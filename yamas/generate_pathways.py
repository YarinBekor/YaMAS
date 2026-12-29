import glob
import shlex
import shutil
from pathlib import Path
from typing import Union
from collections import defaultdict
from .parallel_samples import HUMANN, METAPHLAN, input_gb, plan, run_samples
from .utilities import run_cmd


TABLES = ["genefamilies", "pathabundance", "pathcoverage"]


def group_samples(fastq_files) -> dict:
    """{sample: its files}, so the two files of paired-end reads go together."""
    samples = defaultdict(list)
    for fq in sorted(fastq_files):
        name = fq.name
        # Strip common paired-end suffixes to get the base sample name
        for suffix in ["_1_1.fastq", "_1_2.fastq", "_1.fastq", "_2.fastq", ".fastq", ".fq"]:
            if name.endswith(suffix):
                sample_name = name.replace(suffix, "")
                break
        samples[sample_name].append(fq)
    return samples


def _input_file(sample_name: str, files: list, humann_dir: Path) -> Path:
    """What HUMAnN reads: the file of the sample, or a temporary one with both files."""
    return humann_dir / f"{sample_name}_temp_concat.fastq" if len(files) > 1 else files[0]


def find_profile(sample_name: str, files: list, qza_dir: Path):
    """The MetaPhlAn profile of a sample, or None."""
    # MetaPhlAn names the profile after the sample, or after the file for single-end reads.
    # After cleaning, the sample name has an extra "_1".
    return next((path for path in (qza_dir / f"{sample_name}_profile.txt",
                                   qza_dir / f"{sample_name}_1_profile.txt",
                                   qza_dir / f"{sorted(files)[0].name}_profile.txt") if path.exists()), None)


def humann_command(sample_name: str, files: list, humann_dir: Path, profile_path, threads: int) -> str:
    files = sorted(files) # Ensure _1 comes before _2
    input_fastq = _input_file(sample_name, files, humann_dir)
    cmd_parts = [
        "humann",
        f"--input {shlex.quote(str(input_fastq))}",
        f"--output {shlex.quote(str(humann_dir))}",
        f"--threads {threads}",
        "--input-format fastq",
        "--remove-temp-output"
    ]

    # Skip taxonomic prescreen if profile exists
    if profile_path:
        cmd_parts.append(f"--taxonomic-profile {shlex.quote(str(profile_path))}")

    command = " ".join(cmd_parts)
    if len(files) > 1:
        # The temp file exists only while its sample runs, to save disk space
        temp = shlex.quote(str(input_fastq))
        sources = " ".join(shlex.quote(str(f)) for f in files)
        command = f"cat {sources} > {temp} && {command}; code=$?; rm -f {temp}; exit $code"
    return command


def run_humann_pipeline(dir_path: Union[str, Path], dataset_id: str, threads: int = None,
                        parallel_samples: int = None) -> list:
    """
    Runs HUMAnN on each sample individually (concatenating Paired-end if needed), 
    then joins the tables so the final output is exactly 4 files: 3 merged tables and 1 log file.
    `threads` is the total, shared by the `parallel_samples` that run together; None means the
    best for this computer.
    Returns the samples that failed; if there are any, the tables of each sample are kept too.
    """
    base_dir = Path(dir_path)
    fastq_dir = base_dir / "fastq"
    qza_dir = base_dir / "qza"
    humann_dir = base_dir / "humann_results"
    humann_dir.mkdir(parents=True, exist_ok=True)

    print(f"[HUMAnN] Starting pipeline for dataset: {dataset_id}")

    all_fastq = sorted(list(fastq_dir.glob("*.fastq")) + list(fastq_dir.glob("*.fq")))
    if not all_fastq:
        print(f"[HUMAnN] No FASTQ files found in {fastq_dir}. Aborting.")
        return

    log_file = humann_dir / f"{dataset_id}_humann.log"
    if log_file.exists():
        log_file.unlink()

    # 1. Group files by sample to handle Paired-end data correctly
    samples = group_samples(all_fastq)

    print(f"[HUMAnN] Found {len(samples)} sample(s) from {len(all_fastq)} FASTQ file(s). Running HUMAnN per sample...")

    # 2. Run HUMAnN on the samples
    parallel_samples, sample_threads = plan(HUMANN, len(samples), threads, parallel_samples)

    commands = {}
    sample_memory = HUMANN.memory_gb
    for sample_name, fq_list in samples.items():
        profile_path = find_profile(sample_name, fq_list, qza_dir)
        if not profile_path:
            print(f"  -> Warning: Profile not found for {sample_name}. HUMAnN will run MetaPhlAn internally.")
            sample_memory = METAPHLAN.memory_gb
        commands[sample_name] = humann_command(sample_name, fq_list, humann_dir, profile_path, sample_threads)

    failed = run_samples(HUMANN, commands, humann_dir, log_file, parallel_samples,
                         {name: input_gb(files) for name, files in samples.items()}, sample_memory)
    join_humann_tables(humann_dir, dataset_id, samples, failed)
    return failed


def join_humann_tables(humann_dir: Path, dataset_id: str, samples: dict, failed: list):
    """Turn the tables of all the samples into the 3 final ones, and remove what isn't needed."""
    log_file = humann_dir / f"{dataset_id}_humann.log"
    stems = {name: _input_file(name, files, humann_dir).stem for name, files in samples.items()}

    # A sample that was stopped leaves its temporary files
    for sample_name, stem in stems.items():
        if len(samples[sample_name]) > 1:
            (humann_dir / f"{stem}.fastq").unlink(missing_ok=True)
        if sample_name not in failed:
            for temp_dir in humann_dir.glob(f"{glob.escape(stem)}_humann_temp_*"):
                shutil.rmtree(temp_dir, ignore_errors=True)

    for sample_name in failed:
        for table in TABLES:  # a failed sample may leave only some of its tables
            (humann_dir / f"{stems[sample_name]}_{table}.tsv").unlink(missing_ok=True)
    if len(failed) == len(samples):
        print(f"[HUMAnN] All samples failed, so there are no tables. See {log_file}")
        return

    # 3. Join the individual tables into 3 merged matrices
    print("\n[HUMAnN] Joining tables across all samples...")
    joined = True
    for table in TABLES:
        out_merged = humann_dir / f"{dataset_id}_merged_{table}.tsv"
        out_merged.unlink(missing_ok=True)  # from an earlier run; it would be joined as a sample
        join_cmd = (
            f"humann_join_tables --input {shlex.quote(str(humann_dir))} "
            f"--output {shlex.quote(str(out_merged))} --file_name {table}"
        )
        run_cmd([join_cmd], strict=False)
        joined = joined and out_merged.exists()

    # 4. Cleanup: Remove individual sample TSVs, keeping only the 3 merged tables + log
    if failed or not joined:
        print("[HUMAnN] Not everything succeeded, so the tables of each sample are kept.")
    else:
        print("[HUMAnN] Cleaning up intermediate sample files...")
        for stem in stems.values():
            for table in TABLES:
                (humann_dir / f"{stem}_{table}.tsv").unlink(missing_ok=True)

    # 5. Fix column headers in the final merged files
    print("\n[HUMAnN] Formatting column headers in final tables...")
    for table in TABLES:
        merged_file = humann_dir / f"{dataset_id}_merged_{table}.tsv"
        if merged_file.exists():
            with open(merged_file, 'r') as f:
                lines = f.readlines()
            
            if lines:
                headers = lines[0].strip('\n').split('\t')
                clean_headers = []
                for h in headers:
                    if h.startswith("#"):
                        clean_headers.append(h)  # Keep "# Pathway" or "# Gene Family"
                    else:
                        # מחיקת החלקים המיותרים בלבד:
                        clean_h = h.replace("_temp_concat", "").replace("-RPKs", "")
                        clean_headers.append(clean_h)
                
                lines[0] = '\t'.join(clean_headers) + '\n'
                
                with open(merged_file, 'w') as f:
                    f.writelines(lines)

    print(f"\n[HUMAnN] Pipeline complete! Final output files in {humann_dir}:")
    for f in sorted(humann_dir.iterdir()):
        if f.is_file():
            print(f"  - {f.name}")
    if failed:
        print(f"\n[HUMAnN] Warning: {len(failed)} of {len(samples)} samples failed and are missing "
              f"from the merged tables: {' '.join(failed)}")
