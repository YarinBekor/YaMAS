from __future__ import annotations
import os
import csv
import os.path
import pickle
import datetime
from metaphlan.utils.merge_metaphlan_tables import merge
from .utilities import run_cmd, ReadsData
import json
import shutil
from collections import Counter

# Correct import
from .generate_pathways import run_humann_pipeline
from pathlib import Path

from .generate_dehost import run_dehost_pipeline  
from .parallel_download import download_runs, DEFAULT_CONNECTIONS
from .parallel_samples import FASTERQ_DUMP, METAPHLAN, READ_COUNTS, input_gb, plan, run_samples, threads_or_free
from .shotgun_counts import add_read_counts, read_stats_command, samples_to_count
from typing import Union

CONDA_PREFIX = os.environ.get("CONDA_PREFIX", None)

def check_input(acc_list: str):
    print("Input path:", acc_list, "... ", end=" ")
    if not (os.path.exists(acc_list)):
        print("Invalid. File does not exist.")
    elif not (os.path.isfile(acc_list)):
        print("Invalid. Not a file.")
    else:
        print("Valid.")
        
def create_dir(dir_name, specific_location):
    if specific_location:
        dir_path = os.path.join(os.path.abspath(specific_location), dir_name)
    else:
        dir_path = os.path.abspath(dir_name)

    os.makedirs(dir_path, exist_ok=True)
    print(f"{dir_path} created.")

    for sub in ['sra', 'fastq', 'qza', 'vis', 'humann_results', 'export']:
        os.makedirs(os.path.join(dir_path, sub), exist_ok=True)

    return dir_path

def read_accessions(acc_list: str) -> list:
    with open(acc_list) as f:
        accessions = list(dict.fromkeys(line.strip() for line in f if line.strip()))
    if not accessions:
        print(f"Warning: no runs to download in {acc_list}. The NCBI search may have failed; try again.")
    return accessions

def move_from_ncbi_folder(dir_path: str):
    """Some prefetch settings ignore the output folder, so collect the files from the default one."""
    repo_root = Path(os.environ.get("NCBI_VDB_REPOSITORY_ROOT", Path.home() / "ncbi"))
    src_dir   = repo_root / "public" / "sra"
    dst_dir   = Path(dir_path) / "sra"
    
    if src_dir.exists():
        for sra_file in src_dir.glob("*.sra"):
            shutil.move(str(sra_file), str(dst_dir / sra_file.name))
            print(f"moved {sra_file} -> {dst_dir/sra_file.name}")

def download_data_from_sra(dir_path: str, acc_list: str = "", connections=DEFAULT_CONNECTIONS):
    sra_dir = os.path.join(dir_path, 'sra')
    accessions = read_accessions(acc_list)
    if not accessions:
        return

    remaining = download_runs(accessions, dir_path, connections)
    print(f"{len(accessions) - len(remaining)} of {len(accessions)} runs downloaded in parallel.")
    if not remaining:
        return

    print(f"Downloading the other {len(remaining)} with prefetch: {' '.join(remaining[:10])}")
    prefetch_list = os.path.join(dir_path, 'prefetch_list.txt')
    with open(prefetch_list, 'w') as f:
        f.write('\n'.join(remaining) + '\n')
    run_cmd(['prefetch',
             "--option-file", prefetch_list,
             "--output-directory", sra_dir,
             "--max-size", "100G"])
    move_from_ncbi_folder(dir_path)

def sra_file(item_path: str):
    """The file to convert for an item of the sra folder, or None for an empty folder."""
    if not os.path.isdir(item_path):
        return item_path
    nested_files = os.listdir(item_path)
    return os.path.join(item_path, nested_files[0]) if nested_files else None

def fasterq_dump_command(target_sra: str, fastq_path: str) -> str:
    return f"fasterq-dump --split-files {target_sra} -O {fastq_path}"

def is_paired(fastqs: list) -> bool:
    """Whether the project is paired-end, by the first three file names."""
    prefix_counts = Counter(f.split("_")[0] for f in sorted(fastqs)[:3])
    return any(count == 2 for count in prefix_counts.values())

def sra_to_fastq(dir_path: str, as_single, threads=None, parallel_samples=None):
    print(f"converting files from .sra to .fastq.")
    sra_root = os.path.join(dir_path, "sra")
    fastq_path = os.path.join(dir_path, "fastq")
    
    if not os.path.exists(sra_root):
        if os.path.exists(fastq_path) and os.listdir(fastq_path):
             pass 
        else:
             print("Warning: SRA directory missing and no FastQ files found.")
        return ReadsData(dir_path, fwd=True, rev=False)

    commands, sizes = {}, {}
    for item in sorted(os.listdir(sra_root)):
        target_sra = sra_file(os.path.join(sra_root, item))
        if target_sra is None: continue
        commands[item] = fasterq_dump_command(target_sra, fastq_path)
        sizes[item] = input_gb([target_sra])

    parallel_samples, _ = plan(FASTERQ_DUMP, len(commands), threads, parallel_samples)
    os.makedirs(fastq_path, exist_ok=True)
    run_samples(FASTERQ_DUMP, commands, dir_path, os.path.join(dir_path, "fasterq-dump.log"),
                parallel_samples, sizes)

    if is_paired([f for f in os.listdir(fastq_path) if f.endswith(".fastq") or f.endswith(".fq")]):
        if as_single:
            run_cmd([f"rm {os.path.join(fastq_path, '*_2.fastq')}"])
            print("Single reads requested - reverse reads deleted.")
            return ReadsData(dir_path, fwd=True, rev=False)
        else:
            return ReadsData(dir_path, fwd=True, rev=True)

    return ReadsData(dir_path, fwd=True, rev=False)

def create_manifest(reads_data: ReadsData):
    base_dir = os.path.abspath(reads_data.dir_path)
    fastq_path = os.path.join(base_dir, "fastq")
    manifest_path = os.path.join(base_dir, 'manifest.tsv')
    
    if os.path.exists(os.path.join(base_dir, "sra")) and os.listdir(os.path.join(base_dir, "sra")):
        names = sorted([os.path.splitext(os.path.basename(f))[0] for f in os.listdir(os.path.join(base_dir, "sra"))])
    else:
        fq_files = sorted([f for f in os.listdir(fastq_path) if f.endswith(".fastq")])
        names = sorted(list(set([f.split("_")[0] for f in fq_files])))

    with open(manifest_path, 'w', newline='') as manifest:
        tsv_writer = csv.writer(manifest, delimiter='\t')
        if not reads_data.rev:
            tsv_writer.writerow(["SampleID", "absolute-filepath"])
            for n in names:
                f_path = os.path.join(fastq_path, f"{n}.fastq")
                if not os.path.exists(f_path): f_path = os.path.join(fastq_path, f"{n}_1.fastq")
                if os.path.exists(f_path): tsv_writer.writerow([n, os.path.abspath(f_path)])
        else:
            tsv_writer.writerow(["SampleID", "forward-absolute-filepath", "reverse-absolute-filepath"])
            for n in names:
                f1 = os.path.join(fastq_path, f"{n}_1.fastq")
                f2 = os.path.join(fastq_path, f"{n}_2.fastq")
                if os.path.exists(f1) and os.path.exists(f2):
                    tsv_writer.writerow([n, os.path.abspath(f1), os.path.abspath(f2)])

def run_fastqc_multiqc(reads_data: ReadsData, dataset_id: str, threads: int = 8):
    """Run FastQC on all FASTQ files, then MultiQC to produce a single HTML report.

    Replaces the old qiime import + qiime demux summarize visualization.
    The report is saved as  vis/multiqc_report.html.
    """
    fastq_dir = os.path.join(reads_data.dir_path, "fastq")
    vis_dir = os.path.join(reads_data.dir_path, "vis")
    fastqc_out = os.path.join(vis_dir, "fastqc")
    os.makedirs(fastqc_out, exist_ok=True)

    fastq_files = [
        os.path.join(fastq_dir, f)
        for f in sorted(os.listdir(fastq_dir))
        if f.endswith(".fastq") or f.endswith(".fq")
    ]
    if not fastq_files:
        print("Warning: No FASTQ files found for QC.")
        return None

    file_list = " ".join(fastq_files)
    run_cmd([f"fastqc -t {threads} -o {fastqc_out} {file_list}"])
    run_cmd([f"multiqc {fastqc_out} -o {vis_dir} -f -n {dataset_id}_multiqc_report"])

    report_path = os.path.join(vis_dir, f"{dataset_id}_multiqc_report.html")
    if os.path.exists(report_path):
        print(f"QC report: {report_path}")
    return report_path

# FIXED: Enforce the 'Jun23' database which is compatible with HUMAnN 3.x/4.x
METAPHLAN_INDEX = "mpa_vJun23_CHOCOPhlAnSGB_202307"

def metaphlan_db_param() -> str:
    # Get database directory from environment variable if set, otherwise let MetaPhlan use its default
    db_dir = os.environ.get("METAPHLAN_DB", None)
    return f" --bowtie2db {db_dir}" if db_dir else ""

def metaphlan_install_command(threads: int) -> str:
    """Downloads the database if it is missing. Samples that start together must not all do that."""
    return f"metaphlan --install --nproc {threads} --index {METAPHLAN_INDEX}{metaphlan_db_param()}"

def metaphlan_samples(fastq_files: list, paired: bool) -> list:
    """The name and the files of every sample."""
    if not paired:
        return [(os.path.basename(f), [f]) for f in sorted(fastq_files)]
    samples = []
    for f1 in sorted(f for f in fastq_files if "_1.fastq" in os.path.basename(f)):
        fname = os.path.basename(f1).replace("_1.fastq", "")
        f2 = os.path.join(os.path.dirname(f1), f"{fname}_2.fastq")
        if os.path.exists(f2):
            samples.append((fname, [f1, f2]))
    return samples

def metaphlan_command(dir_path: str, name: str, reads: list, threads: int) -> str:
    map_out = os.path.join(dir_path, "fastq", f"{name}.bowtie2.bz2")
    profile_out = os.path.join(dir_path, "qza", f"{name}_profile.txt")
    return (
        f"metaphlan {','.join(reads)} --input_type fastq "
        f"--nproc {threads} --bowtie2out {map_out} -o {profile_out} "
        f"--index {METAPHLAN_INDEX}{metaphlan_db_param()}"
    )

def merge_profiles(dir_path: str, dataset_id: str):
    export_path = os.path.join(dir_path, "export")
    final_output_path = os.path.join(export_path, f'{dataset_id}_final.txt')
    os.makedirs(export_path, exist_ok=True)
    open(final_output_path, 'a').close()

    # Sorted, so the table is the same whichever sample finished first
    qza_dir = os.path.join(dir_path, 'qza')
    profile_files = [os.path.join(qza_dir, f) for f in sorted(os.listdir(qza_dir)) if f.endswith("_profile.txt")]
    if profile_files:
        with open(final_output_path, 'w') as out:
            merge(profile_files, out, False)

def metaphlan_extraction(reads_data, dataset_id, threads=None, parallel_samples=None):
    """
    Runs MetaPhlAn on each sample and merges the profiles into one table.
    `threads` is the total, shared by the `parallel_samples` that run together; None means the
    best for this computer.
    Returns the samples that failed.
    """
    paired = reads_data.rev and reads_data.fwd
    dir_path = reads_data.dir_path
    fastq_path = os.path.join(dir_path, "fastq")
    qza_dir = os.path.join(dir_path, 'qza')
    samples = metaphlan_samples([os.path.join(fastq_path, f) for f in os.listdir(fastq_path)
                                 if f.endswith(".fastq")], paired)

    parallel_samples, sample_threads = plan(METAPHLAN, len(samples), threads, parallel_samples)
    if parallel_samples > 1 and os.system(metaphlan_install_command(parallel_samples * sample_threads)) != 0:
        print("Warning: could not check the MetaPhlAn database. Running one sample at a time.")
        parallel_samples, sample_threads = plan(METAPHLAN, len(samples), threads, 1)

    commands = {name: metaphlan_command(dir_path, name, reads, sample_threads) for name, reads in samples}
    log_file = os.path.join(qza_dir, f"{dataset_id}_metaphlan.log")
    failed = run_samples(METAPHLAN, commands, qza_dir, log_file, parallel_samples,
                         {name: input_gb(reads) for name, reads in samples})
    if failed:
        print(f"[MetaPhlAn] Warning: {len(failed)} of {len(samples)} samples failed: {' '.join(failed)}")

    merge_profiles(dir_path, dataset_id)
    count_reads(dir_path, dataset_id, threads)
    return failed

def count_command(dir_path: str, name: str) -> str:
    return read_stats_command(dir_path, name, METAPHLAN_INDEX, metaphlan_db_param())

def count_reads(dir_path: str, dataset_id: str, threads=None):
    """Estimated read counts next to the % table (see shotgun_counts.py)."""
    names = samples_to_count(dir_path)
    together = plan(READ_COUNTS, len(names), threads)[0] if names else 1
    run_samples(READ_COUNTS, {name: count_command(dir_path, name) for name in names}, os.path.join(dir_path, "qza"),
                os.path.join(dir_path, "qza", f"{dataset_id}_read_counts.log"), together)
    add_read_counts(dir_path, dataset_id)

def metaphlan_txt_csv(reads_data, dataset_id):
    export_path = os.path.join(reads_data.dir_path, "export")
    input_file = os.path.join(export_path, f"{dataset_id}_final.txt")
    output_file = os.path.join(export_path, f"{dataset_id}_final_table.csv")
    
    if not os.path.exists(input_file):
        print(f"Error: {input_file} not found.")
        return

    with open(input_file, 'r') as txt:
        lines = txt.readlines()
    if not lines: return

    headers = lines[0].strip().split('\t')
    data = [line.strip().split('\t') for line in lines[1:]]
    headers = [h.replace('|', ',') for h in headers]
    data = [[e.replace('|', ',') for e in row] for row in data]
    transposed = list(map(list, zip(*data)))

    with open(output_file, 'w', newline='') as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(headers)
        writer.writerows(transposed)

def name_after_cleaning(name: str):
    """The name of a clean file in the fastq folder, or None if it doesn't go there."""
    if "paired_1" in name:
        return name.split("_kneaddata")[0] + "_1.fastq"
    if "paired_2" in name:
        return name.split("_kneaddata")[0] + "_2.fastq"
    if "_1.fastq" in name and "paired" not in name:
        return name
    return None

# Where a download keeps the clean files until all its samples are done
CLEAN_UNTIL_DONE = "fastq_clean_until_done"

def run_cleaning_pipeline(dir_path, threads=None, backup=False, parallel_samples=None):
    # Left by a download that was interrupted. All the samples are cleaned again here.
    shutil.rmtree(Path(dir_path) / CLEAN_UNTIL_DONE, ignore_errors=True)
    run_dehost_pipeline(dir_path, threads=threads, parallel_samples=parallel_samples)
    
    base = Path(dir_path)
    fastq_dir = base / "fastq"
    fastq_clean = base / "fastq_clean"
    fastq_raw = base / "fastq_raw"
    
    if not fastq_clean.exists() or not list(fastq_clean.iterdir()):
        print("Warning: Cleaning pipeline produced no output. Using raw reads.")
        return

    if backup:
        fastq_raw.mkdir(exist_ok=True)
        for f in fastq_dir.iterdir():
            if f.is_file():
                shutil.move(str(f), str(fastq_raw / f.name))
    else:
        for f in fastq_dir.iterdir():
            if f.is_file():
                os.remove(f)
    
    swapped_count = 0
    for f in fastq_clean.iterdir():
        if f.suffix not in ['.fastq', '.fq']: continue
        
        clean_name = name_after_cleaning(f.name)
        if clean_name:
            shutil.copy2(str(f), str(fastq_dir / clean_name))
            swapped_count += 1
            
    print(f"Swapped {swapped_count} cleaned paired files into active fastq folder.")

    # Remove fastq_clean — contents already copied into fastq/
    if fastq_clean.exists():
        shutil.rmtree(fastq_clean)
        print("[Cleaning] Removed fastq_clean/ to save disk space.")

# --- Main Logic ---

def visualization(acc_list, dataset_id, data_type, verbose_print, specific_location, as_single, 
                  threads: int = None, pathways: str = "no", clean: bool = False,
                  download_connections=DEFAULT_CONNECTIONS, parallel_samples: int = None):
    
    verbose_print("\n" + datetime.datetime.now().strftime('%d/%m/%Y %H:%M:%S'))
    dir_name = f"{dataset_id}-{datetime.datetime.now().strftime('%d-%m-%Y_%H-%M-%S')}"

    verbose_print("Checking inputs...")
    check_input(acc_list)

    verbose_print(f"Creating directory: {dir_name}")
    dir_path = create_dir(dir_name, specific_location)
    json_file_path = f"{dir_path}/metadata.json"

    if data_type == 'Shotgun':
        from .shotgun import process_project  # it uses the functions of this file
        failed = process_project(dir_path, dataset_id, read_accessions(acc_list), as_single, threads, pathways,
                                 clean, download_connections, parallel_samples)
        if not failed:
            print("Shotgun analysis finished successfully.")
        return

    verbose_print("Start download (1/6)")
    download_data_from_sra(dir_path, acc_list, download_connections)
    
    data_json = {"dir_path": dir_path, "dataset_id": dataset_id}
    with open(json_file_path, "w") as jf: json.dump(data_json, jf)

    verbose_print("Start conversion (2/6)")
    reads_data = sra_to_fastq(dir_path, as_single, threads, parallel_samples)

    if clean:
        verbose_print("Running KneadData cleaning...")
        run_cleaning_pipeline(dir_path, threads=threads, backup=False, parallel_samples=parallel_samples)

    data_json.update({
        "type": data_type,
        "read_data_fwd": reads_data.fwd,
        "read_data_rev": reads_data.rev
    })
    with open(json_file_path, "w") as jf: json.dump(data_json, jf)

    verbose_print("Start 16S flow...")
    create_manifest(reads_data)
    verbose_print("Running FastQC + MultiQC for QC visualization...")
    run_fastqc_multiqc(reads_data, dataset_id, threads=threads_or_free(threads))
    pickle.dump(reads_data, open(os.path.join(reads_data.dir_path, "reads_data.pkl"), "wb"))
    print(f"QC visualization saved in {os.path.join(reads_data.dir_path, 'vis')}")
    if reads_data.fwd and reads_data.rev:
        print("Note: The data has both forward and reverse reads.\n"
              "Therefore, you must give the parameters 'trim' and 'trunc' of export() "
              "as comma-separated values (e.g. 13,13 150,200).")
    else:
        print("Note: The data has only a forward read.\n"
              "Therefore, you must give the parameters 'trim' and 'trunc' of export() "
              "as single integer values.")
    return reads_data.dir_path

def visualization_continue_fastq(dataset_id, continue_path, data_type, verbose_print, specific_location, 
                                  threads, pathways, clean, parallel_samples: int = None):
    continue_path = Path(continue_path)
    
    if not (continue_path / "fastq").exists():
        print(f"Warning: Fastq directory not found in {continue_path}")

    reads_data = sra_to_fastq(str(continue_path), as_single=False, threads=threads,
                              parallel_samples=parallel_samples)

    if clean:
        run_cleaning_pipeline(str(continue_path), threads=threads, backup=False, parallel_samples=parallel_samples)

    if data_type in ['16S', '18S']:
         create_manifest(reads_data)
         run_fastqc_multiqc(reads_data, dataset_id, threads=threads_or_free(threads))
         pickle.dump(reads_data, open(os.path.join(reads_data.dir_path, "reads_data.pkl"), "wb"))
    else:
         metaphlan_extraction(reads_data, dataset_id, threads, parallel_samples)
         metaphlan_txt_csv(reads_data, dataset_id)
         if pathways == "yes":
             run_humann_pipeline(str(continue_path), dataset_id, threads, parallel_samples)

def visualization_continue(dataset_id, continue_path, data_type, verbose_print, specific_location, threads, pathways, clean,
                           parallel_samples: int = None):
    if clean:
        run_cleaning_pipeline(str(continue_path), threads=threads, backup=False, parallel_samples=parallel_samples)
    
    try:
        with open(os.path.join(continue_path, 'metadata.json'), 'r') as jf:
            meta = json.load(jf)
            reads_data = ReadsData(str(continue_path), fwd=meta.get("read_data_fwd", True), rev=meta.get("read_data_rev", False))
    except:
        reads_data = ReadsData(str(continue_path), fwd=True, rev=False)

    if data_type in ['16S', '18S']:
         create_manifest(reads_data)
         run_fastqc_multiqc(reads_data, dataset_id, threads=threads_or_free(threads))
         pickle.dump(reads_data, open(os.path.join(reads_data.dir_path, "reads_data.pkl"), "wb"))
    else:
         metaphlan_extraction(reads_data, dataset_id, threads, parallel_samples)
         metaphlan_txt_csv(reads_data, dataset_id)
         if pathways == "yes":
             run_humann_pipeline(str(continue_path), dataset_id, threads, parallel_samples)