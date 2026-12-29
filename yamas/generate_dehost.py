import os
import shutil
from pathlib import Path
from typing import Union
from .parallel_samples import KNEADDATA, input_gb, plan, run_samples

def _validate_host_db(db_path: Union[str, Path]) -> Path:
    db_dir = Path(db_path)
    # Check root
    bt2_files = list(db_dir.glob("*.bt2")) + list(db_dir.glob("*.bt2l"))
    if bt2_files: return db_dir

    # Check subdirs
    for sub in ["human_genome", "bowtie2", "human_genome/bowtie2"]:
        check_path = db_dir / sub
        if check_path.exists():
            bt2_files = list(check_path.glob("*.bt2")) + list(check_path.glob("*.bt2l"))
            if bt2_files: return check_path

    raise FileNotFoundError(f"[generate_dehost] Host DB not found in {db_dir}")

def find_host_db():
    """The folder of the host database, or None if cleaning can't run."""
    host_db_path = os.environ.get("YAMAS_HOST_DB")
    if not host_db_path:
        print("Warning: YAMAS_HOST_DB not set. Skipping.")
        return None

    try:
        return _validate_host_db(host_db_path)
    except FileNotFoundError as e:
        print(e)
        raise

def group_samples(fastq_files) -> dict:
    """{sample: its files}"""
    samples = {}
    for f in sorted(fastq_files):
        if "_1.fastq" in f.name:
            s = f.name.replace("_1.fastq", "")
        elif "_2.fastq" in f.name:
            s = f.name.replace("_2.fastq", "")
        else:
            s = f.stem
        samples.setdefault(s, []).append(f)
    return samples

def kneaddata_command(files: list, sample_out_dir: Path, db_path: Path, threads: int) -> str:
    # FIXED COMMAND: Bypass trimming to avoid Java memory crashes completely
    cmd = [
        "kneaddata",
        f"--threads {threads}",
        f"--reference-db {db_path}",
        f"--output {sample_out_dir}",
        "--bypass-trim", # Skip Trimmomatic (Solves memory crash + argument error)
        "--bypass-trf"   # Skip TRF
    ]

    files = sorted(files)
    if len(files) == 2:
        cmd.append(f"--input1 {files[0]}")
        cmd.append(f"--input2 {files[1]}")
    elif len(files) == 1:
        cmd.append(f"--input {files[0]}")

    return " ".join(cmd) + f" > {sample_out_dir}/kneaddata.log 2>&1"

def clean_files(files: list, sample_out_dir: Path) -> list:
    """The final clean outputs of a sample, without the intermediate ones."""
    return [f for f in sample_out_dir.glob("*.fastq")
            if ("paired_" in f.name and "contam" not in f.name)
            or (len(files) == 1 and "kneaddata.fastq" in f.name)]

def run_dehost_pipeline(dir_path: Union[str, Path], threads: int = None, parallel_samples: int = None):
    base_dir = Path(dir_path)
    fastq_dir = base_dir / "fastq"
    knead_out_base = base_dir / "knead_out"
    knead_out_base.mkdir(parents=True, exist_ok=True)
    
    valid_db_path = find_host_db()
    if valid_db_path is None:
        return

    samples = group_samples(list(fastq_dir.glob("*.fastq")) + list(fastq_dir.glob("*.fq")))

    print(f"[KneadData] Found {len(samples)} samples.")
    parallel_samples, sample_threads = plan(KNEADDATA, len(samples), threads, parallel_samples)

    commands = {}
    for sample_name, files in samples.items():
        sample_out_dir = knead_out_base / sample_name
        sample_out_dir.mkdir(parents=True, exist_ok=True)

        commands[sample_name] = kneaddata_command(files, sample_out_dir, valid_db_path, sample_threads)

    run_samples(KNEADDATA, commands, knead_out_base, knead_out_base / "kneaddata.log", parallel_samples,
                {name: input_gb(files) for name, files in samples.items()})

    for sample_name, files in samples.items():
        sample_out_dir = knead_out_base / sample_name
        clean_fastq_dir = base_dir / "fastq_clean"
        clean_fastq_dir.mkdir(parents=True, exist_ok=True)
        
        for f in clean_files(files, sample_out_dir):
            shutil.copy2(str(f), str(clean_fastq_dir / f.name))
