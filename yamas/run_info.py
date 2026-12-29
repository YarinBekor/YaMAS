"""Save the NCBI details of every accession in an --acc_list file."""
from __future__ import annotations

import csv
import os
import shlex
import signal
import subprocess
import tempfile
import threading

from .parallel_download import RUN_PATTERN

BATCH_SIZE = 100
QUERY_TIMEOUT = 180  # seconds
ATTEMPTS = 3


def _query(command: str) -> list:
    """Run an NCBI query; return its table, header first, or [] if it failed."""
    with tempfile.TemporaryFile("w+", newline="") as out:
        process = subprocess.Popen(command, shell=True, stdin=subprocess.DEVNULL, stdout=out,
                                   stderr=subprocess.DEVNULL, start_new_session=True)
        try:
            process.wait(timeout=QUERY_TIMEOUT)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            return []
        out.seek(0)
        rows = [row for row in csv.reader(out) if row]
    return rows if rows and rows[0][0] == "Run" else []


def _save(accessions: list, csv_path: str):
    runs = [a for a in accessions if RUN_PATTERN.match(a)]
    others = [a for a in accessions if not RUN_PATTERN.match(a)]
    header, found = None, {}

    missing = runs
    for _ in range(ATTEMPTS):
        for i in range(0, len(missing), BATCH_SIZE):
            table = _query(f"efetch -db sra -id {','.join(missing[i:i + BATCH_SIZE])} -format runinfo")
            header = header or (table[0] if table else None)
            found.update((row[0], row) for row in table[1:])
        missing = [run for run in missing if run not in found]
        if not missing:
            break

    # Experiments, samples and projects can hold several runs, so each has its own search.
    for accession in others:
        for _ in range(ATTEMPTS):
            table = _query(f"esearch -db sra -query {shlex.quote(accession)} | efetch -format runinfo")
            if table:
                break
        else:
            missing.append(accession)
            continue
        header = header or table[0]
        found.update((row[0], row) for row in table[1:])

    if found:
        with open(csv_path, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([header, *found.values()])
    if missing:
        print(f"Warning: NCBI returned no details for {len(missing)} accessions, so they are not in "
              f"{csv_path}: {' '.join(missing[:10])}. This does not affect the download.")


def save_run_info(accessions: list, csv_path: str) -> threading.Thread:
    """Write the details to csv_path in the background. Join the returned thread to wait for it."""
    def work():
        try:
            _save(accessions, os.path.abspath(csv_path))
        except Exception as error:
            print(f"Warning: could not save {csv_path}: {error}. This does not affect the download.")

    thread = threading.Thread(target=work, daemon=True)
    thread.start()
    return thread
