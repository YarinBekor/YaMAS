"""Process a Shotgun project while it downloads.

Every sample goes through all its steps on its own, as soon as it is downloaded:
fasterq-dump, KneadData (with --clean), MetaPhlAn with its read counts, and HUMAnN (with --pathways yes).
The commands and the final tables are the same as when every step waits for all the
samples; only what depends on the whole project waits:
  - whether it is paired-end, which the first three FASTQ names tell;
  - whether cleaning gave no output at all, and then the raw reads are used;
  - the merged tables.
"""
import json
import queue
import shutil
import subprocess
import threading
from dataclasses import replace
from pathlib import Path

from .create_visualization import (CLEAN_UNTIL_DONE, METAPHLAN_INDEX, count_command, fasterq_dump_command,
                                   is_paired, merge_profiles, metaphlan_command, metaphlan_install_command,
                                   metaphlan_samples, metaphlan_txt_csv, move_from_ncbi_folder,
                                   name_after_cleaning, sra_file)
from .generate_dehost import clean_files, find_host_db, group_samples, kneaddata_command
from .generate_pathways import find_profile, group_samples as group_for_humann, humann_command, join_humann_tables
from .parallel_download import download_runs
from .parallel_samples import (FASTERQ_DUMP, HUMANN, KNEADDATA, METAPHLAN, READ_COUNTS, Task, Tool, input_gb,
                               run_tasks, say)
from .shotgun_counts import add_read_counts, samples_to_count
from .utilities import ReadsData

METAPHLAN_DB = Tool("MetaPhlAn database", 1, 1, 1, may_idle=True)
STEPS = [tool.name for tool in (METAPHLAN_DB, FASTERQ_DUMP, KNEADDATA, METAPHLAN, READ_COUNTS, HUMANN)]
DISK_PER_DOWNLOADED_GB = 8  # the SRA file and its FASTQ files, compared to the SRA file


class _Downloader(threading.Thread):
    """Downloads the project in the background, and puts every finished item of sra/ in `ready`."""

    def __init__(self, dir_path: Path, accessions: list, connections):
        super().__init__(daemon=True)
        self.dir_path, self.accessions, self.connections = dir_path, accessions, connections
        self.ready = queue.Queue()      # (accession, items of sra/); no items if it failed
        self.error = None
        self.stopped = threading.Event()
        self.current = None             # the parallel download, once it started

    def run(self):
        try:
            self._download()
        except BaseException as error:
            self.error = error

    def _download(self):
        # The first names tell if the project is paired-end, so everything waits for them.
        # Then the largest, so no long sample is left for the end.
        first = sorted(self.accessions)[:3]
        order = first + [a for a in self.accessions if a not in first]
        remaining = download_runs(order, str(self.dir_path), self.connections, len(first),
                                  on_ready=lambda run: self.ready.put((run, [run])), on_start=self._follow)
        if self.stopped.is_set():
            return
        say(f"{len(order) - len(remaining)} of {len(order)} runs downloaded in parallel.")
        if not remaining:
            return

        say(f"Downloading the other {len(remaining)} with prefetch: {' '.join(remaining[:10])}")
        sra_dir = self.dir_path / "sra"
        for accession in remaining:
            before = self._items()
            process = subprocess.Popen(["prefetch", accession, "--output-directory", str(sra_dir),
                                        "--max-size", "100G"], stdin=subprocess.DEVNULL)
            while process.poll() is None:
                if self.stopped.wait(0.5):
                    process.terminate()
                    return
            if process.returncode != 0:
                say(f"Warning: prefetch failed for {accession}.")
            self.ready.put((accession, sorted(self._items() - before)))
        before = self._items()
        move_from_ncbi_folder(str(self.dir_path))
        self.ready.put((None, sorted(self._items() - before)))

    def _follow(self, download):
        self.current = download
        if self.stopped.is_set():
            download.stop.set()

    def left_gb(self) -> float:
        return self.current.left_gb() if self.current and self.is_alive() else 0

    def _items(self) -> set:
        return {item.name for item in (self.dir_path / "sra").iterdir()}

    def stop(self):
        self.stopped.set()
        if self.current:
            self.current.stop.set()
        self.join(30)


class _Project:
    def __init__(self, dir_path, dataset_id, accessions, as_single, pathways, clean, downloader):
        self.dir_path, self.dataset_id = Path(dir_path), dataset_id
        self.as_single, self.pathways = as_single, pathways
        self.downloader = downloader
        self.fastq_dir, self.knead_dir = self.dir_path / "fastq", self.dir_path / "knead_out"
        self.qza_dir, self.humann_dir = self.dir_path / "qza", self.dir_path / "humann_results"

        self.host_db = find_host_db() if clean else None
        # Clean files replace the raw ones only when all the samples are done, so a project that was
        # interrupted never has both kinds in fastq/, and --continue_from_fastq works on it.
        self.clean_dir = self.dir_path / CLEAN_UNTIL_DONE
        if self.host_db:
            self.knead_dir.mkdir(exist_ok=True)
            self.clean_dir.mkdir()
        self.logs = {FASTERQ_DUMP.name: self.dir_path / "fasterq-dump.log",
                     KNEADDATA.name: self.knead_dir / "kneaddata.log",
                     METAPHLAN.name: self.qza_dir / f"{dataset_id}_metaphlan.log",
                     METAPHLAN_DB.name: self.qza_dir / f"{dataset_id}_metaphlan.log",
                     READ_COUNTS.name: self.qza_dir / f"{dataset_id}_read_counts.log",
                     HUMANN.name: self.humann_dir / f"{dataset_id}_humann.log"}

        self.downloading = set(accessions)
        self.arrived = set()
        self.converting = set()
        self.converted = {}             # item of sra/: its FASTQ files, until the layout is known
        self.fastq_names = []           # of all the converted runs
        self.any_clean_output = False
        self.paired = None              # not known yet
        self.delete_reverse = False
        self.metaphlan = METAPHLAN
        self.database_ready = False
        self.waiting_for_database = []
        self.raw = []                   # files that went through the cleaning
        self.without_clean_output = []  # raw files of every such run
        self.started = {step: 0 for step in STEPS}  # samples that reached the step
        self.humann_samples = {}

    # --- What the scheduler asks ---

    def new_tasks(self):
        """Tasks that became ready, or None when nothing more will come."""
        if not self.database_ready and not self.started[METAPHLAN_DB.name]:
            return [self._task(METAPHLAN_DB, METAPHLAN_INDEX, metaphlan_install_command, [],
                               self._after_database)]
        finished = not self.downloader.is_alive()  # before the queue is emptied, so nothing is missed
        tasks = []
        while True:
            try:
                accession, items = self.downloader.ready.get_nowait()
            except queue.Empty:
                break
            self.downloading.discard(accession)
            if items:
                self.arrived.add(accession)
            tasks += [task for item in items for task in self._convert(item)]
        if self.downloader.error:
            raise self.downloader.error
        if finished:
            self.downloading.clear()
        tasks += self._check_layout()
        return None if finished and not tasks else tasks

    def to_start(self, tool) -> int:
        """How many samples still have to start this step."""
        expected = len(self.downloading) + self.started[FASTERQ_DUMP.name]
        return expected - self.started[tool.name]

    # --- The steps of one run ---

    def _task(self, tool, name, command, files, finished, memory_gb=0):
        return Task(tool, name, command, self.logs[tool.name].parent, self.logs[tool.name],
                    input_gb(files), memory_gb, finished, on_start=self._count)

    def _count(self, task):
        self.started[task.tool.name] += 1

    def _convert(self, item: str) -> list:
        source = sra_file(str(self.dir_path / "sra" / item))
        if source is None:
            return []
        self.converting.add(item)
        return [self._task(FASTERQ_DUMP, item, lambda _: fasterq_dump_command(source, str(self.fastq_dir)),
                           [source], lambda succeeded: self._after_conversion(item))]

    def _after_conversion(self, item: str) -> list:
        run = item.split(".")[0]
        files = [f for f in self.fastq_dir.iterdir()
                 if f.suffix in (".fastq", ".fq") and f.name[len(run):len(run) + 1] in (".", "_")
                 and f.name.startswith(run)]
        self.converting.discard(item)
        self.converted[item] = files
        self.fastq_names += [f.name for f in files]
        return self._check_layout()

    def _check_layout(self) -> list:
        """Find if the project is paired-end once its first three FASTQ names are known."""
        if self.paired is None:
            first = sorted(self.fastq_names)[:3]
            missing = self.downloading | self.converting
            # The name of a run that isn't here yet starts with its accession, so it can't come
            # before its "<accession>.". Other accessions hold runs of unknown names.
            known = len(first) == 3 and all(m[1:3] == "RR" and m.split(".")[0] + "." > first[2] for m in missing)
            if missing and not known:
                return []
            paired = is_paired(first)
            self.delete_reverse = paired and self.as_single
            self.paired = paired and not self.as_single
            say(f"The project is {'paired-end' if paired else 'single-end'}."
                + (" Single reads requested - reverse reads are deleted." if self.delete_reverse else ""))
            self._save_metadata()
        tasks = [task for files in self.converted.values() for task in self._after_layout(files)]
        self.converted.clear()
        return tasks

    def _save_metadata(self):
        details = {"dir_path": str(self.dir_path), "dataset_id": self.dataset_id, "type": "Shotgun"}
        if self.paired is not None:
            details.update(read_data_fwd=True, read_data_rev=self.paired)
        (self.dir_path / "metadata.json").write_text(json.dumps(details))

    def _after_layout(self, files: list) -> list:
        if self.delete_reverse:
            for f in files:
                if f.name.endswith("_2.fastq"):
                    f.unlink()
            files = [f for f in files if f.exists()]
        if not files:
            return []
        if not self.host_db:
            return self._profile(files)

        samples = group_samples(files)
        left = set(samples)

        def after_sample(name):
            left.discard(name)
            return [] if left else self._after_cleaning(files, samples)

        tasks = []
        for name, sample_files in samples.items():
            out_dir = self.knead_dir / name
            out_dir.mkdir(exist_ok=True)
            tasks.append(self._task(
                KNEADDATA, name,
                lambda threads, f=sample_files, o=out_dir: kneaddata_command(f, o, self.host_db, threads),
                sample_files, lambda succeeded, n=name: after_sample(n)))
        return tasks

    def _after_cleaning(self, raw: list, samples: dict) -> list:
        self.raw += raw
        clean = [f for name, files in samples.items() for f in clean_files(files, self.knead_dir / name)]
        if not clean:
            # The raw reads are used only if no run has a clean output, so wait for the others
            self.without_clean_output.append(raw)
            return []
        self.any_clean_output = True
        files = []
        for f in clean:
            name = name_after_cleaning(f.name)
            if name:
                shutil.copy2(f, self.clean_dir / name)
                files.append(self.clean_dir / name)
        return self._profile(files)

    def after_all_cleaned(self) -> list:
        """What to do with the runs that have no clean output, when all the runs are done."""
        runs, self.without_clean_output = self.without_clean_output, []
        if self.any_clean_output:
            return []
        if runs:
            say("Warning: Cleaning pipeline produced no output. Using raw reads.")
        return [task for files in runs for task in self._profile(files)]

    def use_clean_files(self):
        """Replace the raw files in fastq/ with the clean ones."""
        if self.any_clean_output:
            for f in self.raw:
                f.unlink()
            for f in list(self.clean_dir.iterdir()):
                f.replace(self.fastq_dir / f.name)
        if self.host_db:
            self.clean_dir.rmdir()

    def _after_database(self, succeeded: bool) -> list:
        if not succeeded:
            say("Warning: could not check the MetaPhlAn database. Running MetaPhlAn on one sample at a time.")
            self.metaphlan = replace(METAPHLAN, max_together=1)
        self.database_ready = True
        waiting, self.waiting_for_database = self.waiting_for_database, []
        return [task for files in waiting for task in self._profile(files)]

    def _profile(self, files: list) -> list:
        if not self.database_ready:
            self.waiting_for_database.append(files)
            return []
        samples = metaphlan_samples([str(f) for f in files if f.suffix == ".fastq"], self.paired)
        left = {name for name, _ in samples}

        def after_sample(name):
            left.discard(name)
            return self._count_reads(name) + ([] if left else self._pathways(files))

        tasks = [self._task(self.metaphlan, name,
                            lambda threads, n=name, r=reads: metaphlan_command(str(self.dir_path), n, r, threads),
                            reads, lambda succeeded, n=name: after_sample(n))
                 for name, reads in samples]
        return tasks or self._pathways(files)

    def _count_reads(self, name: str) -> list:
        if name not in samples_to_count(str(self.dir_path)):
            return []
        return [self._task(READ_COUNTS, name, lambda _: count_command(str(self.dir_path), name), [],
                           lambda succeeded: [])]

    def _pathways(self, files: list) -> list:
        if self.pathways != "yes":
            return []
        tasks = []
        for name, sample_files in group_for_humann(files).items():
            self.humann_samples[name] = sample_files
            profile = find_profile(name, sample_files, self.qza_dir)
            if not profile:
                say(f"  -> Warning: Profile not found for {name}. HUMAnN will run MetaPhlAn internally.")
            tasks.append(self._task(
                HUMANN, name,
                lambda threads, n=name, f=sample_files, p=profile: humann_command(n, f, self.humann_dir, p, threads),
                sample_files, lambda succeeded: [], 0 if profile else METAPHLAN.memory_gb))
        return tasks


def process_project(dir_path: str, dataset_id: str, accessions: list, as_single: bool, threads, pathways: str,
                    clean: bool, connections, parallel_samples) -> list:
    """Download and process a project; return the names of the samples that failed in some step."""
    downloader = _Downloader(Path(dir_path), accessions, connections)
    project = _Project(dir_path, dataset_id, accessions, as_single, pathways, clean, downloader)
    project._save_metadata()
    downloader.start()

    try:
        failed = run_tasks(STEPS, project.new_tasks, project.to_start, threads, parallel_samples,
                           lambda: downloader.left_gb() * DISK_PER_DOWNLOADED_GB)
        raw = project.after_all_cleaned()
        if raw:
            failed += run_tasks(STEPS, iter([raw, None]).__next__, project.to_start, threads, parallel_samples)
    finally:
        downloader.stop()
    project.use_clean_files()

    merge_profiles(dir_path, dataset_id)
    add_read_counts(dir_path, dataset_id)
    metaphlan_txt_csv(ReadsData(dir_path, fwd=True, rev=bool(project.paired)), dataset_id)
    if pathways == "yes":
        if project.humann_samples:
            humann_failed = [task.name for task in failed if task.tool.name == HUMANN.name]
            join_humann_tables(project.humann_dir, dataset_id, project.humann_samples, humann_failed)
        else:
            print(f"[HUMAnN] No FASTQ files found in {project.fastq_dir}. Aborting.")

    # add_read_counts() already told about samples without counts; all their other results are complete
    failed = [task for task in failed if task.tool.name not in (METAPHLAN_DB.name, READ_COUNTS.name)]
    missing = [a for a in accessions if a not in project.arrived]
    if missing:
        print(f"[Download] Warning: failed for {len(missing)} run(s): {' '.join(missing)}")
    for tool in (FASTERQ_DUMP, KNEADDATA, METAPHLAN, HUMANN):
        names = sorted({task.name for task in failed if task.tool.name == tool.name})
        if names:
            print(f"[{tool.name}] Warning: failed for {len(names)} sample(s): {' '.join(names)}. "
                  f"See {project.logs[tool.name]}")
    return missing + [task.name for task in failed]
