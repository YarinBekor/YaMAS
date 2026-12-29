"""Download SRA runs over many connections at once.

A single connection to the SRA is slow after its first seconds, so every file is
cut into small pieces, and one pool of connections, shared by the whole project,
downloads them. The files come from the public SRA copy on AWS and are the same
files prefetch downloads. A run that can't be downloaded this way is returned to
the caller, which gets it with prefetch.
"""
from __future__ import annotations

import argparse
import http.client
import os
import re
import shutil
import ssl
import subprocess
import threading
import time
import urllib.error
import urllib.request
from collections import deque
from concurrent.futures import ThreadPoolExecutor

from tqdm import tqdm

DEFAULT_CONNECTIONS = "auto"
MAX_CONNECTIONS = 100
AUTO_LEVELS = (30, 60, 100)  # what "auto" tries, in this order

PIECE_SIZE = 5_000_000
SLOW_PIECE_SECONDS = 10      # after this, go on with the piece over a new connection
MAX_FAILURES = 6             # failures in a row, without any new data, for one piece
SETTLE_SECONDS = 3
MEASURE_SECONDS = 12
RECHECK_SECONDS = 300        # networks change, so "auto" compares again during a long download
MIN_GAIN = 0.4               # more connections must bring at least 40% of the ideal gain

RUN_PATTERN = re.compile(r"^[SED]RR\d+$")
NETWORK_ERRORS = (urllib.error.URLError, http.client.HTTPException, TimeoutError,
                  ConnectionError, ssl.SSLError)


def connections_arg(value: str):
    """argparse type of --download-connections: a number, or 'auto'."""
    if value == "auto":
        return value
    try:
        number = int(value)
    except ValueError:
        number = 0
    if not 1 <= number <= MAX_CONNECTIONS:
        raise argparse.ArgumentTypeError(f"must be 'auto' or a number from 1 to {MAX_CONNECTIONS}")
    return number


def _url(run: str) -> str:
    return f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"


def _file_size(run: str):
    """Size of the run's file in bytes, or None if it can't be downloaded from AWS."""
    for attempt in range(3):
        try:
            request = urllib.request.Request(_url(run), method="HEAD")
            with urllib.request.urlopen(request, timeout=20) as response:
                return int(response.headers["Content-Length"])
        except urllib.error.HTTPError as error:
            if error.code in (403, 404):
                return None
        except NETWORK_ERRORS:
            pass
        time.sleep(1 + attempt)
    return None


def _is_valid(path: str) -> bool:
    # vdb-validate exits with 0 for a file that is not SRA at all, so check its message too.
    result = subprocess.run(["vdb-validate", path], capture_output=True, text=True)
    return result.returncode == 0 and "is consistent" in result.stdout + result.stderr


class _Download:
    def __init__(self, sizes: dict, partial_dir: str, sra_dir: str, on_ready=lambda run: None):
        self.on_ready = on_ready
        self.sizes, self.partial_dir, self.sra_dir = sizes, partial_dir, sra_dir
        self.lock = threading.Lock()
        self.stop = threading.Event()
        self.pieces = deque()
        self.pieces_left = {}
        self.failed = set()
        self.fatal = None
        self.received = 0
        self.errors = 0
        self.target = 0
        self.threads = {}
        self.validators = ThreadPoolExecutor(4)
        self.bar = tqdm(total=sum(sizes.values()), unit="B", unit_scale=True, desc="downloading")

        for run, size in sizes.items():
            with open(self._partial(run), "wb") as f:
                f.truncate(size)
            starts = range(0, size, PIECE_SIZE)
            self.pieces_left[run] = len(starts)
            self.pieces.extend((run, start, min(start + PIECE_SIZE, size)) for start in starts)

    def left_gb(self) -> float:
        return max(0, sum(self.sizes.values()) - self.received) / 1e9

    def _partial(self, run: str) -> str:
        return os.path.join(self.partial_dir, f"{run}.sra")

    def set_connections(self, number: int):
        """Start missing connections; surplus ones end after their current piece."""
        with self.lock:
            self.target = number
            for i in range(number):
                if i not in self.threads:
                    self.threads[i] = threading.Thread(target=self._work, args=(i,), daemon=True)
                    self.threads[i].start()

    def _work(self, index: int):
        while True:
            with self.lock:
                if self.stop.is_set() or index >= self.target or not self.pieces:
                    del self.threads[index]
                    return
                run, start, end = self.pieces.popleft()
                skip = run in self.failed
            try:
                ok = not skip and self._get_piece(run, start, end)
            except Exception as error:  # not a network problem, for example a full disk
                self.fatal = error
                self.stop.set()
                continue
            with self.lock:
                if not ok:
                    self.failed.add(run)
                self.pieces_left[run] -= 1
                complete = self.pieces_left[run] == 0 and run not in self.failed
            if complete and not self.stop.is_set():
                self.validators.submit(self._finish, run)

    def _get_piece(self, run: str, position: int, end: int) -> bool:
        failures = 0
        with open(self._partial(run), "r+b") as out:
            out.seek(position)
            while position < end:
                if self.stop.is_set():
                    return False
                began, before = time.monotonic(), position
                try:
                    request = urllib.request.Request(
                        _url(run), headers={"Range": f"bytes={position}-{end - 1}"})
                    with urllib.request.urlopen(request, timeout=20) as response:
                        if response.status != 206:
                            return False
                        while position < end and not self.stop.is_set():
                            data = response.read(65536)
                            if not data:
                                break
                            out.write(data)
                            position += len(data)
                            with self.lock:
                                self.received += len(data)
                                self.bar.update(len(data))
                            if time.monotonic() - began > SLOW_PIECE_SECONDS:
                                break  # the rest comes over a new connection
                except NETWORK_ERRORS:
                    with self.lock:
                        self.errors += 1
                if position > before:
                    failures = 0
                elif position < end:
                    failures += 1
                    if failures == MAX_FAILURES:
                        return False
                    self.stop.wait(failures)
        return True

    def _finish(self, run: str):
        """Check a complete file, and only then move it to where prefetch would put it."""
        try:
            if _is_valid(self._partial(run)):
                run_dir = os.path.join(self.sra_dir, run)
                os.makedirs(run_dir, exist_ok=True)
                os.replace(self._partial(run), os.path.join(run_dir, f"{run}.sra"))
                self.on_ready(run)
                return
        except OSError as error:
            print(f"Warning: could not check or move {run}: {error}")
        with self.lock:
            self.failed.add(run)

    def _wait(self, seconds: float) -> bool:
        """Wait; False if the queue ran out meanwhile, so a speed measured now means nothing."""
        until = time.monotonic() + seconds
        while time.monotonic() < until:
            if self.stop.is_set() or not self.pieces:
                return False
            time.sleep(0.2)
        return True

    def _measure(self, number: int):
        """(MB/s, errors) with this many connections, or None if the download ended first."""
        self.set_connections(number)
        if not self._wait(SETTLE_SECONDS):
            return None
        began, received, errors = time.monotonic(), self.received, self.errors
        if not self._wait(MEASURE_SECONDS):
            return None
        speed = (self.received - received) / (time.monotonic() - began) / 1e6
        return speed, self.errors - errors

    def choose_connections(self, best: int) -> int:
        """Raise the number of connections during the download while it pays off.

        `best` is the number to go on with if the download ends before anything is measured.
        """
        best_speed = None
        for number in AUTO_LEVELS:
            result = self._measure(number)
            if result is None:
                break
            speed, errors = result
            tqdm.write(f"  {number} connections: {speed:.1f} MB/s, {errors} errors")
            if best_speed is not None:
                needed = 1 + MIN_GAIN * (number / best - 1)
                if errors > number / 10 or speed < best_speed * needed:
                    break
            best, best_speed = number, speed
        self.set_connections(best)
        if best_speed is not None:
            tqdm.write(f"Selected {best} connections ({best_speed:.1f} MB/s).")
        return best

    def run(self, connections):
        try:
            if connections == "auto":
                best = self.choose_connections(AUTO_LEVELS[0])
                while self._wait(RECHECK_SECONDS):
                    best = self.choose_connections(best)
            else:
                self.set_connections(connections)
            while True:
                with self.lock:
                    active = list(self.threads.values())
                if not active:
                    break
                active[0].join(0.5)
        finally:
            self.stop.set()
            self.validators.shutdown(wait=True)
            self.bar.close()
        if self.fatal:
            raise self.fatal
        return self.failed


def download_runs(accessions: list, project_dir: str, connections=DEFAULT_CONNECTIONS, first: int = None,
                  on_ready=lambda run: None, on_start=lambda download: None) -> list:
    """Download runs to <project_dir>/sra/<run>/<run>.sra; return the accessions left for prefetch.

    The first `first` accessions are downloaded first, and then the others from the largest to the
    smallest; None keeps the order of the list. `on_ready(run)` is called, from another thread, for
    every run that is in its place. `on_start` gets the download, to follow it or to stop it.
    """
    if shutil.which("vdb-validate") is None:
        print("Warning: vdb-validate not found, so files can't be checked. Using prefetch.")
        return accessions

    runs = [a for a in accessions if RUN_PATTERN.match(a)]
    with ThreadPoolExecutor(8) as pool:
        sizes = {run: size for run, size in zip(runs, pool.map(_file_size, runs)) if size}
    if not sizes:
        return accessions
    if first is not None:
        others = sorted((run for run in sizes if run not in accessions[:first]), key=lambda run: -sizes[run])
        sizes = {run: sizes[run] for run in [a for a in accessions[:first] if a in sizes] + others}

    # Unfinished files stay out of sra/, because the next step converts whatever is there.
    partial_dir = os.path.join(project_dir, "sra_partial")
    os.makedirs(partial_dir, exist_ok=True)
    try:
        download = _Download(sizes, partial_dir, os.path.join(project_dir, "sra"), on_ready)
        on_start(download)
        failed = download.run(connections)
    finally:
        shutil.rmtree(partial_dir, ignore_errors=True)
    return [a for a in accessions if a not in sizes or a in failed]
