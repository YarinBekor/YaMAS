"""Choose how many samples to process together on this computer, and run them.

Every tool has a part that runs on one core and a part that uses all the cores it
gets, so several samples together finish sooner than one after another. How many
is best depends on the computer: its cores and memory, what other users take now,
and the number of samples.

run_samples() runs one tool on all the samples. run_tasks() runs different tools
at the same time, so every sample can go on to its next step without waiting for
the others, and new samples can arrive while it works.
"""
import argparse
import math
import os
import shutil
import signal
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from tqdm import tqdm

FREE_MEMORY_FRACTION = 0.2   # of the computer's memory, always left for others
HYPER_THREAD_GAIN = 0.3      # what the second thread of a core adds, compared to a core
MAX_SAMPLE_THREADS = 48      # results were checked to be identical up to here
NICENESS = 10                # programs of other users go first
GAIN_FOR_MORE_SAMPLES = 0.02 # don't use more memory for less than this
STALL_SECONDS = 600          # a sample that computes nothing for so long is stuck
STALL_CPU_SECONDS = 5        # less processor time than this is "nothing"
RECHECK_SECONDS = 60         # how often to look again at what other users take


@dataclass(frozen=True)
class Tool:
    """How a tool behaves, measured on one sample of 2.1 million read pairs.

    Only the ratio between the two times matters, so a faster or slower computer
    gets the same choice.
    """
    name: str
    memory_gb: float            # peak of one sample
    one_core_seconds: float     # time that more threads don't shorten
    shared_core_seconds: float  # work that the threads share
    disk_factor: float = 0      # temporary and output files, compared to the size of the input
    max_together: int = 1000    # for a step that the disk limits, not the cores
    retry_option: str = ""      # lets a second attempt replace the files of the first
    threads: int = 0            # for a tool that always uses the same number
    may_idle: bool = False      # it can wait long without computing, so it is never called stuck


FASTERQ_DUMP = Tool("fasterq-dump", 1, 2, 12, disk_factor=16, max_together=5, retry_option=" --force",
                    threads=6)
KNEADDATA = Tool("KneadData", 5, 35, 190, disk_factor=4, max_together=5)
METAPHLAN = Tool("MetaPhlAn", 20, 112, 580, retry_option=" --force")
READ_COUNTS = Tool("Read counts", 5, 73, 0, threads=1)
HUMANN = Tool("HUMAnN", 13, 679, 11880, disk_factor=5.5)


def auto_or_number(value: str):
    """argparse type of --threads and --parallel-samples: a number, or 'auto' (None)."""
    if value == "auto":
        return None
    if not value.isdigit() or int(value) < 1:
        raise argparse.ArgumentTypeError("must be 'auto' or a whole number, 1 or more")
    return int(value)


# --- What this computer has free now ---

def _read(path: str) -> str:
    try:
        with open(path) as f:
            return f.read().strip()
    except OSError:
        return ""


def _cgroup_dirs() -> list:
    """Folders with the limits that a container or a job scheduler set for this process."""
    dirs = []
    for line in _read("/proc/self/cgroup").splitlines():
        _, controllers, path = line.split(":", 2)
        roots = ["/sys/fs/cgroup"] if not controllers else [f"/sys/fs/cgroup/{c}" for c in controllers.split(",")]
        for root in roots:
            folder = Path(root + path)
            while str(folder).startswith(root):
                dirs.append(str(folder))
                folder = folder.parent
    return dirs


def memory_gb():
    """(total, available) memory in GB, or None if the system doesn't tell."""
    try:
        fields = {line.split(":")[0]: int(line.split()[1]) / 1e6
                  for line in _read("/proc/meminfo").splitlines()}
        total, available = fields["MemTotal"], fields["MemAvailable"]
    except (KeyError, ValueError, IndexError):
        return None
    for folder in _cgroup_dirs():
        for limit_file, used_file in (("memory.max", "memory.current"),
                                      ("memory.limit_in_bytes", "memory.usage_in_bytes")):
            limit, used = _read(f"{folder}/{limit_file}"), _read(f"{folder}/{used_file}")
            if limit.isdigit() and used.isdigit() and int(limit) / 1e9 < total:
                # File cache counts as used, but is given back when it is needed
                cache = sum(int(line.split()[1]) for line in _read(f"{folder}/memory.stat").splitlines()
                            if line.split()[0] in ("inactive_file", "active_file"))
                total = int(limit) / 1e9
                available = min(available, total - max(0, int(used) - cache) / 1e9)
    return total, max(0, available)


def _processor_times() -> tuple:
    """(all, idle, used by low-priority programs) since the computer started, or None."""
    try:
        values = [int(v) for v in _read("/proc/stat").splitlines()[0].split()[1:9]]
        return sum(values), values[3] + values[4], values[1]
    except (IndexError, ValueError):
        return None


def _busy_fraction(seconds: float = 1) -> float:
    """How much of the processors is in use now, from 0 to 1."""
    before = _processor_times()
    if before is None:
        return 0
    time.sleep(seconds)
    after = _processor_times()
    return 1 - (after[1] - before[1]) / max(1, after[0] - before[0])


def _allowed_processors() -> tuple:
    """(threads, physical cores) this process may use."""
    try:
        allowed = os.sched_getaffinity(0)
    except AttributeError:  # not Linux
        count = os.cpu_count() or 1
        return count, count
    threads = len(allowed)
    cores = {_read(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list") or str(c) for c in allowed}
    limit = threads
    for folder in _cgroup_dirs():
        quota, _, period = _read(f"{folder}/cpu.max").partition(" ")
        if not quota:
            quota, period = _read(f"{folder}/cpu.cfs_quota_us"), _read(f"{folder}/cpu.cfs_period_us")
        if quota.isdigit() and period.isdigit():
            limit = min(limit, max(1, int(quota) // int(period)))
    return limit, min(limit, len(cores))


def free_processors() -> tuple:
    """(threads, physical cores) that nobody uses now."""
    threads, cores = _allowed_processors()
    free = 1 - _busy_fraction()
    return max(1, round(threads * free)), max(1, round(cores * free))


def threads_or_free(threads) -> int:
    """The number the user asked for, or all the threads nobody uses now."""
    return threads or min(free_processors()[0], MAX_SAMPLE_THREADS)


# --- How many samples together ---

def _seconds(tool: Tool, threads: int, together: int, cores: int) -> float:
    """Expected time of one sample when `together` samples run with `threads` threads each."""
    used = threads * together
    speed = min(used, cores) + HYPER_THREAD_GAIN * max(0, used - cores)
    return tool.one_core_seconds + tool.shared_core_seconds / (speed / together)


def choose(tool: Tool, samples: int, threads: int, cores: int, memory, together=None) -> tuple:
    """(samples together, threads for each); `memory` is (total, available) in GB or None."""
    def threads_each(count):
        return max(1, min(threads // count, MAX_SAMPLE_THREADS))

    if together:
        together = max(1, min(together, samples))
        return together, threads_each(together)
    if memory is None:
        return 1, threads_each(1)

    total, available = memory
    room = min(tool.max_together, int((available - FREE_MEMORY_FRACTION * total) / tool.memory_gb))
    best, best_time = 1, None
    for count in range(1, max(1, min(samples, threads, room)) + 1):
        rounds, last = divmod(samples, count)
        expected = rounds * _seconds(tool, threads_each(count), count, cores)
        if last:
            expected += _seconds(tool, threads_each(last), last, cores)
        if best_time is None or expected < best_time * (1 - GAIN_FOR_MORE_SAMPLES):
            best, best_time = count, expected
    return best, threads_each(best)


def plan(tool: Tool, samples: int, threads=None, together=None) -> tuple:
    """(samples together, threads for each) on this computer, now.

    `threads` is the total and `together` the number of samples; None means choose.
    """
    if samples < 1:
        return 1, threads or 1
    free, cores = free_processors()
    if threads:
        cores = min(threads, _allowed_processors()[1])
    memory = memory_gb()
    together_now, each = choose(tool, samples, threads or free, cores, memory, together)
    available = f", {memory[1]:.0f} GB of memory available" if memory else ""
    print(f"[{tool.name}] {samples} sample(s). Free now: {free} threads{available}. "
          f"Running {together_now} at a time, {each} threads each.")
    return together_now, each


# --- Running them ---

def say(text: str):
    """Print without breaking the progress bar of a download."""
    tqdm.write(text)


@dataclass(eq=False)
class Task:
    """One tool on one sample."""
    tool: Tool
    name: str
    command: Callable[[int], str]    # the shell command for a number of threads
    work_dir: Path
    log_file: Path                   # shared by all the samples of the tool
    size: float = 0                  # GB of input
    memory_gb: float = 0             # if this sample needs more than usual
    finished: Callable[[bool], list] = lambda succeeded: []  # returns the tasks that can start now
    on_start: Callable = lambda task: None
    threads: int = 0
    attempts: int = 0
    # While it runs
    process: subprocess.Popen = None
    log: Path = None
    started: float = 0
    active: float = 0                # when it last computed something
    processor_seconds: int = 0
    pids: frozenset = field(default_factory=frozenset)

    @property
    def memory(self) -> float:
        return self.memory_gb or self.tool.memory_gb

    def start(self, threads: int):
        self.threads, self.attempts = threads, self.attempts + 1
        command = self.command(threads) + (self.tool.retry_option if self.attempts > 1 else "")
        self.log = Path(self.work_dir) / f"{self.name}_running.log"
        with open(self.log, "w") as out:
            self.process = subprocess.Popen(["nice", "-n", str(NICENESS), "sh", "-c", command],
                                            stdin=subprocess.DEVNULL, stdout=out,
                                            stderr=subprocess.STDOUT, start_new_session=True)
        self.started = self.active = time.monotonic()
        self.processor_seconds, self.pids = 0, frozenset()

    def is_stuck(self, sessions: dict) -> bool:
        if self.tool.may_idle:
            return False
        now = time.monotonic()
        _, seconds, pids = sessions.get(self.process.pid, (0, 0, frozenset()))
        # Without information about the processes, don't call it stuck
        if not pids or pids != self.pids or seconds - self.processor_seconds >= STALL_CPU_SECONDS:
            self.active, self.processor_seconds, self.pids = now, seconds, pids
        return now - self.active > STALL_SECONDS

    def kill(self, how=signal.SIGTERM):
        _, _, pids = _sessions().get(self.process.pid, (0, 0, frozenset()))
        for pid in pids | {self.process.pid}:
            try:
                os.kill(pid, how)
            except ProcessLookupError:
                pass

    def save_log(self, note: str = ""):
        with open(self.log_file, "a") as log:
            log.write(f"\n===== {self.name} =====\n{self.log.read_text(errors='replace')}{note}")
        self.log.unlink()


def _sessions() -> dict:
    """{session: (memory in GB, processor seconds, process ids)} of all the running programs.

    Every sample has its own session, which holds all the programs it starts.
    """
    result = subprocess.run(["ps", "-eo", "sid=,pid=,rss=,cputimes="], capture_output=True, text=True)
    sessions = {}
    for line in result.stdout.splitlines():
        session, pid, rss, seconds = (int(value) for value in line.split())
        memory, total, pids = sessions.get(session, (0, 0, frozenset()))
        sessions[session] = (memory + rss / 1e6, total + seconds, pids | {pid})
    return sessions


def input_gb(files) -> float:
    return sum(os.path.getsize(f) for f in files if os.path.exists(f)) / 1e9


class _Runner:
    """Starts tasks while there is memory and disk space for them, and follows them to the end.

    `pick(ready, running)` returns the next task and its threads, or None to wait.
    """
    def __init__(self, pick, reserved_gb=lambda: 0):
        self.pick, self.reserved_gb = pick, reserved_gb
        self.ready, self.running, self.failed = [], [], []
        self.used = {}      # GB of memory each session uses now
        self.largest = {}   # GB of memory a tool turned out to need
        self.told_waiting = False

    def _missing_room(self, task: Task):
        """Why this task can't start now, or None."""
        needs = {t: max(t.memory, self.largest.get(t.tool.name, 0)) for t in [task, *self.running]}
        memory = memory_gb()
        if memory:
            total, available = memory
            growing = sum(max(0, needs[t] - self.used.get(t.process.pid, 0)) for t in self.running)
            if available < total * FREE_MEMORY_FRACTION + growing + needs[task]:
                return f"{available:.0f} GB of memory available"
        needed = sum(t.tool.disk_factor * t.size for t in needs) + self.reserved_gb()
        free = shutil.disk_usage(task.work_dir).free / 1e9
        if needed > free:
            return f"{free:.0f} GB of disk space free"
        return None

    def _start_tasks(self):
        while self.ready:
            choice = self.pick(self.ready, self.running)
            if choice is None:
                return
            task, threads = choice
            missing = self._missing_room(task) if self.running else None  # a first one always starts
            if missing:
                if not self.told_waiting:
                    say(f"  -> {missing}: running {len(self.running)} samples for now, "
                        "more will start when there is room.")
                    self.told_waiting = True
                return
            self.ready.remove(task)
            if task.attempts == 0:
                task.on_start(task)
            task.start(threads)
            self.running.append(task)
            say(f"  -> {task.tool.name}: processing {task.name}"
                + (f" with {threads} threads" if threads and not task.tool.threads else "")
                + f" ({len(self.running)} running)...")

    def _end(self, task: Task, stuck: bool):
        self.running.remove(task)
        task.save_log(f"\nYaMAS stopped it: no activity for {STALL_SECONDS / 60:.0f} minutes.\n" if stuck else "")
        minutes = (time.monotonic() - task.started) / 60
        if stuck and task.attempts == 1:
            say(f"  -> {task.tool.name} got stuck on {task.name} after {minutes:.1f} minutes. Starting it again.")
            self.ready.insert(0, task)
            return
        succeeded = not stuck and task.process.returncode == 0
        if succeeded:
            say(f"  -> {task.tool.name}: finished {task.name} in {minutes:.1f} minutes.")
        else:
            self.failed.append(task)
            say(f"  -> Warning: {task.tool.name} failed for {task.name} after {minutes:.1f} minutes. "
                f"See {task.log_file}")
        self.ready += task.finished(succeeded)

    def run(self, more=lambda: None) -> list:
        """Run everything; return the failed tasks. `more()` gives new tasks, or None when no more will come."""
        try:
            coming = True
            while coming or self.ready or self.running:
                if coming:
                    new = more()
                    coming = new is not None
                    self.ready += new or []
                sessions = _sessions() if self.running else {}
                self.used = {session: values[0] for session, values in sessions.items()}
                for task in self.running:
                    name = task.tool.name
                    self.largest[name] = max(self.largest.get(name, 0), self.used.get(task.process.pid, 0))
                self._start_tasks()
                for task in list(self.running):
                    stuck = task.process.poll() is None and task.is_stuck(sessions)
                    if stuck:
                        task.kill(signal.SIGKILL)
                        task.process.wait()
                    if task.process.returncode is not None:
                        self._end(task, stuck)
                if self.running or (coming and not self.ready):
                    time.sleep(1)
        finally:
            # Only after Ctrl-C or an error: don't leave samples running in the background.
            for task in self.running:
                task.kill()
        return self.failed


def run_samples(tool: Tool, commands: dict, work_dir, log_file, together: int, sizes: dict = None,
                memory_per_sample: float = None) -> list:
    """Run one shell command per sample, up to `together` at a time; return the failed samples.

    The largest samples (`sizes`, in GB of input) go first, so no long one is left for the
    end. Another sample starts only if there is memory and disk space for it, on top of
    what the running samples may still take. A sample that is stuck is stopped and started
    once more.
    """
    sizes = sizes or {}
    Path(log_file).unlink(missing_ok=True)

    def pick(ready, running):
        return (ready[0], 0) if len(running) < together else None

    runner = _Runner(pick)
    runner.ready = [Task(tool, name, lambda _, command=commands[name]: command, Path(work_dir), Path(log_file),
                         sizes.get(name, 0), memory_per_sample or 0)
                    for name in sorted(commands, key=lambda name: -sizes.get(name, 0))]
    return [task.name for task in runner.run()]


# --- Different tools at the same time ---

def next_task(order: list, ready: list, running: list, to_start, threads: int, cores: int, memory,
              together=None):
    """(task, threads) to start now, or None to wait for a running one.

    Earlier steps go first, and larger samples before smaller ones. Compared to other rules in
    simulations of small and large computers with slow and fast networks, this one was the best
    or close to it everywhere: it keeps enough samples ready to fill the computer until the end.

    `to_start(tool)` is how many samples still have to start this step, also those that were not
    downloaded yet. `memory` is (total, available without our tasks) in GB, or None if unknown.
    """
    if together is None and memory is None:
        together = 1
    if together and len(running) >= together:
        return None
    free = threads - sum(task.threads for task in running)
    for task in sorted(ready, key=lambda t: (order.index(t.tool.name), -t.size)):
        tool = task.tool
        same = sum(t.tool.name == tool.name for t in running)
        if same >= tool.max_together:
            continue
        waiting = max(1, to_start(tool))
        if tool.threads:
            each = min(tool.threads, threads)
        elif together:
            each = max(1, min(threads // together, MAX_SAMPLE_THREADS))
        else:
            _, each = choose(tool, waiting + same, threads, cores, memory)
            # Near the end the last samples share all that is free
            each = max(each, min(free // waiting, MAX_SAMPLE_THREADS))
        if free >= each / 2 or not running:
            return task, max(1, min(each, free)) if running else each
    return None


class _Computer:
    """What other users leave free, measured again while our own low-priority tasks run."""

    def __init__(self):
        self.threads, self.cores = free_processors()
        self.allowed = _allowed_processors()
        self.times, self.checked = _processor_times(), time.monotonic()

    def free(self) -> tuple:
        now = time.monotonic()
        if self.times and now - self.checked >= RECHECK_SECONDS:
            total, idle, low = _processor_times()
            passed = max(1, total - self.times[0])
            others = max(0, (passed - (idle - self.times[1]) - (low - self.times[2])) / passed)
            self.times, self.checked = (total, idle, low), now
            self.threads, self.cores = (max(1, round(count * (1 - others))) for count in self.allowed)
        return self.threads, self.cores


def run_tasks(order: list, more, to_start, threads=None, together=None, reserved_gb=lambda: 0) -> list:
    """Run tasks of different tools together; return the failed ones.

    `order` has the names of the tools from the first step to the last. `more()` gives the tasks
    that became ready, or None when no more will come. `threads` is the total and `together` the
    number of samples; None means the best for this computer. `reserved_gb()` is disk space that
    something else, such as a download, will still take.
    """
    computer = _Computer()
    memory = memory_gb()
    say(f"Free now: {threads or computer.threads} threads"
        + (f", {memory[1]:.0f} of {memory[0]:.0f} GB of memory. " if memory else ". ")
        + "Every sample goes on to its next step as soon as it can.")

    def pick(ready, running):
        free, cores = computer.free()
        if threads:
            free, cores = threads, min(threads, computer.allowed[1])
        now = memory_gb()
        if now:
            now = now[0], min(now[0], now[1] + sum(runner.used.get(t.process.pid, 0) for t in running))
        return next_task(order, ready, running, to_start, free, cores, now, together)

    runner = _Runner(pick, reserved_gb)
    return runner.run(more)
