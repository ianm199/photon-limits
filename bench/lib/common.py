"""Shared pieces: paths, host and source metadata, measured process runs, perf phases."""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import platform
import re
import shutil
import socket
import subprocess
import time
from pathlib import Path

SCHEMA = "bounds-bench/metrics/v1"
BENCH = Path(__file__).resolve().parent.parent
BOUNDS = BENCH.parent
CACHE = Path(os.environ.get("BENCH_CACHE", BENCH / ".cache"))
RESULTS = BENCH / "results"
BASELINES = BENCH / "baselines"


def utc_stamp() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def utc_iso() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sh(cmd: list[str], cwd: Path | None = None) -> str:
    return subprocess.run(cmd, cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()


def load1() -> float:
    return os.getloadavg()[0]


def host_info() -> dict:
    cpu = "unknown"
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    mem_gb = None
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemTotal"):
                mem_gb = round(int(line.split()[1]) / 1024 / 1024, 1)
    except OSError:
        pass
    gpu = None
    if shutil.which("nvidia-smi"):
        try:
            gpu = sh(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"]).splitlines()[0]
        except (subprocess.CalledProcessError, IndexError):
            gpu = None
    pod = None
    if os.environ.get("BENCH_POD_TYPE"):
        pod = {"instance_type": os.environ["BENCH_POD_TYPE"], "slot": os.environ.get("BOUNDS_POD_SLOT", "bench")}
    return {
        "hostname": socket.gethostname(),
        "cpu_model": cpu,
        "logical_cpus": os.cpu_count(),
        "mem_gb": mem_gb,
        "gpu": gpu,
        "kernel": platform.release(),
        "pod": pod,
    }


def tree_sha256(root: Path, exclude=("target", "target-dev", "runs", ".cache")) -> str:
    """sha256 over relative paths and bytes of every file under root, sorted."""
    h = hashlib.sha256()
    files = []
    for p in root.rglob("*"):
        rel = p.relative_to(root)
        if any(part in exclude for part in rel.parts) or not p.is_file():
            continue
        files.append(rel)
    for rel in sorted(files, key=str):
        h.update(str(rel).encode() + b"\0")
        h.update((root / rel).read_bytes())
        h.update(b"\0")
    return h.hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


class Measured:
    def __init__(self, wall_s, cpu_s, maxrss_bytes, rc, stdout, stderr, load_before, load_after):
        self.wall_s = wall_s
        self.cpu_s = cpu_s
        self.maxrss_bytes = maxrss_bytes
        self.rc = rc
        self.stdout = stdout
        self.stderr = stderr
        self.load_before = load_before
        self.load_after = load_after


def run_measured(cmd: list[str], log_dir: Path, name: str, cwd: Path | None = None, env: dict | None = None,
                 perf_out: Path | None = None, perf_hz: int = 499, timeout: float | None = None) -> Measured:
    """Runs cmd, optionally under `perf record`, and returns wall, CPU and peak RSS.

    stdout and stderr go to log_dir/<name>.out and .err. wait4 on the child
    gives its own rusage; with perf in front, peak RSS is the max over perf and
    the component, and perf's RSS is far smaller than any rung worth fitting.
    """
    import signal
    import threading

    full = list(cmd)
    if perf_out is not None:
        full = ["perf", "record", "-q", "-e", "task-clock", "-F", str(perf_hz), "-g", "--call-graph=fp", "-o", str(perf_out), "--"] + full
    e = dict(os.environ)
    if env:
        e.update(env)
    log_dir.mkdir(parents=True, exist_ok=True)
    out_p, err_p = log_dir / f"{name}.out", log_dir / f"{name}.err"
    lb = load1()
    with open(out_p, "w") as fo, open(err_p, "w") as fe:
        t0 = time.perf_counter()
        # Own process group, so a timeout kills the component along with perf.
        p = subprocess.Popen(full, cwd=cwd, env=e, stdout=fo, stderr=fe, start_new_session=True)
        timer = None
        if timeout:
            timer = threading.Timer(timeout, lambda: os.killpg(p.pid, signal.SIGKILL))
            timer.start()
        _, status, ru = os.wait4(p.pid, 0)
        wall = time.perf_counter() - t0
        if timer:
            timer.cancel()
    p.returncode = os.waitstatus_to_exitcode(status)
    return Measured(wall, ru.ru_utime + ru.ru_stime, ru.ru_maxrss * 1024, p.returncode,
                    out_p.read_text(errors="replace"), err_p.read_text(errors="replace"), lb, load1())


def perf_available() -> bool:
    if not shutil.which("perf"):
        return False
    try:
        return int(Path("/proc/sys/kernel/perf_event_paranoid").read_text()) <= 2
    except (OSError, ValueError):
        return False


def perf_phases(perf_data: Path, rules: list[tuple[str, str]]) -> tuple[dict[str, int], int]:
    """Classifies perf samples into phases.

    rules: ordered (phase, regex). Each sample's call chain is joined leaf to
    root as "f0 < f1 < ...". A sample belongs to the first rule whose regex
    matches that string. Unmatched samples are "other".
    Returns ({phase: samples}, total samples).
    """
    compiled = [(name, re.compile(rx)) for name, rx in rules]
    txt = subprocess.run(
        ["perf", "script", "-i", str(perf_data), "-F", "ip,sym", "--no-inline"],
        check=True, capture_output=True, text=True,
    ).stdout
    counts: dict[str, int] = {}
    total = 0
    for chunk in txt.split("\n\n"):
        frames = [ln.strip().split(None, 1)[1] if len(ln.strip().split(None, 1)) == 2 else "" for ln in chunk.splitlines() if ln.strip()]
        if not frames:
            continue
        total += 1
        chain = " < ".join(frames)
        phase = "other"
        for name, rx in compiled:
            if rx.search(chain):
                phase = name
                break
        counts[phase] = counts.get(phase, 0) + 1
    return counts, total


def write_jsonl(path: Path, records: list[dict], mode: str = "a") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, mode) as f:
        for r in records:
            f.write(json.dumps(r, sort_keys=True) + "\n")


def read_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    return [json.loads(ln) for ln in path.read_text().splitlines() if ln.strip()]
