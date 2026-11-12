"""Warm worker: runs cipm.py jobs in one process so CuPy and the CUDA context stay initialized.

Each job is a JSON file {"argv": [...]} dropped into the queue directory; the worker runs
cipm.main(argv), then renames the file to .done (or .failed with the traceback).

  python worker.py --queue /workspace/q
"""
import argparse
import glob
import json
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cipm  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--queue", required=True)
a = ap.parse_args()
try:
    import cupy

    cupy.zeros(1).sum()
    print("cupy", cupy.__version__, cupy.cuda.runtime.getDeviceProperties(0)["name"], flush=True)
except Exception as e:  # noqa: BLE001
    print("no cupy:", e, flush=True)
while True:
    jobs = sorted(glob.glob(os.path.join(a.queue, "*.json")))
    if not jobs:
        time.sleep(2)
        continue
    job = jobs[0]
    run = job[:-5] + ".running"
    os.rename(job, run)
    argv = json.load(open(run))["argv"]
    print(time.strftime("%H:%M:%S"), "start", os.path.basename(job), " ".join(argv), flush=True)
    try:
        cipm.main(argv)
        os.rename(run, job[:-5] + ".done")
    except (Exception, SystemExit):  # noqa: BLE001
        # SystemExit covers argparse rejecting a job's arguments; the worker must outlive it.
        with open(run, "a") as f:
            f.write("\n" + traceback.format_exc())
        os.rename(run, job[:-5] + ".failed")
        traceback.print_exc()
    try:
        cupy.get_default_memory_pool().free_all_blocks()
    except Exception:  # noqa: BLE001
        pass
    print(time.strftime("%H:%M:%S"), "end", os.path.basename(job), flush=True)
