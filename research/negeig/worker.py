"""Warm worker: runs query scripts from QDIR in one persistent namespace.

  python -u worker.py QDIR

Each QDIR/NNN-name.py is exec'd once, in name order, with stdout and stderr going to
QDIR/NNN-name.out (line-buffered). QDIR/NNN-name.done gets the wall time, or the traceback on
failure. Loaded instances, factorizations and eigenpairs stay in the namespace between queries.
A heartbeat line goes to QDIR/heartbeat every 30 s.
"""
import contextlib
import glob
import os
import sys
import threading
import time
import traceback

qdir = sys.argv[1]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ns = {"__name__": "query", "QDIR": qdir}
exec("import numpy as np, scipy.sparse as sp, json, time, os\nimport core\nfrom core import log", ns)
state = {"q": None, "t": time.time()}


def beat():
    while True:
        with open(os.path.join(qdir, "heartbeat"), "w") as f:
            f.write(f"{time.strftime('%H:%M:%S')} running {state['q']} for {time.time() - state['t']:.0f}s\n")
        time.sleep(30)


threading.Thread(target=beat, daemon=True).start()
while True:
    todo = [p for p in sorted(glob.glob(os.path.join(qdir, "*.py")))
            if not os.path.exists(p[:-3] + ".done")]
    if not todo:
        if os.path.exists(os.path.join(qdir, "STOP")):
            break
        time.sleep(2)
        continue
    p = todo[0]
    state["q"], state["t"] = os.path.basename(p), time.time()
    t = time.time()
    with open(p[:-3] + ".out", "w", buffering=1) as out, contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            exec(compile(open(p).read(), p, "exec"), ns)
            msg = f"ok {time.time() - t:.1f}s\n"
        except BaseException:
            msg = f"FAILED {time.time() - t:.1f}s\n" + traceback.format_exc()
            traceback.print_exc()
    with open(p[:-3] + ".done", "w") as f:
        f.write(msg)
    state["q"] = None
