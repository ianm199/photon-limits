"""G0 pass check: every g0 instance solved by every CPU solver matches its known
answer (or, for the QCQP, the other solvers) to 1e-6 relative.

Reads the latest ledger line per (instance, solver). Also checks that the
QCQP Shor bound is at least the best of the 256 box vertices, a sanity check
that the relaxation bounds the right problem.

Usage: python3 builder/g0_report.py
"""

from __future__ import annotations

import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOL = 1e-6


def main():
    latest = {}
    with open(os.path.join(ROOT, "ledger.jsonl")) as f:
        for line in f:
            r = json.loads(line)
            if r["instance"].startswith("g0-"):
                latest[(r["instance"], r["solver"].split("-")[0])] = r
    ok = True
    names = sorted({k[0] for k in latest})
    for name in names:
        with open(os.path.join(ROOT, "instances", name + ".json")) as f:
            meta = json.load(f)
        rows = {s: r for (n, s), r in latest.items() if n == name}
        vals = {s: r["physical_bound"] for s, r in rows.items()}
        exp = meta["expected"]["value"]
        ref = exp if exp is not None else float(np.median(list(vals.values())))
        for s, v in sorted(vals.items()):
            rel = abs(v - ref) / max(abs(ref), 1e-12)
            good = rel <= TOL and rows[s]["sha256"] == meta["sha256"]
            ok &= good
            print(f"{'PASS' if good else 'FAIL'} {name:16s} {s:9s} {v:.12f} ref={ref:.12f} rel={rel:.1e}")
    P_prob, _ = build.g0_qcqp_shor()
    Ph = P_prob.mats[0][1].toarray()
    n = Ph.shape[0] - 1
    best = max(np.array(v + (1.0,)) @ Ph @ np.array(v + (1.0,))
               for v in itertools.product((-1.0, 1.0), repeat=n))
    shor = [r["physical_bound"] for (nm, _), r in latest.items() if nm == "g0-qcqp-shor"]
    good = all(s >= best - 1e-9 for s in shor)
    ok &= good
    print(f"{'PASS' if good else 'FAIL'} qcqp vertex check: best vertex {best:.6f} <= shor {min(shor):.6f}")
    print("G0 CPU solves:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
