#!/usr/bin/env python3
"""Planted bad duals: verify2 must certify at or above the known optimum, or refuse.

Uses the G0 instances whose optimum is known (instances/g0-*.json "expected").
Each base dual (from the CPU solves) is perturbed below the optimum and at random.
"""
import glob, json, os, sys, tempfile
import numpy as np
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import verify2
ROOT = os.path.dirname(HERE)
fails = 0; total = 0; refused = 0
rng = np.random.default_rng(2026)
for meta in sorted(glob.glob(os.path.join(ROOT, "instances", "g0-*.json"))):
    d = json.load(open(meta)); opt = (d.get("expected") or {}).get("value")
    if opt is None:
        continue
    sdpa = meta[:-5] + ".dat-s"
    ys = sorted(glob.glob(os.path.join(ROOT, "runs", "*" + os.path.basename(meta)[:-5] + "-csdp", "y.txt")))
    y0 = np.loadtxt(ys[0]).ravel(); nu = d["identity_direction_index"]
    cases = []
    for dlt in (1e-3, 1e-9, 1e-14, 10.0, 1e6):
        y = y0.copy(); y[nu - 1] -= dlt; cases.append(y)
    y = y0.copy(); y[nu - 1] = np.nextafter(y[nu - 1], -np.inf); cases.append(y)
    cases.append(-y0); cases.append(y0 * 0 + 1e300)
    for k in range(30):
        cases.append(y0 + rng.normal(size=y0.size) * 10.0 ** rng.uniform(-15, 0))
    for y in cases:
        total += 1
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
            f.write(" ".join(repr(float(v)) for v in np.atleast_1d(y))); p = f.name
        try:
            r = verify2.certify(sdpa, meta, p)
        except Exception as e:  # noqa: BLE001
            r = dict(status=f"refused: {e}")
        os.unlink(p)
        if r["status"] != "certified":
            refused += 1; continue
        if Fraction(r["certified_physical_bound"]) < Fraction(opt) * (1 - Fraction(1, 10**12)):
            fails += 1; print("FAIL", os.path.basename(meta), r["certified_physical_bound"], opt)
print(json.dumps(dict(total=total, refused=refused, certified=total - refused, below_optimum=fails)))
sys.exit(1 if fails else 0)
