#!/usr/bin/env python3
"""Planted bad duals on the G0 known answers, run through certifier/.

Same cases as verify2/test_planted.py: each CSDP dual with y_nu lowered by
1e-3, 1e-9, 1e-14, 10, 1e6 and one ulp, the negated dual, 1e300, and 30
random perturbations at scales 1e-15 to 1. Every case must certify at or
above the known optimum (to 1e-12 relative, the eigvalsh reference's
accuracy) or refuse.
Usage: verify2/env.sh python3 runs/<this dir>/planted_g0.py certifier/target/release/certify
"""
import glob, json, os, subprocess, sys, tempfile
import numpy as np
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = sys.argv[1]
rng = np.random.default_rng(2026)
total = refused = fails = 0
for meta in sorted(glob.glob(os.path.join(ROOT, "instances", "g0-*.json"))):
    d = json.load(open(meta))
    opt = (d.get("expected") or {}).get("value")
    if opt is None:
        continue
    sdpa = meta[:-5] + ".dat-s"
    ys = sorted(glob.glob(os.path.join(ROOT, "runs", "*" + os.path.basename(meta)[:-5] + "-csdp", "y.txt")))
    y0 = np.loadtxt(ys[0]).ravel()
    nu = d["identity_direction_index"]
    cases = []
    for dlt in (1e-3, 1e-9, 1e-14, 10.0, 1e6):
        y = y0.copy(); y[nu - 1] -= dlt; cases.append(y)
    y = y0.copy(); y[nu - 1] = np.nextafter(y[nu - 1], -np.inf); cases.append(y)
    cases.append(-y0); cases.append(y0 * 0 + 1e300)
    for k in range(30):
        cases.append(y0 + rng.normal(size=y0.size) * 10.0 ** rng.uniform(-15, 0))
    floor = Fraction(opt) * (1 - Fraction(1, 10**12))
    for y in cases:
        total += 1
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
            f.write("\n".join(repr(float(v)) for v in y) + "\n")
        out = subprocess.run([BIN, "--sdpa", sdpa, "--meta", meta, "--y", f.name], capture_output=True, text=True)
        os.unlink(f.name)
        r = json.loads(out.stdout)
        if r["status"] != "certified":
            refused += 1
            continue
        txt = json.dumps(r["certified_objective"])
        if Fraction(txt) < floor:
            fails += 1
            print("BELOW OPTIMUM", meta, txt, opt)
print(json.dumps({"cases": total, "refused": refused, "certified": total - refused, "below_optimum": fails}))
sys.exit(1 if fails else 0)
