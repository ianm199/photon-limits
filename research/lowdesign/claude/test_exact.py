"""Checks exact.py against fresh solves on the best existing mask of a size.

Usage: python3 research/lowdesign/claude/test_exact.py 'GLOB of designs.jsonl' [L_cells]
"""
import glob
import json
import sys
import time

import numpy as np

import exact

paths = glob.glob(sys.argv[1])
L = int(sys.argv[2]) if len(sys.argv) > 2 else 80
recs = [json.loads(line) for p in paths for line in open(p)]
recs = [r for r in recs if r["L_cells"] == L and abs(r["imchi"] - 1e-4) < 1e-12]
best = max(recs, key=lambda r: r["eta_polished"])
chi = complex(5.0, 1e-4)
mask = exact.mask_from(best["mask"])
geom = exact.Geometry(L)
t0 = time.time()
e0 = geom.eta(chi, mask)
print("designs", len(recs), "best eta_polished", best["eta_polished"], "fresh", e0, "one solve s", round(time.time() - t0, 3))
t0 = time.time()
ex = exact.Exact(geom, chi, mask)
print("G seconds", round(time.time() - t0, 1), "exact eta", ex.eta(), "diff", ex.eta() - e0)

rng = np.random.default_rng(0)
single = ex.single()
worst = 0.0
for j in rng.choice(len(mask), 6, replace=False):
    m2 = mask.copy()
    m2[j] ^= True
    worst = max(worst, abs(single[j] - geom.eta(chi, m2)))
print("single-flip max abs error vs fresh solve", worst, "best single", float(single.max()), "improving flips", int((single > ex.eta()).sum()))

t0 = time.time()
pairs = ex.best_pairs(top=5)
print("pair scan seconds", round(time.time() - t0, 1), "best pairs", [(round(e, 4), j, k) for e, j, k in pairs[:3]])
e, j, k = pairs[0]
m2 = mask.copy()
m2[[j, k]] ^= True
print("best pair exact", e, "fresh", geom.eta(chi, m2), "set_eta", ex.set_eta([j, k]))
t0 = time.time()
ex.apply([j, k])
print("apply seconds", round(time.time() - t0, 2), "eta after apply", ex.eta(), "fresh", geom.eta(chi, ex.mask))
print("peak", exact.peak(geom, chi, mask))
