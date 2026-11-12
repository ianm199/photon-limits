"""Exact 1-opt and 2-opt ascent on a binary LDOS mask (exact.py).

Greedy: apply the best single flip while one improves eta; when none does, scan every pair
and apply the best improving pair; stop when neither exists, or at the move or time limit.
G is rebuilt from a fresh LU every --refresh moves, and the final eta is a fresh solve.

Usage: python3 run_flip.py --designs 'GLOB' --L-cells 80 --out DIR [--pick best|INDEX]
           [--imchi 1e-4] [--f 1.0] [--max-moves 5000] [--seconds 3000] [--refresh 300]
           [--cand 0] [--flat 0 --flat-window 200]
       python3 run_flip.py --mask-file M.txt --L-cells 80 --out DIR ...
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--designs")
ap.add_argument("--mask-file")
ap.add_argument("--pick", default="best")
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--imchi", type=float, default=1e-4)
ap.add_argument("--f", type=float, default=1.0)
ap.add_argument("--max-moves", type=int, default=5000)
ap.add_argument("--seconds", type=float, default=3000)
ap.add_argument("--refresh", type=int, default=300)
ap.add_argument("--pairs", type=int, default=1, help="0 disables the pair scan")
ap.add_argument("--cand", type=int, default=0, help="keep only this many most sensitive pixels as flip candidates (0: all)")
ap.add_argument("--tol", type=float, default=1e-9, help="least relative gain that counts as an improvement")
ap.add_argument("--flat", type=float, default=0.0, help="stop when the last --flat-window moves gained less than this fraction (0: never)")
ap.add_argument("--flat-window", type=int, default=200)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
chi = complex(5.0, a.imchi)
if a.mask_file:
    src, mask = a.mask_file, exact.mask_from(open(a.mask_file).read().strip())
else:
    recs = [json.loads(line) for p in sorted(glob.glob(a.designs)) for line in open(p)]
    recs = [r for r in recs if r["L_cells"] == a.L_cells]
    r = max(recs, key=lambda r: r.get("eta_polished", 0)) if a.pick == "best" else recs[int(a.pick)]
    src, mask = f"{a.designs}#{a.pick}", exact.mask_from(r["mask"])
json.dump(dict(vars(a), source=src, predicted_s=a.seconds), open(os.path.join(a.out, "config.json"), "w"))
tr = open(os.path.join(a.out, "trace.jsonl"), "a", buffering=1)
t0 = time.time()


def log(**kw):
    tr.write(json.dumps(dict(wall_s=round(time.time() - t0, 1), **kw)) + "\n")


geom = exact.Geometry(a.L_cells)
ex = exact.Exact(geom, chi, mask, f=a.f, log=log, cand=a.cand)
eta0 = ex.eta()
moves, n1, n2, stop = 0, 0, 0, "local optimum"
hist = [eta0]
while True:
    if moves >= a.max_moves:
        stop = "move limit"
        break
    if time.time() - t0 > a.seconds:
        stop = "time limit"
        break
    eta = ex.eta()
    single = ex.single()
    j = int(np.argmax(single))
    if single[j] > eta * (1 + a.tol):
        ex.apply([j])
        n1 += 1
    elif a.pairs:
        e, j, k = ex.best_pairs(top=4)[0]
        if e <= eta * (1 + a.tol):
            break
        ex.apply([j, k])
        n2 += 1
    else:
        break
    moves += 1
    hist.append(ex.eta())
    if a.flat and moves >= a.flat_window and hist[-1] < hist[-1 - a.flat_window] * (1 + a.flat):
        stop = "gain flattened"
        break
    if moves % 20 == 0:
        log(phase="move", moves=moves, singles=n1, pairs=n2, eta=ex.eta())
    if ex.moves_since_refresh >= a.refresh:
        before = ex.eta()
        ex.refresh()
        log(phase="drift", moves=moves, before=before, after=ex.eta())
        open(os.path.join(a.out, "mask-latest.txt"), "w").write(exact.mask_str(ex.mask))
final = geom.eta(chi, ex.mask, a.f)
pk = exact.peak(geom, chi, ex.mask) if a.f == 1.0 else {}
rec = dict(L_cells=a.L_cells, imchi=a.imchi, method="exact 1-opt/2-opt ascent", params=dict(f=a.f, source=src),
           eta_start=eta0, eta_polished=float(final), eta_tracked=ex.eta(), moves=moves, singles=n1, pairs=n2,
           stop=stop, fill=float(ex.mask.mean()), seconds=round(time.time() - t0, 1), peak=pk, mask=exact.mask_str(ex.mask))
with open(os.path.join(a.out, "designs.jsonl"), "a") as fh:
    fh.write(json.dumps(rec) + "\n")
log(phase="done", **{k: v for k, v in rec.items() if k != "mask"})
print(json.dumps({k: v for k, v in rec.items() if k != "mask"}))
