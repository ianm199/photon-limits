"""Walk a binary mask's resonance onto f = 1 with exact flips, then polish at f = 1.

1. Find the mask's strongest resonance near f = 1 (exact.best_mode) and refine its peak.
2. Step the working frequency from the peak toward 1 by a fraction of the half width. At
   each step run the exact 1-opt ascent of eta at that frequency (pairs when no single flip
   helps and eta fell). Flips that pull the resonance toward the working frequency raise
   eta there, so the resonance follows.
3. At f = 1 run the full 1-opt and 2-opt ascent.

Usage: python3 tune.py --designs FILE.jsonl --L-cells 80 --out DIR [--pick best|INDEX] [--frac 0.6]
           [--step-moves 60] [--final-moves 3000] [--seconds 3000] [--key eta_peak]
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
ap.add_argument("--designs", required=True)
ap.add_argument("--pick", default="best")
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--imchi", type=float, default=1e-4)
ap.add_argument("--frac", type=float, default=0.6)
ap.add_argument("--step-moves", type=int, default=60)
ap.add_argument("--final-moves", type=int, default=3000)
ap.add_argument("--seconds", type=float, default=3000)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
chi = complex(5.0, a.imchi)
recs = [json.loads(line) for p in sorted(glob.glob(a.designs)) for line in open(p)]
recs = [r for r in recs if r["L_cells"] == a.L_cells]
r = max(recs, key=lambda r: (r.get("peak") or {}).get("eta_peak", r.get("eta_polished", 0))) if a.pick == "best" else recs[int(a.pick)]
mask = exact.mask_from(r["mask"])
json.dump(dict(vars(a), predicted_s=a.seconds), open(os.path.join(a.out, "config.json"), "w"))
tr = open(os.path.join(a.out, "trace.jsonl"), "a", buffering=1)
t0 = time.time()


def log(**kw):
    tr.write(json.dumps(dict(wall_s=round(time.time() - t0, 1), **kw)) + "\n")


geom = exact.Geometry(a.L_cells)
eta_f1_start = float(geom.eta(chi, mask, 1.0))
bm = exact.best_mode(geom, chi, mask)
if bm is None:
    bm = dict(f=1.0, Q=1000.0, eta=eta_f1_start)
pk = exact.peak(geom, chi, mask, f0=bm["f"], span=3 * bm["f"] / (2 * bm["Q"]), coarse=13)
f, Q, e_peak0 = pk["f_peak"], pk["Q"], pk["eta_peak"]
log(phase="start", eta_f1=eta_f1_start, mode=bm, peak=pk)


def ascend(ex, max_moves, pairs):
    n = 0
    while n < max_moves and time.time() - t0 < a.seconds:
        eta = ex.eta()
        single = ex.single()
        j = int(np.argmax(single))
        if single[j] > eta * (1 + 1e-9):
            ex.apply([j])
        elif pairs:
            e, j, k = ex.best_pairs(top=4)[0]
            if e <= eta * (1 + 1e-9):
                break
            ex.apply([j, k])
        else:
            break
        n += 1
    return n


steps, total = 0, 0
e_prev = e_peak0
while abs(f - 1.0) > 1e-12 and time.time() - t0 < a.seconds:
    hw = f / (2 * Q)
    f_new = f + float(np.clip(1.0 - f, -a.frac * hw, a.frac * hw))
    ex = exact.Exact(geom, chi, mask, f=f_new)
    e_before = ex.eta()
    n = ascend(ex, a.step_moves, pairs=False)
    if ex.eta() < 0.6 * e_prev:
        n += ascend(ex, 20, pairs=True)
    mask, f, e_prev = ex.mask.copy(), f_new, ex.eta()
    steps, total = steps + 1, total + n
    if steps % 5 == 0:
        q2 = exact.peak(geom, chi, mask, f0=f, span=3 * hw, coarse=13)
        Q = max(q2["Q"], 50.0)
        log(phase="step", steps=steps, f=f, eta_before=e_before, eta=e_prev, moves=n, Q=Q, f_peak=q2["f_peak"], eta_peak=q2["eta_peak"])
    else:
        log(phase="step", steps=steps, f=f, eta_before=e_before, eta=e_prev, moves=n)
ex = exact.Exact(geom, chi, mask, f=1.0)
e_arrive = ex.eta()
n_final = 0
while n_final < a.final_moves and time.time() - t0 < a.seconds:
    n = ascend(ex, 300, pairs=True)
    n_final += n
    if n < 300:
        break
    before = ex.eta()
    ex.refresh()
    log(phase="final", moves=n_final, eta=ex.eta(), drift=ex.eta() - before)
final = float(geom.eta(chi, ex.mask, 1.0))
rec = dict(L_cells=a.L_cells, imchi=a.imchi, method="frequency walk with exact flips, then 1-opt/2-opt at f = 1",
           params=dict(source=a.designs, pick=a.pick, frac=a.frac), eta_f1_start=eta_f1_start, peak_start=pk,
           walk_steps=steps, walk_moves=total, eta_arrive=e_arrive, final_moves=n_final, eta_polished=final,
           reached_f1=bool(abs(f - 1.0) <= 1e-12), fill=float(ex.mask.mean()), seconds=round(time.time() - t0, 1),
           mask=exact.mask_str(ex.mask))
with open(os.path.join(a.out, "designs.jsonl"), "a") as fh:
    fh.write(json.dumps(rec) + "\n")
log(phase="done", **{k: v for k, v in rec.items() if k != "mask"})
print(json.dumps({k: v for k, v in rec.items() if k != "mask"}))
