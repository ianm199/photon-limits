"""Iterated local search on a binary LDOS mask with the exact flip engine.

Each round kicks the incumbent (flips --kick pixels: a random compact patch of sensitive
pixels, or random picks among the most sensitive), climbs by exact single flips to a
1-opt optimum, then by pairs, and keeps the result only if eta at f = 1 improved. The
incumbent is rebuilt from a fresh LU at the start of every round, so no drift accumulates.

Usage: python3 ils.py --mask-file M.txt | --designs FILE.jsonl  --L-cells 80 --out DIR
           [--rounds 200] [--kick 6] [--mode patch|sens] [--seed 0] [--seconds 3000] [--pair-moves 40]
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
ap.add_argument("--mask-file")
ap.add_argument("--designs")
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--imchi", type=float, default=1e-4)
ap.add_argument("--rounds", type=int, default=200)
ap.add_argument("--kick", type=int, default=6)
ap.add_argument("--mode", default="patch")
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--seconds", type=float, default=3000)
ap.add_argument("--single-moves", type=int, default=400)
ap.add_argument("--pair-moves", type=int, default=40)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
chi = complex(5.0, a.imchi)
if a.mask_file:
    mask = exact.mask_from(open(a.mask_file).read().strip())
else:
    recs = [json.loads(line) for p in sorted(glob.glob(a.designs)) for line in open(p)]
    mask = exact.mask_from(max((r for r in recs if r["L_cells"] == a.L_cells), key=lambda r: r["eta_polished"])["mask"])
json.dump(dict(vars(a), predicted_s=a.seconds), open(os.path.join(a.out, "config.json"), "w"))
tr = open(os.path.join(a.out, "trace.jsonl"), "a", buffering=1)
t0 = time.time()
rng = np.random.default_rng(a.seed)
geom = exact.Geometry(a.L_cells)
L = a.L_cells


def log(**kw):
    tr.write(json.dumps(dict(wall_s=round(time.time() - t0, 1), **kw)) + "\n")


def climb(ex):
    n = 0
    for _ in range(a.single_moves):
        single = ex.single()
        j = int(np.argmax(single))
        if single[j] <= ex.eta() * (1 + 1e-9):
            break
        ex.apply([j])
        n += 1
    for _ in range(a.pair_moves):
        e, j, k = ex.best_pairs(top=4)[0]
        if e <= ex.eta() * (1 + 1e-9):
            break
        ex.apply([j, k])
        n += 1
        for _ in range(50):
            single = ex.single()
            j = int(np.argmax(single))
            if single[j] <= ex.eta() * (1 + 1e-9):
                break
            ex.apply([j])
            n += 1
    return n


best = mask.copy()
ex = exact.Exact(geom, chi, best)
n0 = climb(ex)
best, best_eta = ex.mask.copy(), float(geom.eta(chi, ex.mask, 1.0))
log(phase="start", eta=best_eta, moves=n0)
accepted = 0
for r in range(a.rounds):
    if time.time() - t0 > a.seconds:
        break
    ex = exact.Exact(geom, chi, best)
    sens = np.abs(ex.lam * ex.x)
    top = np.argsort(-sens)[: max(200, 20 * a.kick)]
    if a.mode == "patch":
        c = int(rng.choice(top))
        ci, cj = divmod(c, L)
        d2 = (np.arange(L)[:, None] - ci) ** 2 + (np.arange(L)[None, :] - cj) ** 2
        S = np.argsort(d2.ravel(), kind="stable")[: a.kick]
    else:
        S = rng.choice(top, a.kick, replace=False)
    ex.apply(np.asarray(S))
    e_kick = ex.eta()
    n = climb(ex)
    e = float(geom.eta(chi, ex.mask, 1.0))
    ok = e > best_eta * (1 + 1e-9)
    if ok:
        best, best_eta, accepted = ex.mask.copy(), e, accepted + 1
        open(os.path.join(a.out, "mask-latest.txt"), "w").write(exact.mask_str(best))
    log(phase="round", round=r, eta_kick=e_kick, eta=e, moves=n, accepted=ok, best=best_eta)
rec = dict(L_cells=a.L_cells, imchi=a.imchi, method="iterated local search with exact flips", params=vars(a),
           eta_polished=float(geom.eta(chi, best, 1.0)), rounds=r + 1, accepted=accepted, mode=exact.best_mode(geom, chi, best),
           fill=float(best.mean()), seconds=round(time.time() - t0, 1), mask=exact.mask_str(best))
with open(os.path.join(a.out, "designs.jsonl"), "a") as fh:
    fh.write(json.dumps(rec) + "\n")
print(json.dumps({k: v for k, v in rec.items() if k not in ("mask", "params")}))
