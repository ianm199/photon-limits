"""Interior-point variants on one mode-converter floor instance, single block, in memory.

Prints iterations, final gap and the dual objective for each variant, so a change to the
iteration can be judged on the crawl seen at lambda/60 before it is used on a pod.

Usage: research/modeconv/ipm_variants.py --n 60 --d-size 1/3 --tau 0.1 --max-iter 250 --variant base ...
  variants: base, recenter (sigma >= 0.5 after a step below 0.1), nocorr (no corrector after an
  affine step below 0.1), both, center (pure centering step after a step below 0.1)
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
sys.path.insert(0, os.path.join(ROOT, "ipm"))
import block_ipm  # noqa: E402
import modeconv_floor as mf  # noqa: E402
import sdpa_ipm  # noqa: E402

VARIANTS = dict(base={}, recenter=dict(recenter=0.1), nocorr=dict(corr_min=0.1), both=dict(recenter=0.1, corr_min=0.1),
                center=dict(center=0.1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--d-size", required=True)
    ap.add_argument("--tau", type=float, default=0.1)
    ap.add_argument("--b-scale", type=float)
    ap.add_argument("--cap", type=float)
    ap.add_argument("--x0", type=float, default=100.0)
    ap.add_argument("--max-iter", type=int, default=250)
    ap.add_argument("--variant", nargs="+", default=["base"])
    ap.add_argument("--centrality", action="store_true")
    ap.add_argument("--trace", help="write each variant's iterations to TRACE-VARIANT.jsonl")
    a = ap.parse_args()
    a.phase = True
    d, _, _, _, K = mf.setup(a)
    m_, sizes, c, ent = mf.arrays(d, K, True, "main", cap=a.cap)
    full = sdpa_ipm.Problem(m_, sizes, c, ent, fix_zero=[m_])
    blk = block_ipm.Block(full.n, full.m, full.R, full.k, full.U, full.D, full.F0)
    pr = block_ipm.Problem([blk], full.b, full.AL, full.f0, eps=1e-9)
    for v in a.variant:
        t0 = time.time()
        _, _, y, h = block_ipm.solve(pr, max_iter=a.max_iter, x0=a.x0, s0=a.x0, centrality=a.centrality, **VARIANTS[v])
        if a.trace:
            with open(f"{a.trace}-{v}.jsonl", "w") as f:
                f.writelines(json.dumps(r) + "\n" for r in h)
        first = {g: next((r["it"] for r in h if r["gap"] < 10 ** -g), None) for g in (2, 4, 6, 8)}
        print(json.dumps(dict(variant=v, iters=len(h), stop=h[-1].get("stop"), gap=h[-1]["gap"], dobj=h[-1]["dobj"],
                              first_it_gap_below_1e={str(g): it for g, it in first.items()},
                              seconds=round(time.time() - t0, 1))), flush=True)


if __name__ == "__main__":
    main()
