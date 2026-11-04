"""Krylov recycling between the predictor and corrector solves (same M, different right sides).

  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 nice -n 10 \
      completion/run.sh research/schur-lab/mf_recycle.py SIZE [--its ...] [--prec jacobi,nys50q1,struct4] [--keep 300]

For each saved system and preconditioner: PCG on the predictor right side (keeping its search directions),
then PCG on the corrector right side plain, and again deflated by the predictor's directions. Iteration
counts per stopping rule (mf_lib.targets). A third solve (refinement) deflated by both is also timed.
Writes data/mf/recycle_<tag>.json.
"""
import argparse
import json
import os

import numpy as np

import mf_lib as L
import mf_pcg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size")
    ap.add_argument("--its", default="")
    ap.add_argument("--prec", default="jacobi,nys50q1,struct4")
    ap.add_argument("--keep", type=int, default=300)
    ap.add_argument("--cap", type=int, default=1500)
    a = ap.parse_args()
    its = [int(t) for t in a.its.split(",")] if a.its else sorted(L.load.iterations(a.size))
    path = os.path.join(L.MFDIR, f"recycle_{L.load.tag(a.size)}.json")
    out = {}
    for it in its:
        sy = L.Sys(a.size, it)
        rec = dict(roles=sy.roles, runs={})
        for nm in a.prec.split(","):
            name = "diag" if nm == "jacobi" else nm
            Pinv, prods, desc = mf_pcg.build(name, sy)
            tp, tc = sy.targets(sy.rhs_pred), sy.targets(sy.rhs)
            rp = L.pcg_defl(sy.M, sy.rhs_pred, Pinv, tp, cap=a.cap, keep=a.keep)
            rc = L.pcg_defl(sy.M, sy.rhs, Pinv, tc, cap=a.cap)
            rd = L.pcg_defl(sy.M, sy.rhs, Pinv, tc, cap=a.cap, Z=rp["P"], MZ=rp["MP"])
            rec["runs"][nm] = dict(pred=rp["iters"], corr=rc["iters"], corr_deflated=rd["iters"], kept=int(rp["P"].shape[1]))
            print(a.size, it, nm, "pred", rp["iters"], "corr", rc["iters"], "defl", rd["iters"], flush=True)
        out[it] = rec
        json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
