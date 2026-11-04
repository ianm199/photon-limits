"""Condition numbers and Jacobi-PCG iteration counts of the saved Schur matrices (baseline for the analysts).

  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 completion/run.sh research/schur-lab/spectra.py SIZE [--no-eig]

Per saved iteration: lambda_min, lambda_max and cond of M (dense eigvalsh, skipped with --no-eig),
the same after Jacobi scaling, and the iterations plain CG and Jacobi-PCG need on the corrector
right side to reach |r|/|rhs| < 1e-8 (cap --cap, default 4000). Writes data/spectra_<tag>.json.
"""
import argparse
import json
import os
import time

import numpy as np
import scipy.linalg as sla

import load


def pcg(M, b, dinv, tol=1e-8, cap=4000):
    x = np.zeros_like(b)
    r = b.copy()
    z = dinv * r
    p = z.copy()
    rz = r @ z
    nb = np.linalg.norm(b)
    for k in range(cap):
        if np.linalg.norm(r) < tol * nb:
            return k, float(np.linalg.norm(r) / nb)
        q = M @ p
        al = rz / (p @ q)
        x += al * p
        r -= al * q
        z = dinv * r
        rz2 = r @ z
        p = z + (rz2 / rz) * p
        rz = rz2
    return cap, float(np.linalg.norm(r) / nb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size")
    ap.add_argument("--no-eig", action="store_true")
    ap.add_argument("--cap", type=int, default=4000)
    a = ap.parse_args()
    out = {}
    for it, roles in load.iterations(a.size).items():
        s = load.System(a.size, it, mmap=False)
        M, b = np.asarray(s.M), s.rhs
        d = np.diag(M).copy()
        rec = dict(roles=roles)
        if not a.no_eig:
            t = time.time()
            ev = sla.eigvalsh(M, check_finite=False)
            Dm = 1 / np.sqrt(d)
            evj = sla.eigvalsh(M * Dm[:, None] * Dm[None, :], check_finite=False)
            rec.update(lam_min=float(ev[0]), lam_max=float(ev[-1]), cond=float(ev[-1] / ev[0]),
                       cond_jacobi=float(evj[-1] / evj[0]), eig_s=round(time.time() - t, 1))
        rec["cg_iters"], rec["cg_rel_res"] = pcg(M, b, np.ones_like(d), cap=a.cap)
        rec["pcg_jacobi_iters"], rec["pcg_jacobi_rel_res"] = pcg(M, b, 1 / d, cap=a.cap)
        out[it] = rec
        print(it, json.dumps(rec), flush=True)
    json.dump(out, open(os.path.join(load.DATA, f"spectra_{load.tag(a.size)}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
