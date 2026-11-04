"""Spectrum of M and of its Jacobi scaling, and what exact two-ended deflation would buy (an upper bound
for any low-rank preconditioner).

  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 nice -n 10 \
      completion/run.sh research/schur-lab/mf_oracle.py SIZE [--its 20,48] [--vecs]

For the Jacobi-scaled matrix B = D^-1/2 M D^-1/2 (D = diag M): the sorted eigenvalues (saved as
npz), cond after removing the k largest or k smallest eigenvalues exactly, and with --vecs the PCG
iterations when the k smallest and K largest eigenpairs are flattened exactly
(P^-1 = I + sum (lam_ref/lam_i - 1) v_i v_i^T). Writes data/mf/oracle_<tag>.json and
data/mf/eig_<tag>_it<N>.npz.
"""
import argparse
import json
import os
import time

import numpy as np
import scipy.linalg as sla

import mf_lib as L

KS = (0, 1, 3, 9, 25, 50, 100, 200)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size")
    ap.add_argument("--its", default="")
    ap.add_argument("--vecs", action="store_true")
    ap.add_argument("--cap", type=int, default=2000)
    ap.add_argument("--suffix", default="")
    ap.add_argument("--skip-m", action="store_true", help="eigenvalues of the Jacobi-scaled matrix only (cond M reported as the scaled one)")
    a = ap.parse_args()
    its = [int(t) for t in a.its.split(",")] if a.its else sorted(L.load.iterations(a.size))
    tag = L.load.tag(a.size)
    path = os.path.join(L.MFDIR, f"oracle_{tag}{a.suffix}.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    for it in its:
        sy = L.Sys(a.size, it)
        M = sy.M
        d = np.diag(M).copy()
        sc = 1 / np.sqrt(d)
        B = M * sc[:, None] * sc[None, :]
        t0 = time.process_time()
        if a.vecs:
            ev, V = sla.eigh(B, check_finite=False)
        else:
            ev = sla.eigvalsh(B, check_finite=False)
            V = None
        evm = sla.eigvalsh(M, check_finite=False) if not a.skip_m else ev
        te = time.process_time() - t0
        np.savez(os.path.join(L.MFDIR, f"eig_{tag}_it{it:04d}.npz"), ev_jacobi=ev, ev=evm)
        rec = dict(roles=sy.roles, m=sy.m, eig_cpu_s=round(te, 1),
                   cond=float(evm[-1] / evm[0]), cond_jacobi=float(ev[-1] / ev[0]),
                   lam_min=float(evm[0]), lam_max=float(evm[-1]),
                   jac=dict(lam_min=float(ev[0]), lam_max=float(ev[-1]), median=float(np.median(ev))))
        # eigenvalues of the Jacobi-scaled matrix relative to the smallest: how many are far from the bottom
        rel = ev / ev[0]
        rec["jac"]["count_over_1e1_1e3_1e6_of_min"] = [int((rel > t).sum()) for t in (1e1, 1e3, 1e6)]
        rec["cond_after_removing_top_k"] = {k: float(ev[-1 - k] / ev[0]) for k in KS if k < len(ev)}
        rec["cond_after_removing_bottom_k"] = {k: float(ev[-1] / ev[k]) for k in KS if k < len(ev)}
        rec["cond_after_removing_both_k"] = {k: float(ev[-1 - k] / ev[k]) for k in KS if 2 * k < len(ev)}
        if V is not None:
            rec["oracle_pcg"] = {}
            for ks, kt in ((0, 0), (10, 0), (50, 0), (200, 0), (0, 10), (10, 10), (50, 50), (200, 200)):
                fs = np.zeros(0)
                parts = []
                if ks:
                    lamref = ev[ks]
                    parts.append((V[:, :ks], lamref / ev[:ks] - 1))
                if kt:
                    lamref = ev[-1 - kt]
                    parts.append((V[:, -kt:], lamref / ev[-kt:] - 1))

                def Pinv(r, parts=parts):
                    z = sc * r                                  # D^-1/2 r
                    w = z.copy()
                    for Vk, f in parts:
                        w += Vk @ (f * (Vk.T @ z))
                    return sc * w

                res = L.pcg(M, sy.rhs, Pinv, sy.targets(sy.rhs), cap=a.cap)
                rec["oracle_pcg"][f"small{ks}_large{kt}"] = res["iters"]
                print(a.size, it, f"small{ks} large{kt}", res["iters"], flush=True)
        out[it] = rec
        json.dump(out, open(path, "w"), indent=1)
        print(a.size, it, "cond %.2e cond_jac %.2e eig %.1fs" % (rec["cond"], rec["cond_jacobi"], te), rec["cond_after_removing_top_k"], flush=True)


if __name__ == "__main__":
    main()
