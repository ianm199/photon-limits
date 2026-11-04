"""PCG iterations on the saved Schur systems for several preconditioners and stopping rules.

  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 nice -n 10 \
      completion/run.sh research/schur-lab/mf_pcg.py SIZE [--its 1,20] [--cap 3000] [--only none,diag]

For every saved iteration: iterations of CG/PCG on the corrector right side (and the predictor right
side) until the true residual meets each rule (targets() in mf_lib.py), for each preconditioner.
Preconditioner build cost is counted in M v products (a sketch of k vectors is a batch: 0.09/0.14 of
an M v each). Writes data/mf/pcg_<tag>[_<suffix>].json.
"""
import argparse
import json
import os
import time

import numpy as np

import mf_lib as L


def build(name, sy):
    """(Pinv, extra M v products in batch units, description)."""
    M = sy.M
    d = np.diag(M).copy()
    if name == "none":
        return None, 0, "identity"
    if name == "diag":
        return L.jacobi(M), 0, "diag(M)"
    if name.startswith("bj"):
        p = int(name[2:])
        blocks = L.patch_blocks(sy, p)
        return L.block_jacobi(M, blocks), 0, f"block Jacobi {p}x{p} pixel patches ({2 * p * p} rows)"
    if name.startswith("struct"):
        import mf_struct as S
        r = int(name[6:])
        return S.Struct(sy, r, r).precond(d), 0, f"structure rank {r} x {r} plus Jacobi remainder"
    if name.startswith("nys") or name.startswith("nysu"):
        # nys50, nys50q1 (power step), nysu50 (no Jacobi scaling)
        unscaled = name.startswith("nysu")
        body = name[4:] if unscaled else name[3:]
        q = 0
        if "q" in body:
            body, qs = body.split("q")
            q = int(qs)
        k = int(body)
        sc = np.ones_like(d) if unscaled else 1 / np.sqrt(d)
        U, lam, prods = L.nystrom(lambda Y: sc[:, None] * (M @ (sc[:, None] * Y)), sy.m, k, q=q)
        F = L.flatten_top(U, lam, k)
        return (lambda r: sc * F(sc * r)), prods, f"Nystrom k={k} q={q}{' unscaled' if unscaled else ' on Jacobi-scaled M'}"
    raise ValueError(name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size")
    ap.add_argument("--its", default="")
    ap.add_argument("--cap", type=int, default=3000)
    ap.add_argument("--only", default="none,diag,bj2,bj4,bj8,nys10,nys50,nys200,nys50q1")
    ap.add_argument("--suffix", default="")
    ap.add_argument("--skip-pred", action="store_true")
    a = ap.parse_args()
    its = [int(t) for t in a.its.split(",")] if a.its else sorted(L.load.iterations(a.size))
    names = a.only.split(",")
    path = os.path.join(L.MFDIR, f"pcg_{L.load.tag(a.size)}{a.suffix}.json")
    out = json.load(open(path)) if os.path.exists(path) else {}   # runs of other preconditioners are kept
    for it in its:
        sy = L.Sys(a.size, it)
        rec = out.get(str(it)) or dict(roles=sy.roles, pinf=sy.pinf, mu=sy.mu, gap=sy.gap, m=sy.m,
                                       rhs_over_nb=float(np.linalg.norm(sy.rhs) / sy.nb), r_direct_over_nb=sy.r_direct / sy.nb, runs={})
        for nm in names:
            t0 = time.process_time()
            Pinv, prods, desc = build(nm, sy)
            tb = time.process_time() - t0
            res = {}
            for which, b in (("corr", sy.rhs), ("pred", sy.rhs_pred)):
                if which == "pred" and a.skip_pred:
                    continue
                t0 = time.process_time()
                tg = sy.targets(b)
                r = L.pcg(sy.M, b, Pinv, tg, cap=a.cap)
                res[which] = dict(iters=r["iters"], k=r["k"], true_rel=r["true_final"] / np.linalg.norm(b),
                                  targets_rel={k: v / np.linalg.norm(b) for k, v in tg.items()}, lab_s=round(time.process_time() - t0, 2))
            rec["runs"][nm] = dict(desc=desc, build_mv_batch=prods, build_lab_s=round(tb, 2), **res)
            print(a.size, it, nm, {w: res[w]["iters"] for w in res}, flush=True)
        out[str(it)] = rec
        json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
