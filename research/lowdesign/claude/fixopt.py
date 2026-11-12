"""Long unfiltered grey optimization followed by incremental fixing, for any size.

The method is Codex's (research/lowdesign/codex2): optimize the grey density with no filter
or projection for thousands of iterations, then repeatedly fix the most decided pixels to
0 or 1 and re-optimize the pixels still free, until none is free. The free grey pixels keep
the resonance tuned while the rest of the structure becomes binary. This file is a
size-general version for the pod.

Usage: python3 fixopt.py --L-cells 120 --out DIR [--start seed.npy|uniform|noise] [--seed 0]
           [--grey-iter 3000] [--fix-iter 100] [--shrink 0.75] [--stop-free 0] [--imchi 1e-4]
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import exact  # noqa: E402
import ldos  # noqa: E402  (exact.py put builder/ on the path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-cells", type=int, required=True)
    ap.add_argument("--imchi", type=float, default=1e-4)
    ap.add_argument("--start", default="uniform")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--grey-iter", type=int, default=3000)
    ap.add_argument("--fix-iter", type=int, default=100)
    ap.add_argument("--shrink", type=float, default=0.75, help="fraction of free pixels kept free at each fixing stage")
    ap.add_argument("--stop-free", type=int, default=0, help="round every remaining pixel once this few are free")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    json.dump(dict(vars(a), predicted_s=3600), open(os.path.join(a.out, "config.json"), "w"))
    trf = open(os.path.join(a.out, "trace.jsonl"), "a", buffering=1)
    t0 = time.time()
    last = [0.0]
    evals = [0]

    def log(force=False, **kw):
        now = time.time() - t0
        if force or now - last[0] > 20:
            last[0] = now
            trf.write(json.dumps(dict(wall_s=round(now, 1), evals=evals[0], **kw)) + "\n")

    geom = exact.Geometry(a.L_cells)
    N = a.L_cells**2
    chi = complex(5.0, a.imchi)
    M, im_x0 = geom.vacuum(1.0)
    es = np.zeros(geom.n, complex)
    es[geom.s] = 1.0
    w2chi = ldos.OMEGA**2 * chi
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    def eta_grad(rho):
        d = np.zeros(geom.n, complex)
        d[geom.idx] = w2chi * rho
        lu = spla.splu((M - sp.diags(d)).tocsc())
        x = lu.solve(es)
        lam = lu.solve(es, trans="T")
        evals[0] += 1
        return x[geom.s].imag / im_x0, (w2chi * lam[geom.idx] * x[geom.idx]).imag / im_x0

    rng = np.random.default_rng(a.seed)
    if a.start == "uniform":
        rho = np.full(N, 0.5)
    elif a.start == "noise":
        rho = np.clip(0.5 + 0.1 * rng.standard_normal(N), 0, 1)
    else:
        rho = np.clip(np.load(a.start).ravel().astype(float), 0, 1)

    def optimize(rho, free, iters, tag):
        """L-BFGS-B on -log eta over the free pixels; restarts while iterations remain."""
        done = 0
        e = None
        while done < iters and len(free):
            def fun(z):
                r = rho.copy()
                r[free] = z
                e, g = eta_grad(r)
                log(phase="opt", tag=tag, eta=float(e), free=int(len(free)))
                e = max(e, 1e-12)
                return -np.log(e), -g[free] / e

            res = minimize(fun, rho[free], jac=True, method="L-BFGS-B", bounds=[(0, 1)] * len(free),
                           options=dict(maxiter=iters - done, maxcor=20, maxls=40, ftol=1e-14, gtol=1e-9))
            rho[free] = res.x
            done += max(int(res.nit), 1)
            if res.nit < 3:
                break
        e, _ = eta_grad(rho)
        return float(e), done

    free = np.arange(N)
    e, nit = optimize(rho, free, a.grey_iter, "grey")
    np.save(os.path.join(a.out, "grey.npy"), rho)
    hist = [dict(stage="grey", free=N, eta=e, nit=nit, grey=float(np.mean(4 * rho * (1 - rho))))]
    log(force=True, phase="stage", **hist[-1])
    n_free = N
    while n_free > 0:
        n_free = int(n_free * a.shrink) if n_free > 8 else 0
        if n_free <= a.stop_free:
            n_free = 0
        order = np.argsort(np.minimum(rho, 1 - rho), kind="stable")   # most decided first
        fix = order[: N - n_free]
        rho[fix] = np.round(rho[fix])
        free = np.sort(order[N - n_free:])
        e, nit = optimize(rho, free, a.fix_iter, f"fix{n_free}")
        hist.append(dict(stage="fix", free=n_free, eta=e, nit=nit, grey=float(np.mean(4 * rho * (1 - rho)))))
        log(force=True, phase="stage", **hist[-1])
        np.save(os.path.join(a.out, "rho-latest.npy"), rho)
    mask = rho > 0.5
    final = float(geom.eta(chi, mask, 1.0))
    bm = exact.best_mode(geom, chi, mask)
    rec = dict(L_cells=a.L_cells, imchi=a.imchi, method="grey then incremental fixing", params=vars(a), stages=hist,
               eta_grey=hist[0]["eta"], eta_polished=final, mode=bm, fill=float(mask.mean()), evals=evals[0],
               seconds=round(time.time() - t0, 1), mask=exact.mask_str(mask))
    with open(os.path.join(a.out, "designs.jsonl"), "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    log(force=True, phase="done", eta_f1=final, mode=bm)
    print(json.dumps({k: v for k, v in rec.items() if k not in ("mask", "stages", "params")}))


if __name__ == "__main__":
    main()
