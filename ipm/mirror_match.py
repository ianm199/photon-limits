"""Iterate-match check of ldos_ipm_gpu.py --mirror against the full solver.

Runs both solvers from the same start for a few iterations on one mirror-invariant
instance and reports, per trace field, the largest relative difference over the compared
iterations, the relative difference of the (expanded) dual y after each iteration, and
seconds per iteration of each solver.

  ipm/mirror_match.py --spec S --g G --iters 15 --out O.json [--device gpu] [--gop fft|dense]
      [--only full|mirror] [--exact-steps]

--exact-steps takes every step length from a dense eigvalsh of L^-1 D L^-H instead of the
solver's Lanczos. On a mirror-invariant instance the full solver's Lanczos, warm-started from
the last Ritz vector, can stay in one parity and miss the extreme eigenvalue of the other, so
Lanczos step lengths are not a fair reference for the full solver.
"""
import argparse
import io
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos_ipm_gpu as M  # noqa: E402


def run(a, mirror, G, spec, E, g, chi):
    be = M.Backend(a.device)
    pr = M.Problem(be, G, E, g, chi, spec["rho_vac"], a.eps)
    kop = M.ToeplitzK(pr, G) if a.gop == "fft" else M.DenseK(pr)
    ys, log = [], io.StringIO()
    np.random.seed(0)
    if be.device == "gpu":
        be.xp.random.seed(0)
    t0 = time.time()
    if mirror:
        prm = M.MirrorProblem(pr, kop, gop=a.gop)
        pr.K = None
        M.solve_mirror(prm, max_iter=a.iters + 1, x0=a.x0, s0=a.s0, log=log, time_limit=a.time_limit,
                       on_iter=lambda it, y: ys.append(prm.full_y(be.asnumpy(y))))
    else:
        M.solve(pr, kop, max_iter=a.iters + 1, x0=a.x0, s0=a.s0, log=log, time_limit=a.time_limit,
                on_iter=lambda it, y: ys.append(be.asnumpy(y)))
    recs = [json.loads(l) for l in log.getvalue().splitlines()[1:]]
    recs = [r for r in recs if "iter_s" in r]
    del pr, kop
    be.free()
    return recs, ys, round(time.time() - t0, 2)


ATOL = dict(pinf=1e-11, dinf=1e-11, sigma=1e-12)


def exact_max_step(be, Lc, D, key=None):
    T = be.tri(Lc, D)
    T = be.tri(Lc, T.conj().T)
    T = 0.5 * (T + T.conj().T)
    lam = float(be.xp.linalg.eigvalsh(T)[0])
    del T
    return np.inf if lam >= 0 else -1.0 / lam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--iters", type=int, default=15)
    ap.add_argument("--device", choices=["gpu", "cpu"], default="cpu")
    ap.add_argument("--gop", choices=["fft", "dense"], default="fft")
    ap.add_argument("--eps", type=float, default=1e-10)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--only", choices=["full", "mirror"])
    ap.add_argument("--exact-steps", action="store_true")
    a = ap.parse_args()
    if a.exact_steps:
        M.max_step = exact_max_step
    spec, G, E, g, chi = M.load_instance(a.spec, a.g)
    G = np.ascontiguousarray(G)
    out = dict(spec=a.spec, device=a.device, gop=a.gop, iters=a.iters, eps=a.eps, exact_steps=a.exact_steps)
    res = {}
    for name, mirror in (("full", False), ("mirror", True)):
        if a.only and a.only != name:
            continue
        recs, ys, wall = run(a, mirror, G, spec, E, g, chi)
        res[name] = (recs, ys)
        out[name] = dict(wall_s=wall, iter_s=[r["iter_s"] for r in recs],
                         trace=[{k: r.get(k) for k in ("it", "dobj", "pinf", "dinf", "gap", "ap", "ad", "sigma")} for r in recs])
        print(json.dumps({name: dict(wall_s=wall, median_iter_s=float(np.median(out[name]["iter_s"])))}), flush=True)
    if len(res) == 2:
        (ra, ya), (rb, yb) = res["full"], res["mirror"]
        diff = {}
        # Once a residual or sigma reaches the rounding floor the two runs differ by rounding,
        # so absolute differences below ATOL are not counted.
        for k in ("pobj", "dobj", "mu", "pinf", "dinf", "sigma", "ap", "ad"):
            d = [max(0.0, abs(x[k] - y[k]) - ATOL.get(k, 0.0)) / max(abs(x[k]), 1e-300) for x, y in zip(ra, rb)]
            diff[k] = max(d) if d else None
        diff["y"] = [float(np.linalg.norm(p - q) / max(np.linalg.norm(p), 1e-300)) for p, q in zip(ya, yb)]
        out["diff"] = diff
        out["compared"] = min(len(ra), len(rb))
        print(json.dumps(dict(compared=out["compared"], diff={k: v for k, v in diff.items() if k != "y"},
                              y_max=max(diff["y"]) if diff["y"] else None)), flush=True)
    json.dump(out, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
