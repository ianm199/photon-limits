"""Designs for the scaled mode-converter instances (G5a): purity of a design, transfer of the
G1 design to the larger cases, and an L-BFGS-B design run.

The L-BFGS-B run ports PhysicalBounds.jl heuristic_solve(LBFGS, ...) as the paper script
calls it: maximize purity |c^H z_t|^2 / ||z_t||^2 over theta in [0, 1]^n, objective scaled by
1e4 (the script passes 100 c), m = 20, factr = 1e7, pgtol = 1e-8, maxiter = 500, maxfun = 1000.
The Julia code forms the full Jacobian dz/dtheta; this port uses one adjoint solve per
gradient, so a 3660-pixel run costs two LU-sized solves per evaluation instead of n.

Usage (builder/env.sh python3 builder/modeconv_scale_design.py ...):
  eval   --case C --theta FILE                 purity of a design (one theta per line)
  transfer --case C --theta G1FILE --out FILE  G1 design mapped onto case C
  lbfgs  --case C [--theta FILE | --seed S] --out FILE   design run, prints purity
  gradcheck --case C                           adjoint gradients against central differences
  binarize --case C --theta F --out F2         threshold, then a penalty continuation; best binary design
  blocker --case C [--theta F | --seed S]      minimize output power; prints tr(M X) of the design, a lower bound on R
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import modeconv as mc  # noqa: E402
from modeconv_scale import CASES  # noqa: E402


def problem(case):
    spec = CASES[case]
    return mc.paper_mode_converter(n=spec["n"], d_size=spec["d_size"])


def solve(p, theta):
    ph = p.phys
    A = np.eye(len(theta)) + ph.G_design * theta[None, :]
    lu = sla.lu_factor(A)
    z = sla.lu_solve(lu, ph.b_design)
    zt = ph.b_target + ph.G_target @ (theta * z)
    return lu, z, zt


def purity(p, theta):
    _, _, zt = solve(p, theta)
    return float(abs(np.vdot(p.c, zt)) ** 2 / np.vdot(zt, zt).real)


def objective(p, theta, scale=1e4):
    """-scale * purity and its gradient in theta (adjoint method)."""
    ph = p.phys
    lu, z, zt = solve(p, theta)
    s = np.vdot(p.c, zt)  # c^H z_t
    a = abs(s) ** 2
    b = np.vdot(zt, zt).real
    w = p.c * s / b - (a / b**2) * zt  # d purity / d conj(z_t)
    u = ph.G_target.conj().T @ w
    q = sla.lu_solve(lu, theta * u, trans=2)
    v = u - ph.G_design.conj().T @ q
    grad = 2.0 * np.real(np.conj(v) * z)
    return -scale * a / b, -scale * grad


def log_transmission(p, theta):
    """log ||z_t||^2 and its gradient in theta: a blocker design drives it down."""
    ph = p.phys
    lu, z, zt = solve(p, theta)
    f = np.vdot(zt, zt).real
    u = ph.G_target.conj().T @ zt
    q = sla.lu_solve(lu, theta * u, trans=2)
    v = u - ph.G_design.conj().T @ q
    return np.log(f), 2.0 * np.real(np.conj(v) * z) / f


def trace_ratio(p, theta, b_scale):
    """tr(M X) at the design's rank-one point X = x x^T, x = (y, alpha) / ||z_t||, alpha = 1 / b_scale.

    tr(M X) = ||x||^2 + sum_i s_i with s_i = -x^T A_i x = theta_i (1 - theta_i) |z_i|^2 per pixel (scaled).
    Every design is feasible for the auxiliary SDP, so this is a lower bound on its optimum R.
    """
    _, z, zt = solve(p, theta)
    y = theta * z
    nt = np.vdot(zt, zt).real
    slack = float(np.sum(theta * (1 - theta) * np.abs(z) ** 2))
    return (np.vdot(y, y).real + 1.0 / b_scale**2 + slack) / nt


def read_theta(path):
    with open(path) as f:
        return np.array([float(v) for v in f.read().split()])


def write_theta(path, theta):
    with open(path, "w") as f:
        for v in theta:
            f.write(repr(float(v)) + "\n")


def pixel_rc(p):
    return p.phys.design_idx  # (n, 2) 0-based (row, col), Julia column-major order


def transfer(case, theta_g1):
    """Maps the 400-pixel G1 design onto a case.

    Twice the grid density (same design square): G1 pixel (r, c) becomes the 2 x 2 block of
    fine pixels (2r-1..2r, 2c-1..2c), which tiles the fine square exactly.
    Larger square (same grid): G1 pixels keep their value, waveguide pixels outside the G1
    square get theta = 1 and the rest theta = 0, which is the G1 structure exactly.
    """
    g1 = mc.paper_mode_converter()
    p = problem(case)
    rc1 = pixel_rc(g1)
    rc = pixel_rc(p)
    lookup = {tuple(r): t for r, t in zip(rc1.tolist(), theta_g1)}
    if CASES[case]["n"] == 120:
        return p, np.array([lookup[((r + 1) // 2, (c + 1) // 2)] for r, c in rc.tolist()])
    wg_rows = np.abs(rc[:, 0] * p.grid.h - 0.5) <= 0.125
    theta = np.where(wg_rows, 1.0, 0.0)
    for k, r in enumerate(rc.tolist()):
        if tuple(r) in lookup:
            theta[k] = lookup[tuple(r)]
    if sum(tuple(r) in lookup for r in rc.tolist()) != len(theta_g1):
        raise SystemExit("G1 design square is not inside the case's design square")
    return p, theta


def lbfgs(p, theta0, maxiter=500, maxfun=1000):
    t0 = time.time()
    hist = []

    def fg(th):
        f, g = objective(p, th)
        hist.append(-f / 1e4)
        return f, g

    res = minimize(fg, theta0, jac=True, method="L-BFGS-B", bounds=[(0.0, 1.0)] * len(theta0),
                   options=dict(maxcor=20, ftol=1e7 * np.finfo(float).eps, gtol=1e-8, maxiter=maxiter,
                                maxfun=maxfun))
    return res, time.time() - t0, hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["eval", "transfer", "lbfgs", "gradcheck", "blocker", "binarize"])
    ap.add_argument("--case", choices=CASES, required=True)
    ap.add_argument("--theta")
    ap.add_argument("--seed", type=int)
    ap.add_argument("--out")
    ap.add_argument("--maxiter", type=int, default=500)
    ap.add_argument("--maxfun", type=int, default=1000)
    args = ap.parse_args()
    if args.cmd == "eval":
        p = problem(args.case)
        th = read_theta(args.theta)
        print(json.dumps(dict(case=args.case, pixels=len(th), purity=purity(p, th))))
    elif args.cmd == "transfer":
        p, th = transfer(args.case, read_theta(args.theta))
        write_theta(args.out, th)
        print(json.dumps(dict(case=args.case, pixels=len(th), purity=purity(p, th), out=args.out)))
    elif args.cmd == "binarize":
        p = problem(args.case)
        th0 = read_theta(args.theta)
        t0 = time.time()
        rows = [dict(stage="grayscale start", purity=purity(p, th0))]
        best_th = (th0 > 0.5).astype(float)
        best = purity(p, best_th)
        rows.append(dict(stage="threshold 0.5", purity=best))
        th = th0.copy()
        for beta in [1.0, 4.0, 16.0, 64.0, 256.0, 1024.0]:
            def fg(x, beta=beta):
                f, g = objective(p, x)
                return f + beta * float(np.sum(x * (1 - x))), g + beta * (1 - 2 * x)
            res = minimize(fg, th, jac=True, method="L-BFGS-B", bounds=[(0.0, 1.0)] * len(th),
                           options=dict(maxcor=20, maxiter=args.maxiter, maxfun=args.maxfun))
            th = res.x
            tb = (th > 0.5).astype(float)
            pb = purity(p, tb)
            rows.append(dict(stage=f"penalty beta {beta:g}", purity_relaxed=purity(p, th), purity=pb,
                             binary_fraction=float(np.mean((th < 1e-3) | (th > 1 - 1e-3))), nit=int(res.nit)))
            if pb > best:
                best, best_th = pb, tb
        out = dict(case=args.case, pixels=len(th0), start=args.theta, purity_grayscale=rows[0]["purity"],
                   purity_binary=best, stages=rows, seconds=round(time.time() - t0, 1))
        if args.out:
            write_theta(args.out, best_th)
        print(json.dumps(out))
    elif args.cmd == "blocker":
        p = problem(args.case)
        bs = CASES[args.case]["b_scale"]
        th0 = read_theta(args.theta) if args.theta else np.random.default_rng(args.seed).random(p.design_count)
        t0 = time.time()
        res = minimize(lambda th: log_transmission(p, th), th0, jac=True, method="L-BFGS-B",
                       bounds=[(0.0, 1.0)] * len(th0),
                       options=dict(maxcor=20, ftol=1e7 * np.finfo(float).eps, gtol=1e-8, maxiter=args.maxiter,
                                    maxfun=args.maxfun))
        th = res.x
        out = dict(case=args.case, pixels=len(th), b_scale=bs, start=args.theta or f"seed {args.seed}",
                   trace_ratio_start=trace_ratio(p, th0, bs), trace_ratio=trace_ratio(p, th, bs),
                   log_transmission=float(res.fun), nit=int(res.nit), nfev=int(res.nfev), message=str(res.message),
                   seconds=round(time.time() - t0, 1))
        if args.out:
            write_theta(args.out, th)
        print(json.dumps(out))
    elif args.cmd == "gradcheck":
        p = problem(args.case)
        rng = np.random.default_rng(1)
        th = rng.uniform(0.2, 0.8, p.design_count)
        f, g = objective(p, th)
        f2, g2 = log_transmission(p, th)
        worst = 0.0
        for k in rng.choice(len(th), 8, replace=False):
            e = np.zeros_like(th)
            e[k] = 1e-6
            fd = (objective(p, th + e)[0] - objective(p, th - e)[0]) / 2e-6
            worst = max(worst, abs(fd - g[k]) / max(1.0, abs(fd)))
            fd2 = (log_transmission(p, th + e)[0] - log_transmission(p, th - e)[0]) / 2e-6
            worst = max(worst, abs(fd2 - g2[k]) / max(1.0, abs(fd2)))
        print(json.dumps(dict(case=args.case, f=f, max_rel_err=worst)))
    else:
        p = problem(args.case)
        if args.theta:
            th0, start = read_theta(args.theta), args.theta
        else:
            th0, start = np.random.default_rng(args.seed).random(p.design_count), f"uniform random, seed {args.seed}"
        res, secs, hist = lbfgs(p, th0, args.maxiter, args.maxfun)
        th = res.x
        out = dict(case=args.case, pixels=len(th), start=start, purity_start=purity(p, th0), purity=purity(p, th),
                   nit=int(res.nit), nfev=int(res.nfev), message=str(res.message), seconds=round(secs, 1),
                   theta_binary_fraction=float(np.mean((th < 1e-3) | (th > 1 - 1e-3))))
        if args.out:
            write_theta(args.out, th)
            with open(args.out + ".json", "w") as f:
                json.dump(out | dict(history=hist), f)
        print(json.dumps(out))


if __name__ == "__main__":
    main()
