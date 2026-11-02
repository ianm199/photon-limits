"""Binary LDOS designs for the dense-ldos family by topology optimization on the
full FDFD grid (geometry of ldos.LdosGeometry with L_cells = 40 L).

eta(rho) = Im x_s / Im x0_s, where x = A(rho)^-1 e_s, A = M - omega^2 chi diag(rho)
on the design pixels, and x0 = M^-1 e_s (the source term i omega J / h^2 cancels).
Design variables theta in [0, 1]^N pass through a conic density filter of radius
r pixels and a tanh projection at threshold 0.5 with sharpness beta. beta follows
a continuation schedule, each stage an L-BFGS-B solve. Adjoint: d x_s / d rho_j =
omega^2 chi lam_j x_j with lam = A^-T e_s, one LU per evaluation.

The final design is thresholded to a mask and polished by gradient-guided pixel
flips, each accepted only if a fresh solve improves eta. Masks are written as
'0'/'1' strings in design pixel order (k = i * L_cells + j); builder/ldos_score.py
scores them independently.

Usage: python3 builder/ldos_topopt.py --L-cells 40 --imchi 1e-2 --starts 4 --out DIR
       [--radius 2] [--seed 0] [--stage-iter 60] [--flip-evals 300] [--loss-path 1e-2:4,1e-3:16]
       [--grey-pen 0.01]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos  # noqa: E402

OMEGA = ldos.OMEGA
BETAS = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024)


class Grid:
    def __init__(self, L_cells):
        g = ldos.LdosGeometry(L_cells=L_cells)
        p, mg, dc = g.pml_cells, g.margin_cells, g.d_cells
        x0 = p + mg + dc
        self.nx, self.ny = x0 + L_cells + mg + p, p + mg + L_cells + mg + p
        y0 = p + mg
        self.L = L_cells
        self.s = (x0 - dc) * self.ny + y0 + L_cells // 2
        self.idx = np.array([(x0 + i) * self.ny + y0 + j for i in range(L_cells) for j in range(L_cells)])
        self.M = ldos.vacuum_operator(self.nx, self.ny, g.h, p)
        self.es = np.zeros(self.nx * self.ny, complex)
        self.es[self.s] = 1.0
        self.im_x0 = spla.spsolve(self.M, self.es)[self.s].imag

    def operator(self, chi, rho):
        d = np.zeros(self.nx * self.ny, complex)
        d[self.idx] = OMEGA**2 * chi * rho
        return (self.M - sp.diags(d)).tocsc()

    def eta_grad(self, chi, rho):
        lu = spla.splu(self.operator(chi, rho))
        x = lu.solve(self.es)
        lam = lu.solve(self.es, trans="T")
        g = (OMEGA**2 * chi * lam[self.idx] * x[self.idx]).imag / self.im_x0
        return x[self.s].imag / self.im_x0, g


def conic_filter(L, r):
    if r <= 0:
        return sp.identity(L * L, format="csr")
    rows, cols, vals = [], [], []
    R = int(math.ceil(r))
    for i in range(L):
        for j in range(L):
            for di in range(-R, R + 1):
                for dj in range(-R, R + 1):
                    a, b = i + di, j + dj
                    w = r - math.hypot(di, dj)
                    if 0 <= a < L and 0 <= b < L and w > 0:
                        rows.append(i * L + j)
                        cols.append(a * L + b)
                        vals.append(w)
    W = sp.csr_matrix((vals, (rows, cols)), shape=(L * L, L * L))
    return sp.diags(1 / np.asarray(W.sum(1)).ravel()) @ W


def project(x, beta, t=0.5):
    a, b = math.tanh(beta * t), math.tanh(beta * (1 - t))
    y = (a + np.tanh(beta * (x - t))) / (a + b)
    dy = beta * (1 - np.tanh(beta * (x - t)) ** 2) / (a + b)
    return y, dy


class Tracer:
    def __init__(self, path):
        self.f = open(path, "a", buffering=1)
        self.t0 = time.time()
        self.last = 0.0

    def log(self, force=False, **kw):
        now = time.time() - self.t0
        if force or now - self.last >= 20:
            self.last = now
            self.f.write(json.dumps(dict(wall_s=round(now, 1), **kw)) + "\n")


def flip_polish(grid, chi, mask, budget, tr, tag):
    """Flip the k pixels with the largest predicted gain; on failure halve k, and
    at k = 1 walk down the candidate list until one single flip helps."""
    eta, g = grid.eta_grad(chi, mask.astype(float))
    evals, k, skip = 1, 32, 0
    while evals < budget:
        gain = g * (1 - 2 * mask)
        cand = np.argsort(-gain)
        cand = cand[gain[cand] > 0][skip:skip + k]
        if len(cand) == 0:
            break
        trial = mask.copy()
        trial[cand] ^= True
        e2, g2 = grid.eta_grad(chi, trial.astype(float))
        evals += 1
        if e2 > eta:
            mask, eta, g = trial, e2, g2
            k, skip = min(64, k * 2), 0
        elif k > 1:
            k //= 2
        else:
            skip += 1
        tr.log(phase="flip", start=tag, evals=evals, eta=eta, k=k, skip=skip)
    return mask, eta, evals


def stage_chi(chi, loss_path, beta):
    """Im chi for a stage: the first (imchi, beta_max) pair in loss_path with beta <= beta_max."""
    for imchi, bmax in loss_path:
        if beta <= bmax:
            return complex(chi.real, imchi)
    return chi


def run_start(grid, chi_target, W, theta0, stage_iter, tr, tag, loss_path=(), grey_pen=0.0):
    """Continuation over BETAS. From beta = 32 on, grey_pen > 0 subtracts
    w * sum 4 rho (1 - rho) from eta, with w = grey_pen * min(1, beta / 128) times
    eta at the stage start, so a pixel left at 0.5 costs that fraction of eta."""
    theta = theta0.copy()
    hist = []
    for beta in BETAS:
        chi = stage_chi(chi_target, loss_path, beta)
        w = 0.0
        if grey_pen > 0 and beta >= 32:
            e0, _ = grid.eta_grad(chi, project(W @ theta, beta)[0])
            w = grey_pen * min(1.0, beta / 128) * e0

        def fun(th):
            rp, dp = project(W @ th, beta)
            e, g = grid.eta_grad(chi, rp)
            tr.log(phase="opt", start=tag, beta=beta, eta=e)
            pen = 4 * rp * (1 - rp)
            return -(e - w * pen.sum()), -(W.T @ (dp * (g - w * 4 * (1 - 2 * rp))))

        res = minimize(fun, theta, jac=True, method="L-BFGS-B", bounds=[(0, 1)] * len(theta),
                       options=dict(maxiter=stage_iter))
        theta = res.x
        rp, _ = project(W @ theta, beta)
        eta, _ = grid.eta_grad(chi, rp)
        grey = float(np.mean(4 * rp * (1 - rp)))
        hist.append(dict(beta=beta, imchi=chi.imag, eta=float(eta), nit=int(res.nit), grey=round(grey, 4)))
        tr.log(force=True, phase="stage", start=tag, beta=beta, eta=float(eta), grey=grey)
    return project(W @ theta, BETAS[-1])[0], hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-cells", type=int, required=True)
    ap.add_argument("--imchi", type=float, required=True)
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--first-start", type=int, default=0)
    ap.add_argument("--radius", type=float, default=2.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--stage-iter", type=int, default=60)
    ap.add_argument("--flip-evals", type=int, default=300)
    ap.add_argument("--loss-path", default="", help="imchi:beta_max pairs for early stages, e.g. 1e-2:4,1e-3:16")
    ap.add_argument("--grey-pen", type=float, default=0.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tr = Tracer(os.path.join(a.out, "trace.jsonl"))
    grid = Grid(a.L_cells)
    chi = complex(5.0, a.imchi)
    W = conic_filter(a.L_cells, a.radius)
    N = a.L_cells**2
    loss_path = [tuple(float(v) for v in p.split(":")) for p in a.loss_path.split(",") if p]
    for s in range(a.first_start, a.first_start + a.starts):
        rng = np.random.default_rng(1000 * a.seed + s)
        if s == 0:
            theta0 = np.full(N, 0.5)
        elif s % 2:
            theta0 = rng.uniform(0, 1, N)
        else:
            theta0 = np.clip(0.5 + 0.1 * rng.standard_normal(N), 0, 1)
        t0 = time.time()
        rp, hist = run_start(grid, chi, W, theta0, a.stage_iter, tr, s, loss_path, a.grey_pen)
        mask = rp > 0.5
        eta_thr, _ = grid.eta_grad(chi, mask.astype(float))
        mask, eta_pol, evals = flip_polish(grid, chi, mask, a.flip_evals, tr, s)
        rec = dict(L_cells=a.L_cells, imchi=a.imchi, radius=a.radius, seed=a.seed, start=s, loss_path=a.loss_path,
                   grey_pen=a.grey_pen, stage_iter=a.stage_iter,
                   stages=hist, eta_threshold=float(eta_thr), eta_polished=float(eta_pol),
                   flip_evals=evals, fill=float(mask.mean()), seconds=round(time.time() - t0, 1),
                   mask="".join("1" if b else "0" for b in mask))
        with open(os.path.join(a.out, "designs.jsonl"), "a") as f:
            f.write(json.dumps(rec) + "\n")
        tr.log(force=True, phase="done", start=s, eta=float(eta_pol), seconds=rec["seconds"])
        print(json.dumps({k: v for k, v in rec.items() if k not in ("mask", "stages")}), flush=True)


if __name__ == "__main__":
    main()
