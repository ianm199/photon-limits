"""Certification cost R of the rotated normalization direction, as L grows.

For the dense LDOS form, the normalization matrix is the Hermitian form on
w = (P, s)
    H(theta, kappa) = [[Q(theta), b(theta)], [b^H, kappa]],
    Q = -(e^{i theta} K - e^{-i theta} K^H) / (2i),  K = I/chi - G,
    b = -(i/2) e^{i theta} E_i,
whose real embedding (with Im s dropped) is F_nu in the SDPA files; its
lambda_min is at least lambda_min(H), so R = kappa / lambda_min(H) is an upper
bound on the file's R. For each L: lambda_min(Q) over a theta grid, then at the
best theta a full eigendecomposition of Q gives lambda_min(H) for every kappa
from the secular equation, and the kappa minimizing R.

Usage: python3 builder/r_scan.py --L-cells 20 40 80 120 --imchi 1e-4 1e-2 --out FILE.json
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos  # noqa: E402

THETAS = [-0.08, -0.06, -0.05, -0.04, -0.03, -0.02, -0.01, -0.005, -0.002, 0.0, 0.002, 0.005]


def lam_min_H(evals, coeffs, kappa):
    """Smallest eigenvalue of [[Q, b], [b^H, kappa]] given Q = V diag(evals) V^H and
    coeffs = |V^H b|^2: the smallest root of f(t) = kappa - t - sum c_i / (evals_i - t)
    below evals[0] (bisection)."""
    f = lambda t: kappa - t - np.sum(coeffs / (evals - t))  # noqa: E731
    hi = evals[0] - 1e-300
    if f(hi - 1e-15 * max(1.0, abs(hi))) > 0 and coeffs[0] < 1e-300:
        return min(evals[0], kappa)
    lo = min(evals[0], kappa) - 1.0 - np.sum(coeffs) ** 0.5
    while f(lo) < 0:
        lo -= 2 * (abs(lo) + 1)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def scan(Lc, imchi):
    t0 = time.time()
    prob = ldos.build_problem(ldos.LdosGeometry(L_cells=Lc))
    chi = complex(5.0, imchi)
    N = prob.G.shape[0]
    K = np.eye(N, dtype=np.complex128) / chi - prob.G
    rows = []
    best = None
    for th in THETAS:
        Q = -(np.exp(1j * th) * K - np.exp(-1j * th) * K.conj().T) / 2j
        Q = 0.5 * (Q + Q.conj().T)
        lq = float(sla.eigh(Q, eigvals_only=True, subset_by_index=[0, 0])[0])
        rows.append(dict(theta=th, lambda_min_Q=lq))
        if lq > 0 and (best is None or lq > best[1]):
            best = (th, lq)
    out = dict(L_cells=Lc, L=Lc / 40, N=N, imchi=imchi, theta_scan=rows)
    if best is None:
        out["status"] = "no theta in the grid gives a positive definite Q"
        return out
    th = best[0]
    Q = -(np.exp(1j * th) * K - np.exp(-1j * th) * K.conj().T) / 2j
    Q = 0.5 * (Q + Q.conj().T)
    ev, V = sla.eigh(Q)
    b = -0.5j * np.exp(1j * th) * prob.E_i
    coeffs = np.abs(V.conj().T @ b) ** 2
    kr = []
    for lk in np.arange(-2.0, 8.01, 0.25):
        k = 10**lk
        lam = lam_min_H(ev, coeffs, k)
        kr.append((lk, lam, k / lam if lam > 0 else math.inf))
    lk, lam, R = min(kr, key=lambda r: r[2])
    out.update(status="ok", theta=th, lambda_min_Q=best[1], kappa=10**lk, lambda_min_H=lam, R=R,
               b_norm=float(np.linalg.norm(b)), seconds=round(time.time() - t0, 1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-cells", type=int, nargs="+", required=True)
    ap.add_argument("--imchi", type=float, nargs="+", default=[1e-4])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    res = []
    for Lc in a.L_cells:
        for ic in a.imchi:
            r = scan(Lc, ic)
            print(json.dumps({k: r.get(k) for k in ("L", "imchi", "status", "theta", "lambda_min_Q", "kappa",
                                                     "lambda_min_H", "R", "seconds")}), flush=True)
            res.append(r)
            json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
