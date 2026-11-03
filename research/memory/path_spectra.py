"""Low-rank structure along the dense LDOS interior-point path.

Runs ipm/ldos_ipm.py's HKM + Mehrotra iteration (copied loop, same Problem and
step rules; ipm/ is imported, not edited) and, at every iteration, records how
much of X, of X - mu S^-1 and of the Schur matrix a rank-r representation
captures. Question: can a low-rank (or low-rank-plus-mu S^-1) primal carry
the IPM, which would remove the dense n x n X and make matrix-free Schur
products cheap?

Usage: pod/py.sh research/memory/path_spectra.py --spec S --g G --out DIR
       [--eps 1e-10 --x0 1000 --s0 1000 --max-iter 150 --every 1 --resume DIR]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "ipm"))

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402

import ldos_ipm as L  # noqa: E402


def rank_at(ev_desc, tol):
    """Smallest r with sum of the discarded eigenvalue magnitudes <= tol * sum of all
    (trace-norm tail), and the spectral count above tol * max."""
    a = np.abs(ev_desc)
    tot = a.sum()
    tail = tot - np.cumsum(a)
    r_tr = int(np.searchsorted(-tail, -tol * tot)) + 1
    r_sp = int((a > tol * a[0]).sum())
    return min(r_tr, len(a)), r_sp


def probe(X, S, W, mu, M):
    out = {}
    ex = np.linalg.eigvalsh(X)[::-1]
    out["x_max"] = float(ex[0])
    out["x_min"] = float(ex[-1])
    out["trX"] = float(ex.sum())
    for tol in (1e-3, 1e-6, 1e-10):
        rt, rs = rank_at(ex, tol)
        out[f"rX_tr{tol:g}"] = rt
        out[f"rX_sp{tol:g}"] = rs
    D = L.herm(X - mu * W)
    ed = np.linalg.eigvalsh(D)
    ed = ed[np.argsort(-np.abs(ed))]
    out["D_over_X"] = float(np.abs(ed[0]) / ex[0])
    for tol in (1e-3, 1e-6, 1e-10):
        # D's tail measured against X's trace norm: the error a low-rank D
        # leaves in X itself.
        a = np.abs(ed)
        tail = a.sum() - np.cumsum(a)
        r = int(np.searchsorted(-tail, -tol * ex.sum())) + 1
        out[f"rD_tr{tol:g}"] = min(r, len(a))
    # centrality: eigenvalues of S^1/2 X S^1/2 / mu
    Sc = np.linalg.cholesky(S)
    T = L.herm(Sc.conj().T @ X @ Sc) / mu
    et = np.linalg.eigvalsh(T)
    out["cent_min"] = float(et[0])
    out["cent_max"] = float(et[-1])
    if M is not None:
        em = np.linalg.eigvalsh(M)
        out["schur_cond"] = float(em[-1] / em[0]) if em[0] > 0 else float("inf")
        # how many eigenvalues of the Schur matrix sit above 1e-6 of the max:
        # a low-rank-plus-identity preconditioner needs this to be small
        out["schur_r1e-6"] = int((em > 1e-6 * em[-1]).sum())
        out["schur_r1e-3"] = int((em > 1e-3 * em[-1]).sum())
    return out


def solve(pr, max_iter, tol, ptol, x0, s0, every, log, tau=0.95, state=None):
    n, m = pr.n, pr.m
    if state is None:
        X = x0 * np.eye(n, dtype=np.complex128)
        S = s0 * np.eye(n, dtype=np.complex128)
        y = np.zeros(m)
        it0 = 0
    else:
        X, S, y, it0 = state
    t0 = time.time()
    for it in range(it0, max_iter):
        Rp = pr.b - pr.A(X)
        Rd = pr.At(y) - S - pr.C
        mu = np.real(np.vdot(X, S)) / n
        pobj = np.real(np.vdot(pr.C, X))
        dobj = pr.b @ y
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = np.linalg.norm(Rd) / (1 + np.linalg.norm(pr.C))
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu)
        Sc = np.linalg.cholesky(S)
        Xc = np.linalg.cholesky(X)
        Sinv_c = sla.solve_triangular(Sc, np.eye(n), lower=True)
        W = Sinv_c.conj().T @ Sinv_c
        M = pr.schur(X, W)
        if it % every == 0 or gap < tol:
            rec.update(probe(X, S, W, mu, M))
        rec["wall"] = round(time.time() - t0, 2)
        print(json.dumps(rec), file=log, flush=True)
        if gap < tol and dinf < tol and pinf < ptol:
            break
        Mc = sla.cho_factor(M, lower=True)
        XRdW = L.herm(X @ Rd @ W)
        AW = pr.A(W)
        base = -pr.b - pr.A(XRdW)

        def direction(sigma, corr):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = L.herm(corr @ W)
                rhs = rhs - pr.A(Hc)
            dy = sla.cho_solve(Mc, rhs)
            dS = pr.At(dy) + Rd
            dX = sigma * mu * W - X - L.herm(X @ dS @ W)
            if Hc is not None:
                dX = dX - Hc
            return dX, dy, dS

        dXa, dya, dSa = direction(0.0, None)
        ap = min(1.0, L.max_step(Xc, dXa))
        ad = min(1.0, L.max_step(Sc, dSa))
        mu_aff = np.real(np.vdot(X + ap * dXa, S + ad * dSa)) / n
        sigma = min(1.0, (mu_aff / mu) ** 3)
        dX, dy, dS = direction(sigma, dXa @ dSa)
        ap = min(1.0, tau * L.max_step(Xc, dX))
        ad = min(1.0, tau * L.max_step(Sc, dS))
        for _ in range(8):
            Xn = L.herm(X + ap * dX)
            if L.chol_ok(Xn):
                break
            ap *= 0.7
        for _ in range(8):
            Sn = L.herm(S + ad * dS)
            if L.chol_ok(Sn):
                break
            ad *= 0.7
        X, S = Xn, Sn
        y = y + ad * dy
    return X, S, y, it


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=1e-10)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--every", type=int, default=1)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ptol", type=float, default=1e-8)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    spec, G, E, g, chi = L.load_instance(args.spec, args.g)
    pr = L.Problem(G, E, g, chi, spec["rho_vac"], eps=args.eps)
    with open(os.path.join(args.out, "spectra.jsonl"), "w") as log:
        X, S, y, it = solve(pr, args.max_iter, args.tol, args.ptol, args.x0, args.s0, args.every, log)
    nz = spec["normalization"]
    np.save(os.path.join(args.out, "y.npy"), L.sdpa_y(y, pr.N, nz["kappa"], nz["w_re"], nz["w_im"]))
    np.save(os.path.join(args.out, "X_final.npy"), X)
    sc = spec["sense"]
    print(json.dumps(dict(iters=it + 1, eta_dual_raw=sc["offset"] + sc["scale"] * y[2 * pr.N])))


if __name__ == "__main__":
    main()
