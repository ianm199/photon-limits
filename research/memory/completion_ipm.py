"""Dense emulation of a completion-based (SDPA-C style) HKM interior-point method.

In design-field coordinates w' = (E_D, s) every constraint, the objective and
the dual slack S_f = T^H S_d T touch X_f only on a sparse pattern E (13-point
stencil, one dense boundary-ring block, s). A completion IPM stores X_f only
on a chordal extension E' of E and uses the max-determinant completion
X^ of X_E' wherever the HKM step needs the full matrix. X^^-1 = L D L^H has
the sparsity of E', so X^ is never dense in a real implementation.

This script emulates that method densely at small n, to test its numerics on
our near-degenerate optimum before anyone builds the sparse version:
  - after every update, X_f is replaced by maxdet_completion(X_f on E'),
  - the primal step length is the largest alpha that keeps every clique
    block of X_E' + alpha dX_E' positive definite (completability),
  - everything else is ipm/ldos_ipm.py's iteration (imported, not edited).
A(X), <C, X> and <X, S> do not change under completion, so primal residuals,
objective and mu are those of the stored entries.

Usage: sparse-ipm/run.sh research/memory/completion_ipm.py --spec S --g G --out DIR
       [--eps 1e-10 --x0 1000 --s0 1000 --max-iter 150 --order nesdis]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "ipm"))

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from sksparse.cholmod import cholesky  # noqa: E402

import ldos_ipm as L  # noqa: E402

herm = L.herm


class Chordal:
    """Chordal extension of a pattern from a CHOLMOD symbolic factor, with the
    clique of each column in the elimination order."""

    def __init__(self, mask, order):
        n = mask.shape[0]
        A = sp.csc_matrix(np.where(mask, -1.0 / mask.sum(0).max(), 0.0) + 2.0 * np.eye(n))
        R, perm = cholesky(sp.triu(A).tocsc(), lower=False, order=order, supernodal_mode="supernodal")
        Lp = (R.T.tocsc() != 0)
        self.perm = np.asarray(perm)
        self.eta = []
        for j in range(n):
            rows = Lp.indices[Lp.indptr[j]:Lp.indptr[j + 1]]
            self.eta.append(np.sort(rows[rows > j]))
        filled = np.zeros((n, n), bool)
        for j, e in enumerate(self.eta):
            filled[e, j] = filled[j, e] = True
            filled[j, j] = True
        inv = np.empty(n, int)
        inv[self.perm] = np.arange(n)
        self.mask = filled[np.ix_(inv, inv)]  # E' in the original order
        assert (self.mask | ~mask).all(), "extension must contain E"
        self.nnz = int(self.mask.sum())
        self.max_clique = 1 + max(len(e) for e in self.eta)
        # C_j = {j} u eta_j is maximal unless a child i has C_i = {i} u C_j
        maximal = np.ones(n, bool)
        for e in self.eta:
            if len(e) and len(e) == len(self.eta[e[0]]) + 1:
                maximal[e[0]] = False
        self.cliques = [np.concatenate([[j], self.eta[j]]) for j in range(n) if maximal[j]]

    def complete(self, X):
        """Max-determinant completion of X restricted to E'. Returns (Xhat, ok)."""
        p = self.perm
        Y = X[np.ix_(p, p)]
        n = Y.shape[0]
        Lm = np.eye(n, dtype=Y.dtype)
        D = np.empty(n)
        for j in range(n):
            e = self.eta[j]
            if len(e):
                Yee = Y[np.ix_(e, e)]
                try:
                    c = sla.cho_factor(Yee, lower=True)
                except np.linalg.LinAlgError:
                    return None, False
                l = -sla.cho_solve(c, Y[e, j])
                Lm[e, j] = l
                d = (Y[j, j] + Y[j, e] @ l).real
            else:
                d = Y[j, j].real
            if not d > 0:
                return None, False
            D[j] = 1.0 / d
        Winv = (Lm * D[None, :]) @ Lm.conj().T
        Yh = np.linalg.inv(herm(Winv))
        inv = np.empty(n, int)
        inv[p] = np.arange(n)
        return herm(Yh[np.ix_(inv, inv)]), True

    def max_step(self, X, D):
        """Largest alpha with every clique block of X + alpha D positive definite."""
        p = self.perm
        Xp, Dp = X[np.ix_(p, p)], D[np.ix_(p, p)]
        best = np.inf
        for c in self.cliques:
            Xc = np.linalg.cholesky(Xp[np.ix_(c, c)])
            best = min(best, L.max_step(Xc, Dp[np.ix_(c, c)]))
        return best


def solve(pr, ch, Ti, T, max_iter, tol, ptol, x0, s0, log, tau=0.95, state=None, time_limit=None):
    n, m = pr.n, pr.m
    to_f = lambda Xd: herm(Ti @ Xd @ Ti.conj().T)  # noqa: E731
    to_d = lambda Xf: herm(T @ Xf @ T.conj().T)  # noqa: E731
    if state is None:
        Xf, ok = ch.complete(to_f(x0 * np.eye(n, dtype=np.complex128)))
        assert ok
        X = to_d(Xf)
        S = s0 * np.eye(n, dtype=np.complex128)
        y = np.zeros(m)
        it0 = 0
    else:
        X, S, y, it0 = state
    t0 = time.time()
    hist = []
    for it in range(it0, max_iter):
        if time_limit and time.time() - t0 > time_limit:
            solve.state = (X, S, y, it)
            hist.append(dict(it=it, stop="time_limit"))
            return X, y, S, hist
        Rp = pr.b - pr.A(X)
        Rd = pr.At(y) - S - pr.C
        mu = np.real(np.vdot(X, S)) / n
        pobj = np.real(np.vdot(pr.C, X))
        dobj = pr.b @ y
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = np.linalg.norm(Rd) / (1 + np.linalg.norm(pr.C))
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu, wall=round(time.time() - t0, 2))
        hist.append(rec)
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            print(json.dumps(rec), file=log, flush=True)
            break
        try:
            Sc = np.linalg.cholesky(S)
        except np.linalg.LinAlgError:
            rec["stop"] = "lost_definiteness"
            print(json.dumps(rec), file=log, flush=True)
            break
        Sinv_c = sla.solve_triangular(Sc, np.eye(n), lower=True)
        W = Sinv_c.conj().T @ Sinv_c
        M = pr.schur(X, W)
        try:
            Mc = sla.cho_factor(M, lower=True)
        except np.linalg.LinAlgError:
            rec["stop"] = "schur_not_pd"
            print(json.dumps(rec), file=log, flush=True)
            break
        XRdW = herm(X @ Rd @ W)
        AW = pr.A(W)
        base = -pr.b - pr.A(XRdW)

        def direction(sigma, corr):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = herm(corr @ W)
                rhs = rhs - pr.A(Hc)
            dy = sla.cho_solve(Mc, rhs)
            dS = pr.At(dy) + Rd
            dX = sigma * mu * W - X - herm(X @ dS @ W)
            if Hc is not None:
                dX = dX - Hc
            return dX, dy, dS

        if dinf < 1e-12 and (solve.best is None or dobj < solve.best[0]):
            solve.best = (dobj, y.copy(), it)
        Xf = to_f(X)
        dXa, dya, dSa = direction(0.0, None)
        try:
            ap = min(1.0, ch.max_step(Xf, to_f(dXa)))
        except np.linalg.LinAlgError:
            rec["stop"] = "primal_clique_not_pd"
            print(json.dumps(rec), file=log, flush=True)
            break
        ad = min(1.0, L.max_step(Sc, dSa))
        mu_aff = np.real(np.vdot(X + ap * dXa, S + ad * dSa)) / n
        sigma = min(1.0, (mu_aff / mu) ** 3)
        dX, dy, dS = direction(sigma, dXa @ dSa)
        dXf = to_f(dX)
        ap = min(1.0, tau * ch.max_step(Xf, dXf))
        ad = min(1.0, tau * L.max_step(Sc, dS))
        for _ in range(8):
            Xnf, ok = ch.complete(herm(Xf + ap * dXf))
            if ok:
                break
            ap *= 0.7
        for _ in range(8):
            Sn = herm(S + ad * dS)
            if L.chol_ok(Sn):
                break
            ad *= 0.7
        X, S = to_d(Xnf), Sn
        y = y + ad * dy
        rec.update(sigma=sigma, ap=ap, ad=ad)
        print(json.dumps(rec), file=log, flush=True)
    return X, y, S, hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=1e-10)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ptol", type=float, default=1e-8)
    ap.add_argument("--order", default="nesdis")
    ap.add_argument("--pattern-tol", type=float, default=1e-11)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--resume", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    spec, G, E, g, chi = L.load_instance(a.spec, a.g)
    pr = L.Problem(G, E, g, chi, spec["rho_vac"], eps=a.eps)
    N, n = pr.N, pr.n
    Ti = np.eye(n, dtype=np.complex128)
    Ti[:N, :N] = G
    Ti[:N, N] = E
    T = np.linalg.inv(Ti)
    info = dict(cond_T=float(np.linalg.cond(T)))
    # pattern of S_f = T^H S_d T for a generic dual point, and of C_f
    rng = np.random.default_rng(0)
    yr = rng.standard_normal(pr.m)
    Sf = herm(T.conj().T @ (pr.At(yr) - pr.C) @ T)
    Cf = herm(T.conj().T @ pr.C @ T)
    mask = (np.abs(Sf) > a.pattern_tol * np.abs(Sf).max()) | (np.abs(Cf) > a.pattern_tol * np.abs(Cf).max())
    mask |= mask.T
    mask[np.diag_indices(n)] = True
    ch = Chordal(mask, a.order)
    info.update(nnz_E=int(mask.sum()), nnz_Eprime=ch.nnz, dense=n * n, max_clique=ch.max_clique, n_cliques=len(ch.cliques),
                off_pattern_Sf=float(np.abs(Sf[~mask]).max() / np.abs(Sf).max()))
    # completion self-check on a random PD matrix
    Z = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    P0 = herm(Z @ Z.conj().T) + n * np.eye(n)
    Ph, ok = ch.complete(P0)
    Wh = np.linalg.inv(Ph)
    info.update(check_agree_on_Eprime=float(np.abs((Ph - P0)[ch.mask]).max() / np.abs(P0).max()),
                check_inverse_off_Eprime=float(np.abs(Wh[~ch.mask]).max() / np.abs(Wh).max()))
    print(json.dumps(info), flush=True)
    t0 = time.time()
    st = os.path.join(a.out, "state.npz")
    state = None
    if a.resume:
        z = np.load(st)
        state = (z["X"], z["S"], z["y"], int(z["it"]))
    solve.state = None
    solve.best = None
    with open(os.path.join(a.out, "trace.jsonl"), "a" if a.resume else "w") as log:
        X, y, S, hist = solve(pr, ch, Ti, T, a.max_iter, a.tol, a.ptol, a.x0, a.s0, log, state=state, time_limit=a.time_limit)
    if solve.state is not None:
        Xs, Ss, ys_, its_ = solve.state
        np.savez(st, X=Xs, S=Ss, y=ys_, it=its_)
    nz = spec["normalization"]
    ys = L.sdpa_y(y, N, nz["kappa"], nz["w_re"], nz["w_im"])
    np.save(os.path.join(a.out, "y.npy"), ys)
    if solve.best is not None:
        np.save(os.path.join(a.out, "y_best.npy"), L.sdpa_y(solve.best[1], N, nz["kappa"], nz["w_re"], nz["w_im"]))
    sc = spec["sense"]
    res = dict(info, best_dual_it=solve.best[2] if solve.best else None, iters=len(hist), wall_s=round(time.time() - t0, 1), final=hist[-1],
               eta_dual_raw=sc["offset"] + sc["scale"] * y[2 * N],
               eta_primal=sc["offset"] + sc["scale"] * float(np.real(np.vdot(pr.F0, X))),
               y_sha256=hashlib.sha256(open(os.path.join(a.out, "y.npy"), "rb").read()).hexdigest())
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
