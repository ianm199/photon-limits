"""Structured primal-dual interior point (HKM + Mehrotra) for SDPs with several SDP blocks and an
LP block, where most constraints are sums of row terms Sym(e_k u^T) within a block.

  dual    min b.y  s.t.  S_b = sum_i y_i F_i,b - F_0,b - eps I >= 0 per block,  s = A_L y - f_0 - eps >= 0

This is ipm/sdpa_ipm.py's iteration with X, S and W kept per block; the Schur matrix is the sum of
the blocks' term-level Schur matrices folded onto constraints, plus three GEMMs per dense
constraint part. It exists for symmetry-reduced problems (research/modeconv/mirror_solve.py),
where a mirror splits one block of size n into even and odd blocks of about n/2.
"""

from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ldos_ipm import chol_ok  # noqa: E402

LANCZOS_MIN_N = 600  # below this a dense eigvalsh is cheaper than ARPACK


def max_step(Xc, D):
    """Largest a with X + a D >= 0 given the Cholesky factor Xc of X; the caller backs off on failure."""
    T = sla.solve_triangular(Xc, D, lower=True)
    T = sla.solve_triangular(Xc, T.T, lower=True)
    T = 0.5 * (T + T.T)
    if T.shape[0] >= LANCZOS_MIN_N:
        lam = spla.eigsh(T, k=1, which="SA", tol=1e-6, ncv=40, maxiter=5000, return_eigenvectors=False)[0]
        lam = lam - 1e-6 * abs(lam)
    else:
        lam = np.linalg.eigvalsh(T)[0]
    return np.inf if lam >= 0 else -1.0 / lam


def sym(Y):
    return 0.5 * (Y + Y.T)


class Block:
    """One SDP block: row terms (owner constraint R, row k, vector U) and dense parts [(i, F)]."""

    def __init__(self, n, m, R, k, U, dense, F0):
        self.n, self.m = n, m
        self.R = np.asarray(R, dtype=np.int64)
        self.k = np.asarray(k, dtype=np.int64)
        self.U = np.asarray(U, dtype=np.float64).reshape(len(self.R), n)
        self.D = dense
        assert not set(d for d, _ in dense) & set(self.R.tolist()), "a constraint is either row terms or dense"
        self.F0 = F0
        self.P = sp.csr_matrix((np.ones(len(self.R)), (np.arange(len(self.R)), self.R)), shape=(len(self.R), m))

    def A(self, H):
        """<F_i, H> for every constraint; H symmetric."""
        out = np.zeros(self.m)
        if len(self.R):
            np.add.at(out, self.R, np.einsum("tj,tj->t", self.U, H[self.k, :]))
        for d, F in self.D:
            out[d] += np.vdot(F, H)
        return out

    def At(self, y):
        Y = np.zeros((self.n, self.n))
        if len(self.R):
            np.add.at(Y, self.k, y[self.R][:, None] * self.U)
        S = sym(Y)
        for d, F in self.D:
            S += y[d] * F
        return S

    def schur(self, X, W):
        M = np.zeros((self.m, self.m))
        if len(self.R):
            U, k = self.U, self.k
            P1 = U @ X
            P2 = U @ W
            T1 = P1[:, k] * P2[:, k].T
            T = T1 + T1.T
            T += (P1 @ U.T) * W[np.ix_(k, k)]  # W_kk and U W U^T are symmetric
            T += X[np.ix_(k, k)] * (P2 @ U.T)
            T *= 0.25
            M += (self.P.T @ (self.P.T @ T).T).T
        for d, F in self.D:  # col_i = tr(F_i X F_d W) for every i, the full row and column of d
            col = self.A(sym(X @ F @ W))
            M[:, d] = col
            M[d, :] = col
        return M


class Problem:
    def __init__(self, blocks, b, AL, f0, eps=0.0):
        self.blocks, self.b, self.m = blocks, np.asarray(b, dtype=np.float64), len(b)
        self.AL, self.f0, self.nl = sp.csr_matrix(AL), np.asarray(f0, dtype=np.float64) + eps, AL.shape[0]
        self.C = [bl.F0 + eps * np.eye(bl.n) for bl in blocks]
        self.eps = eps

    def A(self, Hs):
        return sum(bl.A(H) for bl, H in zip(self.blocks, Hs))

    def At(self, y):
        return [bl.At(y) for bl in self.blocks]

    def schur(self, Xs, Ws):
        return sum(bl.schur(X, W) for bl, X, W in zip(self.blocks, Xs, Ws))


def vdot(As, Bs):
    return sum(np.vdot(a, b) for a, b in zip(As, Bs))


def solve(pr, max_iter=200, tol=1e-9, ptol=1e-8, x0=1.0, s0=1.0, tau=0.95, log=None, time_limit=None,
          on_iter=None, recenter=0.0, corr_min=0.0, center=0.0, centrality=False):
    """recenter > 0: after an iteration whose shorter step was below `recenter`, use sigma >= 0.5.
    corr_min > 0: drop the second-order corrector when the shorter affine step is below corr_min.
    center > 0: after an iteration whose shorter step was below `center`, take a pure centering step
    (sigma = 1, no corrector). centrality: record min and max eigenvalue of X^1/2 S X^1/2 / mu."""
    nb = [bl.n for bl in pr.blocks]
    ntot, nl, m = sum(nb), pr.nl, pr.m
    AL, ALT = pr.AL, pr.AL.T.tocsr()
    X = [x0 * np.eye(n) for n in nb]
    S = [s0 * np.eye(n) for n in nb]
    xl, sl = np.full(nl, x0), np.full(nl, s0)
    y = np.zeros(m)
    t0 = time.time()
    hist, stall, short = [], 0, False
    nbn = 1 + np.linalg.norm(pr.b)
    nc = 1 + np.sqrt(sum(np.linalg.norm(C) ** 2 for C in pr.C)) + np.linalg.norm(pr.f0)
    for it in range(max_iter):
        Rp = pr.b - pr.A(X) - ALT @ xl
        Rd = [a - s - c for a, s, c in zip(pr.At(y), S, pr.C)]
        Rdl = AL @ y - sl - pr.f0
        mu = (vdot(X, S) + xl @ sl) / (ntot + nl)
        pobj = vdot(pr.C, X) + pr.f0 @ xl
        dobj = pr.b @ y
        pinf = np.linalg.norm(Rp) / nbn
        dinf = (np.sqrt(sum(np.linalg.norm(r) ** 2 for r in Rd)) + np.linalg.norm(Rdl)) / nc
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu, wall=round(time.time() - t0, 2))
        if hist and log:
            print(json.dumps(hist[-1]), file=log, flush=True)
        hist.append(rec)
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            break
        if time_limit and time.time() - t0 > time_limit:
            rec["stop"] = "time_limit"
            break
        try:
            Sc = [np.linalg.cholesky(s) for s in S]
            Xc = [np.linalg.cholesky(x) for x in X]
        except np.linalg.LinAlgError:
            rec["stop"] = "lost_definiteness"
            break
        W = []
        for c in Sc:
            Si = sla.solve_triangular(c, np.eye(c.shape[0]), lower=True)
            W.append(Si.T @ Si)
        M = pr.schur(X, W)
        if nl:
            M += (ALT @ sp.diags(xl / sl) @ AL).toarray()
        msolve = None
        for reg in (0.0, 1e-15, 1e-13, 1e-11):
            try:
                Mc = sla.cho_factor(M + reg * np.abs(np.diag(M)).max() * np.eye(m), lower=True)
                msolve = lambda r, Mc=Mc: sla.cho_solve(Mc, r)  # noqa: E731
                break
            except np.linalg.LinAlgError:
                continue
        if msolve is None:
            rec["stop"] = "schur_not_pd"
            break
        rec["schur_reg"] = reg
        AW = pr.A(W) + ALT @ (1 / sl)
        base = -pr.b - pr.A([sym(x @ r @ w) for x, r, w in zip(X, Rd, W)]) - ALT @ (xl * Rdl / sl)

        def direction(sigma, corr, corrl):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = [sym(c @ w) for c, w in zip(corr, W)]
                rhs = rhs - pr.A(Hc) - ALT @ (corrl / sl)
            dy = msolve(rhs)
            dS = [a + r for a, r in zip(pr.At(dy), Rd)]
            dsl = AL @ dy + Rdl
            dX = [sigma * mu * w - x - sym(x @ ds @ w) for x, ds, w in zip(X, dS, W)]
            dxl = (sigma * mu - xl * sl - xl * dsl) / sl
            if Hc is not None:
                dX = [d - h for d, h in zip(dX, Hc)]
                dxl = dxl - corrl / sl
            return dX, dxl, dy, dS, dsl

        def lp_step(v, dv):
            neg = dv < 0
            return np.min(-v[neg] / dv[neg]) if neg.any() else np.inf

        def sdp_step(Cs, Ds):
            return min(max_step(c, d) for c, d in zip(Cs, Ds))

        dXa, dxla, dya, dSa, dsla = direction(0.0, None, None)
        ap = min(1.0, sdp_step(Xc, dXa), lp_step(xl, dxla))
        ad = min(1.0, sdp_step(Sc, dSa), lp_step(sl, dsla))
        mu_aff = (vdot([x + ap * d for x, d in zip(X, dXa)], [s + ad * d for s, d in zip(S, dSa)])
                  + (xl + ap * dxla) @ (sl + ad * dsla)) / (ntot + nl)
        sigma = min(1.0, (mu_aff / mu) ** 3)
        if short:
            sigma = max(sigma, 0.5)
        pure = center > 0 and it > 0 and min(hist[-2]["ap"], hist[-2]["ad"]) < center
        if pure:
            sigma = 1.0
        if centrality:
            ev = np.concatenate([np.linalg.eigvalsh(c.T @ s @ c) for c, s in zip(Xc, S)]) / mu
            rec.update(cmin=float(ev.min()), cmax=float(ev.max()))
        if pure or min(ap, ad) < corr_min:
            dX, dxl, dy, dS, dsl = direction(sigma, None, None)
        else:
            dX, dxl, dy, dS, dsl = direction(sigma, [a @ b for a, b in zip(dXa, dSa)], dxla * dsla)
        ap = min(1.0, tau * min(sdp_step(Xc, dX), lp_step(xl, dxl)))
        ad = min(1.0, tau * min(sdp_step(Sc, dS), lp_step(sl, dsl)))
        for _ in range(8):
            Xn = [sym(x + ap * d) for x, d in zip(X, dX)]
            if all(chol_ok(x) for x in Xn):
                break
            ap *= 0.7
        for _ in range(8):
            Sn = [sym(s + ad * d) for s, d in zip(S, dS)]
            if all(chol_ok(s) for s in Sn):
                break
            ad *= 0.7
        X, S = Xn, Sn
        xl, sl = xl + ap * dxl, sl + ad * dsl
        y = y + ad * dy
        rec.update(sigma=sigma, ap=ap, ad=ad)
        if on_iter:
            on_iter(it, y)
        short = recenter > 0 and min(ap, ad) < recenter
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            rec["stop"] = "stalled"
            break
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, xl, y, hist
