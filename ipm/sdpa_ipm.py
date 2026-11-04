"""Structured primal-dual interior-point solver for SDPA files with one SDP block,
an optional LP block, and mostly rank-2 "row" constraints (the G1 mode-converter family).

  dual    min c.y  s.t.  S = sum_i y_i F_i - F_0 - eps I >= 0,  s = A_L y - f_0 - eps >= 0
  primal  max <F_0 + eps I, X> + (f_0 + eps).x  s.t.  tr(F_i X) + (A_L^T x)_i = c_i

A constraint whose SDP part lives in row and column k is Sym(e_k u^T) with
u_j = 2 F[k, j] (j != k) and u_k = F[k, k]. A constraint that lives in a few rows (the mode
converter's per-pixel phase equality, two; its cross-frequency equalities, four) is a sum of such terms.
For those, the HKM Schur complement over terms comes from U X, U W, U X U^T and
U W U^T (four GEMMs) as in ldos_ipm.py, summed onto constraints. Every other
constraint is stored dense and costs three GEMMs per iteration.

--fix-zero drops constraints (1-based SDPA indices) by pinning y_i = 0; LP rows
left with no constraint are dropped too. The written y has zeros there.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ldos_ipm import chol_ok, max_step  # noqa: E402


def sym(Y):
    return 0.5 * (Y + Y.T)


def centering(mu_aff, mu, ap, ad):
    """Mehrotra sigma = (mu_aff/mu)^e with SDPT3's exponent: e = 1 after a short predictor step
    (min(ap, ad) < 1/sqrt 3), else max(1, 3 min(ap, ad)^2), capped at 3 once mu <= 1e-6. A fixed
    e = 3 lets the iterates drift off the central path on the mode-converter instances."""
    m = min(ap, ad)
    e = 1.0 if m < 1 / np.sqrt(3) else max(1.0, 3 * m * m)
    if mu <= 1e-6:
        e = max(1.0, min(3.0, 3 * m * m))
    return min(1.0, (mu_aff / mu) ** e)


def step_fraction(prev):
    """Fraction of the step to the boundary, 0.9 + 0.09 min(ap, ad) of the previous iteration (SDPT3)."""
    return 0.9 if prev is None else 0.9 + 0.09 * min(prev["ap"], prev["ad"])


def one_row(I, J, V, cand, n):
    u = np.zeros(n)
    other = np.where(I == cand, J, I)
    diag = other == cand
    np.add.at(u, other[~diag], 2 * V[~diag])
    u[cand] = V[diag].sum() if diag.any() else 0.0
    return u


def row_terms(I, J, V, n, max_terms=4):
    """Splits a constraint's entries into at most max_terms row terms Sym(e_k u^T), greedily by the
    row that touches the most remaining entries; [] if it needs more."""
    terms = []
    while len(I):
        if len(terms) == max_terms:
            return []
        cand = np.bincount(np.r_[I, J]).argmax()
        on = (I == cand) | (J == cand)
        terms.append((cand, one_row(I[on], J[on], V[on], cand, n)))
        I, J, V = I[~on], J[~on], V[~on]
    return terms


def read_sdpa(path):
    with open(path, "rb") as f:
        data = f.read()
    lines = data.split(b"\n", 6)
    pos = 0
    while lines[pos].startswith(b'"') or lines[pos].startswith(b"*"):
        pos += 1
    clean = lambda s: s.replace(b",", b" ").replace(b"{", b" ").replace(b"}", b" ").replace(b"(", b" ").replace(b")", b" ")  # noqa: E731
    m = int(clean(lines[pos]).split()[0])
    nb = int(clean(lines[pos + 1]).split()[0])
    sizes = [int(v) for v in clean(lines[pos + 2]).split()[:nb]]
    rest = data.split(b"\n", pos + 3)[pos + 3]
    toks = np.fromstring(clean(rest), dtype=np.float64, sep=" ")
    c = toks[:m]
    ent = toks[m:].reshape(-1, 5)
    return m, sizes, c, ent


class Problem:
    def __init__(self, m, sizes, c, ent, fix_zero=(), eps=0.0):
        assert len(sizes) in (1, 2) and sizes[0] > 0 and (len(sizes) == 1 or sizes[1] < 0)
        n = sizes[0]
        nl = -sizes[1] if len(sizes) == 2 else 0
        mat = ent[:, 0].astype(np.int64)
        blk = ent[:, 1].astype(np.int64)
        ii = ent[:, 2].astype(np.int64) - 1
        jj = ent[:, 3].astype(np.int64) - 1
        v = ent[:, 4]
        keep = np.array([i for i in range(1, m + 1) if i not in set(fix_zero)])
        self.m_full, self.keep = m, keep
        idx_of = np.full(m + 1, -1)
        idx_of[keep] = np.arange(len(keep))
        self.n, self.m = n, len(keep)
        self.b = c[keep - 1]
        # F_0
        s0 = (mat == 0) & (blk == 1)
        F0 = np.zeros((n, n))
        F0[ii[s0], jj[s0]] = v[s0]
        F0[jj[s0], ii[s0]] = v[s0]
        self.F0 = F0
        self.C = F0 + eps * np.eye(n)
        # LP block
        lp = (blk == 2)
        f0 = np.zeros(nl)
        sel = lp & (mat == 0)
        f0[ii[sel]] = v[sel]
        sel = lp & (mat > 0) & (idx_of[np.clip(mat, 0, m)] >= 0)
        AL = sp.csr_matrix((v[sel], (ii[sel], idx_of[mat[sel]])), shape=(nl, self.m))
        rows = np.flatnonzero(np.asarray(abs(AL).sum(axis=1)).ravel() > 0)
        assert np.all(f0[np.setdiff1d(np.arange(nl), rows)] <= 0), "dropped LP row with positive f0"
        self.AL = AL[rows]
        self.f0 = f0[rows] + eps
        self.nl = len(rows)
        # SDP constraint parts, grouped by constraint
        sd = (blk == 1) & (mat > 0)
        order = np.argsort(mat[sd], kind="stable")
        Ms, Is, Js, Vs = mat[sd][order], ii[sd][order], jj[sd][order], v[sd][order]
        bounds = np.searchsorted(Ms, np.arange(1, m + 2))
        rk, ku, Ulist, dense = [], [], [], []
        for i in keep:
            a, z = bounds[i - 1], bounds[i]
            I, J, V = Is[a:z], Js[a:z], Vs[a:z]
            if len(I) == 0:
                continue
            terms = row_terms(I, J, V, n)
            if terms:
                for cand, u in terms:
                    rk.append(idx_of[i])
                    ku.append(cand)
                    Ulist.append(u)
            else:
                F = np.zeros((n, n))
                F[I, J] = V
                F[J, I] = V
                dense.append((idx_of[i], F))
        self.R = np.array(rk, dtype=np.int64)
        self.k = np.array(ku, dtype=np.int64)
        self.U = np.array(Ulist) if Ulist else np.zeros((0, n))
        self.D = dense
        # terms -> constraints, when some constraint has two terms
        self.P = None
        if len(self.R) and len(np.unique(self.R)) < len(self.R):
            self.P = sp.csr_matrix((np.ones(len(self.R)), (np.arange(len(self.R)), self.R)),
                                   shape=(len(self.R), self.m))

    # SDP-part operators
    def A(self, H):
        out = np.zeros(self.m)
        if len(self.R):
            np.add.at(out, self.R, np.sum(self.U * H[:, self.k].T, axis=1))
        for d, F in self.D:
            out[d] = np.vdot(F, H)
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
        m = self.m
        M = np.zeros((m, m))
        R, k, U = self.R, self.k, self.U
        if len(R):
            P1 = U @ X
            P2 = U @ W
            P3 = P1 @ U.T
            P4 = P2 @ U.T
            T1 = P1[:, k] * P2[:, k].T
            T = T1 + T1.T + P3 * W[np.ix_(k, k)].T + X[np.ix_(k, k)] * P4.T
            if self.P is None:
                M[np.ix_(R, R)] = T / 4
            else:
                M += (self.P.T @ (self.P.T @ (T / 4)).T).T
        for d, F in self.D:
            Yd = sym(X @ F @ W)
            col = self.A(Yd)
            M[:, d] = col
            M[d, :] = col
        return M


def solve(pr, max_iter=150, tol=1e-9, ptol=1e-8, dstall=0.0, x0=1.0, s0=1.0,
          log=None, time_limit=None, on_iter=None):
    n, nl, m = pr.n, pr.nl, pr.m
    AL, ALT = pr.AL, pr.AL.T.tocsr()
    X = x0 * np.eye(n)
    S = s0 * np.eye(n)
    xl = np.full(nl, x0)
    sl = np.full(nl, s0)
    y = np.zeros(m)
    t0 = time.time()
    hist, stall = [], 0
    nb = 1 + np.linalg.norm(pr.b)
    nc = 1 + np.linalg.norm(pr.C) + np.linalg.norm(pr.f0)
    for it in range(max_iter):
        Rp = pr.b - pr.A(X) - ALT @ xl
        Rd = pr.At(y) - S - pr.C
        Rdl = AL @ y - sl - pr.f0
        mu = (np.vdot(X, S) + xl @ sl) / (n + nl)
        pobj = np.vdot(pr.C, X) + pr.f0 @ xl
        dobj = pr.b @ y
        pinf = np.linalg.norm(Rp) / nb
        dinf = (np.linalg.norm(Rd) + np.linalg.norm(Rdl)) / nc
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu,
                   wall=round(time.time() - t0, 2))
        if hist and log:
            print(json.dumps(hist[-1]), file=log, flush=True)
        hist.append(rec)
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            break
        if dstall and len(hist) > 4 and dinf < tol and abs(hist[-4]["dobj"] - dobj) < dstall * (1 + abs(dobj)):
            rec["stop"] = "dual_converged"
            break
        if time_limit and time.time() - t0 > time_limit:
            rec["stop"] = "time_limit"
            break
        try:
            Sc = np.linalg.cholesky(S)
            Xc = np.linalg.cholesky(X)
        except np.linalg.LinAlgError:
            rec["stop"] = "lost_definiteness"
            break
        Si = sla.solve_triangular(Sc, np.eye(n), lower=True)
        W = Si.T @ Si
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
        base = -pr.b - pr.A(sym(X @ Rd @ W)) - ALT @ (xl * Rdl / sl)

        def direction(sigma, corr, corrl):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = sym(corr @ W)
                rhs = rhs - pr.A(Hc) - ALT @ (corrl / sl)
            dy = msolve(rhs)
            dS = pr.At(dy) + Rd
            dsl = AL @ dy + Rdl
            dX = sigma * mu * W - X - sym(X @ dS @ W)
            dxl = (sigma * mu - xl * sl - xl * dsl) / sl
            if Hc is not None:
                dX = dX - Hc
                dxl = dxl - corrl / sl
            return dX, dxl, dy, dS, dsl

        def lp_step(v, dv):
            neg = dv < 0
            return np.min(-v[neg] / dv[neg]) if neg.any() else np.inf

        dXa, dxla, dya, dSa, dsla = direction(0.0, None, None)
        ap = min(1.0, max_step(Xc, dXa), lp_step(xl, dxla))
        ad = min(1.0, max_step(Sc, dSa), lp_step(sl, dsla))
        mu_aff = (np.vdot(X + ap * dXa, S + ad * dSa) + (xl + ap * dxla) @ (sl + ad * dsla)) / (n + nl)
        sigma = centering(mu_aff, mu, ap, ad)
        dX, dxl, dy, dS, dsl = direction(sigma, dXa @ dSa, dxla * dsla)
        frac = step_fraction(hist[-2] if it else None)
        ap = min(1.0, frac * min(max_step(Xc, dX), lp_step(xl, dxl)))
        ad = min(1.0, frac * min(max_step(Sc, dS), lp_step(sl, dsl)))
        for _ in range(8):
            Xn = sym(X + ap * dX)
            if chol_ok(Xn):
                break
            ap *= 0.7
        for _ in range(8):
            Sn = sym(S + ad * dS)
            if chol_ok(Sn):
                break
            ad *= 0.7
        X, S = Xn, Sn
        xl, sl = xl + ap * dxl, sl + ad * dsl
        y = y + ad * dy
        rec.update(sigma=sigma, ap=ap, ad=ad)
        if on_iter:
            on_iter(it, y)
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            rec["stop"] = "stalled"
            break
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, xl, y, hist


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdpa", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--fix-zero", type=int, nargs="*", default=[])
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ptol", type=float, default=1e-8)
    ap.add_argument("--dstall", type=float, default=0.0)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--x0", type=float, default=1.0)
    ap.add_argument("--s0", type=float, default=1.0)
    ap.add_argument("--time-limit", type=float)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    pr = Problem(*read_sdpa(args.sdpa), fix_zero=args.fix_zero, eps=args.eps)
    t_read = time.time() - t0

    def full_y(y):
        out = np.zeros(pr.m_full)
        out[pr.keep - 1] = y
        return out

    def save_y(it, y):
        np.save(os.path.join(args.out, "y_last.npy"), full_y(y))

    with open(os.path.join(args.out, "trace.jsonl"), "w") as log:
        X, xl, y, hist = solve(pr, max_iter=args.max_iter, tol=args.tol, ptol=args.ptol, dstall=args.dstall,
                               x0=args.x0, s0=args.s0, log=log, time_limit=args.time_limit, on_iter=save_y)
    np.save(os.path.join(args.out, "y.npy"), full_y(y))
    res = dict(sdpa=os.path.abspath(args.sdpa), n=pr.n, m=pr.m, n_lp=pr.nl, rank2=len(pr.R), dense=len(pr.D),
               eps=args.eps, fix_zero=args.fix_zero, read_s=round(t_read, 1), iters=len(hist),
               wall_s=round(time.time() - t0, 1), final=hist[-1], dual_raw=float(pr.b @ y),
               primal_unshifted=float(np.vdot(pr.F0, X) + (pr.f0 - args.eps) @ xl),
               trace_X=float(np.trace(X)),
               y_sha256=hashlib.sha256(open(os.path.join(args.out, "y.npy"), "rb").read()).hexdigest())
    json.dump(res, open(os.path.join(args.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
