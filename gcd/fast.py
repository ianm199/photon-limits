#!/usr/bin/env python3
"""Generalized constraint descent (GCD) for the 2504.10469 Fig. 2a LDOS dual, rebuilt for speed.

The algorithm is dolphindes' run_gcd with its alternating Newton / gradient inner solve
(dolphindes git 759ef85, MIT License, Copyright (c) 2025 DolphinDes contributors;
cvxopt/gcd.py, cvxopt/optimization.py, cvxopt/_base_qcqp.py). With --ls stock and --batch 0 it
follows the same arithmetic. The linear algebra differs:

  * Every quantity depends on the multipliers only through the pixel field d = P lags, so
    A(d) = A0 + Sym(A1 diag(d) A2) is assembled from a fixed sparse map plus one dense GEMM on the
    perimeter block of G^-1, at a cost independent of the constraint count k.
  * A_k v for all k, the gradient and the Hessian columns come from two sparse-times-(n x k)
    products instead of k stored matrices.
  * New constraints are HS-orthonormalized by block classical Gram-Schmidt run twice, with the
    HS kernels applied once per new vector.

Options that change the search:
  --ls fast   the line search keeps stock's feasibility backtracking, then replaces the 0.7x
              descent backtracking by a cubic fit to the value and slope at both ends.
  --batch B   each GCD iteration adds B more constraints (see new_directions).

Usage: fast.py L IMCHI OUTDIR [--max-c K] [--time-limit S] [--eps E] [--ls stock|fast] [--inner alt|newton]
                [--batch B --batch-mode modes] [--init-d D.npy] [--gpu] ...
Writes trace.jsonl, result.json, d.npy and d_best.npy in the layout gcd/calib_cert.sh reads.
"""
import argparse, json, os, resource, sys, time
from collections import OrderedDict
import numpy as np, scipy.sparse as sp, scipy.linalg as la, scipy.sparse.linalg as spla

# fast_gpu imports this module as `fast`; make that the running script, not a second copy
sys.modules.setdefault("fast", sys.modules[__name__])

PH = {k: 0.0 for k in ("assemble", "factor", "solve", "grad", "hess", "eigsh", "constr")}
NC = {k: 0 for k in PH}
HB = {"fn": None, "t": time.time()}  # a progress line at least every 60 s, from inside any phase


class timed:
    def __init__(self, ph): self.ph = ph
    def __enter__(self): self.t = time.perf_counter()
    def __exit__(self, *a):
        PH[self.ph] += time.perf_counter() - self.t; NC[self.ph] += 1
        if HB["fn"] is not None and time.time() - HB["t"] > 60:
            HB["t"] = time.time(); HB["fn"]()


def csc(M): return sp.csc_array(M)


class Chol:
    """CHOLMOD through scikit-sparse: a symbolic analysis reused for every numeric factorization
    when the installed version offers one (< 0.5), else a fresh cho_factor per call."""
    def __init__(self, A):
        import sksparse.cholmod as cm
        self.cm = cm
        # supernodal forces LL^T, which raises on a matrix that is not positive definite
        self.sym = cm.analyze(A, mode="supernodal") if hasattr(cm, "analyze") else None

    def factor(self, A):
        try:
            if self.sym is not None:
                return self.sym.cholesky(A)
            return self.cm.cho_factor(A, lower=True)
        except self.cm.CholmodNotPositiveDefiniteError:
            return None

    def solve(self, f, B):
        return f.solve_A(B) if self.sym is not None else f.solve(B)


def _triples(U, V, scale):
    """(rows, cols, j, coef) of U[:, j] V[j, :] summed over j, for sparse U and V."""
    U, V = sp.csc_array(U), sp.csr_array(V)
    cu, rv = np.diff(U.indptr), np.diff(V.indptr)
    cnt = cu * rv
    tot = int(cnt.sum())
    jj = np.repeat(np.arange(len(cnt)), cnt)
    off = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    a, b = off // rv[jj], off % rv[jj]
    iu, iv = U.indptr[jj] + a, V.indptr[jj] + b
    return U.indices[iu], V.indices[iv], jj, scale * U.data[iu] * V.data[iv]


class Problem:
    """A(d), S(d) and their derivatives for the dolphindes LDOS QCQP, with
    A1 = w (cbar G^H - I), A2 = G and G = Gs + B (B dense on rows R x cols C)."""
    def __init__(self, Q, info):
        self.n = n = Q.A1.shape[0]
        self.A1, self.A2 = csc(Q.A1), csc(Q.A2)
        self.A1H, self.A2H = csc(self.A1.conj().T), csc(self.A2.conj().T)
        self.s0, self.s1, self.c0 = np.asarray(Q.s0, complex), np.asarray(Q.s1, complex), float(Q.c0)
        w, cb, spl = info["w"], info["cbar"], info["split"]
        Gs, R, C, B = csc(spl["Gs"]), spl["rows"], spl["cols"], spl["B"]
        Gp = csc(sp.coo_array((B.ravel(), (np.repeat(R, len(C)), np.tile(C, len(R)))), shape=(n, n)))
        G = Gs + Gp
        e2 = abs(G - self.A2).max() / abs(self.A2).max()
        e1 = abs(w * (cb * G.conj().T - sp.eye_array(n)) - self.A1).max() / abs(self.A1).max()
        assert e1 < 1e-12 and e2 < 1e-12, (e1, e2)
        wc = w * cb
        GsH, GpH = csc(Gs.conj().T), csc(Gp.conj().T)
        parts = [_triples(GsH, Gs, wc), _triples(GsH, Gp, wc), _triples(GpH, Gs, wc),
                 _triples(sp.eye_array(n, format="csc"), G, -w)]
        r = np.concatenate([p[0] for p in parts]); c = np.concatenate([p[1] for p in parts])
        j = np.concatenate([p[2] for p in parts]); v = np.concatenate([p[3] for p in parts])
        A0 = sp.coo_array(Q.A0)
        dr, dc = np.repeat(C, len(C)), np.tile(C, len(C))
        keys = np.unique(np.concatenate([c * n + r, r * n + c, dc * n + dr, A0.col * n + A0.row]))
        self.keys = keys
        cols_, rows_ = keys // n, keys % n
        self.indices = rows_.astype(np.int32)
        self.indptr = np.searchsorted(cols_, np.arange(n + 1)).astype(np.int32)
        pos = lambda rr, cc: np.searchsorted(keys, cc * n + rr)
        self.K = sp.csr_array((v, (pos(r, c), j)), shape=(len(keys), n))
        self.posD = pos(dr, dc).reshape(len(C), len(C))
        self.R, self.B, self.BH, self.wc = R, B, np.ascontiguousarray(B.conj().T), wc
        self.perm = pos(cols_, rows_)
        self.nnz = len(keys)
        self.a0 = np.zeros(len(keys), complex)
        np.add.at(self.a0, pos(A0.row, A0.col), A0.data)

    def assemble(self, d):
        x = self.K @ d
        x[self.posD] += self.wc * (self.BH @ (d[self.R, None] * self.B))
        data = self.a0 + 0.5 * (x + np.conj(x[self.perm]))
        return sp.csc_array((data, self.indices, self.indptr), shape=(self.n, self.n))

    def S(self, d): return self.s0 + self.A2H @ (np.conj(d) * self.s1)

    def allA(self, P, V):
        """Columns A_k v for every constraint k and every column v of V: shape (n, k, m)."""
        y, u = self.A2 @ V, self.A1H @ V
        m = V.shape[1]; k = P.shape[1]
        a = (P[:, :, None] * y[:, None, :]).reshape(self.n, k * m)
        b = (np.conj(P)[:, :, None] * u[:, None, :]).reshape(self.n, k * m)
        return (0.5 * (self.A1 @ a + self.A2H @ b)).reshape(self.n, k, m)


class Dual:
    """dolphindes' get_dual on the pixel-field representation, with an LRU cache of two
    factorizations keyed by the multipliers (as dolphindes keeps)."""
    def __init__(self, prob):
        self.pb = prob
        self.chol = Chol(prob.assemble(np.ones(prob.n, complex) * (1 + 0.37j)))
        self.cache = OrderedDict()
        self.P = None

    def set_P(self, P):
        self.P = np.ascontiguousarray(P); self.cache.clear()

    def factor_at(self, lags):
        key = np.ascontiguousarray(lags, np.float64).tobytes()
        if key in self.cache:
            self.cache.move_to_end(key); return self.cache[key]
        d = self.P @ lags
        with timed("assemble"):
            A = self.pb.assemble(d)
        with timed("factor"):
            f = self.chol.factor(A)
        if f is None:
            return None
        self.cache[key] = (A, f, d); self.cache.move_to_end(key)
        while len(self.cache) > 2:
            self.cache.popitem(last=False)
        return self.cache[key]

    def feasible(self, lags): return self.factor_at(lags) is not None

    def solve(self, f, B):
        with timed("solve"):
            return self.chol.solve(f, B)

    def xstar(self, lags):
        A, f, d = self.factor_at(lags)
        S = self.pb.S(d)
        x = self.solve(f, S)
        return x, self.pb.c0 + float(np.real(np.vdot(x, S)))

    def __call__(self, lags, get_grad=False, get_hess=False, penalty_vectors=()):
        pb, P = self.pb, self.P
        ent = self.factor_at(lags)
        if ent is None:  # rounding at the PSD wall; the line searches treat it as infeasible
            return np.inf, None, None, None
        A, f, d = ent
        S = pb.S(d)
        x = self.solve(f, S)
        val = pb.c0 + float(np.real(np.vdot(x, S)))
        grad = hess = None
        if get_grad or get_hess:
            with timed("grad"):
                y, u = pb.A2 @ x, pb.A1H @ x
                grad = np.real((y * np.conj(2 * pb.s1 - u)) @ P)
        if get_hess:
            with timed("hess"):
                Ft = -0.5 * (pb.A1 @ (P * y[:, None])) + pb.A2H @ (np.conj(P) * (pb.s1 - 0.5 * u)[:, None])
            Z = self.solve(f, Ft)
            with timed("hess"):
                hess = 2 * np.real(Ft.conj().T @ Z)
        if len(penalty_vectors):
            V = np.column_stack(penalty_vectors).astype(complex)
            W = self.solve(f, V)
            val += float(np.sum(np.real(np.conj(W) * V)))
            if get_grad or get_hess:
                with timed("grad"):
                    yp, up = pb.A2 @ W, pb.A1H @ W
                    gj = -np.real(np.einsum("jm,jk,jm->mk", np.conj(up), P, yp))
                    grad = grad + gj.sum(0)
            if get_hess:
                with timed("hess"):
                    Fv = pb.allA(P, W)  # (n, k, m)
                    Fv = Fv.transpose(0, 2, 1).reshape(pb.n, -1)  # columns (m, k)
                Zv = self.solve(f, Fv)
                with timed("hess"):
                    k = P.shape[1]
                    for jm in range(W.shape[1]):
                        sl = slice(jm * k, (jm + 1) * k)
                        hess = hess + 2 * np.real(Fv[:, sl].conj().T @ Zv[:, sl])
        return val, grad, hess, x

    def min_eig(self, lags):
        """dolphindes' _get_PSD_penalty: the eigenvector of A(lags) nearest 0, by shift-invert."""
        A, f, d = self.factor_at(lags)
        with timed("eigsh"):
            op = spla.LinearOperator(A.shape, matvec=lambda b: self.chol.solve(f, b), dtype=complex)
            w, v = spla.eigsh(A, k=1, sigma=0.0, which="LM", OPinv=op)
        return v[:, 0], w[0]


class AltNewtonGD:
    """dolphindes Alt_Newton_GD.run with GCD's inner settings (opttol 1e-2, min_inner_iter 5,
    max_restart 1, penalty_ratio 1e-2, penalty_reduction 0.1, break_iter_period 20)."""
    opttol, min_inner, max_restart, ratio0, reduction, period = 1e-2, 5, 1, 1e-2, 0.1, 20

    def __init__(self, dual, ls="stock", inner="alt", ninit="memory", inner_max=np.inf, passes=2):
        self.f, self.ls, self.inner, self.ninit = dual, ls, inner, ninit
        self.inner_max, self.passes = inner_max, passes
        self.nsteps = 0; self.xs = []; self.dbg = None

    def _break(self, it, kind):
        if kind == "inner":
            if it > self.min_inner:
                fx = self.fx - np.dot(self.x, self.g)
                rem = np.abs(self.x) @ np.abs(self.g)
                if abs(self.fx - fx) < self.opttol * abs(fx) and abs(rem) < self.opttol * abs(fx):
                    return True
            if it % self.period == 0:
                if abs(self.prev_fx - self.fx) < abs(self.fx) * self.opttol or np.isclose(self.fx, 0, atol=1e-14):
                    return True
                self.prev_fx = self.fx
            return False
        if abs(self.prev_fx_outer - self.fx) < abs(self.fx) * self.opttol or np.isclose(self.fx, 0, atol=1e-14):
            return True
        self.prev_fx_outer = self.fx
        return it > self.max_restart

    def _line_search(self, dirv, x0, fx0, grad, init):
        alpha = init
        nb = 0
        while not self.f.feasible(x0 + alpha * dirv):
            alpha *= 0.7; nb += 1
            if nb > 80:  # 0.7^80 ~ 4e-13: no feasible step along this direction
                return 0.0, 0.0
        a_feas = alpha
        if self.ls == "fast":
            return self._fit(dirv, x0, fx0, grad, a_feas), a_feas
        a_opt, opt_val = alpha, np.inf
        while True:
            v = self.f(x0 + alpha * dirv, penalty_vectors=self.pen)[0]
            if v < opt_val:
                opt_val, a_opt = v, alpha
            else:
                break
            alpha *= 0.7
        return a_opt, a_feas

    def _fit(self, dirv, x0, f0, g0, a1):
        """One cubic Hermite fit on [0, a1] from the values and slopes at both ends; the
        minimizer is tried once and kept if lower. A non-negative slope at a1 is impossible
        to improve on inside the feasible segment, so a1 is returned (stock does the same)."""
        f1, g1, _, _ = self.f(x0 + a1 * dirv, get_grad=True, penalty_vectors=self.pen)
        if g1 is None:
            return a1
        d0, d1 = float(g0 @ dirv), float(g1 @ dirv)
        if d1 <= 0:
            return a1
        # cubic in t = alpha / a1 with p(0)=f0, p'(0)=a1 d0, p(1)=f1, p'(1)=a1 d1
        s0, s1 = a1 * d0, a1 * d1
        c3 = s0 + s1 - 2 * (f1 - f0); c2 = 3 * (f1 - f0) - 2 * s0 - s1
        roots = np.roots([3 * c3, 2 * c2, s0]) if abs(c3) > 1e-300 else np.array([-s0 / (2 * c2)])
        roots = [float(np.real(t)) for t in roots if abs(np.imag(t)) < 1e-12 and 0 < np.real(t) < 1]
        if not roots:
            return a1
        t = min(roots, key=lambda t: ((c3 * t + c2) * t + s0) * t)
        t = min(max(t, 0.05), 0.95)
        ft = self.f(x0 + t * a1 * dirv, penalty_vectors=self.pen)[0]
        return t * a1 if ft < f1 else a1

    def _update_step(self, a_opt, last, a_feas, x0, dirv, f0):
        if np.isclose(a_opt, last, atol=0.0):
            return a_opt * 2
        if a_feas < last and np.isclose(a_opt, a_feas, atol=0.0):
            v, _ = self.f.min_eig(x0 + a_opt * dirv)
            pv = self.f(x0, penalty_vectors=[v])[0]
            self.pen.append(np.sqrt(self.ratio * abs(f0 / pv)) * v)
        return a_opt

    def run_pure(self, x0):
        """Damped Newton on the unpenalized dual: the full Newton step, halved until A(lags) is
        positive definite, then the cubic fit of _fit on that feasible segment. Stops when the
        Newton decrement g^T H^-1 g falls below pure_tol |f| or after inner_max steps."""
        x = np.asarray(x0, np.float64).copy()
        self.pen, self.xs, steps = [], [], 0
        while True:
            f, g, H, xs = self.f(x, get_grad=True, get_hess=True)
            self.xs.append(xs)
            try:
                Nd = la.solve(H, -g, assume_a="pos")
            except (np.linalg.LinAlgError, la.LinAlgError, ValueError):
                Nd = np.linalg.lstsq(H, -g, rcond=1e-12)[0]
            dec = float(-g @ Nd)
            if dec <= self.pure_tol * abs(f) or steps >= self.inner_max or dec <= 0:
                break
            a, nb = 1.0, 0
            while not self.f.feasible(x + a * Nd) and nb < 60:
                a *= 0.5; nb += 1
            a_f = a
            a = self._fit(Nd, x, f, g, a)
            if self.dbg is not None:
                self.dbg(phase="inner", step=self.nsteps, f=f, gn=float(np.linalg.norm(g)), Nd=float(np.linalg.norm(Nd)),
                         dec=dec, a_feas=a_f, a_opt=a, nback=nb)
            x = x + a * Nd
            steps += 1; self.nsteps += 1
        self.x, self.fx, self.g = x, f, g
        return x, f

    def run(self, x0):
        if self.inner == "pure":
            return self.run_pure(x0)
        self.x = np.asarray(x0, np.float64).copy()
        self.prev_fx = self.prev_fx_outer = np.inf
        self.ratio = self.ratio0
        self.xs = []
        outer = 1
        while True:
            self.pen = []
            lastN = lastGD = 1.0
            inner = 1
            while True:
                doN = inner % 2 == 1 or self.inner == "newton"
                self.fx, self.g, H, xs = self.f(self.x, get_grad=True, get_hess=doN, penalty_vectors=self.pen)
                if doN:
                    self.xs.append(xs)
                if self._break(inner, "inner") or inner > self.inner_max:
                    break
                if doN:
                    try:
                        Nd = np.linalg.solve(H, -self.g)
                        dirv = Nd / np.linalg.norm(Nd); last = lastN
                        if self.ninit == "full":
                            last = np.linalg.norm(Nd)
                    except np.linalg.LinAlgError:
                        doN = False
                if not doN:
                    dirv = -self.g / np.linalg.norm(self.g); last = lastGD
                a_opt, a_feas = self._line_search(dirv, self.x, self.fx, self.g, last)
                if self.dbg is not None:
                    self.dbg(phase="inner", step=self.nsteps, outer=outer, inner=inner, N=bool(doN), f=self.fx,
                             gn=float(np.linalg.norm(self.g)), Nd=float(np.linalg.norm(Nd)) if doN else None,
                             init=float(last), a_feas=float(a_feas), a_opt=float(a_opt), npen=len(self.pen),
                             dec=float(-self.g @ Nd) if doN else None)
                last = self._update_step(a_opt, last, a_feas, self.x, dirv, self.fx)
                if doN:
                    lastN = last
                else:
                    lastGD = last
                self.x = self.x + a_opt * dirv
                inner += 1; self.nsteps += 1
            if outer >= self.passes:
                break
            self.ratio *= self.reduction
            outer += 1
        return self.x, self.fx


class GCD:
    """dolphindes' run_gcd. Pixel-sized arrays live where the Dual keeps them (numpy, or CuPy for
    gcd/fast_gpu.py); multipliers and k x k algebra stay in numpy."""
    def __init__(self, Q, prob, dual, args, trace):
        import dolphindes.cvxopt.gcd as dgcd
        self.xp = xp = getattr(dual, "xp", np)
        kern = dgcd._hs_kernels(Q)  # (L, K, N) of dolphindes' closed-form HS metric
        self.Lk, self.Kk, self.Nk = (dual.to_device(M) for M in kern) if xp is not np else kern
        self.pb, self.f, self.args, self.trace = prob, dual, args, trace
        self.opt = AltNewtonGD(dual, ls=args.ls, inner=args.inner, ninit=args.newton_init,
                               inner_max=args.inner_max, passes=args.passes)
        self.opt.pure_tol = args.pure_tol

    def host(self, a): return a.get() if hasattr(a, "get") else a

    def hs_apply(self, V):
        """(L V, K V, N conj(V)): the HS inner product <p, v> is
        0.5 Re(p^T L v) + 0.5 Re(p^H K v) + Re(p^T N conj(v))."""
        return self.Lk @ V, self.Kk @ V, self.Nk @ self.xp.conj(V)

    def hs_dot(self, Pm, ap):
        La, Ka, Na = ap
        xp = self.xp
        return self.host(0.5 * xp.real(Pm.T @ La) + 0.5 * xp.real(Pm.conj().T @ Ka) + xp.real(Pm.T @ Na))

    def orthonormalize_all(self, P, lags):
        G = self.hs_dot(P, self.hs_apply(P)); G = 0.5 * (G + G.T)
        Rm = la.cholesky(G, lower=False)
        return P @ self.xp.asarray(la.solve_triangular(Rm, np.eye(len(G)), lower=False)), Rm @ lags

    def add(self, P, lags, new):
        """Block classical Gram-Schmidt, twice, in the HS metric, then the same for each new vector
        against the ones kept before it; vectors already (numerically) in the span are dropped."""
        xp = self.xp
        with timed("constr"):
            Vn = xp.column_stack(new).astype(complex)
            init = np.sqrt(np.maximum(np.diag(self.hs_dot(Vn, self.hs_apply(Vn))), 0))
            for _ in range(2):
                Vn = Vn - P @ xp.asarray(self.hs_dot(P, self.hs_apply(Vn)))
            keep = []
            for i in range(Vn.shape[1]):
                for _ in range(2):
                    if keep:
                        Bk = xp.column_stack(keep)
                        Vn[:, i] -= Bk @ xp.asarray(self.hs_dot(Bk, self.hs_apply(Vn[:, i:i + 1]))[:, 0])
                nrm2 = float(self.hs_dot(Vn[:, i:i + 1], self.hs_apply(Vn[:, i:i + 1]))[0, 0])
                if nrm2 > 1e-14 * max(init[i] ** 2, 1.0):
                    keep.append(Vn[:, i] / np.sqrt(nrm2))
            if not keep:
                return P, lags
            P2 = xp.column_stack([P] + keep)
            return P2, np.concatenate([lags, np.zeros(len(keep))])

    def merge(self, P, lags, m):
        xp = self.xp
        newp = P[:, :m] @ xp.asarray(lags[:m])
        nrm = float(np.sqrt(self.hs_dot(newp[:, None], self.hs_apply(newp[:, None]))[0, 0]))
        P2 = xp.column_stack([newp / nrm, P[:, m:]])
        return P2, np.concatenate([[nrm], lags[m:]])

    def new_directions(self, P, lags, x):
        pb, xp = self.pb, self.xp
        u, y = pb.A1H @ x, pb.A2 @ x
        new = []
        viol = (2 * pb.s1 - u) * xp.conj(y)
        if float(xp.linalg.norm(viol)) >= 1e-14:
            new.append(viol)
        v, _ = self.f.min_eig(lags)
        e = (pb.A1H @ v) * xp.conj(pb.A2 @ v)
        ne = float(xp.linalg.norm(e))
        if ne >= 1e-14:
            new.append(e / ne)
        return new + self.extra_directions(P, lags, x, viol)

    def extra_directions(self, P, lags, x, viol):
        B = self.args.batch
        if B <= 0:
            return []
        pb, xp, out = self.pb, self.xp, []
        if self.args.batch_mode == "hist":
            # violations at the inner solve's Newton iterates, latest first
            for xs in self.opt.xs[::-1][1:B + 1]:
                out.append((2 * pb.s1 - pb.A1H @ xs) * xp.conj(pb.A2 @ xs))
        elif self.args.batch_mode == "tiles":
            T = int(np.ceil(np.sqrt(B)))
            c = self.coords
            lo, hi = c.min(0), c.max(0) + 1
            tid = xp.asarray((((c[:, 0] - lo[0]) * T) // (hi[0] - lo[0])) * T + ((c[:, 1] - lo[1]) * T) // (hi[1] - lo[1]))
            for t in range(T * T):
                out.append(xp.where(tid == t, viol, 0))
        elif self.args.batch_mode == "modes":
            if getattr(self, "_modes", None) is None:
                c = self.coords.astype(float)
                lo, hi = c.min(0), c.max(0)
                s = (c - lo) / np.maximum(hi - lo, 1)
                M = int(np.ceil(np.sqrt(B + 1)))
                ms = [np.cos(np.pi * a * s[:, 0]) * np.cos(np.pi * b * s[:, 1])
                      for a in range(M) for b in range(M) if a or b]
                self._modes = xp.asarray(np.column_stack(ms[:B]))
            out = list((viol[:, None] * self._modes).T)
        return out[:B]

    def run(self, P, lags0, on_iter):
        f, a = self.f, self.args
        f.set_P(P)
        lags = lags0
        lags[1] = 0.1
        while not f.feasible(lags):
            lags[1] *= 1.5
        P, lags = self.orthonormalize_all(P, lags)
        f.set_P(P)
        it, prev = 0, np.inf
        while True:
            it += 1
            lags, fpen = self.opt.run(lags)
            x, dtrue = f.xstar(lags)
            stop = on_iter(it, P, lags, fpen, dtrue)
            if stop or it > a.max_iter:
                return P, lags, stop or "max_iter"
            if it % a.period == 0:
                if prev - fpen < a.tol * abs(prev):
                    return P, lags, "converged"
                prev = fpen
            new = self.new_directions(P, lags, x)
            P, lags = self.add(P, lags, new)
            if P.shape[1] > a.max_c:
                P, lags = self.merge(P, lags, P.shape[1] - a.max_c + 1)
            f.set_P(P)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("L", type=float); ap.add_argument("imchi", type=float); ap.add_argument("out")
    ap.add_argument("--max-c", type=int, default=1500)
    ap.add_argument("--max-iter", type=int, default=100000)
    ap.add_argument("--tol", type=float, default=-1.0)
    ap.add_argument("--period", type=int, default=5)
    ap.add_argument("--time-limit", type=float, default=float("inf"))
    ap.add_argument("--target-eta", type=float, default=-np.inf)
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--ls", choices=("stock", "fast"), default="stock")
    ap.add_argument("--inner", choices=("alt", "newton", "pure"), default="alt")
    ap.add_argument("--inner-max", type=int, default=10**9)
    ap.add_argument("--passes", type=int, default=2)
    ap.add_argument("--pure-tol", type=float, default=1e-6)
    ap.add_argument("--newton-init", choices=("memory", "full"), default="memory")
    ap.add_argument("--batch", type=int, default=0)
    ap.add_argument("--batch-mode", choices=("hist", "tiles", "modes"), default="hist")
    ap.add_argument("--gpu", action="store_true")
    ap.add_argument("--init-d", help="warm start from a saved multiplier field d.npy")
    ap.add_argument("--ckpt-s", type=float, default=600)
    ap.add_argument("--operator", choices=("dolphindes", "spec"), default="dolphindes",
                    help="spec: GCD on the vacuum operator of the certifier's spec (gcd/fast_setup.py)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    np.random.seed(int(os.environ.get("SEED", "0")))
    T0 = time.time()
    tr = open(os.path.join(args.out, "trace.jsonl"), "a", buffering=1)
    rss = lambda: round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 3)

    def trace(**kw):
        kw.update(wall=round(time.time() - T0, 2), rss_gb=rss()); tr.write(json.dumps(kw) + "\n")

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from fast_setup import setup
    Q, VAC, n, mask, ei, info = setup(args.L, args.imchi, args.eps, args.operator)
    trace(phase="setup_start", n_px=n, grid=info["grid"], vac=VAC, eps=args.eps, args=vars(args))
    pb = Problem(Q, info)
    if args.gpu:
        import fast_gpu
        if os.environ.get("CUDSS_TRACE"):
            fast_gpu.Slot.trace = open(os.environ["CUDSS_TRACE"], "w")
            fast_gpu.Slot.dump = os.environ.get("CUDSS_DUMP")
        pb = fast_gpu.GpuProblem(pb)
        dual = fast_gpu.GpuDual(pb)
    else:
        dual = Dual(pb)
    gcd = GCD(Q, pb, dual, args, trace)
    gcd.coords = np.argwhere(mask)
    HB["fn"] = lambda: trace(phase="hb", steps=gcd.opt.nsteps, ph={k: round(v, 2) for k, v in PH.items()}, nc=dict(NC))
    if os.environ.get("GCD_DEBUG"):
        gcd.opt.dbg = trace
    T1 = time.time()
    trace(phase="setup_done", nnz_A=int(pb.nnz), setup_s=round(T1 - T0, 2))
    for k in PH: PH[k] = 0.0; NC[k] = 0
    np.random.rand(2)  # dolphindes draws these for its first symbolic analysis
    lags0 = np.random.random(2) * 1e-6
    best = {"val": np.inf}
    ck = {"t": time.time()}

    def save(tag, P, lags, dtrue):
        np.save(os.path.join(args.out, f"d{tag}.npy"), gcd.host(P @ gcd.xp.asarray(lags)))

    def on_iter(it, P, lags, fpen, dtrue):
        if dtrue < best["val"]:
            best.update(val=dtrue, it=it, d=gcd.host(P @ gcd.xp.asarray(lags)))
        trace(phase="gcd", it=it, dual=dtrue, eta=dtrue / VAC, eta_pen=fpen / VAC, k=int(P.shape[1]),
              steps=gcd.opt.nsteps, gcd_s=round(time.time() - T1, 2),
              ph={k: round(v, 2) for k, v in PH.items()}, nc=dict(NC))
        if time.time() - ck["t"] >= args.ckpt_s:
            ck["t"] = time.time(); save(f"_it{it:04d}", P, lags, dtrue)
        if time.time() - T0 >= args.time_limit:
            return "time_limit"
        if dtrue / VAC <= args.target_eta:
            return "target"
        return None

    P0 = Q.Proj.get_Pdata_column_stack().astype(complex)
    if args.init_d:
        # warm start, as calib_run.py --init-d: the saved multiplier field as a third projector
        d0 = np.load(args.init_d)
        P0 = np.column_stack([P0, d0 / np.max(np.abs(d0))])
        lags0 = np.concatenate([lags0, [0.0]])
    P0 = gcd.xp.asarray(P0)
    P, lags, stop = gcd.run(P0, lags0, on_iter)
    x, dtrue = dual.xstar(lags)
    save("", P, lags, dtrue)
    np.save(os.path.join(args.out, "d_best.npy"), best["d"])
    its = best.get("it")
    res = dict(L=args.L, imchi=args.imchi, n_px=n, grid=info["grid"], Dx=info["Dx"], vac=VAC, dual=dtrue,
               eta=dtrue / VAC, best_dual=best["val"], best_eta=best["val"] / VAC, best_it=its, stop=stop,
               k=int(P.shape[1]), setup_s=round(T1 - T0, 1), gcd_s=round(time.time() - T1, 1),
               seconds=round(time.time() - T0, 1), peak_rss_gb=rss(), phases=PH, ncall=NC, args=vars(args),
               dolphindes_git="759ef85ab2a29c628a4481619f7b52aff583a50f", threads=os.environ.get("OMP_NUM_THREADS"))
    json.dump(res, open(os.path.join(args.out, "result.json"), "w"), indent=1)
    trace(phase="done", eta=res["eta"], best_eta=res["best_eta"], stop=stop, seconds=res["seconds"])
    print(json.dumps({k: res[k] for k in ("eta", "best_eta", "stop", "k", "gcd_s")}))


if __name__ == "__main__":
    main()
