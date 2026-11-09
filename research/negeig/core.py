"""Negative eigenvalues of F(y) on null(L): operators, exact exterior elimination, eigenpairs.

Everything works in the design-field coordinates w' = (E_D, s) of builder/ldos_field.py. On
null(L) of the certifier's field form, z = (u, P, s) with M u = omega^2 Pi P, and with
E_D = u_D + E_i s the map is P = A (E_D - E_i s), A = (M_DD - M_Db M_bb^-1 M_bD) / omega^2, the
Schur complement of the background block. So the certifier's F(y) restricted to null(L) is the
field form of completion/field.py with U = [A, -A E_i] and the objective row
r = [-Y_src on Q, Y_src . E_i,Q], Y = M_bb^-1 M_bQ. Its inertia is the inertia the certifier
counts. Here A is computed from the spec's M with iterative refinement whose residual is
evaluated in double-double, so U is the binary64 rounding of the exact map (to about 1e-15).

The solvers' operators differ from it only through their own U (completion IPM: the instance
files, mirror-averaged with --mirror) or Ginv (fast GCD: dolphindes' get_GaaInv), both computed
with one plain LU solve of the background block.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


def cplx(d):
    return np.asarray(d["re"], dtype=np.float64) + 1j * np.asarray(d["im"], dtype=np.float64)


# ---------------------------------------------------------------- spec and the certifier's M

class Spec:
    def __init__(self, path=None, spec=None):
        if spec is None:
            raw = open(path, "rb").read()
            self.sha256 = hashlib.sha256(raw).hexdigest()
            spec = json.loads(raw)
        else:
            self.sha256 = None
        self.s = s = spec
        g = s["grid"]
        self.nx, self.ny = g["nx"], g["ny"]
        self.inv_h2, self.omega_sq = g["inv_h2"], g["omega_sq"]
        self.px, self.qx = cplx(g["inv_s_x_int"]), cplx(g["inv_s_x_half"])
        self.py, self.qy = cplx(g["inv_s_y_int"]), cplx(g["inv_s_y_half"])
        d = s["design"]
        self.x0, self.y0, self.lx, self.ly = d["x0"], d["y0"], d["lx"], d["ly"]
        self.N = self.lx * self.ly
        self.src = s["source"]["ix"] * self.ny + s["source"]["iy"]
        self.chi = complex(s["chi"]["re"], s["chi"]["im"])
        self.Ei = cplx(s["incident_field"])
        self.rho_vac = s["rho_vac"]
        nz = s["normalization"]
        self.w_re, self.w_im, self.kappa = nz["w_re"], nz["w_im"], nz["kappa"]
        k = np.arange(self.N)
        i, j = divmod(k, self.ly)
        self.D = (self.x0 + i) * self.ny + (self.y0 + j)
        self.meta = dict(N=self.N, chi=dict(re=self.chi.real, im=self.chi.imag), rho_vac=self.rho_vac,
                         L_cells=self.lx)

    def M(self):
        """M exactly as certifier/README.md "sparse-ldos mode" defines it, in binary64."""
        nx, ny, h2, w2 = self.nx, self.ny, self.inv_h2, self.omega_sq

        def axis(p, q):
            cp = p * q
            cm = np.zeros_like(p)
            cm[1:] = p[1:] * q[:-1]
            return cp, cm

        cpx, cmx = axis(self.px, self.qx)
        cpy, cmy = axis(self.py, self.qy)
        IX, IY = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        IX, IY = IX.ravel(), IY.ravel()
        idx = IX * ny + IY
        diag = ((cpx[IX] + cmx[IX]) + (cpy[IY] + cmy[IY])) * h2 - w2
        rows, cols, vals = [idx], [idx], [diag]
        for sel, nb, c in ((IX < nx - 1, idx + ny, cpx[IX]), (IX > 0, idx - ny, cmx[IX]),
                           (IY < ny - 1, idx + 1, cpy[IY]), (IY > 0, idx - 1, cmy[IY])):
            rows.append(idx[sel]); cols.append(nb[sel]); vals.append(-(c[sel] * h2))
        n = nx * ny
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


# ---------------------------------------------------------------- double-double helpers

_SPLIT = 134217729.0


def two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def two_prod(a, ah, al, b):
    """a * b exactly as p + e; ah, al is Dekker's split of a."""
    p = a * b
    c = _SPLIT * b
    bh = c - (c - b)
    bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


class PaddedStencil:
    """A sparse matrix with at most K entries per row, stored as (n, K) arrays for the
    double-double residual."""
    def __init__(self, A):
        A = sp.csr_matrix(A)
        n = A.shape[0]
        cnt = np.diff(A.indptr)
        K = int(cnt.max())
        self.cols = np.zeros((n, K), dtype=np.int64)
        self.vals = np.zeros((n, K), dtype=np.complex128)
        for k in range(K):
            has = cnt > k
            pos = A.indptr[:-1][has] + k
            self.cols[has, k] = A.indices[pos]
            self.vals[has, k] = A.data[pos]
        self.K = K
        self.split = []
        for k in range(K):
            parts = []
            for a in (self.vals[:, k].real, self.vals[:, k].imag):
                c = _SPLIT * a
                ah = c - (c - a)
                parts.append((a[:, None], ah[:, None], (a - ah)[:, None]))
            self.split.append(parts)

    def residual(self, B, Xh, Xl):
        """B - A (Xh + Xl), with every product exact and the sums in double-double; rounded
        to binary64 at the end. B, Xh, Xl are complex (n, k)."""
        rh, rl = B.real.copy(), np.zeros(B.shape)
        ih, il = B.imag.copy(), np.zeros(B.shape)
        for k in range(self.K):
            c = self.cols[:, k]
            xh, xl = Xh[c], Xl[c]
            (ar, arh, arl), (ai, aih, ail) = self.split[k]
            # real part: - (ar xr - ai xi); imaginary part: - (ar xi + ai xr)
            for (a, ah, al, xp, xlp, sgn, re) in ((ar, arh, arl, xh.real, xl.real, -1.0, True),
                                                   (ai, aih, ail, xh.imag, xl.imag, 1.0, True),
                                                   (ar, arh, arl, xh.imag, xl.imag, -1.0, False),
                                                   (ai, aih, ail, xh.real, xl.real, -1.0, False)):
                p, e = two_prod(a, ah, al, xp)
                low = e + a * xlp
                if re:
                    rh, err = two_sum(rh, sgn * p)
                    rl += err + sgn * low
                else:
                    ih, err = two_sum(ih, sgn * p)
                    il += err + sgn * low
        return (rh + rl) + 1j * (ih + il)


def refined_solve(A, B, lu=None, iters=6, chunk=48, threads=16, tag=""):
    """X = A^-1 B for dense B: one LU solve, then refinement with double-double residuals.
    Returns (X_plain, X, per-iteration max relative corrections)."""
    A = sp.csc_matrix(A)
    if lu is None:
        t = time.time()
        lu = spla.splu(A, permc_spec="COLAMD")
        log(f"{tag} LU of {A.shape[0]}: {time.time() - t:.1f}s")
    ps = PaddedStencil(A.tocsr())
    t = time.time()
    X0 = lu.solve(B)
    log(f"{tag} plain solve of {B.shape[1]} rhs: {time.time() - t:.1f}s")
    Xh, Xl = X0.copy(), np.zeros_like(X0)
    hist = []
    chunks = [(c, min(c + chunk, B.shape[1])) for c in range(0, B.shape[1], chunk)]
    for it in range(iters):
        t = time.time()

        def step(c):
            c0, c1 = c
            R = ps.residual(B[:, c0:c1], Xh[:, c0:c1], Xl[:, c0:c1])
            return c0, c1, R

        dmax = 0.0
        with ThreadPoolExecutor(threads) as ex:
            for c0, c1, R in ex.map(step, chunks):
                Dx = lu.solve(R)
                s, e = two_sum(Xh[:, c0:c1].real, Dx.real)
                si, ei = two_sum(Xh[:, c0:c1].imag, Dx.imag)
                lo_r = Xl[:, c0:c1].real + e
                lo_i = Xl[:, c0:c1].imag + ei
                hr, lr = two_sum(s, lo_r)
                hi, li = two_sum(si, lo_i)
                Xh[:, c0:c1] = hr + 1j * hi
                Xl[:, c0:c1] = lr + 1j * li
                dmax = max(dmax, float(np.abs(Dx).max()))
        rel = dmax / float(np.abs(Xh).max())
        hist.append(rel)
        log(f"{tag} refine {it}: max correction / max|X| = {rel:.3e} ({time.time() - t:.1f}s)")
        if rel < 1e-18:
            break
    return X0, Xh, hist


# ---------------------------------------------------------------- exterior elimination

class Exterior:
    """The Schur complement A of the background block for a Spec, plain and refined."""
    def __init__(self, spec, iters=6, threads=16):
        self.spec = S = spec
        M = S.M().tocsr()
        self.M = M
        n = M.shape[0]
        D = S.D
        in_d = np.zeros(n, dtype=bool)
        in_d[D] = True
        bg = np.flatnonzero(~in_d)
        pos_bg = -np.ones(n, dtype=np.int64)
        pos_bg[bg] = np.arange(len(bg))
        self.bg, self.pos_bg = bg, pos_bg
        Mbb = M[bg][:, bg].tocsc()
        MDb = M[D][:, bg].tocsr()
        self.MDD = M[D][:, D].tocsr()
        q = np.flatnonzero(np.diff(MDb.indptr) > 0)          # pixel indices of Q
        self.q = q
        MbQ = M[bg][:, D[q]].toarray()
        log(f"exterior: grid {S.nx}x{S.ny}, N {S.N}, background {len(bg)}, Q {len(q)}")
        Y0, Y, hist = refined_solve(Mbb, MbQ, iters=iters, threads=threads, tag="Mbb")
        self.hist = hist
        self.Y0, self.Y = Y0, Y
        MQb = MDb[q]
        self.dense0 = np.asarray(MQb @ Y0)       # Q x Q, subtracted, before / omega^2
        self.dense = np.asarray(MQb @ Y)
        sb = pos_bg[S.src]
        self.Ysrc0, self.Ysrc = Y0[sb].copy(), Y[sb].copy()

    def A(self, refined=True):
        S, q = self.spec, self.q
        dense = self.dense if refined else self.dense0
        w2 = S.omega_sq
        Ad = (self.MDD / w2).tocoo()
        rows = np.concatenate([Ad.row, np.repeat(q, len(q))])
        cols = np.concatenate([Ad.col, np.tile(q, len(q))])
        vals = np.concatenate([Ad.data, -(dense / w2).ravel()])
        A = sp.csr_matrix((vals, (rows, cols)), shape=(S.N, S.N))
        A.sum_duplicates()
        A.sort_indices()
        return A

    def U_r(self, refined=True, Ei=None):
        """U = [A, -A E_i] and r = [-Y_src on Q, Y_src . E_i,Q] for the certifier's form."""
        S, q = self.spec, self.q
        Ei = S.Ei if Ei is None else Ei
        A = self.A(refined)
        a = -(A @ Ei)
        U = sp.hstack([A, sp.csr_matrix(a[:, None])]).tocsr()
        U.sort_indices()
        Ysrc = self.Ysrc if refined else self.Ysrc0
        r = np.zeros(S.N + 1, dtype=np.complex128)
        r[q] = -Ysrc
        r[S.N] = Ysrc @ Ei[q]
        return U, r


# ---------------------------------------------------------------- the field form

def field_problem(meta, U, r):
    sys.path.insert(0, os.environ.get("NEGEIG_COMPLETION", "/workspace/in"))
    import field as F
    return F.FieldProblem(meta, U, r, 0.0)


def y_internal(y, spec):
    """SDPA y (certifier input) to the solver's internal (a, b, t)."""
    N = spec.N
    ym = y[2 * N]
    return np.concatenate([y[0:2 * N:2] - ym * spec.w_re, y[1:2 * N:2] - ym * spec.w_im, [ym * spec.kappa]])


def form(prob, yint):
    """F(y) = A*(y) - F0 in w' coordinates (no epsilon shift)."""
    return (prob.At(yint) - prob.F0).tocsc()


def mirror_average(U, r, N):
    Lc = int(round(N ** 0.5))
    k = np.arange(N)
    i, j = divmod(k, Lc)
    p = i * Lc + (Lc - 1 - j)
    pc = np.concatenate([p, [N]])
    U = sp.csr_matrix(U)
    Um = U[p][:, pc]
    return (0.5 * (U + Um)).tocsr(), 0.5 * (r + r[pc]), p


# ---------------------------------------------------------------- inertia and eigenpairs

def count_below(F, Id, sigma, tag=""):
    """Number of eigenvalues of the pencil (F, Id) below sigma: negative pivots of an
    unpivoted simplicial LDL^H of F - sigma Id (CHOLMOD, AMD)."""
    from sksparse.cholmod import cholesky
    t = time.time()
    A = (F - sigma * Id).tocsc()
    f = cholesky(A, mode="simplicial", ordering_method="amd")
    d = np.real(f.D())
    neg = int((d < 0).sum())
    log(f"{tag} count sigma {sigma:+.3e}: {neg} below ({time.time() - t:.1f}s, min|d| {np.abs(d).min():.2e})")
    return neg


def eig_near(F, Id, sigma, k=12, iters=40, tol=1e-9, seed=0, tag="", lu=None):
    """Eigenpairs of the pencil (F, Id) nearest sigma by shift-invert subspace iteration with
    Rayleigh-Ritz. Returns (theta, X, residual norms) sorted by theta; X is Id-orthonormal."""
    t = time.time()
    if lu is None:
        lu = spla.splu((F - sigma * Id).tocsc(), permc_spec="MMD_AT_PLUS_A",
                       diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        log(f"{tag} shift-invert LU at {sigma:+.3e}: {time.time() - t:.1f}s, nnz L+U {lu.L.nnz + lu.U.nnz}")
    rng = np.random.default_rng(seed)
    n = F.shape[0]
    X = rng.standard_normal((n, k)) + 1j * rng.standard_normal((n, k))
    th = None
    for it in range(iters):
        Z = lu.solve(np.asarray(Id @ X))
        G = Z.conj().T @ (Id @ Z)
        G = 0.5 * (G + G.conj().T)
        w, V = np.linalg.eigh(G)
        keep = w > w.max() * 1e-14
        Qb = Z @ (V[:, keep] / np.sqrt(w[keep]))
        H = Qb.conj().T @ (F @ Qb)
        H = 0.5 * (H + H.conj().T)
        th, W = np.linalg.eigh(H)
        X = Qb @ W
        R = F @ X - (Id @ X) * th
        res = np.linalg.norm(R, axis=0)
        order = np.argsort(np.abs(th - sigma))
        conv = res[order[:max(1, k // 2)]].max()
        if it % 5 == 0 or conv < tol:
            log(f"{tag} it {it}: nearest {np.sort(th[order[:6]])} max res (half block) {conv:.2e}")
        if conv < tol:
            break
    o = np.argsort(th)
    return th[o], X[:, o], res[o], lu


# ---------------------------------------------------------------- eigenvector diagnostics

def pixel_forms(U, chi, x):
    """Q_j = conj(P_j) (V x)_j with P = U x, V x = P / chi - E_D; v^H F_(Re j) v = Re Q_j and
    v^H F_(Im j) v = Im Q_j."""
    N = U.shape[0]
    P = U @ x
    Vx = P / chi - x[:N]
    return np.conj(P) * Vx, P


def diagnose(x, spec, U, Id, F, theta, others=None, p_mirror=None):
    """One eigenvector's support, parity, overlaps and the operator gaps to `others`
    (dict name -> F_alt, each in the same coordinates)."""
    N, ly = spec.N, spec.ly
    out = {}
    nrm = float(np.real(x.conj() @ (Id @ x)))
    out["theta"] = float(theta)
    out["rayleigh"] = float(np.real(x.conj() @ (F @ x)) / nrm)
    out["s_frac"] = float(abs(x[N]) ** 2 / nrm)
    Q, P = pixel_forms(U, spec.chi, x)
    P2 = np.abs(P) ** 2
    out["P_frac"] = float(P2.sum() / nrm)
    E2 = np.abs(x[:N]) ** 2
    i, j = divmod(np.arange(N), ly)
    dist = np.minimum(np.minimum(i, spec.lx - 1 - i), np.minimum(j, ly - 1 - j))
    for name, w in (("P", P2), ("E", E2)):
        tot = w.sum()
        out[f"{name}_band1"] = float(w[dist < 1].sum() / tot)
        out[f"{name}_band5"] = float(w[dist < 5].sum() / tot)
        out[f"{name}_band20"] = float(w[dist < 20].sum() / tot)
        ci, cj = float((w * i).sum() / tot), float((w * j).sum() / tot)
        out[f"{name}_centroid"] = [ci, cj]
        out[f"{name}_rg"] = float(np.sqrt((w * ((i - ci) ** 2 + (j - cj) ** 2)).sum() / tot))
        srt = np.sort(w)[::-1]
        out[f"{name}_n90"] = int(np.searchsorted(np.cumsum(srt), 0.9 * tot) + 1)
        k0 = int(np.argmax(w))
        out[f"{name}_peak"] = [int(i[k0]), int(j[k0])]
    if p_mirror is not None:
        xe = x[:N]
        even = 0.5 * (xe + xe[p_mirror])
        out["even_frac"] = float(np.linalg.norm(even) ** 2 / np.linalg.norm(xe) ** 2)
    g = np.abs(Q)
    out["sum_absQ"] = float(g.sum() / nrm)
    out["sumQ_re"] = float(Q.real.sum() / nrm)
    out["sumQ_im"] = float(Q.imag.sum() / nrm)
    srt = np.sort(g)[::-1]
    out["Q_n90"] = int(np.searchsorted(np.cumsum(srt), 0.9 * g.sum()) + 1)
    # derivative of x^H F x along the SDPA identity direction y_m
    out["dF_dym"] = float((-spec.w_im * Q.imag.sum() - spec.w_re * Q.real.sum() + spec.kappa * abs(x[N]) ** 2) / nrm)
    if others:
        for name, Fa in others.items():
            out[f"gap_{name}"] = float(np.real(x.conj() @ ((Fa - F) @ x)) / nrm)
    return out, Q, P


def save_vec(path, **arrs):
    np.savez_compressed(path, **arrs)
