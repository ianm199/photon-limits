"""The many-right-side work of the completion IPM on numpy or cupy.

Per-clique numerics (the supernodal factor of S, the inverse factor of X̂, step
lengths, completability) stay on the host in chordal.py; their blocks are
uploaded once per iteration. This module does what scales with n right-hand
sides: block triangular solves with both factors, the Schur build, the passes
that produce herm(X̂ G W) on E', and the Schur Cholesky. With xp = numpy it
runs the same code on the CPU, which is how it is checked against cipm.py.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp


class DevOps:
    def __init__(self, pr, sym, block=2048, device="cpu"):
        self.pr, self.sym, self.b = pr, sym, block
        if device == "gpu":
            import cupy as cp
            import cupyx.scipy.linalg as cla
            import cupyx.scipy.sparse as csp

            self.xp, self.tri, self.sp = cp, cla.solve_triangular, csp
            self.sync = cp.cuda.Device().synchronize
        else:
            import scipy.linalg as sla

            self.xp, self.sp = np, sp
            self.tri = lambda a, b, **kw: sla.solve_triangular(a, b, check_finite=False, **kw)
            self.sync = lambda: None
        xp = self.xp
        self.perm = xp.asarray(sym.perm)
        self.iperm = xp.asarray(sym.iperm)
        self.alpha = [xp.asarray(a) for a in sym.alpha]
        self.f = [int(v) for v in sym.f]
        self.k = [int(v) for v in sym.k]
        self.rows = xp.asarray(sym.E.indices.astype(np.int64))
        self.colof = xp.asarray(sym.colof)
        self.indptr = sym.E.indptr.astype(np.int64)
        self.tpos = xp.asarray(sym.tpos)
        self.U = self.dsparse(pr.U.tocsr())
        self.Uh = pr.Uh.tocsc()
        self.chi = pr.chi
        self.M = None
        self.generic_factors = False          # True runs the device factor code on numpy (tests)

    # ---- transfers -----------------------------------------------------------
    def dsparse(self, A):
        A = sp.csr_matrix(A)
        return A if self.xp is np else self.sp.csr_matrix(A)

    def up(self, a):
        return self.xp.asarray(a)

    def down(self, a):
        return a if self.xp is np else a.get()

    def upload_chol(self, L):
        return L if self.xp is np else [self.up(b) for b in L]

    def upload_inv(self, LD):
        if self.xp is np:
            return LD
        L, D = LD
        return [self.up(b) for b in L], self.up(D)

    # ---- block solves ----------------------------------------------------------
    def _fwd(self, L, Z, unit):
        for s, blk in enumerate(L):
            f, k = self.f[s], self.k[s]
            zn = self.tri(blk[:k], Z[f:f + k], lower=True, unit_diagonal=unit)
            Z[f:f + k] = zn
            if blk.shape[0] > k:
                a = self.alpha[s]
                Z[a] -= blk[k:] @ zn

    def _bwd(self, L, Z, unit):
        for s in range(len(L) - 1, -1, -1):
            blk = L[s]
            f, k = self.f[s], self.k[s]
            zn = Z[f:f + k]
            if blk.shape[0] > k:
                zn = zn - blk[k:].conj().T @ Z[self.alpha[s]]
            Z[f:f + k] = self.tri(blk[:k], zn, lower=True, trans="C", unit_diagonal=unit)

    def chol_solve(self, L, B):
        Z = self.xp.ascontiguousarray(B[self.perm])
        self._fwd(L, Z, False)
        self._bwd(L, Z, False)
        return Z[self.iperm]

    def xhat_solve(self, LD, B):
        L, D = LD
        Z = self.xp.ascontiguousarray(B[self.perm])
        self._fwd(L, Z, True)
        Z /= D[:, None]
        self._bwd(L, Z, True)
        return Z[self.iperm]

    # ---- E' data -----------------------------------------------------------------
    def eye_cols(self, j0, j1):
        xp = self.xp
        Z = xp.zeros((self.pr.n, j1 - j0), dtype=xp.complex128)
        Z[xp.arange(j0, j1), xp.arange(j1 - j0)] = 1.0
        return Z

    def gather_cols(self, Z, j0, j1, out):
        a, b = int(self.indptr[j0]), int(self.indptr[j1])
        out[a:b] = Z[self.rows[a:b], self.colof[a:b] - j0]

    def herm(self, d):
        return 0.5 * (d + self.xp.conj(d[self.tpos]))

    # ---- Schur matrix ---------------------------------------------------------------
    def schur(self, LD, LS):
        """M (device) and A(W) (host) for X̂ and W = S⁻¹ given as uploaded factors."""
        xp, pr, b, chi, U = self.xp, self.pr, self.b, self.chi, self.U
        N = pr.N
        self.M = self.Mc = None
        M = xp.empty((2 * N + 1, 2 * N + 1))
        e = self.eye_cols(N, N + 1)
        xs = self.xhat_solve(LD, e)[:, 0]
        ws = self.chol_solve(LS, e)[:, 0]
        Xus, Wus = U @ xs, U @ ws
        Xvs, Wvs = Xus / chi - xs[:N], Wus / chi - ws[:N]
        dW = xp.empty(N, dtype=xp.complex128)

        def proj(Y, w):
            Yu, Ye = Y[:, :w], Y[:, w:]
            Huu = U @ Yu
            Hvu = Huu / chi - Yu[:N]
            Yv = Yu / np.conj(chi) - Ye
            Huv = U @ Yv
            Hvv = Huv / chi - Yv[:N]
            return Hvu, Hvv, Huu, Huv

        for j0 in range(0, N, b):
            j1 = min(N, j0 + b)
            w = j1 - j0
            R = xp.concatenate([self.dsparse(self.Uh[:, j0:j1]).toarray(), self.eye_cols(j0, j1)], axis=1)
            Xvu, Xvv, Xuu, Xuv = proj(self.xhat_solve(LD, R), w)
            Wvu, Wvv, Wuu, Wuv = proj(self.chol_solve(LS, R), w)
            del R
            dW[j0:j1] = Wvu[xp.arange(j0, j1), xp.arange(w)]
            T1 = Xvu * xp.conj(Wuv)
            T1 += xp.conj(Xuv) * Wvu
            T2 = Xvv * xp.conj(Wuu)
            T3 = Xuu * xp.conj(Wvv)
            del Xvu, Xvv, Xuu, Xuv, Wvu, Wvv, Wuu, Wuv
            M[:N, j0:j1] = 0.25 * (T1.real + T2.real + T3.real)
            M[N:2 * N, N + j0:N + j1] = 0.25 * (T2.real + T3.real - T1.real)
            M[:N, N + j0:N + j1] = 0.25 * (T1.imag - T2.imag + T3.imag)
            M[N:2 * N, j0:j1] = 0.25 * (T1.imag + T2.imag - T3.imag)
            del T1, T2, T3
        u = xp.conj(Wus) * Xvs
        v = xp.conj(Wvs) * Xus
        M[:N, 2 * N] = (u + v).real / 2
        M[N:2 * N, 2 * N] = (-1j * u + 1j * v).real / 2
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        M[2 * N, 2 * N] = (xs[N] * ws[N]).real
        AW = xp.concatenate([dW.real, dW.imag, (ws[N:N + 1]).real])
        self.M = M
        return self.down(AW)

    def factor_schur(self):
        """Cholesky of self.M in place of M; returns the regularization used or None."""
        xp = self.xp
        M = self.M
        dmax = float(xp.abs(xp.diagonal(M)).max())
        for reg in (0.0, 1e-15, 1e-13, 1e-11):
            A = M
            if reg:
                A = M.copy()
                A[xp.diag_indices(A.shape[0])] += reg * dmax
            if xp is np:
                import scipy.linalg as sla
                try:
                    self.Mc = sla.cho_factor(A, lower=True, overwrite_a=bool(reg), check_finite=False)
                except np.linalg.LinAlgError:
                    continue
            else:
                import cupyx
                xp.get_default_memory_pool().free_all_blocks()
                try:
                    with cupyx.errstate(linalg="raise"):
                        self.Mc = xp.linalg.cholesky(A)
                except Exception:
                    continue
            self.M = None
            return reg
        return None

    def msolve(self, r):
        if self.xp is np:
            import scipy.linalg as sla
            return sla.cho_solve(self.Mc, r, check_finite=False)
        L = self.Mc
        z = self.tri(L, self.up(r), lower=True)
        return self.down(self.tri(L, z, lower=True, trans="T"))

    # ---- passes ---------------------------------------------------------------------
    def pass_xgw(self, LD, LS, G, want_W=False):
        """herm(X̂ G W) on E' for G from make_G; optionally W on E'. Host arrays out."""
        xp, n, b = self.xp, self.pr.n, self.b
        m = len(self.sym.E.data)
        K = xp.empty(m, dtype=xp.complex128)
        Wd = xp.empty(m, dtype=xp.complex128) if want_W else None
        Gd = G
        for j0 in range(0, n, b):
            j1 = min(n, j0 + b)
            w = self.chol_solve(LS, self.eye_cols(j0, j1))
            if want_W:
                self.gather_cols(w, j0, j1, Wd)
            self.gather_cols(self.xhat_solve(LD, self.apply_G(Gd, w)), j0, j1, K)
        return self.down(self.herm(K)), (self.down(self.herm(Wd)) if want_W else None)

    def pass_predictor(self, LD, LS, dSa):
        """herm(X̂ dSa W), herm(dXa dSa W) with dXa = -X̂ - herm(X̂ dSa W), and W, on E'."""
        xp, n, b = self.xp, self.pr.n, self.b
        m = len(self.sym.E.data)
        K1, K23, Wd = (xp.empty(m, dtype=xp.complex128) for _ in range(3))
        G = dSa
        for j0 in range(0, n, b):
            j1 = min(n, j0 + b)
            w = self.chol_solve(LS, self.eye_cols(j0, j1))
            self.gather_cols(w, j0, j1, Wd)
            a = self.apply_G(G, w)
            del w
            k1 = self.xhat_solve(LD, a)
            self.gather_cols(k1, j0, j1, K1)
            ww = self.chol_solve(LS, xp.concatenate([self.apply_G(G, k1), a], axis=1))
            del k1, a
            k3, wa = ww[:, :j1 - j0], ww[:, j1 - j0:]
            k2 = self.xhat_solve(LD, self.apply_G(G, wa))
            self.gather_cols(0.5 * (k2 + k3), j0, j1, K23)
            del ww, k2, k3, wa
        hK1 = self.herm(K1)
        return self.down(hK1), self.down(self.herm(-K1 - K23)), self.down(self.herm(Wd))

    # ---- clique step lengths on the device --------------------------------------------
    def _cliques(self, d):
        xp, sym = self.xp, self.sym
        if not hasattr(self, "_pos"):
            self._pos = [xp.asarray(p) for p in sym.pos]
            self._rel = [xp.asarray(r) for r in sym.rel]
        held = {}
        left = sym.nchild.copy()
        for s in range(sym.ns - 1, -1, -1):
            k = self.k[s]
            B = d[self._pos[s]].reshape(k, -1).T
            m = B.shape[0]
            Y = xp.empty((m, m), dtype=xp.complex128)
            Y[:, :k] = B
            Y[:k, k:] = B[k:].conj().T
            p = sym.par[s]
            if p >= 0:
                r = self._rel[s]
                Y[k:, k:] = held[p][r[:, None], r[None, :]]
                left[p] -= 1
                if left[p] == 0:
                    del held[p]
            if sym.nchild[s]:
                held[s] = Y
            yield s, Y

    def max_step_cliques(self, d, dd):
        """Largest alpha with every clique block of d + alpha dd positive definite (host d, dd)."""
        xp = self.xp
        dg, ddg = self.up(d), self.up(dd)
        lam_min = 0.0
        for (_s, Y), (_s2, Yd) in zip(self._cliques(dg), self._cliques(ddg)):
            if xp is np:
                try:
                    Lc = np.linalg.cholesky(Y)
                except np.linalg.LinAlgError:
                    return 0.0
            else:
                import cupyx
                try:
                    with cupyx.errstate(linalg="raise"):
                        Lc = xp.linalg.cholesky(Y)
                except Exception:
                    return 0.0
            T = self.tri(Lc, Yd, lower=True)
            T = self.tri(Lc, T.conj().T, lower=True)
            lam = float(xp.linalg.eigvalsh(0.5 * (T + T.conj().T))[0])
            lam_min = min(lam_min, lam)
        return np.inf if lam_min >= 0 else -1.0 / lam_min

    # ---- sparse Hermitian operators given as data on E' ----------------------------------
    def setup_split(self, Epat, dense_row_nnz=64):
        """G = (rows/cols outside the dense boundary block, as CSR) + (the dense block D x D).
        Epat is the pattern every S-like matrix lives on."""
        sym, n = self.sym, self.pr.n
        P = sp.csr_matrix(Epat)
        P.sort_indices()
        deg = np.diff(P.indptr)
        D = np.nonzero(deg > dense_row_nnz)[0]
        inD = np.zeros(n, bool)
        inD[D] = True
        keys = sym.colof.astype(np.int64) * n + sym.E.indices.astype(np.int64)

        def pos(a, b, missing_ok=False):
            k = b.astype(np.int64) * n + a.astype(np.int64)
            p = np.minimum(np.searchsorted(keys, k), len(keys) - 1)
            hit = keys[p] == k
            if missing_ok:
                return np.where(hit, p, len(keys))     # the zero slot make_G appends
            assert hit.all(), "pattern outside E'"
            return p

        r = np.repeat(np.arange(n), deg)
        c = P.indices
        keep = ~(inD[r] & inD[c])
        r, c = r[keep], c[keep]
        R = sp.csr_matrix((np.arange(1, len(r) + 1, dtype=float), (r, c)), shape=(n, n))
        R.sort_indices()
        order = R.data.astype(np.int64) - 1
        self._rest_pos = self.up(pos(r[order], c[order]))
        self._rest_indices = R.indices.copy()
        self._rest_indptr = R.indptr.copy()
        da, db = np.meshgrid(D, D, indexing="ij")
        self._posDD = self.up(pos(da.ravel(), db.ravel(), missing_ok=True).reshape(len(D), len(D)))
        self._D = self.up(D)
        return dict(dense_block=len(D), rest_nnz=len(r))

    def make_G(self, d):
        dg = self.xp.concatenate([self.up(d), self.xp.zeros(1, dtype=self.xp.complex128)])
        n = self.pr.n
        data = dg[self._rest_pos]
        if self.xp is np:
            Gs = sp.csr_matrix((data, self._rest_indices, self._rest_indptr), shape=(n, n))
        else:
            Gs = self.sp.csr_matrix((data, self.up(self._rest_indices), self.up(self._rest_indptr)), shape=(n, n))
        return Gs, dg[self._posDD]

    def apply_G(self, G, w):
        Gs, Gd = G
        out = Gs @ w
        out[self._D] += Gd @ w[self._D]
        return out

    # ---- per-supernode factors on the device ---------------------------------------------
    def _chol(self, A):
        xp = self.xp
        if xp is np:
            return np.linalg.cholesky(A)
        import cupyx
        with cupyx.errstate(linalg="raise"):
            return xp.linalg.cholesky(A)

    def factor_S(self, d):
        """Supernodal multifrontal Cholesky of S (data on E'), as blocks on the device; None if not PD."""
        if self.xp is np and not self.generic_factors:
            return self.sym.cholesky(d)
        xp, sym = self.xp, self.sym
        if not hasattr(self, "_pos"):
            self._pos = [xp.asarray(p) for p in sym.pos]
            self._rel = [xp.asarray(r) for r in sym.rel]
        dg = self.up(d)
        L = [None] * sym.ns
        upd = {}
        try:
            for s in range(sym.ns):
                k = self.k[s]
                B = dg[self._pos[s]].reshape(k, -1).T
                m = B.shape[0]
                F = xp.zeros((m, m), dtype=xp.complex128)
                F[:, :k] = B
                F[:k, k:] = B[k:].conj().T
                for r, Uc in upd.pop(s, ()):
                    F[r[:, None], r[None, :]] += Uc
                L11 = self._chol(F[:k, :k])
                if m > k:
                    L21 = self.tri(L11, F[k:, :k].conj().T, lower=True).conj().T
                    L[s] = xp.concatenate([L11, L21], axis=0)
                    upd.setdefault(int(sym.par[s]), []).append((self._rel[s], F[k:, k:] - L21 @ L21.conj().T))
                else:
                    L[s] = L11
        except Exception:  # noqa: BLE001  (cupy raises LinAlgError on a failed potrf)
            return None
        return L

    def factor_X(self, d):
        """Inverse factor (L, D) of the max-determinant completion of d, on the device; None if a
        clique block is not PD."""
        if self.xp is np and not self.generic_factors:
            return self.sym.inverse_factor(d)
        xp, sym = self.xp, self.sym
        dg = self.up(d)
        L = [None] * sym.ns
        Dv = xp.empty(sym.n)
        try:
            for s, Y in self._cliques(dg):
                k, f = self.k[s], self.f[s]
                m = Y.shape[0]
                if m > k:
                    Lc = self._chol(Y[k:, k:])
                    Z = self.tri(Lc, Y[k:, :k], lower=True)
                    Z = self.tri(Lc, Z, lower=True, trans="C")
                    Sm = Y[:k, :k] - Y[:k, k:] @ Z
                else:
                    Sm = Y[:k, :k]
                Rr = self._chol(xp.ascontiguousarray((0.5 * (Sm + Sm.conj().T))[::-1, ::-1]))
                Up = xp.ascontiguousarray(Rr[::-1, ::-1])
                Lt = self.tri(Up, xp.eye(k, dtype=xp.complex128), lower=False).conj().T
                lam = xp.diagonal(Lt).copy()
                L11 = Lt / lam[None, :]
                Dv[f:f + k] = xp.abs(lam) ** 2
                L[s] = xp.concatenate([L11, -Z @ L11], axis=0) if m > k else L11
        except Exception:  # noqa: BLE001
            return None
        return L, Dv
