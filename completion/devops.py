"""The many-right-side work of the completion IPM on numpy or cupy.

Per-clique numerics (the supernodal factor of S, the inverse factor of X̂, step
lengths, completability) stay on the host in chordal.py; their blocks are
uploaded once per iteration. This module does what scales with n right-hand
sides: block triangular solves with both factors, the Schur build, the passes
that produce herm(X̂ G W) on E', and the Schur Cholesky. With xp = numpy it
runs the same code on the CPU, which is how it is checked against cipm.py.
"""

from __future__ import annotations

import os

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
        self.plain = getattr(pr, "plain", True)
        self.has_s = getattr(pr, "has_s", True)
        if not self.plain:
            self.P = self.dsparse(pr.P.tocsr())
            self.Ph = pr.P.conj().T.tocsc()
        self.M = None
        self.ooc = None                       # ooc_cholesky.TiledSPD holding M in host tiles
        self.generic_factors = False          # True runs the device factor code on numpy (tests)
        self.batch = None                     # BatchPlan when block solves batch the small supernodes
        self.batch_factors = False            # inverse factor of X̂ through the batch plan's buckets
        self.device_lanczos = False           # dual step length from the device factor of S
        self._prep = []                       # [(factor list, its batch blocks)], most recent last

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
        if self.batch is not None:
            Z = self._padded(B)
            pb = self._prepared(L)
            self.batch.fwd(self, L, pb, Z)
            self.batch.bwd(self, L, pb, Z)
            return Z[:-1][self.iperm]
        Z = self.xp.ascontiguousarray(B[self.perm])
        self._fwd(L, Z, False)
        self._bwd(L, Z, False)
        return Z[self.iperm]

    def xhat_solve(self, LD, B):
        L, D = LD
        if self.batch is not None:
            Z = self._padded(B)
            pb = self._prepared(L)
            self.batch.fwd(self, L, pb, Z)
            Z[:-1] /= D[:, None]
            self.batch.bwd(self, L, pb, Z)
            return Z[:-1][self.iperm]
        Z = self.xp.ascontiguousarray(B[self.perm])
        self._fwd(L, Z, True)
        Z /= D[:, None]
        self._bwd(L, Z, True)
        return Z[self.iperm]

    def max_step_S_lanczos(self, LS, Dd, steps=80, tol=1e-7, seed=0):
        """Largest alpha with S + alpha D PSD, S = L Lᴴ from factor_S: Lanczos with full
        reorthogonalization for the smallest eigenvalue of L⁻¹ D L⁻ᴴ, on the device. The
        backoff Cholesky still checks the step."""
        xp, n = self.xp, self.pr.n
        G = self.make_G(Dd)
        pb = self._prepared(LS) if self.batch is not None else None

        def op(v):
            if pb is not None:
                Z = xp.zeros((n + 1, 1), dtype=xp.complex128)
                Z[:-1, 0] = v
                self.batch.bwd(self, LS, pb, Z)
                w = Z[:-1][self.iperm]
            else:
                Z = xp.ascontiguousarray(v[:, None].astype(xp.complex128))
                self._bwd(LS, Z, False)
                w = Z[self.iperm]
            u = self.apply_G(G, w)[self.perm]
            if pb is not None:
                Z = xp.zeros((n + 1, 1), dtype=xp.complex128)
                Z[:-1] = u
                self.batch.fwd(self, LS, pb, Z)
                return Z[:-1, 0]
            Z = xp.ascontiguousarray(u)
            self._fwd(LS, Z, False)
            return Z[:, 0]

        rng = np.random.default_rng(seed)
        q = self.up(rng.standard_normal(n) + 1j * rng.standard_normal(n))
        q /= xp.linalg.norm(q)
        Q = [q]
        a, b = [], []
        theta_old = None
        theta = 0.0
        for j in range(steps):
            w = op(Q[-1])
            aj = float(xp.real(xp.vdot(Q[-1], w)))
            a.append(aj)
            Qm = xp.stack(Q, axis=1)
            w = w - Qm @ (Qm.conj().T @ w)
            w = w - Qm @ (Qm.conj().T @ w)
            bj = float(xp.linalg.norm(w))
            Tm = np.diag(a) + np.diag(b, 1) + np.diag(b, -1)
            theta = float(np.linalg.eigvalsh(Tm)[0])
            if bj < 1e-14 * max(1.0, abs(theta)):
                break
            if j >= 10 and j % 5 == 0:
                if theta_old is not None and abs(theta - theta_old) <= tol * abs(theta):
                    break
                theta_old = theta
            b.append(bj)
            Q.append(w / bj)
        lam = theta - 1e-6 * abs(theta)
        return np.inf if lam >= 0 else -1.0 / lam

    def use_batched_solves(self, kmax=64, amax=1024):
        self.batch = BatchPlan(self, kmax, amax)
        return self.batch.info

    def _padded(self, B):
        """B in elimination order with one zero row appended (padding of batched blocks reads and
        writes it, and it stays zero)."""
        xp = self.xp
        Z = xp.empty((self.pr.n + 1, B.shape[1]), dtype=xp.complex128)
        Z[:-1] = B[self.perm]
        Z[-1] = 0
        return Z

    def _prepared(self, L):
        for L_, pb in self._prep:
            if L_ is L:
                return pb
        pb = self.batch.prepare(self, L)
        self._prep = (self._prep + [(L, pb)])[-4:]
        return pb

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
    def sel(self, Y):
        """P Y: the pixel selector applied to n-row columns."""
        return Y[:self.pr.N] if self.plain else self.P @ Y

    def sel_h_cols(self, j0, j1):
        """Columns j0..j1 of Pᴴ, dense."""
        if self.plain:
            return self.eye_cols(j0, j1)
        return self.dsparse(self.Ph[:, j0:j1]).toarray()

    def schur(self, LD, LS, into=None):
        """M (device) and A(W) (host) for X̂ and W = S⁻¹ given as uploaded factors. With
        `into` (another DevOps on the same device holding a built M), this block's terms
        are added to into.M instead: the Schur matrix of a block-diagonal problem is the
        sum over blocks."""
        xp, pr, b = self.xp, self.pr, self.b
        N = pr.N
        self.M = self.Mc = None
        if into is None:
            M = xp.empty((2 * N + 1, 2 * N + 1))
        else:
            M = into.M
        acc = into is not None
        pre = self._schur_pre(LD, LS)
        dW = xp.empty(N, dtype=xp.complex128)

        def put(blk, val):
            if acc:
                blk += val
            else:
                blk[...] = val

        for j0 in range(0, N, b):
            j1 = min(N, j0 + b)
            T1, T2, T3 = self._schur_slab(LD, LS, j0, j1, dW)
            put(M[:N, j0:j1], 0.25 * (T1.real + T2.real + T3.real))
            put(M[N:2 * N, N + j0:N + j1], 0.25 * (T2.real + T3.real - T1.real))
            put(M[:N, N + j0:N + j1], 0.25 * (T1.imag - T2.imag + T3.imag))
            put(M[N:2 * N, j0:j1], 0.25 * (T1.imag + T2.imag - T3.imag))
            del T1, T2, T3
        if pre is not None:
            ure, uim, tt = self._schur_t(pre)
            put(M[:N, 2 * N], ure)
            put(M[N:2 * N, 2 * N], uim)
            put(M[2 * N, :N], ure)
            put(M[2 * N, N:2 * N], uim)
            put(M[2 * N, 2 * N:], tt)
        elif not acc:
            M[:, 2 * N] = 0.0
            M[2 * N, :] = 0.0
        if not acc:
            self.M = M
        return self._schur_aw(dW, pre)

    def _schur_pre(self, LD, LS):
        """Solves for the normalization column, or None for a block without one."""
        if not self.has_s:
            return None
        U, chi, n = self.U, self.chi, self.pr.n
        e = self.eye_cols(n - 1, n)
        xs = self.xhat_solve(LD, e)[:, 0]
        ws = self.chol_solve(LS, e)[:, 0]
        Xus, Wus = U @ xs, U @ ws
        Xvs, Wvs = Xus / chi - self.sel(xs), Wus / chi - self.sel(ws)
        return xs, ws, Xus, Wus, Xvs, Wvs

    def _schur_t(self, pre):
        """Row 2N of M: its Re-pixel part, its Im-pixel part, and M[2N, 2N]."""
        xp, n = self.xp, self.pr.n
        xs, ws, Xus, Wus, Xvs, Wvs = pre
        u = xp.conj(Wus) * Xvs
        v = xp.conj(Wvs) * Xus
        return (u + v).real / 2, (-1j * u + 1j * v).real / 2, (xs[n - 1:n] * ws[n - 1:n]).real

    def _schur_aw(self, dW, pre):
        xp, n = self.xp, self.pr.n
        ws_s = pre[1][n - 1:n].real if pre is not None else xp.zeros(1)
        return self.down(xp.concatenate([dW.real, dW.imag, ws_s]))

    def _schur_slab(self, LD, LS, j0, j1, dW):
        """T1, T2, T3 (N × w complex) for pixel columns j0..j1; the four real blocks of M in
        those columns are fixed combinations of them. Fills dW[j0:j1]."""
        xp, U, chi = self.xp, self.U, self.chi
        w = j1 - j0

        def proj(Y):
            Yu, Ye = Y[:, :w], Y[:, w:]
            Huu = U @ Yu
            Hvu = Huu / chi - self.sel(Yu)
            Yv = Yu / np.conj(chi) - Ye
            Huv = U @ Yv
            Hvv = Huv / chi - self.sel(Yv)
            return Hvu, Hvv, Huu, Huv

        R = xp.concatenate([self.dsparse(self.Uh[:, j0:j1]).toarray(), self.sel_h_cols(j0, j1)], axis=1)
        Xvu, Xvv, Xuu, Xuv = proj(self.xhat_solve(LD, R))
        Wvu, Wvv, Wuu, Wuv = proj(self.chol_solve(LS, R))
        del R
        dW[j0:j1] = Wvu[xp.arange(j0, j1), xp.arange(w)]
        T1 = Xvu * xp.conj(Wuv)
        T1 += xp.conj(Xuv) * Wvu
        T2 = Xvv * xp.conj(Wuu)
        T3 = Xuu * xp.conj(Wvv)
        return T1, T2, T3

    def schur_ooc(self, store, LD, LS, peers=()):
        """Build M into the host tiles of `store` (ooc_cholesky.TiledSPD on
        ooc_cholesky.schur_bounds(N, block)), one pixel slab at a time. The slabs of the
        peer blocks [(DevOps, LD, LS)] are summed on the device before each write, and
        only the lower triangle is written. Returns A(W) summed over the blocks."""
        import ooc_cholesky as oc

        xp, N, b = self.xp, self.pr.N, self.b
        self.M = self.Mc = None
        store.release_device()
        blocks = [(self, LD, LS)] + list(peers)
        pres = [d._schur_pre(ld, ls) for d, ld, ls in blocks]
        tvals = [d._schur_t(p_) if p_ is not None else None for (d, _, _), p_ in zip(blocks, pres)]
        dWs = [xp.empty(N, dtype=xp.complex128) for _ in blocks]
        m = 2 * N + 1
        starts = list(range(0, N, b))
        assert store.m == m and len(store.bounds) == 2 * len(starts) + 1, "store tiles must follow the build blocks"
        for k, j0 in enumerate(starts):
            j1 = min(N, j0 + b)
            w = j1 - j0
            last = j1 == N
            # Re columns j0..j1 hold rows j0..2N of [A; D; row 2N]; Im columns N+j0..N+j1 hold
            # rows N+j0..2N of [B; row 2N], and the last Im tile also holds column 2N.
            re = xp.zeros((m - j0, w), order="F")
            im = xp.zeros((m - N - j0, w + int(last)), order="F")
            for (d, ld, ls), dW, tv in zip(blocks, dWs, tvals):
                T1, T2, T3 = d._schur_slab(ld, ls, j0, j1, dW)
                re[:N - j0] += 0.25 * (T1.real[j0:] + T2.real[j0:] + T3.real[j0:])
                re[N - j0:2 * N - j0] += 0.25 * (T1.imag + T2.imag - T3.imag)
                im[:N - j0, :w] += 0.25 * (T2.real[j0:] + T3.real[j0:] - T1.real[j0:])
                del T1, T2, T3
                if tv is not None:
                    re[2 * N - j0] += tv[0][j0:j1]
                    im[N - j0, :w] += tv[1][j0:j1]
                    if last:
                        im[N - j0, w] += tv[2][0]
            oc.zero_upper_head(re)
            oc.zero_upper_head(im)
            store.put_panel(k, re)
            store.put_panel(len(starts) + k, im)
            del re, im
        store.sync()
        aw = [d._schur_aw(dW, p_) for (d, _, _), dW, p_ in zip(blocks, dWs, pres)]
        tot = aw[0]
        for a in aw[1:]:
            tot = tot + a
        return tot

    def factor_schur(self):
        """Cholesky of self.M in place of M; returns the regularization used or None."""
        xp = self.xp
        if self.ooc is not None:
            return 0.0 if self.ooc.factor() else None   # factored in place: no copy to retry on
        M = self.M
        dmax = float(xp.abs(xp.diagonal(M)).max())
        for reg in (0.0, 1e-15, 1e-13, 1e-11):
            A = M
            if reg and self.inplace_schur and xp is not np:
                return None                      # the failed factorization overwrote M; no copy to retry on
            if reg:
                A = M.copy()
                A[xp.diag_indices(A.shape[0])] += reg * dmax
            if xp is np:
                import scipy.linalg as sla
                try:
                    self.Mc = sla.cho_factor(A, lower=True, overwrite_a=bool(reg), check_finite=False)
                except np.linalg.LinAlgError:
                    continue
            elif self.inplace_schur:
                if not self._potrf_inplace(M):
                    return None
                self.Mc = ("inplace", M)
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

    inplace_schur = False

    def _potrf_inplace(self, M):
        """cuSOLVER dpotrf on M in place. M is symmetric and C-ordered, so its memory is also M
        in column-major order; the factor lands in one triangle."""
        import cupy as cp
        from cupy_backends.cuda.libs import cublas, cusolver
        h = cp.cuda.device.get_cusolver_handle()
        n = M.shape[0]
        lo = cublas.CUBLAS_FILL_MODE_LOWER
        lwork = cusolver.dpotrf_bufferSize(h, lo, n, M.data.ptr, n)
        work = cp.empty(lwork, dtype=cp.float64)
        info = cp.zeros(1, dtype=cp.int32)
        cusolver.dpotrf(h, lo, n, M.data.ptr, n, work.data.ptr, lwork, info.data.ptr)
        del work
        return int(info.get()[0]) == 0

    def msolve(self, r):
        if self.ooc is not None:
            return self.ooc.solve(r)
        if self.xp is np:
            import scipy.linalg as sla
            return sla.cho_solve(self.Mc, r, check_finite=False)
        if isinstance(self.Mc, tuple) and self.Mc[0] == "inplace":
            import cupy as cp
            from cupy_backends.cuda.libs import cublas, cusolver
            M = self.Mc[1]
            n = M.shape[0]
            b = cp.array(self.up(r), dtype=cp.float64, order="F").reshape(n, 1, order="F")
            info = cp.zeros(1, dtype=cp.int32)
            cusolver.dpotrs(cp.cuda.device.get_cusolver_handle(), cublas.CUBLAS_FILL_MODE_LOWER, n, 1,
                            M.data.ptr, n, b.data.ptr, n, info.data.ptr)
            return self.down(b[:, 0])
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

    def use_batched_cliques(self, cmax=256):
        """Clique blocks gathered straight from E' data (every clique is a principal block of
        X on E'), cliques up to cmax padded into buckets close to their sizes for batched Cholesky and
        eigenvalue calls. Padding is the identity in X and zero in the direction."""
        from chordal import positions
        xp, sym = self.xp, self.sym
        m = len(sym.E.data)
        groups, big = {}, []
        for s in range(sym.ns):
            c = sym.perm[sym.C[s]]
            a, b = np.meshgrid(c, c, indexing="ij")
            pm = positions(sym, a.ravel(), b.ravel()).reshape(len(c), len(c))
            if len(c) <= cmax:
                cp = _pad(len(c), 32)
                groups.setdefault(cp, []).append(pm)
            else:
                big.append(xp.asarray(pm))
        self._cbuckets = []
        for cp, pms in sorted(groups.items()):
            P = np.full((len(pms), cp, cp), m, dtype=np.int64)
            P[:, np.arange(cp), np.arange(cp)] = m + 1
            for i, pm in enumerate(pms):
                P[i, :pm.shape[0], :pm.shape[0]] = pm
            self._cbuckets.append(xp.asarray(P))
        self._cbig = big
        return dict(clique_buckets=len(self._cbuckets), big_cliques=len(big))

    def max_step_cliques_batched(self, d, dd):
        xp = self.xp
        one = xp.asarray(np.array([0.0, 1.0], dtype=np.complex128))
        dg = xp.concatenate([self.up(d), one])
        ddg = xp.concatenate([self.up(dd), xp.zeros(2, dtype=xp.complex128)])
        lam_min = 0.0
        for P in self._cbuckets + self._cbig:
            Y, D = dg[P], ddg[P]
            try:
                if xp is np:
                    Lc = np.linalg.cholesky(Y)
                else:
                    import cupyx
                    with cupyx.errstate(linalg="raise"):
                        Lc = xp.linalg.cholesky(Y)
            except Exception:  # noqa: BLE001
                return 0.0
            Li = xp.linalg.inv(Lc)
            T = Li @ D @ xp.conj(xp.swapaxes(Li, -1, -2))
            T = 0.5 * (T + xp.conj(xp.swapaxes(T, -1, -2)))
            lam_min = min(lam_min, float(xp.linalg.eigvalsh(T).min()))
        return np.inf if lam_min >= 0 else -1.0 / lam_min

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
        if self.batch is not None and self.batch_factors:
            out = self.batch.factor_X(self, d)
            if out is None:
                return None
            L, D, pb = out
            self._prep = (self._prep + [(L, pb)])[-4:]
            return L, D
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


def _pad(v, q):
    """Bucket size for v: v itself up to q, else the next multiple of q. Padding is wasted fp64
    work (cubic in the block size), so buckets stay close to the true sizes."""
    if v <= 0:
        return 0
    if v <= q:
        return 1 << int(np.ceil(np.log2(v))) if v < q else q
    return q * int(np.ceil(v / q))


class BatchPlan:
    """Level-batched block solves. Supernodes at the same height of the elimination tree
    are independent in both sweeps: the forward sweep needs every descendant done (all
    lower), the backward sweep every ancestor (all higher), and updates within a height
    land only on ancestor rows. Small supernodes (k <= kmax, |alpha| <= amax) of one
    height are padded into buckets close to their true sizes and solved by batched
    products with the inverses of their diagonal blocks; the updates to ancestor rows
    are summed by one sparse 0/1 scatter matrix per bucket. Larger supernodes keep the
    per-supernode path. Padding indexes the extra zero row n of the right-hand side.
    The inverse of a small diagonal block replaces a triangular solve, so results move
    at the level of that block's condition number times the rounding unit."""

    def __init__(self, dev, kmax, amax):
        xp, sym = dev.xp, dev.sym
        n, ns = sym.n, sym.ns
        h = np.zeros(ns, dtype=np.int64)
        for s in range(ns):                        # postorder: children before parents
            p = sym.par[s]
            if p >= 0:
                h[p] = max(h[p], h[s] + 1)
        self.levels = []                           # per height: (buckets, big supernodes)
        nb_super = 0
        for lev in range(int(h.max()) + 1 if ns else 0):
            ss = np.nonzero(h == lev)[0]
            small = [s for s in ss if sym.k[s] <= kmax and len(sym.alpha[s]) <= amax]
            big = [int(s) for s in ss if not (sym.k[s] <= kmax and len(sym.alpha[s]) <= amax)]
            groups = {}
            for s in small:
                kp = _pad(int(sym.k[s]), 16)
                a = len(sym.alpha[s])
                ap = _pad(a, 64)
                groups.setdefault((kp, ap), []).append(int(s))
            buckets = []
            for (kp, ap), mem in sorted(groups.items()):
                Bn = len(mem)
                rows = np.full((Bn, kp), n, dtype=np.int64)
                aidx = np.full((Bn, ap), n, dtype=np.int64)
                for i, s in enumerate(mem):
                    f, k = int(sym.f[s]), int(sym.k[s])
                    rows[i, :k] = np.arange(f, f + k)
                    aidx[i, :len(sym.alpha[s])] = sym.alpha[s]
                scat = uniq = None
                if ap:
                    flat = aidx.ravel()
                    uniq, inv = np.unique(flat, return_inverse=True)
                    scat = dev.dsparse(sp.csr_matrix((np.ones(len(flat)), (inv, np.arange(len(flat)))),
                                                     shape=(len(uniq), len(flat))))
                    uniq = xp.asarray(uniq)
                buckets.append(dict(members=mem, kp=kp, ap=ap, rows=xp.asarray(rows), aidx=xp.asarray(aidx),
                                    scat=scat, uniq=uniq))
                nb_super += Bn
            self.levels.append((buckets, big))
        self.info = dict(heights=len(self.levels), batched_supernodes=nb_super, big_supernodes=ns - nb_super,
                         buckets=sum(len(b) for b, _ in self.levels))
        self._clique_maps(dev)

    def _clique_maps(self, dev):
        """Positions in E' data of every clique block {f..f+k} u alpha, laid out as the padded
        (kp + ap) square of its bucket: padding reads slot m (zero) off the diagonal and slot
        m + 1 (one) on it. Big supernodes get their unpadded |C| square."""
        from chordal import positions
        xp, sym = dev.xp, dev.sym
        m = len(sym.E.data)
        perm = sym.perm

        def pmap(s):
            c = perm[np.concatenate([np.arange(sym.f[s], sym.f[s] + sym.k[s]), sym.alpha[s]])]
            a, b = np.meshgrid(c, c, indexing="ij")
            return positions(sym, a.ravel(), b.ravel()).reshape(len(c), len(c))

        for buckets, big in self.levels:
            for b in buckets:
                kp, ap = b["kp"], b["ap"]
                P = np.full((len(b["members"]), kp + ap, kp + ap), m, dtype=np.int64)
                P[:, np.arange(kp + ap), np.arange(kp + ap)] = m + 1
                for i, s in enumerate(b["members"]):
                    k, a = int(sym.k[s]), len(sym.alpha[s])
                    pm = pmap(s)
                    ix = np.concatenate([np.arange(k), kp + np.arange(a)])
                    P[i][np.ix_(ix, ix)] = pm
                b["cmap"] = xp.asarray(P)
            self._big_maps = getattr(self, "_big_maps", {})
            for s in big:
                self._big_maps[s] = xp.asarray(pmap(s))

    def factor_X(self, dev, d):
        """Batched inverse factor of the max-determinant completion (chordal.inverse_factor per
        clique, all cliques of a bucket at once). Returns (L, D, prepared) with L holding only
        the big supernodes' blocks and `prepared` the buckets' (inverse diagonal block, L21)
        that fwd/bwd use, or None if a clique block is not PD."""
        xp = dev.xp
        sym = dev.sym
        n = sym.n
        one = xp.asarray(np.array([0.0, 1.0], dtype=np.complex128))
        dg = xp.concatenate([dev.up(d), one])
        D = xp.empty(n + 1)
        L = [None] * sym.ns
        out = []

        def chol(A):
            if xp is np:
                return np.linalg.cholesky(A)
            import cupyx
            with cupyx.errstate(linalg="raise"):
                return xp.linalg.cholesky(A)

        def H(A):
            return xp.conj(xp.swapaxes(A, -1, -2))

        try:
            for buckets, big in self.levels:
                lev = []
                for b in buckets:
                    kp, ap = b["kp"], b["ap"]
                    Y = dg[b["cmap"]]
                    Ykk = Y[:, :kp, :kp]
                    if ap:
                        Lci = xp.linalg.inv(chol(Y[:, kp:, kp:]))
                        Z = H(Lci) @ (Lci @ Y[:, kp:, :kp])
                        Sm = Ykk - Y[:, :kp, kp:] @ Z
                    else:
                        Sm = Ykk
                    Sm = 0.5 * (Sm + H(Sm))
                    Up = chol(Sm[:, ::-1, ::-1])[:, ::-1, ::-1]       # Sm = Up Upᴴ, Up upper
                    dU = xp.diagonal(Up, axis1=1, axis2=2)
                    lam = xp.conj(1.0 / dU)                            # diag of Lt = Up⁻ᴴ
                    D[b["rows"]] = xp.abs(lam) ** 2
                    Li = lam[:, :, None] * H(Up)                       # inv(L11), L11 = Up⁻ᴴ diag(1/lam)
                    L21 = -(Z @ xp.linalg.inv(Li)) if ap else None
                    lev.append((Li, L21))
                out.append(lev)
                for s in big:
                    k, f = dev.k[s], dev.f[s]
                    Yb = dg[self._big_maps[s]]
                    mm = Yb.shape[0]
                    if mm > k:
                        Lc = chol(Yb[k:, k:])
                        Zb = dev.tri(Lc, Yb[k:, :k], lower=True)
                        Zb = dev.tri(Lc, Zb, lower=True, trans="C")
                        Smb = Yb[:k, :k] - Yb[:k, k:] @ Zb
                    else:
                        Smb = Yb[:k, :k]
                    Rr = chol(xp.ascontiguousarray((0.5 * (Smb + Smb.conj().T))[::-1, ::-1]))
                    Upb = xp.ascontiguousarray(Rr[::-1, ::-1])
                    Lt = dev.tri(Upb, xp.eye(k, dtype=xp.complex128), lower=False).conj().T
                    lamb = xp.diagonal(Lt).copy()
                    L11 = Lt / lamb[None, :]
                    D[f:f + k] = xp.abs(lamb) ** 2
                    L[s] = xp.concatenate([L11, -Zb @ L11], axis=0) if mm > k else L11
        except Exception as e:  # noqa: BLE001
            if os.environ.get("CIPM_DEBUG"):
                import traceback
                traceback.print_exc()
            return None
        return L, D[:n], out

    def prepare(self, dev, L):
        """Padded inverses of the diagonal blocks and padded off-diagonal blocks, per bucket."""
        xp = dev.xp
        out = []
        for buckets, _big in self.levels:
            lev = []
            for b in buckets:
                Bn, kp, ap = len(b["members"]), b["kp"], b["ap"]
                L11 = xp.zeros((Bn, kp, kp), dtype=xp.complex128)
                L11[:] = xp.eye(kp, dtype=xp.complex128)
                L21 = xp.zeros((Bn, ap, kp), dtype=xp.complex128) if ap else None
                for i, s in enumerate(b["members"]):
                    k = dev.k[s]
                    blk = L[s]
                    L11[i, :k, :k] = blk[:k]
                    if ap and blk.shape[0] > k:
                        L21[i, :blk.shape[0] - k, :k] = blk[k:]
                lev.append((xp.linalg.inv(L11), L21))
            out.append(lev)
        return out

    def fwd(self, dev, L, pb, Z):
        xp = dev.xp
        w = Z.shape[1]
        for (buckets, big), lev in zip(self.levels, pb):
            for b, (Li, L21) in zip(buckets, lev):
                zn = xp.matmul(Li, Z[b["rows"]])
                Z[b["rows"]] = zn
                if L21 is not None:
                    Z[b["uniq"]] -= b["scat"] @ xp.matmul(L21, zn).reshape(-1, w)
            for s in big:
                f, k = dev.f[s], dev.k[s]
                blk = L[s]
                zn = dev.tri(blk[:k], Z[f:f + k], lower=True)
                Z[f:f + k] = zn
                if blk.shape[0] > k:
                    Z[dev.alpha[s]] -= blk[k:] @ zn

    def bwd(self, dev, L, pb, Z):
        xp = dev.xp
        for (buckets, big), lev in zip(self.levels[::-1], pb[::-1]):
            for s in big[::-1]:
                blk = L[s]
                f, k = dev.f[s], dev.k[s]
                zn = Z[f:f + k]
                if blk.shape[0] > k:
                    zn = zn - blk[k:].conj().T @ Z[dev.alpha[s]]
                Z[f:f + k] = dev.tri(blk[:k], zn, lower=True, trans="C")
            for b, (Li, L21) in zip(buckets, lev):
                zn = Z[b["rows"]]
                if L21 is not None:
                    zn = zn - xp.matmul(xp.conj(xp.swapaxes(L21, 1, 2)), Z[b["aidx"]])
                Z[b["rows"]] = xp.matmul(xp.conj(xp.swapaxes(Li, 1, 2)), zn)
