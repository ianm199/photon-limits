"""ldos_ipm.py on a GPU (CuPy), or on the CPU through the same code path (--device cpu).

Same method, problem and output as ldos_ipm.py: HKM direction, Mehrotra corrector,
Schur complement from four K products, target F0 + eps I, y in the SDPA convention.
Products with K go through ToeplitzK (FFTs plus a low-rank remainder, equal to the
GEMM to roundoff) or DenseK (--gop dense). Each direction needs one dense GEMM,
X (dS W), with dS W formed from K products. F0 and C are never stored dense (only
the s row and the eps diagonal), and temporaries are freed as soon as they are used.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ldos_ipm import centering, load_instance, sdpa_y, step_fraction  # noqa: E402


class Backend:
    def __init__(self, device):
        self.device = device
        self.lanczos_log = []           # (matvecs, seconds) per Lanczos call
        self.lanczos_v0 = {}            # last Ritz vector per factor, the start of the next call
        if device == "gpu":
            import cupy as cp
            import cupyx
            import cupyx.scipy.linalg as csl
            import cupyx.scipy.sparse.linalg as cspla
            cupyx.seterr(linalg="raise")
            self.xp, self.sl, self.spla = cp, csl, cspla
            self.LinAlgError = tuple({np.linalg.LinAlgError, getattr(cp.linalg, "LinAlgError", np.linalg.LinAlgError)})
        else:
            import scipy.linalg as sl
            import scipy.sparse.linalg as spla
            self.xp, self.sl, self.spla = np, sl, spla
            self.LinAlgError = np.linalg.LinAlgError

    def asnumpy(self, a):
        return a.get() if self.device == "gpu" else np.asarray(a)

    def chol(self, A):
        return self.xp.linalg.cholesky(A)

    def chol_inv(self, Lc):
        """S^-1 from the lower Cholesky factor Lc of S: on the GPU, potri on a copy of the
        factor (triangular inverse and product, about n^3/3)."""
        n = Lc.shape[0]
        if self.device == "cpu":
            return self.sl.cho_solve((Lc, True), np.eye(n, dtype=Lc.dtype), check_finite=False)
        return self._potri(Lc)

    def _cusolver_lib(self):
        import ctypes
        if not hasattr(self, "_csl"):
            path = next(l.split()[-1] for l in open("/proc/self/maps") if "libcusolver.so" in l)
            self._csl = ctypes.CDLL(path)
        return self._csl

    def _potri(self, Lc):
        import ctypes
        from cupy.cuda import device
        xp, n = self.xp, Lc.shape[0]
        assert Lc.flags.c_contiguous and Lc.dtype == xp.complex128
        lib, h = self._cusolver_lib(), ctypes.c_void_p(device.get_cusolver_handle())
        # a copy of the factor with rows padded to a multiple of 64: potri runs about 12% faster
        ld = (n + 63) // 64 * 64
        Ab = xp.empty((n, ld), dtype=xp.complex128)
        A = Ab[:, :n]
        A[...] = Lc
        # Read in column-major order, A is U = Lc^T with U^H U = conj(S). potri on the upper
        # triangle leaves upper(conj(S)^-1) there, which in C order is the lower triangle of S^-1.
        up, lw = ctypes.c_int(1), ctypes.c_int()
        st = lib.cusolverDnZpotri_bufferSize(h, up, ctypes.c_int(n), ctypes.c_void_p(A.data.ptr),
                                             ctypes.c_int(ld), ctypes.byref(lw))
        assert st == 0, f"potri_bufferSize status {st}"
        work = xp.empty(max(lw.value, 1), dtype=xp.complex128)
        info = xp.zeros(1, dtype=xp.int32)
        st = lib.cusolverDnZpotri(h, up, ctypes.c_int(n), ctypes.c_void_p(A.data.ptr), ctypes.c_int(ld),
                                  ctypes.c_void_p(work.data.ptr), lw, ctypes.c_void_p(info.data.ptr))
        del work
        if st != 0 or int(info[0]) != 0:
            raise RuntimeError(f"potri status {st} info {int(info[0])}")
        # fill the upper triangle from the lower, tile by tile
        for i0 in range(0, n, CHUNK):
            i1 = min(n, i0 + CHUNK)
            T = A[i0:i1, i0:i1]
            T[...] = xp.tril(T) + xp.tril(T, -1).conj().T
            for j0 in range(i1, n, CHUNK):
                j1 = min(n, j0 + CHUNK)
                A[i0:i1, j0:j1] = A[j0:j1, i0:i1].conj().T
        W = xp.ascontiguousarray(A)
        del A, Ab
        return W

    def potrf_inplace(self, M):
        """Cholesky of the real symmetric M in place, M stored by rows with row stride ld >= n
        (rows padded to a multiple of 64 run about 10% faster). Afterwards M.T, read as a
        Fortran-ordered array with leading dimension ld, holds the lower factor L (M = L L^T).
        Returns False, with M destroyed, when M is not positive definite."""
        from cupy.cuda import device
        from cupy_backends.cuda.libs import cublas, cusolver
        xp, n = self.xp, M.shape[0]
        assert M.strides[1] == 8 and M.dtype == xp.float64
        ld = M.strides[0] // 8
        h, lo = device.get_cusolver_handle(), cublas.CUBLAS_FILL_MODE_LOWER
        lw = cusolver.dpotrf_bufferSize(h, lo, n, M.data.ptr, ld)
        work = xp.empty(lw, dtype=xp.float64)
        info = xp.zeros(1, dtype=xp.int32)
        cusolver.dpotrf(h, lo, n, M.data.ptr, ld, work.data.ptr, lw, info.data.ptr)
        return int(info[0]) == 0

    def tri_factor(self, M, r, trans):
        """Solve L z = r (trans "N") or L^T z = r ("T") for real r, with L the lower factor that
        potrf_inplace left in M, by one-column cuBLAS trsm on M's own leading dimension."""
        from cupy.cuda import device
        from cupy_backends.cuda.libs import cublas
        n, ld = M.shape[0], M.strides[0] // 8
        z = self.xp.array(r, dtype=self.xp.float64, copy=True)
        one = np.array(1.0)
        op = cublas.CUBLAS_OP_N if trans == "N" else cublas.CUBLAS_OP_T
        cublas.dtrsm(device.get_cublas_handle(), cublas.CUBLAS_SIDE_LEFT, cublas.CUBLAS_FILL_MODE_LOWER, op,
                     cublas.CUBLAS_DIAG_NON_UNIT, n, 1, one.ctypes.data, M.data.ptr, ld, z.data.ptr, n)
        return z

    def mm_h(self, A, B):
        """A @ B^H without materializing B^H."""
        if self.device == "gpu":
            import cupy as cp
            return cp.cublas.gemm("N", "H", A, B)
        return A @ B.conj().T

    def mh_m(self, A, B):
        """A^H @ B without materializing A^H."""
        if self.device == "gpu":
            import cupy as cp
            return cp.cublas.gemm("H", "N", A, B)
        return A.conj().T @ B

    def fft2(self, a, inverse=False):
        """2D FFT over the last two axes, possibly overwriting a."""
        if self.device == "gpu":
            import cupyx.scipy.fft as fft
            kw = {}
        else:
            import scipy.fft as fft
            kw = dict(workers=-1)
        f = fft.ifft2 if inverse else fft.fft2
        return f(a, axes=(-2, -1), overwrite_x=True, **kw)

    def lanczos_min(self, Lc, D, key=None):
        """Smallest eigenvalue of L^-1 D L^-H, applied implicitly (two triangular
        solves and one GEMV per Lanczos step), so no n x n temporary is formed. On the CPU
        this is scipy's eigsh on that operator."""
        if self.device == "gpu":
            return self._lanczos_own(Lc, D, key)
        xp, n = self.xp, D.shape[0]
        # solve_triangular copies a C-ordered factor to Fortran order on every call;
        # convert once so the Lanczos matvecs do not copy n x n data.
        Lc = xp.asfortranarray(Lc)
        t0, nmv = time.time(), [0]

        def mv(v):
            nmv[0] += 1
            v = v.reshape(n, -1)
            w = self.tri(Lc, v, trans="C")
            w = D @ w
            return self.tri(Lc, w).reshape(v.shape[0], -1).squeeze()

        from scipy.sparse.linalg import LinearOperator
        op = LinearOperator((n, n), matvec=mv, dtype=D.dtype)
        v0 = self.lanczos_v0.get(key) if key else None
        lam, vec = self.spla.eigsh(op, k=1, which="SA", tol=1e-6, maxiter=5000, v0=v0,
                                   return_eigenvectors=True)
        if key:
            self.lanczos_v0[key] = vec[:, 0].copy()
        lam = float(self.asnumpy(lam).ravel()[0])
        self.lanczos_log.append((nmv[0], round(time.time() - t0, 3)))
        return lam - 1e-6 * abs(lam)

    def _lanczos_own(self, Lc, D, key, tol=1e-6, steps=60, restarts=8):
        """lanczos_min on the GPU: Lanczos with full reorthogonalization, cuBLAS trsm
        called directly, stopped when the Ritz residual is below tol |theta|, and started
        from the last Ritz vector for the same factor."""
        import scipy.linalg as hsl
        from cupy.cuda import device
        from cupy_backends.cuda.libs import cublas
        xp, n = self.xp, D.shape[0]
        t0, nmv = time.time(), 0
        Lf = xp.asfortranarray(Lc)
        h, one = device.get_cublas_handle(), np.array(1.0, dtype=np.complex128)

        def trsm(w, op):
            cublas.ztrsm(h, cublas.CUBLAS_SIDE_LEFT, cublas.CUBLAS_FILL_MODE_LOWER, op,
                         cublas.CUBLAS_DIAG_NON_UNIT, n, 1, one.ctypes.data, Lf.data.ptr, n, w.data.ptr, n)

        def mv(v):
            w = v.copy()
            trsm(w, cublas.CUBLAS_OP_C)       # L^H w = v
            w = D @ w
            trsm(w, cublas.CUBLAS_OP_N)       # L x = D w
            return w

        v = self.lanczos_v0.get(key) if key else None
        if v is None:
            v = xp.random.standard_normal(n) + 1j * xp.random.standard_normal(n)
        V = xp.empty((steps, n), dtype=xp.complex128)
        for _ in range(restarts):
            v = v / xp.linalg.norm(v)
            al, be = [], []
            for k in range(steps):
                V[k] = v
                w = mv(v)
                nmv += 1
                a = float(xp.real(xp.vdot(v, w)))
                w -= a * v
                if k:
                    w -= be[-1] * V[k - 1]
                c = V[:k + 1].conj() @ w            # full reorthogonalization
                w -= V[:k + 1].T @ c
                b = float(xp.linalg.norm(w))
                al.append(a)
                be.append(b)
                th, sv = hsl.eigh_tridiagonal(np.array(al), np.array(be[:-1]), select="i", select_range=(0, 0))
                if k >= 3 and b * abs(sv[-1, 0]) <= tol * abs(th[0]) or b == 0.0:
                    break
                v = w / b
            v = V[:k + 1].T @ xp.asarray(sv[:, 0].astype(np.complex128))
            if b * abs(sv[-1, 0]) <= tol * abs(th[0]) or b == 0.0:
                break
        if key:
            self.lanczos_v0[key] = v
        lam = float(th[0])
        self.lanczos_log.append((nmv, round(time.time() - t0, 3)))
        return lam - 1e-6 * abs(lam)

    def tri(self, L, B, trans=0):
        return self.sl.solve_triangular(L, B, lower=True, trans=trans)

    def eig_min(self, T):
        n = T.shape[0]
        if n >= 2500 or self.device == "gpu":
            try:
                lam = self.spla.eigsh(T, k=1, which="SA", tol=1e-6, maxiter=5000,
                                      return_eigenvectors=False)
                lam = float(self.asnumpy(lam).ravel()[0])
                return lam - 1e-6 * abs(lam)
            except Exception:
                pass
        if self.device == "cpu":
            # evx: dsyevd/zheevd take seconds on some of these spectra at n = 400
            return float(self.sl.eigvalsh(T, subset_by_index=[0, 0], driver="evx")[0])
        return float(self.asnumpy(self.xp.linalg.eigvalsh(T)[0]))

    def sync(self):
        if self.device == "gpu":
            self.xp.cuda.Device().synchronize()

    def free(self):
        if self.device == "gpu":
            self.xp.get_default_memory_pool().free_all_blocks()


class Problem:
    def __init__(self, be, G, E, g, chi, rho_vac, eps):
        xp = be.xp
        N = G.shape[0]
        self.be, self.N, self.n, self.m, self.eps, self.chi = be, N, N + 1, 2 * N + 1, eps, chi
        K = np.empty((N, N + 1), dtype=np.complex128)
        K[:, :N] = -G
        K[np.arange(N), np.arange(N)] += 1.0 / chi
        K[:, N] = -E
        self.K = xp.asarray(K)
        del K
        self.E = xp.asarray(E)
        self.f = xp.asarray(-g / (4 * rho_vac))          # F0[s, :N]; F0[:N, s] = conj(f)
        b = np.zeros(2 * N + 1)
        b[2 * N] = 1.0
        self.b = xp.asarray(b)

    def obj_F0(self, X):
        N = self.N
        xp = self.be.xp
        return float(xp.real(xp.vdot(self.f, X[N, :N]) + xp.vdot(xp.conj(self.f), X[:N, N])))

    def sub_C(self, R):
        """R -= C in place, C = F0 + eps I."""
        N = self.N
        R[N, :N] -= self.f
        R[:N, N] -= self.be.xp.conj(self.f)
        R[self.be.xp.arange(self.n), self.be.xp.arange(self.n)] -= self.eps

    def A(self, H):
        xp, N = self.be.xp, self.N
        d = xp.empty(N, dtype=xp.complex128)
        for i0 in range(0, N, CHUNK):
            i1 = min(N, i0 + CHUNK)
            d[i0:i1] = xp.sum(self.K[i0:i1] * H[:, i0:i1].T, axis=1)
        return xp.concatenate([d.real, d.imag, xp.real(H[N:N + 1, N])])

    def At(self, y):
        xp, N = self.be.xp, self.N
        gam = 0.5 * (y[:N] - 1j * y[N:2 * N])
        S = xp.zeros((self.n, self.n), dtype=xp.complex128)
        S[:N, :] = gam[:, None] * self.K
        for i0 in range(0, N, CHUNK):
            i1 = min(N, i0 + CHUNK)
            S[:, i0:i1] += (gam[i0:i1, None] * self.K[i0:i1]).conj().T
        S[N, N] += y[2 * N]
        return S

    def diag_prod(self, P, Z):
        """d_k = (P Z)_kk for k < N, P N x n, Z n x n."""
        xp, N = self.be.xp, self.N
        d = xp.empty(N, dtype=xp.complex128)
        for i0 in range(0, N, CHUNK):
            i1 = min(N, i0 + CHUNK)
            d[i0:i1] = xp.sum(P[i0:i1] * Z[:, i0:i1].T, axis=1)
        return d

    def A_herm_outer(self, a, b):
        """A(Herm(a b^T)) for vectors a, b of length n."""
        xp, N = self.be.xp, self.N
        d = 0.5 * ((self.K @ a) * b[:N] + (self.K @ xp.conj(b)) * xp.conj(a[:N]))
        return xp.concatenate([d.real, d.imag, xp.real(a[N:] * b[N:])])

    def add_R0(self, R, ra, rb):
        """R += ra I + rb F0 in place."""
        N = self.N
        R[self.be.xp.arange(self.n), self.be.xp.arange(self.n)] += ra
        R[N, :N] += rb * self.f
        R[:N, N] += rb * self.be.xp.conj(self.f)

    def schur(self, X, W, kop, keep_p2=True, xw=False):
        """M_ij = Re tr(F_i X F_j W), built block by block. With T1 = (KX)_p o (KW)_p^T,
        T2 = (K X K^H) o W_pp^T, T3 = X_pp o (K W K^H)^T and T4 = conj(T1)^T
        (see ldos_ipm.Problem.schur), the four real blocks are
          RR = Re(T1 + T1^T + T2 + T3) / 4      RI = Im(T1 + T1^T - T2 + T3) / 4
          IR = Im(T1 + T1^T + T2 - T3) / 4      II = Re(-T1 - T1^T + T2 + T3) / 4
        Returns M, P2 = K W (None unless keep_p2) and, with xw, A(Herm(X W))."""
        xp, N = self.be.xp, self.N
        m = 2 * N + 1
        if self.be.device == "gpu":
            M = xp.empty((m, (m + 63) // 64 * 64))[:, :m]     # rows padded for dpotrf
        else:
            M = xp.empty((m, m))
        RR, RI, IR, II = M[:N, :N], M[:N, N:2 * N], M[N:2 * N, :N], M[N:2 * N, N:2 * N]
        s = N
        P1 = kop.kmul(X)
        P2 = kop.kmul(W)
        u = W[s, :N] * P1[:, s]
        v = xp.conj(P2[:, s]) * X[:N, s]
        axw = None
        if xw:
            # (K X W)_kk and (K W X)_kk from P1 and P2, so A(Herm(X W)) needs no product
            d = 0.5 * (self.diag_prod(P1, W) + self.diag_prod(P2, X))
            axw = xp.concatenate([d.real, d.imag, xp.atleast_1d(xp.real(xp.sum(X[s, :] * W[:, s])))])
        T = P1[:, :N] * P2[:, :N].T
        T += T.T.copy()
        RR[...] = T.real
        II[...] = -T.real
        RI[...] = T.imag
        IR[...] = T.imag
        del T
        T = kop.kxkh(P1)            # K X K^H
        del P1
        T *= W[:N, :N].T            # T2
        RR += T.real
        II += T.real
        RI -= T.imag
        IR += T.imag
        del T
        T = kop.kxkh(P2)            # K W K^H
        if not keep_p2:
            P2 = None
        T = T.T * X[:N, :N]         # T3
        RR += T.real
        II += T.real
        RI += T.imag
        IR -= T.imag
        del T
        M[:2 * N, :2 * N] *= 0.25
        M[:N, 2 * N] = (u + v).real / 2
        M[N:2 * N, 2 * N] = (-1j * u + 1j * v).real / 2
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        M[2 * N, 2 * N] = float(xp.real(X[s, s] * W[s, s]))
        self.be.free()
        return M, P2, axw


class DenseK:
    """Products with K = [chi^-1 I - G, -E] by GEMM against the stored K."""

    def __init__(self, pr):
        self.pr = pr
        self.info = dict(gop="dense")

    def kmul(self, Z):
        """K Z for Z with n rows."""
        return self.pr.K @ Z

    def kxkh(self, P):
        """K Z K^H from P = K Z, Z Hermitian."""
        return self.pr.be.mm_h(P, self.pr.K)

    def khmul(self, Z, rowscale):
        """K^H diag(rowscale) Z for Z with N rows."""
        return self.pr.be.mh_m(self.pr.K, rowscale[:, None] * Z)


class ToeplitzK:
    """Products with K = [chi^-1 I - G, -E] through G = T + U V^H, where T is the
    symmetric block-Toeplitz part of G and U V^H is the remainder G - T.

    T takes one kernel value per pixel displacement, from the pair nearest the region
    center, and is applied by zero-padded 2D FFTs. The remainder comes from PML
    reflections, which are smooth over the region, so it has low rank (69 at 1λ and
    104 at 2λ for a tail below 1e-14 ||G||_F). U V^H is found once by a
    randomized range finder against the dense K, so products match the GEMM to
    roundoff."""

    def __init__(self, pr, G, tol=1e-14, chunk=1024, sample=192, profile=False):
        be, xp, N = pr.be, pr.be.xp, pr.N
        L = int(round(np.sqrt(N)))
        assert L * L == N, "ToeplitzK needs a square design region"
        t0 = time.time()
        self.pr, self.be, self.xp, self.N, self.L, self.P, self.chunk = pr, be, xp, N, L, 2 * L, chunk
        self.inv_chi = 1.0 / pr.chi
        G4 = G.reshape(L, L, L, L)
        c = (L - 1) / 2.0
        d = np.arange(-(L - 1), L)
        ia = np.clip(np.round(c + d / 2), np.maximum(d, 0), np.minimum(L - 1, L - 1 + d)).astype(np.int64)
        ker = G4[ia[:, None], ia[None, :], (ia - d)[:, None], (ia - d)[None, :]]
        ker = 0.5 * (ker + ker[::-1, ::-1])          # G is symmetric by reciprocity
        kp = np.zeros((self.P, self.P), dtype=np.complex128)
        kp[np.ix_(d % self.P, d % self.P)] = ker     # displacement d at index d mod P
        self.kf = be.fft2(xp.asarray(kp.copy()))
        self.kfc = be.fft2(xp.asarray(np.conj(kp)))
        self.kf32, self.kfc32 = self.kf.astype(xp.complex64), self.kfc.astype(xp.complex64)
        self.U = self.Vh = self.Uc = self.Vhc = None
        self.profile, self.prof, self._pt = False, {}, None
        self.low = False            # complex64 FFTs, set by the solver while it runs TF32 GEMMs
        U, Vh, lr = self._lowrank(float(np.linalg.norm(G)), tol, sample)
        self.U, self.Vh, self.Uc, self.Vhc = U, Vh, xp.conj(U), xp.conj(Vh)
        self.info = dict(gop="fft", L=L, fft_size=self.P, chunk=chunk, lr_tol=tol, **lr,
                         setup_s=round(time.time() - t0, 2), **self.check())
        self.profile = profile

    def _mark(self, key):
        """Accumulate synchronized seconds per part when profiling."""
        if not self.profile:
            return
        self.be.sync()
        now = time.time()
        if key is not None and self._pt is not None:
            self.prof[key] = round(self.prof.get(key, 0.0) + now - self._pt, 4)
        self._pt = now

    def _t(self, Zc, conj_g):
        """T Zc, or conj(T) Zc, for a C-contiguous N x cc block."""
        xp, L, N, cc = self.xp, self.L, self.N, Zc.shape[1]
        self._mark(None)
        B = xp.zeros((cc, self.P, self.P), dtype=xp.complex64 if self.low else xp.complex128)
        self._mark("t.zeros")
        B[:, :L, :L] = Zc.reshape(L, L, cc).transpose(2, 0, 1)
        self._mark("t.pad")
        B = self.be.fft2(B)
        if self.low:
            B *= self.kfc32 if conj_g else self.kf32
        else:
            B *= self.kfc if conj_g else self.kf
        B = self.be.fft2(B, inverse=True)
        self._mark("t.fft")
        Y = xp.ascontiguousarray(B[:, :L, :L].transpose(1, 2, 0)).reshape(N, cc)
        self._mark("t.unpad")
        return Y

    def _g(self, Zc, conj_g, Rc):
        """G Zc, or conj(G) Zc, with Rc = Vh Zc (conj(Vh) Zc) formed by the caller at full width."""
        Y = self._t(Zc, conj_g)
        if self.U is not None:
            Y += (self.Uc if conj_g else self.U) @ Rc
            self._mark("lowrank")
        return Y

    def _delta(self, Z):
        """(G - T) Z by the dense K, for the range finder."""
        xp, N = self.xp, self.N
        Zn = xp.zeros((N + 1, Z.shape[1]), dtype=xp.complex128)
        Zn[:N] = Z
        GZ = self.inv_chi * Z - self.pr.K @ Zn
        del Zn
        for c0 in range(0, Z.shape[1], self.chunk):
            c1 = min(Z.shape[1], c0 + self.chunk)
            GZ[:, c0:c1] -= self._t(xp.ascontiguousarray(Z[:, c0:c1]), False)
        return GZ

    def _lowrank(self, gfro, tol, k):
        xp, N = self.xp, self.N
        rng = np.random.default_rng(0)
        while True:
            k = min(k, N)
            Om = xp.asarray(rng.standard_normal((N, k)) + 1j * rng.standard_normal((N, k)))
            Q, _ = xp.linalg.qr(self._delta(Om))
            del Om
            # Delta is complex symmetric, so Q^H Delta = (Delta conj(Q))^T
            B = self._delta(xp.ascontiguousarray(xp.conj(Q))).T
            Ub, sv, Vbh = xp.linalg.svd(B, full_matrices=False)
            sh = self.be.asnumpy(sv)
            tail = np.sqrt(np.cumsum(sh[::-1] ** 2))[::-1]
            below = np.nonzero(tail < tol * gfro)[0]
            r = int(below[0]) if below.size else k
            if r <= k - 32 or k == N:
                break
            k *= 2
        U = xp.ascontiguousarray((Q @ Ub[:, :r]) * sv[:r])
        Vh = xp.ascontiguousarray(Vbh[:r])
        return U, Vh, dict(lr_rank=r, lr_sample=k, lr_s0_rel=float(sh[0] / gfro),
                           lr_tail_rel=float(tail[r] / gfro) if r < k else None)

    def kmul(self, Z, conj_in=False):
        """K Z (or K conj(Z)) for Z with n rows, any strides."""
        xp, N, c = self.xp, self.N, Z.shape[1]
        out = xp.empty((N, c), dtype=xp.complex128)
        self._mark(None)
        # remainder coefficients for all columns in one product: Vh Z, or Vh conj(Z) = conj(conj(Vh) Z)
        R = xp.conj(self.Vhc @ Z[:N]) if conj_in else self.Vh @ Z[:N]
        self._mark("lowrank.R")
        for c0 in range(0, c, self.chunk):
            c1 = min(c, c0 + self.chunk)
            Zc = xp.ascontiguousarray(Z[:N, c0:c1])
            zs = Z[N, c0:c1]
            if conj_in:
                Zc, zs = Zc.conj(), xp.conj(zs)
            self._mark("k.in")
            Y = self._g(Zc, False, R[:, c0:c1])
            Y *= -1
            Y += self.inv_chi * Zc
            Y -= self.pr.E[:, None] * zs[None, :]
            out[:, c0:c1] = Y
            del Y, Zc
        return out

    def kxkh(self, P):
        """K Z K^H from P = K Z, Z Hermitian: K P^H."""
        return self.kmul(P.T, conj_in=True)

    def khmul(self, Z, rowscale):
        """K^H diag(rowscale) Z for Z with N rows."""
        xp, N, c = self.xp, self.N, Z.shape[1]
        out = xp.empty((N + 1, c), dtype=xp.complex128)
        Ec = xp.conj(self.pr.E)
        self._mark(None)
        R = (self.Vhc * rowscale[None, :]) @ Z
        self._mark("lowrank.R")
        for c0 in range(0, c, self.chunk):
            c1 = min(c, c0 + self.chunk)
            Zc = xp.ascontiguousarray(rowscale[:, None] * Z[:, c0:c1])
            self._mark("kh.in")
            Y = self._g(Zc, True, R[:, c0:c1])
            Y *= -1
            Y += np.conj(self.inv_chi) * Zc
            out[:N, c0:c1] = Y
            out[N, c0:c1] = -(Ec @ Zc)
            self._mark("kh.out")
            del Y, Zc
        return out

    def check(self, cols=64):
        """Relative error of kmul and khmul against the dense K on a random block."""
        xp, N = self.xp, self.N
        rng = np.random.default_rng(1)
        Z = xp.asarray(rng.standard_normal((N + 1, cols)) + 1j * rng.standard_normal((N + 1, cols)))
        r = xp.asarray(rng.standard_normal(N) + 1j * rng.standard_normal(N))
        ref = self.pr.K @ Z
        e1 = float(xp.linalg.norm(self.kmul(Z) - ref) / xp.linalg.norm(ref))
        ref = self.pr.be.mh_m(self.pr.K, r[:, None] * Z[:N])
        e2 = float(xp.linalg.norm(self.khmul(Z[:N], r) - ref) / xp.linalg.norm(ref))
        return dict(kmul_rel_err=e1, khmul_rel_err=e2)


CHUNK = 4096


def herm_(Y):
    """In-place Hermitian part (returns Y), tile by tile so no n x n temporary is made."""
    n = Y.shape[0]
    for i0 in range(0, n, CHUNK):
        i1 = min(n, i0 + CHUNK)
        for j0 in range(i0, n, CHUNK):
            j1 = min(n, j0 + CHUNK)
            avg = 0.5 * (Y[i0:i1, j0:j1] + Y[j0:j1, i0:i1].conj().T)
            Y[i0:i1, j0:j1] = avg
            Y[j0:j1, i0:i1] = avg.conj().T
    return Y


def max_step(be, Lc, D, key=None):
    if be.device == "gpu" or D.shape[0] >= 2500:
        lam = be.lanczos_min(Lc, D, key)
        return np.inf if lam >= 0 else -1.0 / lam
    T = be.tri(Lc, D)
    T = be.tri(Lc, T.conj().T)
    herm_(T)
    lam = be.eig_min(T)
    del T
    return np.inf if lam >= 0 else -1.0 / lam


def chol_or_none(be, A):
    try:
        return be.chol(A)
    except be.LinAlgError:
        return None


class PhaseTimer:
    """Seconds per solver phase within one iteration, synchronized with the device, and
    the largest CuPy pool and device memory use seen at a phase boundary."""

    def __init__(self, be):
        self.be, self.t, self.last = be, {}, time.time()
        self.pool_peak = self.dev_peak = 0

    def __call__(self, key):
        self.be.sync()
        now = time.time()
        self.t[key] = round(self.t.get(key, 0.0) + now - self.last, 3)
        self.last = now
        if self.be.device == "gpu":
            free, total = self.be.xp.cuda.runtime.memGetInfo()
            self.dev_peak = max(self.dev_peak, total - free)
            self.pool_peak = max(self.pool_peak, self.be.xp.get_default_memory_pool().total_bytes())

    def mem(self):
        if self.be.device != "gpu":
            return {}
        return dict(pool_peak_gb=round(self.pool_peak / 1e9, 1), dev_peak_gb=round(self.dev_peak / 1e9, 1))


def env_info(be):
    """Hardware, driver and library versions and the solver file's sha256, to compare runs."""
    info = dict(solver_sha256=hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:16],
                host=os.uname().nodename, numpy=np.__version__, device=be.device)
    if be.device != "gpu":
        return info
    import subprocess
    try:
        import cupy as cp
        rt = cp.cuda.runtime
        p = rt.getDeviceProperties(0)
        name = p["name"].decode() if isinstance(p["name"], bytes) else p["name"]
        info.update(gpu=name, gpu_mem_gb=round(p["totalGlobalMem"] / 1e9, 1), sm_count=p["multiProcessorCount"],
                    cuda_runtime=rt.runtimeGetVersion(), driver=rt.driverGetVersion(), cupy=cp.__version__,
                    tf32=os.environ.get("CUPY_TF32", "0"))
        info["cublas"] = cp.cuda.cublas.getVersion(cp.cuda.device.get_cublas_handle())
    except Exception as e:  # the stamp must never stop a solve
        info["env_error"] = repr(e)
    try:
        q = "clocks.max.sm,clocks.max.mem,power.limit,power.max_limit"
        out = subprocess.run(["nvidia-smi", f"--query-gpu={q}", "--format=csv,noheader,nounits", "-i", "0"],
                             capture_output=True, text=True, timeout=10).stdout.strip().split(", ")
        info.update(zip(("sm_clock_max_mhz", "mem_clock_max_mhz", "power_limit_w", "power_max_w"), out))
    except (OSError, subprocess.SubprocessError):
        pass
    return info


def mm(A, B, low):
    """A @ B; with low set, in complex64 on TF32 tensor cores (mm_tf32)."""
    if low:
        if isinstance(A, np.ndarray):
            return (A.astype(np.complex64) @ B.astype(np.complex64)).astype(A.dtype)
        return mm_tf32(A, B)
    if (not isinstance(A, np.ndarray) and B.shape[1] % 64 and A.dtype == B.dtype == np.complex128
            and A.flags.c_contiguous and B.flags.c_contiguous):
        return mm_aligned(A, B)
    return A @ B


def mm_tf32(A, B, bw=1024):
    """A @ B for C-ordered complex128 operands, computed in complex64 with TF32 tensor cores
    (cublasGemmEx, CUBLAS_COMPUTE_32F_FAST_TF32). A is cast once into a complex64 buffer with
    rows padded to a multiple of 64; columns of B and of the result pass through two bw-wide
    complex64 buffers. Extra memory is half an n x n matrix, against 1.5 matrices for casting
    both operands and the result."""
    import cupy as cp
    from cupy.cuda import device
    from cupy_backends.cuda.libs import cublas
    m, k = A.shape
    n = B.shape[1]
    lda = (k + 63) // 64 * 64
    A32 = cp.empty((m, lda), dtype=cp.complex64)
    A32[:, :k] = A
    C = cp.empty((m, n), dtype=cp.complex128)
    Bb = cp.empty((k, bw), dtype=cp.complex64)
    Cb = cp.empty((m, bw), dtype=cp.complex64)
    one, zero = np.array(1.0, dtype=np.complex64), np.array(0.0, dtype=np.complex64)
    h, c32f, tf32 = device.get_cublas_handle(), 4, 77    # CUDA_C_32F, CUBLAS_COMPUTE_32F_FAST_TF32
    for j0 in range(0, n, bw):
        j1 = min(n, j0 + bw)
        w = j1 - j0
        Bb[:, :w] = B[:, j0:j1]
        # row-major Cb = A Bb as the column-major product Cb^T = Bb^T A^T
        cublas.gemmEx(h, cublas.CUBLAS_OP_N, cublas.CUBLAS_OP_N, w, m, k, one.ctypes.data,
                      Bb.data.ptr, c32f, bw, A32.data.ptr, c32f, lda, zero.ctypes.data, Cb.data.ptr, c32f, bw, tf32, -1)
        C[:, j0:j1] = Cb[:, :w]
    return C


def mm_aligned(A, B, bw=1024):
    """A @ B on the GPU for C-ordered complex128 operands whose row length is not a multiple
    of 64. cuBLAS ZGEMM on such strides runs at about 60% of fp64 peak at n = 14401, against
    72% with aligned rows, so columns of B and of the result pass through two aligned
    n x bw buffers."""
    import cupy as cp
    from cupy.cuda import device
    from cupy_backends.cuda.libs import cublas
    m, k = A.shape
    n = B.shape[1]
    C = cp.empty((m, n), dtype=cp.complex128)
    Bb = cp.empty((k, bw), dtype=cp.complex128)
    Cb = cp.empty((m, bw), dtype=cp.complex128)
    one, zero = np.array(1.0, dtype=np.complex128), np.array(0.0, dtype=np.complex128)
    h = device.get_cublas_handle()
    for j0 in range(0, n, bw):
        j1 = min(n, j0 + bw)
        w = j1 - j0
        Bb[:, :w] = B[:, j0:j1]
        # row-major Cb = A Bb as the column-major product Cb^T = Bb^T A^T
        cublas.zgemm(h, cublas.CUBLAS_OP_N, cublas.CUBLAS_OP_N, w, m, k, one.ctypes.data,
                     Bb.data.ptr, bw, A.data.ptr, k, zero.ctypes.data, Cb.data.ptr, bw)
        C[:, j0:j1] = Cb[:, :w]
    return C


def axpy_rows(Y, u, Z):
    """Y += u[:, None] * Z in row chunks, without an n x n temporary."""
    for i0 in range(0, Y.shape[0], CHUNK):
        i1 = min(Y.shape[0], i0 + CHUNK)
        Y[i0:i1] += u[i0:i1, None] * Z[i0:i1]


def outer_rows(Y, u, v):
    """Y += u v^T in row chunks."""
    for i0 in range(0, Y.shape[0], CHUNK):
        i1 = min(Y.shape[0], i0 + CHUNK)
        Y[i0:i1] += u[i0:i1, None] * v[None, :]


def solve(pr, kop, max_iter=150, tol=1e-9, ptol=1e-8, dstall=0.0, x0=1.0, s0=1.0,
          log=None, time_limit=None, on_iter=None, lowmem=False, schur_host=False, mp_gap=0.0, mp_fft=True):
    be = pr.be
    xp = be.xp
    n, m, N = pr.n, pr.m, pr.N
    X = x0 * xp.eye(n, dtype=xp.complex128)
    S = s0 * xp.eye(n, dtype=xp.complex128)
    y = xp.zeros(pr.m)
    # The dual residual Rd = A*(y) - S - C is kept at theta R0, with
    # R0 = A*(y0) - S0 - C = ra I + rb F0 and theta shrinking by (1 - ad) at every step:
    # each new S is formed from y as A*(y) - C - theta R0. R0 is diagonal plus the s row
    # and column, so the dual residual enters the Newton system without dense products.
    ra, rb = -(s0 + pr.eps), -1.0
    theta = 1.0
    if log:
        print(json.dumps(dict(start="scaled", env=env_info(be), **kop.info)), file=log, flush=True)
    t0 = time.time()
    hist, stall = [], 0
    Sc_next = Xc_next = None
    nb = 1 + float(xp.linalg.norm(pr.b))
    nc = 1 + float(xp.sqrt(2 * xp.sum(xp.abs(pr.f) ** 2) + n * pr.eps ** 2))
    phi = xp.zeros(n, dtype=xp.complex128)
    phi[:N] = pr.f                      # F0 = e_s phi^T + conj(phi) e_s^T
    for it in range(max_iter):
        ti = time.time()
        tm = PhaseTimer(be)
        be.lanczos_log = []
        Rp = pr.b - pr.A(X)
        Rd = pr.At(y)
        Rd -= S
        pr.sub_C(Rd)
        mu = float(xp.real(xp.vdot(X, S))) / n
        pobj = pr.obj_F0(X) + pr.eps * float(xp.real(xp.trace(X)))
        dobj = float(pr.b @ y)
        pinf = float(xp.linalg.norm(Rp)) / nb
        dinf = float(xp.linalg.norm(Rd)) / nc
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu,
                   wall=round(time.time() - t0, 2))
        pr.add_R0(Rd, -theta * ra, -theta * rb)
        rec["rd_err"] = float(xp.linalg.norm(Rd)) / nc
        del Rd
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
        low = bool(mp_gap) and gap > mp_gap
        rec["mp"] = low
        if hasattr(kop, "low"):
            kop.low = low and mp_fft
        tm("residuals")
        try:
            Sc = Sc_next if Sc_next is not None else be.chol(S)
            Xc = None if lowmem else (Xc_next if Xc_next is not None else be.chol(X))
        except be.LinAlgError:
            rec["stop"] = "lost_definiteness"
            break
        Sc_next = Xc_next = None
        W = be.chol_inv(Sc)
        if lowmem:
            del Sc
            Sc = None
        be.free()
        tm("w")
        M, P2, axw = pr.schur(X, W, kop, keep_p2=not lowmem, xw=bool(theta))
        tm("schur")
        Mc, reg_used, Ml = None, None, None
        dmax = float(xp.abs(xp.diag(M)).max())
        if be.device == "gpu":
            if be.potrf_inplace(M):
                Ml, reg_used = M.T, 0.0       # Fortran-ordered lower factor
            else:
                del M
                be.free()
                M, _, _ = pr.schur(X, W, kop, keep_p2=False)
        for reg in (() if Ml is not None else (0.0, 1e-15, 1e-13, 1e-11)):
            try:
                Mr = M if reg == 0.0 else M + reg * dmax * xp.eye(m)
                Mc = be.chol(Mr)
                reg_used = reg
                break
            except be.LinAlgError:
                continue
        del M
        be.free()
        if Mc is None and Ml is None:
            rec["stop"] = "schur_not_pd"
            break
        rec["schur_reg"] = reg_used

        if schur_host and be.device == "gpu":
            # Keep the Schur factor in host RAM; two potrs solves per iteration on the CPU.
            import scipy.linalg as hsl
            # Fortran-ordered: the lower factor L (in place) or the upper factor U = L^T (copy)
            Mf, mlow = (Ml, True) if Ml is not None else (Mc.T, False)
            Mc_host = be.asnumpy(Mf)
            del Mc, Ml, Mf
            Mc = Ml = None
            be.free()

            def msolve(r):
                return xp.asarray(hsl.cho_solve((Mc_host, mlow), be.asnumpy(r), check_finite=False))
        elif Ml is not None:
            # lower factor in place in the row-padded Schur buffer
            Mf = Ml.T
            del Mc, Ml
            Mc = Ml = None

            def msolve(r):
                return be.tri_factor(Mf, be.tri_factor(Mf, r, "N"), "T")
        else:
            # Fortran-ordered upper factor U = L^T, so solve_triangular does not copy it
            Mf = Mc.T
            del Mc, Ml
            Mc = Ml = None

            def msolve(r):
                z = be.sl.solve_triangular(Mf, r, lower=False, trans="T")
                return be.sl.solve_triangular(Mf, z, lower=False, trans="N")
        tm("schur_chol")

        AW = pr.A(W)
        base = -pr.b
        if theta:
            # A(Herm(X Rd W)) with Rd = theta (ra I + rb F0) and
            # X F0 W = X[:, s] (phi^T W) + (X conj(phi)) W[s, :]
            phiW = phi @ W
            axf = pr.A_herm_outer(X[:, N], phiW) + pr.A_herm_outer(X @ xp.conj(phi), W[N])
            base = base - theta * (ra * axw + rb * axf)
            del axf, axw
        tm("aw_base")

        def direction(sigma, Hc, tag):
            rhs = sigma * mu * AW + base
            if Hc is not None:
                rhs = rhs - pr.A(Hc)    # Hc = Herm(dXa dSa W), formed by the caller
            dy = msolve(rhs)
            tm(tag + ".msolve")
            dS = pr.At(dy)
            tm(tag + ".At")
            # U = dS W. A*(dy) = Pd + Pd^H + dy_m e_s e_s^T with Pd = [diag(gam) K; 0],
            # so Pd W = [gam o (K W); 0] and Pd^H W = K^H diag(conj gam) W[:N].
            gam = 0.5 * (dy[:N] - 1j * dy[N:2 * N])
            U = kop.khmul(W[:N], xp.conj(gam))
            tm(tag + ".khmul")
            axpy_rows(U[:N], gam, P2 if P2 is not None else kop.kmul(W))
            U[N] += dy[2 * N] * W[N]
            if theta:
                pr.add_R0(dS, theta * ra, theta * rb)
                for i0 in range(0, n, CHUNK):
                    U[i0:i0 + CHUNK] += (theta * ra) * W[i0:i0 + CHUNK]
                U[N] += (theta * rb) * phiW
                outer_rows(U[:N], (theta * rb) * xp.conj(pr.f), W[N])
            tm(tag + ".uterms")
            dX = mm(X, U, low)
            tm(tag + ".gemm")
            herm_(dX)
            dX *= -1
            dX += sigma * mu * W
            dX -= X
            if Hc is not None:
                dX -= Hc
            return dX, dy, dS, U

        dXa, dya, dSa, Ua = direction(0.0, None, "pred")
        tm("predictor")

        def factors():
            if not lowmem:
                return Xc, Sc
            return be.chol(X), be.chol(S)

        fX, fS = factors()
        ap = min(1.0, max_step(be, fX, dXa, "X"))
        ad = min(1.0, max_step(be, fS, dSa, "S"))
        if lowmem:
            del fX, fS
            be.free()
        tm("steps")
        mu_aff = float(xp.real(xp.vdot(X, S) + ad * xp.vdot(X, dSa) + ap * xp.vdot(dXa, S)
                               + ap * ad * xp.vdot(dXa, dSa))) / n
        sigma = centering(mu_aff, mu, ap, ad)
        Hc = mm(dXa, Ua, low)
        tm("hc.gemm")
        herm_(Hc)
        del dXa, dSa, dya, Ua
        be.free()
        tm("corr")
        dX, dy, dS, U = direction(sigma, Hc, "corr")
        del Hc, W, U, P2
        if not schur_host:
            del Mf
        be.free()
        tm("corrector")
        fX, fS = factors()
        frac = step_fraction(hist[-2] if len(hist) > 1 else None)
        ap = min(1.0, frac * max_step(be, fX, dX, "X"))
        ad = min(1.0, frac * max_step(be, fS, dS, "S"))
        del Xc, Sc, fX, fS
        be.free()
        tm("steps")
        for _ in range(8):
            Xn = dX * ap
            Xn += X
            herm_(Xn)
            Xc_next = chol_or_none(be, Xn)
            if Xc_next is not None:
                break
            ap *= 0.7
        for _ in range(8):
            Sn = pr.At(y + ad * dy)
            pr.sub_C(Sn)
            pr.add_R0(Sn, -theta * (1.0 - ad) * ra, -theta * (1.0 - ad) * rb)
            Sc_next = chol_or_none(be, Sn)
            if Sc_next is not None:
                break
            ad *= 0.7
        X, S = Xn, Sn
        y = y + ad * dy
        theta *= 1.0 - ad
        del dX, dS
        if lowmem:
            Xc_next = None
        be.free()
        tm("update")
        rec.update(sigma=sigma, ap=ap, ad=ad, iter_s=round(time.time() - ti, 2), phase_s=tm.t,
                   lanczos=be.lanczos_log, **tm.mem())
        if be.device == "gpu":
            rec["pool_gb"] = round(xp.get_default_memory_pool().total_bytes() / 1e9, 1)
        if on_iter:
            on_iter(it, y)
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            rec["stop"] = "stalled"
            break
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, y, hist


# ---------------------------------------------------------------------------------------
# Mirror symmetry (--mirror). With an odd number of design rows and an instance that is
# invariant under the row mirror j -> Lc - 1 - j, the SDP is invariant under
# X -> Pi X Pi^T, so X and S can be taken block diagonal in the even/odd basis:
# X = Q_e X_e Q_e^T + Q_o X_o Q_o^T. Even basis: (e_j + e_p(j))/sqrt2 for each mirror
# pair, e_j for each pixel on the axis, and s; odd basis: (e_j - e_p(j))/sqrt2 per pair.
# Constraints j and p(j) agree on such X, so one constraint per orbit remains:
# (R_e X_e c_e + R_o X_o c_o)_o = 0 with R_b = K[orbits] Q_b and c_b = Q_b^T e_o.
# Every term of the full solver keeps its row-times-column shape in each block, so the
# Schur matrix is Problem.schur summed over the two blocks. The full dual is
# y_j = y_p(j) = yhat_o / 2 for a pair orbit and yhat_o for an axis pixel.


def mirror_perm(N):
    Lc = int(round(N ** 0.5))
    assert Lc * Lc == N and Lc % 2 == 1, "--mirror needs an odd square design region"
    k = np.arange(N)
    i, j = divmod(k, Lc)
    return i * Lc + (Lc - 1 - j)


class MirrorBlock:
    """One irreducible block. groups: (full rows, block columns, value) triples of Q_b,
    rows disjoint across groups. cidx, ccoef: c_b,o = ccoef[o] e_cidx[o] (ccoef 0: absent)."""

    def __init__(self, xp, kind, n, groups, cidx, ccoef, s, N):
        self.xp, self.kind, self.n, self.N, self.s = xp, kind, n, N, s
        self.groups = [(xp.asarray(r), xp.asarray(c), float(v)) for r, c, v in groups]
        self.cidx, self.ccoef = xp.asarray(cidx), xp.asarray(ccoef)
        sel = np.nonzero(np.asarray(ccoef) != 0)[0]
        self.sel, self.rows = xp.asarray(sel), xp.asarray(np.asarray(cidx)[sel])
        self.R = self.kop = self.phi = None

    def expand(self, Z):
        """Q_b Z (n_full x c) for Z with n_b rows."""
        xp = self.xp
        Zf = xp.zeros((self.N + 1, Z.shape[1]), dtype=Z.dtype)
        for r, c, v in self.groups:
            Zf[r] = v * Z[c]
        return Zf

    def contract(self, V):
        """Q_b^T V (n_b x c) for V with n_full rows."""
        xp = self.xp
        out = xp.zeros((self.n,) + V.shape[1:], dtype=V.dtype)
        for r, c, v in self.groups:
            out[c] += v * V[r]
        return out

    def colC(self, H):
        """H C_b (n_b x No)."""
        return H[:, self.cidx] * self.ccoef[None, :]


class MirrorDenseK:
    """Products with R_b by GEMM against the stored dense R_b."""

    def __init__(self, be, blk):
        self.be, self.blk = be, blk
        self.info = dict(gop="dense")

    def kmul(self, Z, conj_in=False):
        return self.blk.R @ (Z.conj() if conj_in else Z)

    def kxkh(self, P):
        return self.be.mm_h(P, self.blk.R)

    def khmul(self, Z, rowscale):
        return self.be.mh_m(self.blk.R, rowscale[:, None] * Z)


class MirrorFFTK:
    """Products with R_b = K[orbits] Q_b through the full-grid ToeplitzK: expand the block
    columns to symmetric (or antisymmetric) full vectors, apply K, keep the orbit rows."""

    def __init__(self, base, blk, orbits, chunk=2048):
        self.base, self.blk, self.orbits, self.chunk = base, blk, orbits, chunk
        self.info = base.info

    def kmul(self, Z, conj_in=False):
        xp, b = self.base.xp, self.blk
        out = xp.empty((len(self.orbits), Z.shape[1]), dtype=xp.complex128)
        for c0 in range(0, Z.shape[1], self.chunk):
            c1 = min(Z.shape[1], c0 + self.chunk)
            Zf = b.expand(Z[:, c0:c1])
            out[:, c0:c1] = self.base.kmul(Zf, conj_in=conj_in)[self.orbits]
            del Zf
        return out

    def kxkh(self, P):
        return self.kmul(P.T, conj_in=True)

    def khmul(self, Z, rowscale):
        xp, b, N = self.base.xp, self.blk, self.base.N
        rs = xp.zeros(N, dtype=xp.complex128)
        rs[self.orbits] = rowscale
        out = xp.empty((b.n, Z.shape[1]), dtype=xp.complex128)
        for c0 in range(0, Z.shape[1], self.chunk):
            c1 = min(Z.shape[1], c0 + self.chunk)
            Zf = xp.zeros((N, c1 - c0), dtype=xp.complex128)
            Zf[self.orbits] = Z[:, c0:c1]
            out[:, c0:c1] = b.contract(self.base.khmul(Zf, rs))
            del Zf
        return out


class MirrorProblem:
    """The mirror-reduced problem: two blocks, m = 2 No + 1 constraints. Built from the full
    Problem (whose dense K it reads once and then drops) and its K-product operator."""

    def __init__(self, pr, kop, gop="fft"):
        be, xp, N = pr.be, pr.be.xp, pr.N
        p = mirror_perm(N)
        pairs = np.array([j for j in range(N) if j < p[j]])
        fixed = np.array([j for j in range(N) if j == p[j]])
        orbits = np.concatenate([pairs, fixed])
        Np, Nf = len(pairs), len(fixed)
        No = Np + Nf
        self.be, self.N, self.No, self.Np, self.Nf, self.eps = be, N, No, Np, Nf, pr.eps
        self.p, self.orbits = p, orbits
        r2 = 1 / np.sqrt(2)
        ne, no = Np + Nf + 1, Np
        ar = np.arange(Np)
        even = MirrorBlock(xp, "even", ne, [(pairs, ar, r2), (p[pairs], ar, r2), (fixed, Np + np.arange(Nf), 1.0),
                                            (np.array([N]), np.array([ne - 1]), 1.0)],
                           np.concatenate([ar, Np + np.arange(Nf)]), np.concatenate([np.full(Np, r2), np.ones(Nf)]),
                           ne - 1, N)
        odd = MirrorBlock(xp, "odd", no, [(pairs, ar, r2), (p[pairs], ar, -r2)],
                          np.concatenate([ar, np.zeros(Nf, dtype=np.int64)]), np.concatenate([np.full(Np, r2), np.zeros(Nf)]),
                          None, N)
        self.blocks = [even, odd]
        orb = xp.asarray(orbits)
        Ko = pr.K[orb]                                   # No x n
        for b in self.blocks:
            b.R = xp.ascontiguousarray(b.contract(Ko.T).T)   # K[orbits] Q_b
            b.kop = MirrorDenseK(be, b) if gop == "dense" else MirrorFFTK(kop, b, orb)
        del Ko
        phi = xp.zeros(N + 1, dtype=xp.complex128)
        phi[:N] = pr.f
        even.phi = even.contract(phi)
        po = odd.contract(phi)
        assert float(xp.abs(po).max()) <= 1e-12 * float(xp.abs(even.phi).max()), "objective not mirror invariant"
        self.n, self.m, self.dims = ne + no, 2 * No + 1, [ne, no]
        b = np.zeros(self.m)
        b[-1] = 1.0
        self.b = xp.asarray(b)
        w = np.concatenate([np.full(Np, 2.0), np.ones(Nf)])
        self.pw = xp.asarray(np.concatenate([w, w, [1.0]]))   # pinf weights: a pair orbit is two full constraints
        self.nc = 1 + float(xp.sqrt(2 * xp.sum(xp.abs(pr.f) ** 2) + self.n * pr.eps ** 2))
        info = dict(mirror=True, No=No, pairs=Np, axis=Nf, block_dims=[ne, no])
        self.info = info

    def full_y(self, yh):
        """Reduced (a, b, t) (host array) to the full internal (a, b, t)."""
        N, No, Np = self.N, self.No, self.Np
        a, bb = np.zeros(N), np.zeros(N)
        sc = np.concatenate([np.full(Np, 0.5), np.ones(No - Np)])
        o = self.orbits
        a[o], bb[o] = yh[:No] * sc, yh[No:2 * No] * sc
        a[self.p[o]], bb[self.p[o]] = yh[:No] * sc, yh[No:2 * No] * sc
        return np.concatenate([a, bb, [yh[2 * No]]])

    def A(self, Hs):
        xp, No = self.be.xp, self.No
        d = xp.zeros(No, dtype=xp.complex128)
        for b, H in zip(self.blocks, Hs):
            HC = b.colC(H)
            for i0 in range(0, No, CHUNK):
                i1 = min(No, i0 + CHUNK)
                d[i0:i1] += xp.sum(b.R[i0:i1] * HC[:, i0:i1].T, axis=1)
            del HC
        s = self.blocks[0].s
        return xp.concatenate([d.real, d.imag, xp.real(Hs[0][s:s + 1, s])])

    def At(self, y):
        xp, No = self.be.xp, self.No
        gam = 0.5 * (y[:No] - 1j * y[No:2 * No])
        out = []
        for b in self.blocks:
            g = b.ccoef[b.sel] * gam[b.sel]
            S = xp.zeros((b.n, b.n), dtype=xp.complex128)
            Rs = b.R[b.sel]
            S[b.rows] = g[:, None] * Rs
            for i0 in range(0, len(g), CHUNK):
                i1 = min(len(g), i0 + CHUNK)
                S[:, b.rows[i0:i1]] += (g[i0:i1, None] * Rs[i0:i1]).conj().T
            del Rs
            out.append(S)
        s = self.blocks[0].s
        out[0][s, s] += y[2 * No]
        return out

    def sub_C(self, Rs):
        """R -= C in place, C_b = F0_b + eps I."""
        xp = self.be.xp
        e = self.blocks[0]
        Rs[0][e.s, :] -= e.phi
        Rs[0][:, e.s] -= xp.conj(e.phi)
        for R in Rs:
            R[xp.arange(R.shape[0]), xp.arange(R.shape[0])] -= self.eps

    def add_R0(self, Rs, ra, rb):
        """R += ra I + rb F0 in place, block by block."""
        xp = self.be.xp
        e = self.blocks[0]
        for R in Rs:
            R[xp.arange(R.shape[0]), xp.arange(R.shape[0])] += ra
        Rs[0][e.s, :] += rb * e.phi
        Rs[0][:, e.s] += rb * xp.conj(e.phi)

    def obj_F0(self, Xs):
        xp, e = self.be.xp, self.blocks[0]
        X = Xs[0]
        return float(xp.real(xp.vdot(e.phi, X[e.s, :]) + xp.vdot(xp.conj(e.phi), X[:, e.s])))

    def diag_prod(self, P, Z):
        """d_o = (P Z)_oo, P No x n_b, Z n_b x No."""
        xp, No = self.be.xp, self.No
        d = xp.empty(No, dtype=xp.complex128)
        for i0 in range(0, No, CHUNK):
            i1 = min(No, i0 + CHUNK)
            d[i0:i1] = xp.sum(P[i0:i1] * Z[:, i0:i1].T, axis=1)
        return d

    def A_herm_outer(self, a, bvec):
        """A(Herm(a b^T)) in the even block (a, b of length n_e)."""
        xp, e = self.be.xp, self.blocks[0]
        ca, cb = a[e.cidx] * e.ccoef, bvec[e.cidx] * e.ccoef
        d = 0.5 * ((e.R @ a) * cb + (e.R @ xp.conj(bvec)) * xp.conj(ca))
        return xp.concatenate([d.real, d.imag, xp.real(a[e.s:e.s + 1] * bvec[e.s:e.s + 1])])

    def schur(self, Xs, Ws, keep_p2=True, xw=False):
        """Problem.schur summed over the blocks: T1 = sum_b (R X C) o (R W C)^T,
        T2 = sum_b (R X R^H) o (C^T W C)^T, T3 = sum_b (C^T X C) o (R W R^H)^T."""
        xp, No = self.be.xp, self.No
        M = xp.zeros((2 * No + 1, 2 * No + 1))
        RR, RI, IR, II = M[:No, :No], M[:No, No:2 * No], M[No:2 * No, :No], M[No:2 * No, No:2 * No]
        P2s, u, v = [], None, None
        axd = xp.zeros(No, dtype=xp.complex128) if xw else None
        axs = 0.0
        for b, X, W in zip(self.blocks, Xs, Ws):
            P1 = b.kop.kmul(X)
            P2 = b.kop.kmul(W)
            XC, WC = b.colC(X), b.colC(W)
            if b.s is not None:
                s = b.s
                u = (W[s, b.cidx] * b.ccoef) * P1[:, s]
                v = xp.conj(P2[:, s]) * (X[b.cidx, s] * b.ccoef)
                if xw:
                    axs = float(xp.real(xp.sum(X[s, :] * W[:, s])))
            if xw:
                axd += 0.5 * (self.diag_prod(P1, WC) + self.diag_prod(P2, XC))
            T = b.colC(P1) * b.colC(P2).T
            T += T.T.copy()
            RR += T.real
            II -= T.real
            RI += T.imag
            IR += T.imag
            del T
            CWC = WC[b.cidx] * b.ccoef[:, None]
            CXC = XC[b.cidx] * b.ccoef[:, None]
            del XC, WC
            T = b.kop.kxkh(P1)
            del P1
            T *= CWC.T
            del CWC
            RR += T.real
            II += T.real
            RI -= T.imag
            IR += T.imag
            del T
            T = b.kop.kxkh(P2)
            T = T.T * CXC
            del CXC
            RR += T.real
            II += T.real
            RI += T.imag
            IR -= T.imag
            del T
            P2s.append(P2 if keep_p2 else None)
            del P2
            self.be.free()
        M[:2 * No, :2 * No] *= 0.25
        M[:No, 2 * No] = (u + v).real / 2
        M[No:2 * No, 2 * No] = (-1j * u + 1j * v).real / 2
        M[2 * No, :2 * No] = M[:2 * No, 2 * No]
        s = self.blocks[0].s
        M[2 * No, 2 * No] = float(xp.real(Xs[0][s, s] * Ws[0][s, s]))
        axw = xp.concatenate([axd.real, axd.imag, xp.asarray([axs])]) if xw else None
        return M, P2s, axw


def solve_mirror(pr, max_iter=150, tol=1e-9, ptol=1e-8, dstall=0.0, x0=1.0, s0=1.0,
                 log=None, time_limit=None, on_iter=None):
    """solve() for a MirrorProblem: the same iteration (scaled start, HKM, Mehrotra corrector,
    dual residual kept at theta R0), with X, S, W and the directions as lists of blocks."""
    be = pr.be
    xp = be.xp
    n, m, No = pr.n, pr.m, pr.No
    blocks = pr.blocks
    nbk = len(blocks)
    X = [x0 * xp.eye(d, dtype=xp.complex128) for d in pr.dims]
    S = [s0 * xp.eye(d, dtype=xp.complex128) for d in pr.dims]
    y = xp.zeros(m)
    ra, rb = -(s0 + pr.eps), -1.0
    theta = 1.0
    if log:
        print(json.dumps(dict(start="scaled", env=env_info(be), **pr.info, **blocks[0].kop.info)), file=log, flush=True)
    t0 = time.time()
    hist, stall = [], 0
    Sc_next = Xc_next = None
    nb = 1 + float(xp.linalg.norm(pr.b))
    nc = pr.nc
    es = blocks[0].s

    def vd(A, B):
        return sum(float(xp.real(xp.vdot(a, b))) for a, b in zip(A, B))

    for it in range(max_iter):
        ti = time.time()
        tm = PhaseTimer(be)
        be.lanczos_log = []
        Rp = pr.b - pr.A(X)
        Rd = pr.At(y)
        for r, s_ in zip(Rd, S):
            r -= s_
        pr.sub_C(Rd)
        mu = vd(X, S) / n
        pobj = pr.obj_F0(X) + pr.eps * sum(float(xp.real(xp.trace(x))) for x in X)
        dobj = float(pr.b @ y)
        pinf = float(xp.sqrt(xp.sum(pr.pw * Rp ** 2))) / nb
        dinf = float(np.sqrt(sum(float(xp.linalg.norm(r)) ** 2 for r in Rd))) / nc
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu,
                   wall=round(time.time() - t0, 2))
        pr.add_R0(Rd, -theta * ra, -theta * rb)
        rec["rd_err"] = float(np.sqrt(sum(float(xp.linalg.norm(r)) ** 2 for r in Rd))) / nc
        del Rd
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
        rec["mp"] = False
        tm("residuals")
        try:
            Sc = Sc_next if Sc_next is not None else [be.chol(s_) for s_ in S]
            Xc = Xc_next if Xc_next is not None else [be.chol(x) for x in X]
        except be.LinAlgError:
            rec["stop"] = "lost_definiteness"
            break
        Sc_next = Xc_next = None
        W = [be.chol_inv(c) for c in Sc]
        be.free()
        tm("w")
        M, P2s, axw = pr.schur(X, W, keep_p2=True, xw=bool(theta))
        tm("schur")
        Mc, reg_used, Ml = None, None, None
        dmax = float(xp.abs(xp.diag(M)).max())
        if be.device == "gpu":
            if be.potrf_inplace(M):
                Ml, reg_used = M.T, 0.0
            else:
                del M
                be.free()
                M, _, _ = pr.schur(X, W, keep_p2=False)
        for reg in (() if Ml is not None else (0.0, 1e-15, 1e-13, 1e-11)):
            try:
                Mr = M if reg == 0.0 else M + reg * dmax * xp.eye(m)
                Mc = be.chol(Mr)
                reg_used = reg
                break
            except be.LinAlgError:
                continue
        del M
        be.free()
        if Mc is None and Ml is None:
            rec["stop"] = "schur_not_pd"
            break
        rec["schur_reg"] = reg_used
        Mf, mlow = (Ml, True) if Ml is not None else (Mc.T, False)
        del Mc, Ml
        t1, t2 = ("N", "T") if mlow else ("T", "N")

        def msolve(r):
            z = be.sl.solve_triangular(Mf, r, lower=mlow, trans=t1)
            return be.sl.solve_triangular(Mf, z, lower=mlow, trans=t2)
        tm("schur_chol")

        AW = pr.A(W)
        base = -pr.b
        if theta:
            e = blocks[0]
            phiW = e.phi @ W[0]
            axf = pr.A_herm_outer(X[0][:, es], phiW) + pr.A_herm_outer(X[0] @ xp.conj(e.phi), W[0][es])
            base = base - theta * (ra * axw + rb * axf)
            del axf, axw
        tm("aw_base")

        def direction(sigma, Hc, tag):
            rhs = sigma * mu * AW + base
            if Hc is not None:
                rhs = rhs - pr.A(Hc)
            dy = msolve(rhs)
            tm(tag + ".msolve")
            dS = pr.At(dy)
            tm(tag + ".At")
            gam = 0.5 * (dy[:No] - 1j * dy[No:2 * No])
            dX, Us = [], []
            for bi, b in enumerate(blocks):
                g = b.ccoef * gam
                U = b.kop.khmul(W[bi][b.cidx], xp.conj(g))      # Pd^H W
                tm(tag + ".khmul")
                Pd = xp.zeros((b.n, b.n), dtype=xp.complex128)   # Pd W: rows cidx get g (R W)
                Pd[b.rows] = g[b.sel, None] * P2s[bi][b.sel]
                U += Pd
                del Pd
                if bi == 0:
                    U[es] += dy[2 * No] * W[0][es]
                if theta:
                    for i0 in range(0, b.n, CHUNK):
                        U[i0:i0 + CHUNK] += (theta * ra) * W[bi][i0:i0 + CHUNK]
                    if bi == 0:
                        U[es] += (theta * rb) * phiW
                        outer_rows(U, (theta * rb) * xp.conj(b.phi), W[0][es])
                tm(tag + ".uterms")
                d = mm(X[bi], U, False)
                tm(tag + ".gemm")
                herm_(d)
                d *= -1
                d += sigma * mu * W[bi]
                d -= X[bi]
                if Hc is not None:
                    d -= Hc[bi]
                dX.append(d)
                Us.append(U)
            if theta:
                pr.add_R0(dS, theta * ra, theta * rb)
            return dX, dy, dS, Us

        dXa, dya, dSa, Ua = direction(0.0, None, "pred")
        tm("predictor")
        ap = min(1.0, min(max_step(be, Xc[i], dXa[i], f"X{i}") for i in range(nbk)))
        ad = min(1.0, min(max_step(be, Sc[i], dSa[i], f"S{i}") for i in range(nbk)))
        tm("steps")
        mu_aff = (vd(X, S) + ad * vd(X, dSa) + ap * vd(dXa, S) + ap * ad * vd(dXa, dSa)) / n
        sigma = centering(mu_aff, mu, ap, ad)
        Hc = []
        for i in range(nbk):
            h = mm(dXa[i], Ua[i], False)
            herm_(h)
            Hc.append(h)
        del dXa, dSa, dya, Ua
        be.free()
        tm("corr")
        dX, dy, dS, U = direction(sigma, Hc, "corr")
        del Hc, W, U, P2s, Mf
        be.free()
        tm("corrector")
        frac = step_fraction(hist[-2] if len(hist) > 1 else None)
        ap = min(1.0, frac * min(max_step(be, Xc[i], dX[i], f"X{i}") for i in range(nbk)))
        ad = min(1.0, frac * min(max_step(be, Sc[i], dS[i], f"S{i}") for i in range(nbk)))
        del Xc, Sc
        be.free()
        tm("steps")
        for _ in range(8):
            Xn = []
            for x, d in zip(X, dX):
                t = d * ap
                t += x
                herm_(t)
                Xn.append(t)
            Xc_next = [chol_or_none(be, x) for x in Xn]
            if all(c is not None for c in Xc_next):
                break
            Xc_next = None
            ap *= 0.7
        for _ in range(8):
            Sn = pr.At(y + ad * dy)
            pr.sub_C(Sn)
            pr.add_R0(Sn, -theta * (1.0 - ad) * ra, -theta * (1.0 - ad) * rb)
            Sc_next = [chol_or_none(be, s_) for s_ in Sn]
            if all(c is not None for c in Sc_next):
                break
            Sc_next = None
            ad *= 0.7
        X, S = Xn, Sn
        y = y + ad * dy
        theta *= 1.0 - ad
        del dX, dS
        be.free()
        tm("update")
        rec.update(sigma=sigma, ap=ap, ad=ad, iter_s=round(time.time() - ti, 2), phase_s=tm.t,
                   lanczos=be.lanczos_log, **tm.mem())
        if be.device == "gpu":
            rec["pool_gb"] = round(xp.get_default_memory_pool().total_bytes() / 1e9, 1)
        if on_iter:
            on_iter(it, y)
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            rec["stop"] = "stalled"
            break
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, y, hist


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--device", choices=["gpu", "cpu"], default="gpu")
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ptol", type=float, default=1e-8)
    ap.add_argument("--dstall", type=float, default=0.0)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--mp-gap", type=float, default=0.0,
                    help="direction GEMMs in complex64 on TF32 tensor cores, and K-product FFTs in complex64, "
                         "while the relative gap is above this (0: never)")
    ap.add_argument("--schur-host", action="store_true",
                    help="keep the Schur factor in host RAM and solve with it on the CPU")
    ap.add_argument("--lowmem", action="store_true",
                    help="recompute the Cholesky factors of X and S and the product K W where needed instead of keeping them")
    ap.add_argument("--gop", choices=["fft", "dense"], default="fft",
                    help="K products by FFT plus a low-rank remainder (fft) or by GEMM against the dense K")
    ap.add_argument("--lr-tol", type=float, default=1e-14,
                    help="low-rank remainder tail, relative to ||G||_F (--gop fft)")
    ap.add_argument("--fft-chunk", type=int, default=1024, help="columns per batched FFT (--gop fft)")
    ap.add_argument("--mirror", action="store_true",
                    help="solve the mirror-reduced two-block problem (odd design rows, mirror-invariant instance)")
    ap.add_argument("--keep-from", type=int, default=0,
                    help="also save every dual iterate from this iteration on as y_itNNN.npy (NNN = trace record)")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    be = Backend(a.device)
    spec, G, E, g, chi = load_instance(a.spec, a.g)
    t0 = time.time()
    pr = Problem(be, G, E, g, chi, spec["rho_vac"], a.eps)
    kop = ToeplitzK(pr, G, tol=a.lr_tol, chunk=a.fft_chunk) if a.gop == "fft" else DenseK(pr)
    print(json.dumps(kop.info), flush=True)
    del G
    N = pr.N
    nz = spec["normalization"]
    prm = None
    if a.mirror:
        assert not (a.lowmem or a.schur_host or a.mp_gap), "--mirror supports the default options only"
        prm = MirrorProblem(pr, kop, gop=a.gop)
        pr.K = None
        be.free()
        print(json.dumps(prm.info), flush=True)

    def full_y(y):
        yh = be.asnumpy(y)
        return prm.full_y(yh) if prm is not None else yh

    def save_y(it, y):
        ys = sdpa_y(full_y(y), N, nz["kappa"], nz["w_re"], nz["w_im"])
        np.save(os.path.join(a.out, "y_last.npy"), ys)
        if a.keep_from and it + 1 >= a.keep_from:
            np.save(os.path.join(a.out, f"y_it{it + 1:03d}.npy"), ys)

    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        if prm is not None:
            X, y, hist = solve_mirror(prm, max_iter=a.max_iter, tol=a.tol, ptol=a.ptol, dstall=a.dstall, x0=a.x0,
                                      s0=a.s0, log=log, time_limit=a.time_limit, on_iter=save_y)
        else:
            X, y, hist = solve(pr, kop, max_iter=a.max_iter, tol=a.tol, ptol=a.ptol, dstall=a.dstall, x0=a.x0,
                               s0=a.s0, log=log, time_limit=a.time_limit, on_iter=save_y, lowmem=a.lowmem,
                               schur_host=a.schur_host, mp_gap=a.mp_gap)
    yh = full_y(y)
    ys = sdpa_y(yh, N, nz["kappa"], nz["w_re"], nz["w_im"])
    np.save(os.path.join(a.out, "y.npy"), ys)
    sc = spec["sense"]
    trX = sum(float(be.xp.real(be.xp.trace(x))) for x in (X if prm is not None else [X]))
    res = dict(spec=os.path.abspath(a.spec), device=a.device, N=N, eps=a.eps, iters=len(hist), **kop.info,
               wall_s=round(time.time() - t0, 1), final=hist[-1],
               eta_dual_raw=sc["offset"] + sc["scale"] * float(yh[2 * N]),
               eta_primal=sc["offset"] + sc["scale"] * (prm or pr).obj_F0(X), trace_X=trX, mirror=bool(prm),
               y_sha256=hashlib.sha256(open(os.path.join(a.out, "y.npy"), "rb").read()).hexdigest(),
               env=env_info(be))
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
