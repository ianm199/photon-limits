"""GPU backend for gcd/fast.py (--gpu): the same Problem and Dual arithmetic on CuPy arrays, with A(d)
factorized by cuDSS through nvmath-python's low-level bindings.

A(d) is Hermitian; its CSC arrays read as CSR describe conj(A), so cuDSS gets the CSR pattern of the
CPU Problem and the conjugated values. Two solver objects hold the two cached factorizations that
dolphindes keeps (the line search point and the point it came from).
"""
import os, time
from collections import OrderedDict
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import cupy as cp, cupyx.scipy.sparse as cps
import nvmath.bindings.cudss as cu

import fast
from fast import timed

PEN_CHUNK_BYTES = float(os.environ.get("GCD_PEN_CHUNK_GB", "2")) * 2**30

def dev_sparse(M):
    M = sp.csr_array(M)
    out = cps.csr_matrix((cp.asarray(M.data), cp.asarray(M.indices.astype(np.int32)),
                          cp.asarray(M.indptr.astype(np.int32))), shape=M.shape)
    return out


class GpuProblem:
    def __init__(self, pb):
        self.n, self.nnz = pb.n, pb.nnz
        self.A1, self.A2, self.A1H, self.A2H = (dev_sparse(M) for M in (pb.A1, pb.A2, pb.A1H, pb.A2H))
        self.s0, self.s1, self.c0 = cp.asarray(pb.s0), cp.asarray(pb.s1), pb.c0
        self.K = dev_sparse(pb.K)
        self.posD, self.R = cp.asarray(pb.posD), cp.asarray(pb.R)
        self.B, self.BH, self.wc = cp.asarray(pb.B), cp.asarray(pb.BH), pb.wc
        self.perm, self.a0 = cp.asarray(pb.perm), cp.asarray(pb.a0)
        self.indptr, self.indices = cp.asarray(pb.indptr), cp.asarray(pb.indices)

    def assemble_conj(self, d):
        """Values of conj(A(d)) in the CSR order of the pattern (CSC values of A(d))."""
        x = self.K @ d
        x[self.posD] += self.wc * (self.BH @ (d[self.R, None] * self.B))
        return cp.conj(self.a0 + 0.5 * (x + cp.conj(x[self.perm])))

    def S(self, d): return self.s0 + self.A2H @ (cp.conj(d) * self.s1)

    def allA(self, P, V):
        y, u = self.A2 @ V, self.A1H @ V
        m = V.shape[1]; k = P.shape[1]
        a = (P[:, :, None] * y[:, None, :]).reshape(self.n, k * m)
        b = (cp.conj(P)[:, :, None] * u[:, None, :]).reshape(self.n, k * m)
        return (0.5 * (self.A1 @ a + self.A2H @ b)).reshape(self.n, k, m)


class Slot:
    """One cuDSS factorization of the fixed CSR pattern, through nvmath's low-level cuDSS bindings
    (dense right-hand sides of any width per solve). The default is cuDSS's Hermitian LDL^H, and A counts
    as positive definite when its inertia has n positive eigenvalues: cuDSS's HPD Cholesky hangs on some
    indefinite A(d) at 7λ (gcd/cudss_hang.py reproduces one). With mtype="HPD" a non-positive minor
    (INFO) or a perturbed pivot (NPIVOTS) counts as not positive definite."""
    C_64F, R_32I = 5, 10

    def __init__(self, pb, mtype="HERMITIAN"):
        n, nnz = pb.n, pb.nnz
        self.mtype = mtype
        self.n = n
        self.indptr = cp.ascontiguousarray(pb.indptr.astype(cp.int32))
        self.indices = cp.ascontiguousarray(pb.indices.astype(cp.int32))
        self.vals = pb.assemble_conj(cp.ones(n, complex) * (1 + 0.37j))
        self.h = cu.create()
        self.cfg = cu.config_create()
        self.data = cu.data_create(self.h)
        self.A = cu.matrix_create_csr(n, n, nnz, self.indptr.data.ptr, 0, self.indices.data.ptr, self.vals.data.ptr,
                                      self.R_32I, self.R_32I, self.C_64F, int(getattr(cu.MatrixType, mtype)),
                                      int(cu.MatrixViewType.FULL), int(cu.IndexBase.ZERO))
        x, b = cp.zeros((n, 1), complex, order="F"), cp.zeros((n, 1), complex, order="F")
        X, Bm = self._dn(x), self._dn(b)
        cu.execute(self.h, int(cu.Phase.ANALYSIS), self.cfg, self.data, self.A, X, Bm)
        cp.cuda.Device().synchronize()
        cu.matrix_destroy(X); cu.matrix_destroy(Bm)
        self._x, self._b = x, b
        self._zero = np.zeros(1, np.int32)

    def _dn(self, M):
        return cu.matrix_create_dn(M.shape[0], M.shape[1], M.shape[0], M.data.ptr, self.C_64F, int(cu.Layout.COL_MAJOR))

    def _get_int(self, param):
        out = np.zeros(1, np.int32); sz = np.zeros(1, np.uint64)
        cu.data_get(self.h, self.data, int(param), out.ctypes.data, 4, sz.ctypes.data)
        return int(out[0])

    trace = None  # set to a file to log every cuDSS call (debugging hangs)
    dump = None  # set to a path to save the values of every matrix before it is factorized

    def _log(self, *a):
        if Slot.trace is not None:
            Slot.trace.write(" ".join(str(x) for x in a) + f" {time.time():.3f}\n"); Slot.trace.flush()

    def factor(self, data):
        # a nonzero INFO left by a failed factorization makes cuDSS skip the next one
        cu.data_set(self.h, self.data, int(cu.DataParam.INFO), self._zero.ctypes.data, 4)
        self._log("factor start", id(self), bool(cp.isfinite(data).all()))
        if Slot.dump is not None:
            cp.save(Slot.dump, data)
        self.vals[...] = data
        X, Bm = self._dn(self._x), self._dn(self._b)
        cu.execute(self.h, int(cu.Phase.FACTORIZATION), self.cfg, self.data, self.A, X, Bm)
        cp.cuda.Device().synchronize()
        self._log("factor end")
        cu.matrix_destroy(X); cu.matrix_destroy(Bm)
        if self.mtype == "HPD":
            return self._get_int(cu.DataParam.INFO) == 0 and self._get_int(cu.DataParam.NPIVOTS) == 0
        inertia = np.zeros(2, np.int32); sz = np.zeros(1, np.uint64)
        cu.data_get(self.h, self.data, int(cu.DataParam.INERTIA), inertia.ctypes.data, 8, sz.ctypes.data)
        return self._get_int(cu.DataParam.INFO) == 0 and int(inertia[0]) == self.n

    def solve(self, B):
        B = cp.asfortranarray(B.reshape(B.shape[0], -1).astype(complex))
        x = cp.empty_like(B, order="F")
        X, Bm = self._dn(x), self._dn(B)
        self._log("solve start", id(self), B.shape, bool(cp.isfinite(B).all()))
        cu.execute(self.h, int(cu.Phase.SOLVE), self.cfg, self.data, self.A, X, Bm)
        cp.cuda.Device().synchronize(); self._log("solve end")
        cu.matrix_destroy(X); cu.matrix_destroy(Bm)
        return x


class GpuDual(fast.Dual):
    xp = cp

    def __init__(self, prob):
        self.pb = prob
        self.slots = [Slot(prob), Slot(prob)]
        self.cache = OrderedDict()
        self.P = None

    def to_device(self, M): return dev_sparse(M)

    def set_P(self, P):
        self.P = cp.ascontiguousarray(P); self.cache.clear()

    def factor_at(self, lags):
        key = np.ascontiguousarray(lags, np.float64).tobytes()
        if key in self.cache:
            self.cache.move_to_end(key); return self.cache[key]
        used = {e[1] for e in self.cache.values()}
        if len(self.cache) >= 2:
            _, ev = self.cache.popitem(last=False); used.discard(ev[1])
        slot = next(i for i in range(2) if i not in used)
        d = self.P @ cp.asarray(lags)
        with timed("assemble"):
            data = self.pb.assemble_conj(d)
        with timed("factor"):
            ok = self.slots[slot].factor(data)
        if not ok:
            return None
        self.cache[key] = (None, slot, d)
        return self.cache[key]

    def solve(self, f, B):
        with timed("solve"):
            x = self.slots[f].solve(B)
            cp.cuda.Device().synchronize()
        return x.reshape(B.shape) if B.ndim == 1 else x

    def xstar(self, lags):
        _, f, d = self.factor_at(lags)
        S = self.pb.S(d)
        x = self.solve(f, S)
        return x, self.pb.c0 + float(cp.real(cp.vdot(x, S)))

    def __call__(self, lags, get_grad=False, get_hess=False, penalty_vectors=()):
        pb, P = self.pb, self.P
        ent = self.factor_at(lags)
        if ent is None:
            return np.inf, None, None, None
        _, f, d = ent
        S = pb.S(d)
        x = self.solve(f, S)
        val = pb.c0 + float(cp.real(cp.vdot(x, S)))
        grad = hess = None
        if get_grad or get_hess:
            with timed("grad"):
                y, u = pb.A2 @ x, pb.A1H @ x
                grad = cp.real((y * cp.conj(2 * pb.s1 - u)) @ P)
        if get_hess:
            with timed("hess"):
                Ft = -0.5 * (pb.A1 @ (P * y[:, None])) + pb.A2H @ (cp.conj(P) * (pb.s1 - 0.5 * u)[:, None])
            Z = self.solve(f, Ft)
            with timed("hess"):
                hess = 2 * cp.real(Ft.conj().T @ Z)
        if len(penalty_vectors):
            V = cp.column_stack(penalty_vectors).astype(complex)
            W = self.solve(f, V)
            val += float(cp.sum(cp.real(cp.conj(W) * V)))
            if get_grad or get_hess:
                with timed("grad"):
                    yp, up = pb.A2 @ W, pb.A1H @ W
                    grad = grad - cp.real(cp.einsum("jm,jk,jm->k", cp.conj(up), P, yp))
            if get_hess:
                # Penalty vectors go through in groups whose n x (k * group) block stays under
                # PEN_CHUNK_BYTES, so device memory does not grow with the number of penalty vectors.
                k = P.shape[1]
                g = max(1, int(PEN_CHUNK_BYTES // (16 * pb.n * k)))
                for j0 in range(0, W.shape[1], g):
                    Wj = W[:, j0:j0 + g]
                    with timed("hess"):
                        Fv = pb.allA(P, Wj).transpose(0, 2, 1).reshape(pb.n, -1)
                    Zv = self.solve(f, Fv)
                    with timed("hess"):
                        for jm in range(Wj.shape[1]):
                            sl = slice(jm * k, (jm + 1) * k)
                            hess = hess + 2 * cp.real(Fv[:, sl].conj().T @ Zv[:, sl])
                    del Fv, Zv
        return (val, None if grad is None else cp.asnumpy(grad), None if hess is None else cp.asnumpy(hess), x)

    def min_eig(self, lags):
        """dolphindes' _get_PSD_penalty: the eigenvector of A(lags) nearest 0. ARPACK on A^-1 first,
        capped at about 400 single-vector solves (warm-started from the previous call's vector); when
        the smallest eigenvalues cluster and it does not converge, block subspace iteration on A^-1
        (16 columns per solve) with Rayleigh-Ritz on A gives a vector in the near-null space."""
        _, f, d = self.factor_at(lags)
        sl, n = self.slots[f], self.pb.n
        prev = getattr(self, "_v_prev", None)
        with timed("eigsh"):
            inv = lambda b: cp.asnumpy(sl.solve(cp.asarray(b).reshape(n, 1)))[:, 0]
            op = spla.LinearOperator((n, n), matvec=inv, dtype=complex)
            v0 = cp.asnumpy(prev) if prev is not None else None
            try:
                w, v = spla.eigsh(op, k=1, which="LM", ncv=20, maxiter=20, v0=v0)
                v, th0 = cp.asarray(v[:, 0]), 1.0 / float(np.real(w[0]))
                self.eig_arpack = getattr(self, "eig_arpack", 0) + 1
            except spla.ArpackError:
                v, th0 = self._block_min_eig(sl, prev)
                self.eig_block = getattr(self, "eig_block", 0) + 1
            self._v_prev = v
        return v, th0

    def _block_min_eig(self, sl, prev):
        n = self.pb.n
        Ac = cps.csr_matrix((sl.vals, sl.indices, sl.indptr), shape=(n, n))  # conj(A)
        rng = cp.random.RandomState(1)
        V = rng.standard_normal((n, 16)) + 1j * rng.standard_normal((n, 16))
        if prev is not None:
            V[:, 0] = prev
        V, _ = cp.linalg.qr(V)
        th_prev = None
        for it in range(40):
            V, _ = cp.linalg.qr(sl.solve(V))
            AV = cp.conj(Ac @ cp.conj(V))
            T = V.conj().T @ AV
            th, U = cp.linalg.eigh(0.5 * (T + T.conj().T))
            th0 = float(th[0])
            if th_prev is not None and abs(th0 - th_prev) <= 1e-4 * abs(th0):
                break
            th_prev = th0
        v = V @ U[:, 0]
        return v / cp.linalg.norm(v), th0
