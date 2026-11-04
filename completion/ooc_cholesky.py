"""Out-of-core tiled Cholesky of a dense SPD matrix held in host memory.

The lower triangle lives in host memory as tile-column panels: panel j holds rows
t_j..m of columns t_j..t_{j+1}, column-major (pinned on the GPU path). Nothing m × m
is ever on the device.

Factor (left-looking by super-panels). Consecutive panels k0..k1 form a super-panel P,
as wide as the device budget allows for its height m - t_k0. P is uploaded, then every
factored panel to its left streams through the device in row chunks (double-buffered on
a copy stream) and updates P with one SYRK on P's top W × W block and GEMMs below it.
P is then factored in core tile column by tile column (POTRF, TRSM, SYRK and GEMM on
the rest of P), and each finished panel goes back to the host on a second copy stream
while the next one is factored. Host-to-device traffic is about 8 m³ / (6 W) bytes for
m³ / 3 flops, so the intensity is W / 4 flops per byte.

Solve. Forward and backward sweeps over the panels. Panels of the last super-panel stay
on the device after the factorization, and `cache_gb` more are kept from the first sweep;
the rest stream ("device") or are applied by the host BLAS in place ("hybrid").

The same code runs on numpy (device buffers are separate numpy arrays, streams and events
are no-ops), so the algorithm is tested on the CPU with tiny tiles:
    completion/run.sh completion/check_ooc.py
The time model of a placement:
    completion/run.sh completion/ooc_cholesky.py model --N 80601 --block 2048 --device-gb 60
"""

from __future__ import annotations

import argparse
import json
import time
from typing import NamedTuple

import numpy as np

F8 = 8


def schur_bounds(N, b):
    """Tile bounds of the completion IPM's Schur matrix (2N+1 rows) for build blocks of b
    pixels: Re tiles [j0, j0+b), Im tiles [N+j0, N+j0+b), the last Im tile also holding row 2N."""
    re = list(range(0, N, b))
    return np.array(re + [N + j for j in re] + [2 * N + 1], dtype=np.int64)


def uniform_bounds(m, T):
    return np.array(list(range(0, m, T)) + [m], dtype=np.int64)


def zero_upper_head(a):
    """Zero the strict upper triangle of the top w × w block of an (r, w) panel."""
    w = a.shape[1]
    xp = np if isinstance(a, np.ndarray) else __import__("cupy")
    a[:w, :w] = xp.tril(a[:w, :w])


class Mat(NamedTuple):
    """A column-major view: element (r, c) is buf[off + c * ld + r]."""
    buf: object
    off: int
    ld: int
    rows: int
    cols: int

    def sub(self, r0, c0, rows, cols):
        return Mat(self.buf, self.off + c0 * self.ld + r0, self.ld, rows, cols)


# ---- backends -------------------------------------------------------------------------

class NumpyBackend:
    """Device = separate numpy buffers; streams and events are no-ops."""
    name = "cpu"

    def __init__(self):
        import scipy.linalg as sla
        import scipy.linalg.lapack as lapack
        self.sla, self.lapack = sla, lapack

    def host_empty(self, n):
        return np.empty(n)

    def alloc(self, n):
        return np.empty(max(n, 1))

    def free(self, buf):
        pass

    def view(self, M):
        return np.lib.stride_tricks.as_strided(M.buf[M.off:], shape=(M.rows, M.cols), strides=(F8, M.ld * F8))

    def stream(self):
        return None

    def record(self, s):
        return None

    def wait(self, s, ev):
        pass

    def sync(self, s=None):
        pass

    def copy(self, dst, src, s):
        assert (dst.rows, dst.cols) == (src.rows, src.cols)
        self.view(dst)[...] = self.view(src)

    def zero(self, M, s):
        self.view(M)[...] = 0.0

    def gemm(self, C, A, B, ta, tb, alpha, beta, s):
        a = self.view(A).T if ta == "T" else self.view(A)
        b = self.view(B).T if tb == "T" else self.view(B)
        c = self.view(C)
        if beta != 1.0:
            c *= beta
        c += alpha * (a @ b)

    def syrk_lower(self, C, A, alpha, s):
        a = self.view(A)
        self.view(C)[...] += alpha * np.tril(a @ a.T)

    def potrf(self, A, s):
        c, info = self.lapack.dpotrf(np.array(self.view(A)), lower=1, clean=1)
        if info != 0:
            return False
        self.view(A)[...] = c
        return True

    def ok(self, tokens):
        return all(tokens)

    def trsm_right_lower_t(self, B, L, s):
        b = self.view(B)
        b[...] = self.sla.solve_triangular(self.view(L), b.T, lower=True, check_finite=False).T

    def trsm_left(self, L, B, trans, s):
        b = self.view(B)
        b[...] = self.sla.solve_triangular(self.view(L), b, lower=True, trans="T" if trans else "N", check_finite=False)

    def to_device(self, a):
        return np.array(a, order="F")

    def after_current(self, s):
        pass

    def reset(self):
        pass

    def to_host(self, a):
        return np.asarray(a)


class CupyBackend:
    """cuBLAS/cuSOLVER on raw pointers, cudaMemcpy2DAsync between pinned host panels and
    column-major device buffers.

    CuPy's library wrappers bind the handle to CuPy's current stream on every call, so each
    call runs inside `with s:` to land on stream s."""
    name = "gpu"

    def __init__(self):
        import cupy as cp
        from cupy_backends.cuda.libs import cublas, cusolver
        self.cp, self.cublas, self.cusolver = cp, cublas, cusolver
        self.hb = cp.cuda.device.get_cublas_handle()
        self.hs = cp.cuda.device.get_cusolver_handle()
        self.one, self.minus_one, self.zero_ = np.array(1.0), np.array(-1.0), np.array(0.0)
        self.pending = []

    def host_empty(self, n):
        mem = self.cp.cuda.alloc_pinned_memory(max(n, 1) * F8)
        return np.frombuffer(mem, np.float64, max(n, 1))

    def alloc(self, n):
        return self.cp.empty(max(n, 1), dtype=self.cp.float64)

    def free(self, buf):
        pass

    def ptr(self, M):
        base = M.buf.ctypes.data if isinstance(M.buf, np.ndarray) else M.buf.data.ptr
        return base + M.off * F8

    def stream(self):
        return self.cp.cuda.Stream(non_blocking=True)

    def record(self, s):
        ev = self.cp.cuda.Event(block=False, disable_timing=True)
        ev.record(s)
        return ev

    def wait(self, s, ev):
        if ev is not None:
            s.wait_event(ev)

    def sync(self, s=None):
        (s or self.cp.cuda.get_current_stream()).synchronize()

    def copy(self, dst, src, s):
        assert (dst.rows, dst.cols) == (src.rows, src.cols)
        if dst.rows == 0 or dst.cols == 0:
            return
        self.cp.cuda.runtime.memcpy2DAsync(self.ptr(dst), dst.ld * F8, self.ptr(src), src.ld * F8,
                                           src.rows * F8, src.cols, 4, s.ptr)   # cudaMemcpyDefault

    def zero(self, M, s):
        if M.rows and M.cols:
            cp = self.cp
            v = cp.ndarray((M.rows, M.cols), cp.float64, M.buf.data + M.off * F8, strides=(F8, M.ld * F8))
            with s:
                v.fill(0.0)

    def after_current(self, s):
        """Order stream s after the work queued so far on cupy's current stream."""
        s.wait_event(self.record(self.cp.cuda.get_current_stream()))

    def reset(self):
        cur = self.cp.cuda.get_current_stream().ptr
        self.cublas.setStream(self.hb, cur)
        self.cusolver.setStream(self.hs, cur)

    def _b(self):
        self.cublas.setPointerMode(self.hb, self.cublas.CUBLAS_POINTER_MODE_HOST)
        return self.hb

    def gemm(self, C, A, B, ta, tb, alpha, beta, s):
        cb = self.cublas
        k = A.cols if ta == "N" else A.rows
        if C.rows == 0 or C.cols == 0 or k == 0:
            return
        al, be = np.array(alpha), np.array(beta)
        with s:
            cb.dgemm(self._b(), cb.CUBLAS_OP_N if ta == "N" else cb.CUBLAS_OP_T,
                     cb.CUBLAS_OP_N if tb == "N" else cb.CUBLAS_OP_T, C.rows, C.cols, k,
                     al.ctypes.data, self.ptr(A), A.ld, self.ptr(B), B.ld, be.ctypes.data, self.ptr(C), C.ld)

    def syrk_lower(self, C, A, alpha, s):
        cb = self.cublas
        al = np.array(alpha)
        with s:
            cb.dsyrk(self._b(), cb.CUBLAS_FILL_MODE_LOWER, cb.CUBLAS_OP_N, C.rows, A.cols,
                     al.ctypes.data, self.ptr(A), A.ld, self.one.ctypes.data, self.ptr(C), C.ld)

    def potrf(self, A, s):
        cs, cp = self.cusolver, self.cp
        lo = self.cublas.CUBLAS_FILL_MODE_LOWER
        with s:
            lwork = cs.dpotrf_bufferSize(self.hs, lo, A.rows, self.ptr(A), A.ld)
            work = cp.empty(max(lwork, 1), dtype=cp.float64)
            info = cp.zeros(1, dtype=cp.int32)
            cs.dpotrf(self.hs, lo, A.rows, self.ptr(A), A.ld, work.data.ptr, lwork, info.data.ptr)
        self.pending.append(work)                   # freed after the next ok()
        return info

    def ok(self, tokens):
        self.cp.cuda.Device().synchronize()
        self.pending = []
        return all(int(t.get()[0]) == 0 for t in tokens)

    def trsm_right_lower_t(self, B, L, s):
        cb = self.cublas
        if B.rows == 0:
            return
        with s:
            cb.dtrsm(self._b(), cb.CUBLAS_SIDE_RIGHT, cb.CUBLAS_FILL_MODE_LOWER, cb.CUBLAS_OP_T,
                     cb.CUBLAS_DIAG_NON_UNIT, B.rows, B.cols, self.one.ctypes.data, self.ptr(L), L.ld,
                     self.ptr(B), B.ld)

    def trsm_left(self, L, B, trans, s):
        cb = self.cublas
        with s:
            cb.dtrsm(self._b(), cb.CUBLAS_SIDE_LEFT, cb.CUBLAS_FILL_MODE_LOWER,
                     cb.CUBLAS_OP_T if trans else cb.CUBLAS_OP_N, cb.CUBLAS_DIAG_NON_UNIT, B.rows, B.cols,
                     self.one.ctypes.data, self.ptr(L), L.ld, self.ptr(B), B.ld)

    def to_device(self, a):
        return self.cp.asarray(a, order="F")

    def to_host(self, a):
        return a.get()


def make_backend(name):
    return CupyBackend() if name == "gpu" else NumpyBackend()


# ---- planning ---------------------------------------------------------------------------

def superpanels(bounds, budget, chunk_rows):
    """Greedy super-panels [(k0, k1)]: the widest run of panels whose P buffer, two head
    buffers and two chunk buffers fit `budget` bytes."""
    t = [int(v) for v in bounds]
    m, p = t[-1], len(t) - 1
    wmax = max(t[j + 1] - t[j] for j in range(p))
    out, k0 = [], 0
    while k0 < p:
        rows = m - t[k0]

        def need(k1):
            W = t[k1] - t[k0]
            left = 2 * W * wmax + 2 * min(chunk_rows, max(rows - W, 0)) * wmax if k0 else 0
            return F8 * (rows * W + left)

        if need(k0 + 1) > budget:
            raise MemoryError(f"panel {k0} ({rows} x {t[k0 + 1] - t[k0]}) does not fit {budget / 1e9:.2f} GB")
        k1 = k0 + 1
        while k1 < p and need(k1 + 1) <= budget:
            k1 += 1
        out.append((k0, k1))
        k0 = k1
    return out


def plan_counts(bounds, budget, chunk_rows):
    """Flops and bytes per super-panel of the factorization."""
    t = [int(v) for v in bounds]
    m = t[-1]
    out = []
    for k0, k1 in superpanels(bounds, budget, chunk_rows):
        g0, W = t[k0], t[k1] - t[k0]
        rows = m - g0
        own = sum((m - t[j]) * (t[j + 1] - t[j]) for j in range(k0, k1))
        left_bytes = F8 * rows * g0                                 # every left panel's rows g0..m
        left_flops = (W * W + 2.0 * (rows - W) * W) * g0            # SYRK + GEMMs
        core_flops = W ** 3 / 3.0 + (rows - W) * W * W              # POTRF + TRSM + inner updates
        out.append(dict(k0=k0, k1=k1, rows=rows, W=W, up_own=F8 * own, up_left=left_bytes, down=F8 * own,
                        flops=left_flops + core_flops, P_bytes=F8 * rows * W))
    return out


# ---- the tiled matrix -------------------------------------------------------------------

class TiledSPD:
    """Lower triangle of an SPD matrix in host tile-column panels; factor() in place, solve()."""

    def __init__(self, bounds, backend="cpu", device_gb=40.0, cache_gb=0.0, chunk_rows=8192, solve="device"):
        self.bounds = np.asarray(bounds, dtype=np.int64)
        self.t = [int(v) for v in self.bounds]
        self.m, self.p = self.t[-1], len(self.t) - 1
        self.w = [self.t[j + 1] - self.t[j] for j in range(self.p)]
        self.be = make_backend(backend) if isinstance(backend, str) else backend
        self.budget = int(device_gb * 1e9)
        self.cache_budget = int(cache_gb * 1e9)
        self.chunk_rows = int(chunk_rows)
        self.solve_mode = solve
        self.panels = [self.be.host_empty((self.m - self.t[j]) * self.w[j]) for j in range(self.p)]
        self.cache, self.keep = {}, []
        self.factored = False
        self.stats = {}
        self._s = None
        self._pending = []

    def host_bytes(self):
        return sum(a.nbytes for a in self.panels)

    def pmat(self, j):
        lj = self.m - self.t[j]
        return Mat(self.panels[j], 0, lj, lj, self.w[j])

    def streams(self):
        if self._s is None:
            self._s = (self.be.stream(), self.be.stream(), self.be.stream())   # compute, h2d, d2h
        return self._s

    def release_device(self):
        """Drop the device copies kept for solves (before the next build needs the memory)."""
        self.cache, self.keep = {}, []
        self.factored = False

    # ---- writing -----------------------------------------------------------------------
    def put_panel(self, j, a):
        """Copy panel j from an (m - t_j, w_j) column-major array on the backend's device.
        The copy is asynchronous on the GPU; `a` is held until it completes."""
        lj = self.m - self.t[j]
        assert a.shape == (lj, self.w[j]), (j, a.shape, (lj, self.w[j]))
        if self.be.name == "cpu":
            self.be.view(self.pmat(j))[...] = a
            return
        cp = self.be.cp
        _, _, d2h = self.streams()
        a = cp.asfortranarray(a)
        self.be.wait(d2h, self.be.record(cp.cuda.get_current_stream()))
        self.be.copy(self.pmat(j), Mat(a.ravel(order="K"), 0, lj, lj, self.w[j]), d2h)
        self._pending.append((self.be.record(d2h), a))
        while len(self._pending) > 2:
            ev, _ = self._pending.pop(0)
            ev.synchronize()

    def sync(self):
        for ev, _ in self._pending:
            ev.synchronize()
        self._pending = []

    @classmethod
    def from_dense(cls, M, bounds, **kw):
        st = cls(bounds, **kw)
        for j in range(st.p):
            a = np.array(M[st.t[j]:, st.t[j]:st.t[j + 1]], order="F")
            zero_upper_head(a)
            st.put_panel(j, st.be.to_device(a) if st.be.name == "gpu" else a)
        st.sync()
        return st

    def lower_dense(self):
        L = np.zeros((self.m, self.m))
        for j in range(self.p):
            L[self.t[j]:, self.t[j]:self.t[j + 1]] = np.asarray(self.be.view(self.pmat(j))) if self.be.name == "cpu" \
                else self.panels[j].reshape(self.w[j], -1).T
        return L

    # ---- factorization -----------------------------------------------------------------
    def factor(self):
        """Cholesky in place. False when a diagonal tile is not positive definite (the
        matrix is then partly overwritten)."""
        be, t, m, w = self.be, self.t, self.m, self.w
        self.release_device()
        comp, h2d, d2h = self.streams()
        if be.name == "gpu":
            be.cp.get_default_memory_pool().free_all_blocks()
        # Device buffers come from the pool of CuPy's current stream; order the copy and
        # compute streams after its queued work before reusing them.
        be.after_current(h2d)
        be.after_current(comp)
        sps =superpanels(self.bounds, self.budget, self.chunk_rows)
        st = dict(superpanels=len(sps), widths=[t[k1] - t[k0] for k0, k1 in sps], h2d_gb=0.0, d2h_gb=0.0,
                  gflop=0.0, factor_s=0.0)
        t0 = time.time()
        for si, (k0, k1) in enumerate(sps):
            g0, W = t[k0], t[k1] - t[k0]
            rows = m - g0
            P = be.alloc(rows * W)
            PM = Mat(P, 0, rows, rows, W)
            for j in range(k0, k1):
                c = t[j] - g0
                if c:
                    be.zero(PM.sub(0, c, c, w[j]), h2d)
                be.copy(PM.sub(c, c, m - t[j], w[j]), self.pmat(j), h2d)
                st["h2d_gb"] += F8 * (m - t[j]) * w[j] / 1e9
            be.wait(comp, be.record(h2d))
            if k0:
                self._left_updates(PM, k0, W, rows, comp, h2d, st)
            tokens = []
            for j in range(k0, k1):
                c, wj = t[j] - g0, w[j]
                D = PM.sub(c, c, wj, wj)
                tok = be.potrf(D, comp)
                if be.name == "cpu" and not tok:
                    return False
                tokens.append(tok)
                below = rows - c - wj
                if below:
                    B = PM.sub(c + wj, c, below, wj)
                    be.trsm_right_lower_t(B, D, comp)
                    rem = W - c - wj
                    if rem:
                        be.syrk_lower(PM.sub(c + wj, c + wj, rem, rem), B.sub(0, 0, rem, wj), -1.0, comp)
                        if below > rem:
                            be.gemm(PM.sub(c + wj + rem, c + wj, below - rem, rem), B.sub(rem, 0, below - rem, wj),
                                    B.sub(0, 0, rem, wj), "N", "T", -1.0, 1.0, comp)
                st["gflop"] += (wj ** 3 / 3 + below * wj * wj + (W - c - wj) * wj * (2 * below - (W - c - wj))) / 1e9
                be.wait(d2h, be.record(comp))
                be.copy(self.pmat(j), PM.sub(c, c, m - t[j], wj), d2h)
                st["d2h_gb"] += F8 * (m - t[j]) * wj / 1e9
            if not be.ok(tokens):
                be.sync(d2h)
                be.reset()
                st["factor_s"] = time.time() - t0
                self.stats = st
                return False
            be.sync(d2h)
            if si == len(sps) - 1 and F8 * rows * W <= max(self.cache_budget, self.budget):
                self.keep = [P]
                for j in range(k0, k1):
                    c = t[j] - g0
                    self.cache[j] = PM.sub(c, c, m - t[j], w[j])
            else:
                del P, PM
        be.sync(comp)
        be.reset()
        st["factor_s"] = time.time() - t0
        self.stats = st
        self.factored = True
        self._plan_cache()
        return True

    def _left_updates(self, PM, k0, W, rows, comp, h2d, st):
        """P -= L[g0:, :g0] L[g0:g0+W, :g0]^T, streaming each factored panel left of P."""
        be, t, m, w = self.be, self.t, self.m, self.w
        g0 = t[k0]
        wmax = max(w[:k0])
        ch = min(self.chunk_rows, rows - W)
        H = [be.alloc(W * wmax) for _ in range(2)]
        C = [be.alloc(ch * wmax) for _ in range(2)] if ch > 0 else []
        hfree, cfree, ci = [None, None], [None, None], 0
        for j in range(k0):
            wj, base = w[j], g0 - t[j]
            Lj = self.pmat(j)
            s = j % 2
            be.wait(h2d, hfree[s])
            Hm = Mat(H[s], 0, W, W, wj)
            be.copy(Hm, Lj.sub(base, 0, W, wj), h2d)
            be.wait(comp, be.record(h2d))
            be.syrk_lower(PM.sub(0, 0, W, W), Hm, -1.0, comp)
            st["h2d_gb"] += F8 * W * wj / 1e9
            st["gflop"] += W * W * wj / 1e9
            for r in range(W, rows, max(ch, 1)):
                nr = min(ch, rows - r)
                cs = ci % 2
                ci += 1
                be.wait(h2d, cfree[cs])
                Cm = Mat(C[cs], 0, ch, nr, wj)
                be.copy(Cm, Lj.sub(base + r, 0, nr, wj), h2d)
                be.wait(comp, be.record(h2d))
                be.gemm(PM.sub(r, 0, nr, W), Cm, Hm, "N", "T", -1.0, 1.0, comp)
                cfree[cs] = be.record(comp)
                st["h2d_gb"] += F8 * nr * wj / 1e9
                st["gflop"] += 2.0 * nr * W * wj / 1e9
            hfree[s] = be.record(comp)
        be.sync(comp)

    def _plan_cache(self):
        """Panels to keep on the device from the first sweep: the ones just left of the
        kept super-panel, while cache_gb lasts."""
        used = sum(F8 * self.cache[j].rows * self.cache[j].cols for j in self.cache)
        self.extra = set()
        j = min(self.cache) - 1 if self.cache else self.p - 1
        while j >= 0 and self.solve_mode == "device":
            sz = F8 * (self.m - self.t[j]) * self.w[j]
            if used + sz > self.cache_budget:
                break
            self.extra.add(j)
            used += sz
            j -= 1

    # ---- solves -------------------------------------------------------------------------
    def solve(self, r):
        """M⁻¹ r for host r of shape (m,) or (m, k); returns a host array of r's shape."""
        assert self.factored
        be, m = self.be, self.m
        r = np.asarray(r, dtype=np.float64)
        R = np.array(r.reshape(m, -1), order="F")
        k = R.shape[1]
        t0 = time.time()
        if self.solve_mode == "hybrid":
            dev = sorted(self.cache)
            q = dev[0] if dev else self.p
            hostb = NumpyBackend()
            Zh = Mat(R.ravel(order="F"), 0, m, m, k)
            for j in range(q):
                self._fwd(hostb, j, Mat(self.panels[j], 0, m - self.t[j], m - self.t[j], self.w[j]), Zh, None)
            R = np.asarray(hostb.view(Zh)).copy(order="F")
            if dev:
                zd = be.to_device(R)
                Zd = Mat(zd.ravel(order="K"), 0, m, m, k)
                comp = self.streams()[0]
                be.after_current(comp)
                for j in dev:
                    self._fwd(be, j, self.cache[j], Zd, comp)
                for j in reversed(dev):
                    self._bwd(be, j, self.cache[j], Zd, comp)
                be.sync(comp)
                R = np.array(be.to_host(zd), order="F")
            Zh = Mat(R.ravel(order="F"), 0, m, m, k)
            for j in reversed(range(q)):
                self._bwd(hostb, j, Mat(self.panels[j], 0, m - self.t[j], m - self.t[j], self.w[j]), Zh, None)
            out = np.asarray(hostb.view(Zh))
        else:
            comp, h2d, _ = self.streams()
            zd = be.to_device(R)
            Zd = Mat(zd.ravel(order="K"), 0, m, m, k)
            be.after_current(comp)
            be.after_current(h2d)
            for j, L in self._sweep(range(self.p), comp, h2d):
                self._fwd(be, j, L, Zd, comp)
            for j, L in self._sweep(reversed(range(self.p)), comp, h2d):
                self._bwd(be, j, L, Zd, comp)
            be.sync(comp)
            be.reset()
            out = be.to_host(zd)
        self.stats["solve_s"] = self.stats.get("solve_s", 0.0) + time.time() - t0
        self.stats["solves"] = self.stats.get("solves", 0) + 1
        return np.asarray(out).reshape(r.shape)

    def _fwd(self, be, j, L, Z, s):
        wj, t = self.w[j], self.t[j]
        Zj = Z.sub(t, 0, wj, Z.cols)
        be.trsm_left(L.sub(0, 0, wj, wj), Zj, False, s)
        below = L.rows - wj
        if below:
            be.gemm(Z.sub(t + wj, 0, below, Z.cols), L.sub(wj, 0, below, wj), Zj, "N", "N", -1.0, 1.0, s)

    def _bwd(self, be, j, L, Z, s):
        wj, t = self.w[j], self.t[j]
        Zj = Z.sub(t, 0, wj, Z.cols)
        below = L.rows - wj
        if below:
            be.gemm(Zj, L.sub(wj, 0, below, wj), Z.sub(t + wj, 0, below, Z.cols), "T", "N", -1.0, 1.0, s)
        be.trsm_left(L.sub(0, 0, wj, wj), Zj, True, s)

    def _sweep(self, order, comp, h2d):
        """Yield (j, device Mat of panel j) in `order`: cached panels as they are, the others
        through two stream buffers with the next copy in flight. Panels in self.extra are
        copied to their own buffers and cached."""
        be, m, t, w = self.be, self.m, self.t, self.w
        order = list(order)
        nc = [j for j in order if j not in self.cache]
        size = max([(m - t[j]) * w[j] for j in nc], default=0)
        bufs = [be.alloc(size) for _ in range(2)] if nc else []
        free, ready = [None, None], {}

        def issue(i):
            j = nc[i]
            s = i % 2
            lj = m - t[j]
            be.wait(h2d, free[s])
            dst = Mat(bufs[s], 0, lj, lj, w[j])
            be.copy(dst, self.pmat(j), h2d)
            ready[j] = (be.record(h2d), dst)
            self.stats["solve_h2d_gb"] = self.stats.get("solve_h2d_gb", 0.0) + F8 * lj * w[j] / 1e9

        for i in range(min(2, len(nc))):
            issue(i)
        i = 0
        for j in order:
            if j in self.cache:
                yield j, self.cache[j]
                continue
            ev, L = ready.pop(j)
            be.wait(comp, ev)
            if j in self.extra:
                keep = be.alloc(L.rows * L.cols)
                K = Mat(keep, 0, L.rows, L.rows, L.cols)
                be.copy(K, L, comp)
                self.keep.append(keep)
                self.cache[j] = K
                L = K
            yield j, L
            free[i % 2] = be.record(comp)
            if i + 2 < len(nc):
                issue(i + 2)
            i += 1
        be.sync(comp)                                   # the stream buffers are freed on return


# ---- time model -----------------------------------------------------------------------------

def model(bounds, device_gb, chunk_rows, tflops, bw_gbs, cache_gb, solve_mode="device", host_bw_gbs=50.0):
    """Seconds for one factorization and one solve. Each super-panel: its own upload, then
    max(left-update GEMMs, left-panel stream), then max(in-core factor, download)."""
    t = [int(v) for v in bounds]
    m = t[-1]
    rows_ = plan_counts(bounds, int(device_gb * 1e9), chunk_rows)
    F, bw = tflops * 1e12, bw_gbs * 1e9
    tot, per = 0.0, []
    for r in rows_:
        k0, W, rows = r["k0"], r["W"], r["rows"]
        g0 = t[k0]
        left_fl = (W * W + 2.0 * (rows - W) * W) * g0
        core_fl = r["flops"] - left_fl
        s = r["up_own"] / bw + max(left_fl / F, r["up_left"] / bw) + max(core_fl / F, r["down"] / bw)
        per.append(dict(W=W, rows=rows, s=round(s, 2), gflop=round(r["flops"] / 1e9), up_gb=round((r["up_own"] + r["up_left"]) / 1e9, 1),
                        down_gb=round(r["down"] / 1e9, 1)))
        tot += s
    L_bytes = F8 * sum((m - t[j]) * (t[j + 1] - t[j]) for j in range(len(t) - 1))
    last = rows_[-1]
    kept = F8 * sum((m - t[j]) * (t[j + 1] - t[j]) for j in range(last["k0"], last["k1"]))
    resident = min(L_bytes, kept + cache_gb * 1e9)
    streamed = L_bytes - resident
    solve_s = 2 * streamed / (bw if solve_mode == "device" else host_bw_gbs * 1e9)
    return dict(m=m, L_gb=round(L_bytes / 1e9, 1), flops_pf=round(m ** 3 / 3 / 1e15, 3),
                incore_s=round(m ** 3 / 3 / F, 1), factor_s=round(tot, 1), superpanels=per,
                resident_gb=round(resident / 1e9, 1), solve_s=round(solve_s, 2),
                h2d_gb=round(sum(r["up_own"] + r["up_left"] for r in rows_) / 1e9, 1))


# ---- benchmark --------------------------------------------------------------------------------

def kac_inverse_apply(rho, b):
    """K⁻¹ b for the Kac matrix K_ij = rho^|i-j|; K⁻¹ is tridiagonal."""
    b = np.asarray(b, dtype=np.float64)
    d = np.full(b.shape[0], 1 + rho * rho)
    d[0] = d[-1] = 1.0
    x = d[:, None] * b.reshape(b.shape[0], -1)
    bb = b.reshape(b.shape[0], -1)
    x[1:] -= rho * bb[:-1]
    x[:-1] -= rho * bb[1:]
    return (x / (1 - rho * rho)).reshape(b.shape)


def bench(m, tile, backend, device_gb, cache_gb, chunk_rows, solve, rho, solves, incore, out):
    """Factor and solve the m x m Kac matrix out of core; check solves against its exact inverse."""
    rec = dict(m=m, tile=tile, backend=backend, device_gb=device_gb, cache_gb=cache_gb, chunk_rows=chunk_rows,
               solve=solve, rho=rho)
    t0 = time.time()
    st = TiledSPD(uniform_bounds(m, tile), backend=backend, device_gb=device_gb, cache_gb=cache_gb,
                  chunk_rows=chunk_rows, solve=solve)
    rec["alloc_s"] = round(time.time() - t0, 2)
    rec["host_gb"] = round(st.host_bytes() / 1e9, 2)
    xp = np if backend == "cpu" else st.be.cp
    t0 = time.time()
    lr = np.log(rho)
    for j in range(st.p):
        i = xp.arange(st.t[j], m, dtype=xp.float64)[:, None]
        c = xp.arange(st.t[j], st.t[j + 1], dtype=xp.float64)[None, :]
        a = xp.asfortranarray(xp.exp(xp.abs(i - c) * lr))
        zero_upper_head(a)
        st.put_panel(j, a)
        del a
    st.sync()
    rec["fill_s"] = round(time.time() - t0, 2)
    if backend == "gpu":
        xp.get_default_memory_pool().free_all_blocks()
    ok = st.factor()
    rec.update(factored=ok, **{k: (round(v, 3) if isinstance(v, float) else v) for k, v in st.stats.items()})
    rec["factor_tflops"] = round(m ** 3 / 3 / st.stats["factor_s"] / 1e12, 2)
    rng = np.random.default_rng(0)
    times, errs = [], []
    for _ in range(solves):
        b = rng.standard_normal(m)
        t1 = time.time()
        x = st.solve(b)
        times.append(round(time.time() - t1, 3))
        xr = kac_inverse_apply(rho, b)
        errs.append(float(np.abs(x - xr).max() / np.abs(xr).max()))
    rec.update(solve_s=times, solve_err=errs, cached_gb=round(sum(F8 * c.rows * c.cols for c in st.cache.values()) / 1e9, 2))
    if incore and backend == "gpu":
        cp = xp
        st.release_device()
        del st
        cp.get_default_memory_pool().free_all_blocks()
        A = cp.empty((m, m), dtype=cp.float64)
        for r0 in range(0, m, tile):
            i = cp.arange(r0, min(m, r0 + tile), dtype=cp.float64)[:, None]
            A[r0:r0 + i.shape[0]] = cp.exp(cp.abs(i - cp.arange(m, dtype=cp.float64)[None, :]) * lr)
        be = CupyBackend()
        s = be.stream()
        cp.cuda.Device().synchronize()
        t1 = time.time()
        tok = be.potrf(Mat(A.ravel(), 0, m, m, m), s)
        good = be.ok([tok])
        rec["incore_potrf_s"] = round(time.time() - t1, 2)
        rec["incore_ok"] = good
        be.reset()
    elif incore:
        A = np.exp(np.abs(np.arange(m)[:, None] - np.arange(m)[None, :]) * lr)
        t1 = time.time()
        np.linalg.cholesky(A)
        rec["incore_potrf_s"] = round(time.time() - t1, 3)
    print(json.dumps(rec), flush=True)
    if out:
        with open(out, "a") as f:
            print(json.dumps(rec), file=f)
    return rec


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    mo = sub.add_parser("model", help="time model of one factorization and one solve")
    mo.add_argument("--N", type=int, required=True, help="pixels (orbits with --mirror); m = 2N + 1")
    mo.add_argument("--block", type=int, default=2048)
    mo.add_argument("--device-gb", type=float, default=60.0)
    mo.add_argument("--cache-gb", type=float, default=0.0)
    mo.add_argument("--chunk-rows", type=int, default=8192)
    mo.add_argument("--tflops", type=float, default=50.0)
    mo.add_argument("--bw", type=float, default=25.0, help="host-device GB/s per direction")
    mo.add_argument("--solve", default="device", choices=["device", "hybrid"])
    mo.add_argument("--host-bw", type=float, default=50.0, help="host memory GB/s for hybrid solves")
    be_ = sub.add_parser("bench", help="factor and solve an m x m Kac matrix; solves checked against its exact inverse")
    be_.add_argument("--m", type=int, required=True)
    be_.add_argument("--tile", type=int, default=2048)
    be_.add_argument("--backend", choices=["cpu", "gpu"], default="gpu")
    be_.add_argument("--device-gb", type=float, default=60.0)
    be_.add_argument("--cache-gb", type=float, default=0.0)
    be_.add_argument("--chunk-rows", type=int, default=8192)
    be_.add_argument("--solve", default="device", choices=["device", "hybrid"])
    be_.add_argument("--rho", type=float, default=0.99)
    be_.add_argument("--solves", type=int, default=3)
    be_.add_argument("--incore", action="store_true", help="also time an in-core potrf of the same matrix (must fit)")
    be_.add_argument("--out", help="append the JSON record to this file")
    a = ap.parse_args(argv)
    if a.cmd == "bench":
        bench(a.m, a.tile, a.backend, a.device_gb, a.cache_gb, a.chunk_rows, a.solve, a.rho, a.solves, a.incore, a.out)
    if a.cmd == "model":
        print(json.dumps(model(schur_bounds(a.N, a.block), a.device_gb, a.chunk_rows, a.tflops, a.bw, a.cache_gb,
                               a.solve, a.host_bw), indent=1))


if __name__ == "__main__":
    main()
