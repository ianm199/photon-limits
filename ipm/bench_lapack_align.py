"""Do the solver's factorizations, triangular solves and TF32 products lose speed to an odd
leading dimension, as ZGEMM does at n = 14401? Each kernel runs on a contiguous n x n
buffer (ld = n) and on the same matrix inside a buffer with rows padded to a multiple of 64.

  bench_lapack_align.py [--n 14401] [--reps 3]

Kernels: zpotrf (X, S factors), zpotri (W = S^-1), dpotrf on the real 2N+1 Schur matrix,
one-column ztrsm (Lanczos matvecs), and complex64 GEMM with TF32 tensor cores
(cublasGemmEx, CUBLAS_COMPUTE_32F_FAST_TF32). One JSON line per case.
"""
import argparse
import ctypes
import json
import time

import cupy as cp
import numpy as np
from cupy.cuda import device
from cupy_backends.cuda.libs import cublas, cusolver

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=14401)
ap.add_argument("--reps", type=int, default=3)
a = ap.parse_args()
n = a.n
pad = lambda k: (k + 63) // 64 * 64
rs = cp.random.RandomState(0)
sh, bh = device.get_cusolver_handle(), device.get_cublas_handle()
lib = ctypes.CDLL(next(l.split()[-1] for l in open("/proc/self/maps") if "libcusolver.so" in l))


def sync():
    cp.cuda.Device().synchronize()


def timed(setup, run, reps=a.reps):
    """Seconds of run() alone, with setup() (a fresh input) before each call."""
    tot = 0.0
    for i in range(reps + 1):
        x = setup()
        sync()
        t = time.time()
        run(x)
        sync()
        if i:
            tot += time.time() - t
    return tot / reps


def rep(case, ld, s, **kw):
    print(json.dumps(dict(case=case, n=n, ld=ld, s=round(s, 4), **kw)), flush=True)


def hpd(k, dtype):
    R = rs.standard_normal((k, k)).astype(dtype)
    if dtype == cp.complex128:
        R = R + 1j * rs.standard_normal((k, k))
    S = R @ R.conj().T
    S[cp.arange(k), cp.arange(k)] += k
    return S


def in_ld(M, ld):
    """M (C-ordered k x k) copied into a k x ld buffer; returns the buffer."""
    k = M.shape[0]
    B = cp.zeros((k, ld), dtype=M.dtype)
    B[:, :k] = M
    return B


S = hpd(n, cp.complex128)

# zpotrf, lower in column-major = upper of the C-ordered buffer (the solver's layout question is ld only)
for ld in (n, pad(n)):
    def run(B, ld=ld):
        lw = cusolver.zpotrf_bufferSize(sh, cublas.CUBLAS_FILL_MODE_LOWER, n, B.data.ptr, ld)
        w = cp.empty(lw, dtype=cp.complex128)
        info = cp.zeros(1, dtype=cp.int32)
        cusolver.zpotrf(sh, cublas.CUBLAS_FILL_MODE_LOWER, n, B.data.ptr, ld, w.data.ptr, lw, info.data.ptr)
    rep("zpotrf", ld, timed(lambda ld=ld: in_ld(S, ld) if ld != n else S.copy(), run))

# zpotri from the factor
L = cp.linalg.cholesky(S)
for ld in (n, pad(n)):
    def run(B, ld=ld):
        lw = ctypes.c_int()
        h = ctypes.c_void_p(sh)
        lib.cusolverDnZpotri_bufferSize(h, ctypes.c_int(1), ctypes.c_int(n), ctypes.c_void_p(B.data.ptr),
                                        ctypes.c_int(ld), ctypes.byref(lw))
        w = cp.empty(max(lw.value, 1), dtype=cp.complex128)
        info = cp.zeros(1, dtype=cp.int32)
        lib.cusolverDnZpotri(h, ctypes.c_int(1), ctypes.c_int(n), ctypes.c_void_p(B.data.ptr), ctypes.c_int(ld),
                             ctypes.c_void_p(w.data.ptr), lw, ctypes.c_void_p(info.data.ptr))
    rep("zpotri", ld, timed(lambda ld=ld: in_ld(L, ld) if ld != n else L.copy(), run))

# one-column ztrsm (Lanczos), lower factor in column-major order
Lf = cp.asfortranarray(L)
one = np.array(1.0, dtype=np.complex128)
v = rs.standard_normal(n) + 1j * rs.standard_normal(n)
for ld in (n, pad(n)):
    F = Lf if ld == n else cp.asfortranarray(cp.zeros((ld, n), dtype=cp.complex128))
    if ld != n:
        F[:n, :] = Lf

    def run(w, F=F, ld=ld):
        for _ in range(20):
            cublas.ztrsm(bh, cublas.CUBLAS_SIDE_LEFT, cublas.CUBLAS_FILL_MODE_LOWER, cublas.CUBLAS_OP_C,
                         cublas.CUBLAS_DIAG_NON_UNIT, n, 1, one.ctypes.data, F.data.ptr, ld, w.data.ptr, n)
    rep("ztrsm_1rhs_x20", ld, timed(lambda: v.copy(), run))
del Lf, L
cp.get_default_memory_pool().free_all_blocks()

# dpotrf on the real Schur matrix, m = 2N + 1
m = 2 * (n - 1) + 1
Mr = hpd(m, cp.float64)
for ld in (m, pad(m)):
    def run(B, ld=ld):
        lw = cusolver.dpotrf_bufferSize(sh, cublas.CUBLAS_FILL_MODE_LOWER, m, B.data.ptr, ld)
        w = cp.empty(lw, dtype=cp.float64)
        info = cp.zeros(1, dtype=cp.int32)
        cusolver.dpotrf(sh, cublas.CUBLAS_FILL_MODE_LOWER, m, B.data.ptr, ld, w.data.ptr, lw, info.data.ptr)
    rep("dpotrf_schur", ld, timed(lambda ld=ld: in_ld(Mr, ld) if ld != m else Mr.copy(), run), m=m)
del Mr
cp.get_default_memory_pool().free_all_blocks()

# TF32 complex64 GEMM: cupy matmul (CUPY_TF32 decides) and GemmEx with explicit TF32 compute
A64 = (rs.standard_normal((n, n)) + 1j * rs.standard_normal((n, n))).astype(cp.complex64)
B64 = (rs.standard_normal((n, n)) + 1j * rs.standard_normal((n, n))).astype(cp.complex64)
rep("cgemm_cupy_matmul", n, timed(lambda: None, lambda _: A64 @ B64))
alpha, beta = np.array(1.0, dtype=np.complex64), np.array(0.0, dtype=np.complex64)
CF, TF32 = 4, 77     # CUDA_C_32F, CUBLAS_COMPUTE_32F_FAST_TF32
for ld in (n, pad(n)):
    Ap = A64 if ld == n else in_ld(A64, ld)
    Bp = B64 if ld == n else in_ld(B64, ld)
    Cp = cp.empty((n, ld), dtype=cp.complex64)

    def run(_, Ap=Ap, Bp=Bp, Cp=Cp, ld=ld):
        cublas.gemmEx(bh, cublas.CUBLAS_OP_N, cublas.CUBLAS_OP_N, n, n, n, alpha.ctypes.data,
                      Bp.data.ptr, CF, ld, Ap.data.ptr, CF, ld, beta.ctypes.data, Cp.data.ptr, CF, ld, TF32, -1)
    s = timed(lambda: None, run)
    ref = A64 @ B64
    err = float(cp.linalg.norm(Cp[:, :n] - ref) / cp.linalg.norm(ref))
    rep("cgemm_gemmex_tf32", ld, s, rel_diff_vs_cupy=err)
