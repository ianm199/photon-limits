"""Does ZGEMM speed at the solver's sizes depend on n, on the leading dimension, or on which
of m, n, k is unaligned? C = A @ B with C-ordered complex128 operands, as in the solver.

  bench_gemm_align.py [--reps 3]

Cases: cupy `@` at several square sizes; raw cuBLAS zgemm at n = 14401 with leading
dimensions padded to 14464; and rectangular shapes with one of m, n, k unaligned.
Prints one JSON line per case with seconds and the share of the 67 TFLOPS fp64 peak.
"""
import argparse
import json
import time

import cupy as cp
import numpy as np
from cupy.cuda import device
from cupy_backends.cuda.libs import cublas

ap = argparse.ArgumentParser()
ap.add_argument("--reps", type=int, default=3)
ap.add_argument("--peak", type=float, default=67e12)
a = ap.parse_args()
rs = cp.random.RandomState(0)


def timed(f):
    f()
    cp.cuda.Device().synchronize()
    t = time.time()
    for _ in range(a.reps):
        f()
    cp.cuda.Device().synchronize()
    return (time.time() - t) / a.reps


def rnd(r, c, ld=None):
    buf = cp.zeros((r, ld or c), dtype=cp.complex128)
    buf[:, :c] = rs.standard_normal((r, c)) + 1j * rs.standard_normal((r, c))
    return buf


def report(case, m, n, k, s, **kw):
    print(json.dumps(dict(case=case, m=m, n=n, k=k, s=round(s, 4), pct_peak=round(100 * 8 * m * n * k / s / a.peak, 1), **kw)),
          flush=True)


def zgemm_rowmajor(A, B, C, m, n, k, lda, ldb, ldc):
    """C[:m, :n] = A[:m, :k] @ B[:k, :n] on row-major buffers with the given row lengths, as the
    column-major product C^T = B^T A^T."""
    one, zero = np.array(1.0, dtype=np.complex128), np.array(0.0, dtype=np.complex128)
    cublas.zgemm(device.get_cublas_handle(), cublas.CUBLAS_OP_N, cublas.CUBLAS_OP_N, n, m, k,
                 one.ctypes.data, B.data.ptr, ldb, A.data.ptr, lda, zero.ctypes.data, C.data.ptr, ldc)


for n in (14400, 14401, 14402, 14464, 14642):
    A, B = rnd(n, n), rnd(n, n)
    report("cupy_matmul", n, n, n, timed(lambda: A @ B))
    C = cp.empty((n, n), dtype=cp.complex128)
    report("zgemm_contiguous", n, n, n, timed(lambda: zgemm_rowmajor(A, B, C, n, n, n, n, n, n)))
    del A, B, C
    cp.get_default_memory_pool().free_all_blocks()

n, ld = 14401, 14464
A, B, C = rnd(n, n, ld), rnd(n, n, ld), cp.empty((n, ld), dtype=cp.complex128)
report("zgemm_padded_ld", n, n, n, timed(lambda: zgemm_rowmajor(A, B, C, n, n, n, ld, ld, ld)), ld=ld)
ref = A[:, :n] @ B[:n, :n]
report("check_padded_ld_rel_err", n, n, n, 0.0 + 1e-30,
       err=float(cp.linalg.norm(C[:, :n] - ref) / cp.linalg.norm(ref)))
del A, B, C, ref
cp.get_default_memory_pool().free_all_blocks()

for (m, nn, k) in ((14401, 14400, 14400), (14400, 14401, 14400), (14400, 14400, 14401)):
    A, B, C = rnd(m, k), rnd(k, nn), cp.empty((m, nn), dtype=cp.complex128)
    report("zgemm_one_unaligned", m, nn, k, timed(lambda: zgemm_rowmajor(A, B, C, m, nn, k, k, nn, nn)))
    del A, B, C
    cp.get_default_memory_pool().free_all_blocks()
