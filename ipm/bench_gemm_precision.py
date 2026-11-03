"""Time and accuracy of one n x n complex product in fp64, fp32 and TF32 on the GPU.

  CUPY_TF32=1 bench_gemm_precision.py --n 14401     # TF32 tensor cores for the complex64 product
  bench_gemm_precision.py --n 14401                 # plain fp32

Inputs are Hermitian positive definite with the spectra of IPM iterates (X and S^-1 both
spanning many decades), so the relative error is that of a real direction product.
"""
import argparse
import json
import os
import time

import cupy as cp

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=14401)
ap.add_argument("--decades", type=float, default=8.0)
a = ap.parse_args()
n = a.n
rs = cp.random.RandomState(0)


def hpd(decades):
    Q, _ = cp.linalg.qr(rs.standard_normal((n, n)) + 1j * rs.standard_normal((n, n)))
    ev = cp.logspace(0, -decades, n)
    return (Q * ev) @ Q.conj().T


X = hpd(a.decades)
U = rs.standard_normal((n, n)) + 1j * rs.standard_normal((n, n))


def timed(f, reps=3):
    f()
    cp.cuda.Device().synchronize()
    t = time.time()
    for _ in range(reps):
        r = f()
    cp.cuda.Device().synchronize()
    return r, (time.time() - t) / reps


ref, t64 = timed(lambda: X @ U)
X32, U32 = X.astype(cp.complex64), U.astype(cp.complex64)
r32, t32 = timed(lambda: X32 @ U32)
err = float(cp.linalg.norm(r32.astype(cp.complex128) - ref) / cp.linalg.norm(ref))
print(json.dumps(dict(n=n, tf32_env=os.environ.get("CUPY_TF32", "0"), zgemm_s=round(t64, 4), cgemm_s=round(t32, 4),
                      speedup=round(t64 / t32, 2), rel_err_fro=err)))
