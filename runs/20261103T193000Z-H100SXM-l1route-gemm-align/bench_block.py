import json, time, cupy as cp, numpy as np
from cupy.cuda import device
from cupy_backends.cuda.libs import cublas
rs = cp.random.RandomState(0)
n = 14401
A = rs.standard_normal((n, n)) + 1j * rs.standard_normal((n, n))
B = rs.standard_normal((n, n)) + 1j * rs.standard_normal((n, n))
one, zero = np.array(1.0, dtype=np.complex128), np.array(0.0, dtype=np.complex128)
h = device.get_cublas_handle()
def zg(Ap, lda, Bp, ldb, Cp, ldc, m, nn, k):
    cublas.zgemm(h, cublas.CUBLAS_OP_N, cublas.CUBLAS_OP_N, nn, m, k, one.ctypes.data, Bp, ldb, Ap, lda, zero.ctypes.data, Cp, ldc)
def blocked(bw, padA):
    C = cp.empty((n, n), dtype=cp.complex128)
    if padA:
        lda = (n + 63) // 64 * 64
        Ab = cp.zeros((n, lda), dtype=cp.complex128); Ab[:, :n] = A
    else:
        Ab, lda = A, n
    Bb = cp.empty((n, bw), dtype=cp.complex128); Cb = cp.empty((n, bw), dtype=cp.complex128)
    for j0 in range(0, n, bw):
        j1 = min(n, j0 + bw); w = j1 - j0
        Bb[:, :w] = B[:, j0:j1]
        zg(Ab.data.ptr, lda, Bb.data.ptr, bw, Cb.data.ptr, bw, n, w, n)
        C[:, j0:j1] = Cb[:, :w]
    return C
def timed(f, reps=3):
    r = f(); cp.cuda.Device().synchronize(); t = time.time()
    for _ in range(reps): r = f()
    cp.cuda.Device().synchronize(); return r, (time.time() - t) / reps
ref, t0 = timed(lambda: A @ B)
print(json.dumps(dict(case="cupy_matmul", s=round(t0, 4))))
for padA in (False, True):
    for bw in (1024, 2048, 4096):
        C, t = timed(lambda: blocked(bw, padA))
        print(json.dumps(dict(case="blocked", bw=bw, padA=padA, s=round(t, 4), err=float(cp.abs(C - ref).max() / cp.abs(ref).max()))), flush=True)
