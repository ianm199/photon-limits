"""G @ X by 2D FFT convolution against the dense GEMM, on the GPU.

G is replaced by the block-Toeplitz-with-Toeplitz-blocks matrix whose kernel is read
from G itself (one representative pair per displacement). Reports time per product and
the relative error of the FFT product against the exact GEMM.

  fft_bench.py --g G.c128 --L-cells 120 [--chunk 2048]
"""
import argparse, json, time
import numpy as np
import cupy as cp

ap = argparse.ArgumentParser()
ap.add_argument("--g", required=True)
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--chunk", type=int, default=2048)
a = ap.parse_args()
L = a.L_cells
N = L * L
Gh = np.fromfile(a.g, dtype="<c16").reshape(L, L, L, L)
ker = np.empty((2 * L - 1, 2 * L - 1), dtype=np.complex128)
for di in range(-(L - 1), L):
    ia = max(di, 0)
    for dj in range(-(L - 1), L):
        ja = max(dj, 0)
        ker[di + L - 1, dj + L - 1] = Gh[ia, ja, ia - di, ja - dj]
P = 2 * L  # FFT size per axis (>= 2L - 1)
kp = np.zeros((P, P), dtype=np.complex128)
# circular layout: displacement d at index d mod P
for di in range(-(L - 1), L):
    for dj in range(-(L - 1), L):
        kp[di % P, dj % P] = ker[di + L - 1, dj + L - 1]
Kf = cp.fft.fft2(cp.asarray(kp))
G = cp.asarray(Gh.reshape(N, N))
del Gh
rng = np.random.default_rng(0)
X = cp.asarray(rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)))


def fft_apply(X):
    out = cp.empty_like(X)
    for c0 in range(0, X.shape[1], a.chunk):
        c1 = min(X.shape[1], c0 + a.chunk)
        B = cp.zeros((c1 - c0, P, P), dtype=cp.complex128)
        B[:, :L, :L] = X[:, c0:c1].T.reshape(c1 - c0, L, L)
        B = cp.fft.ifft2(cp.fft.fft2(B) * Kf[None])
        out[:, c0:c1] = B[:, :L, :L].reshape(c1 - c0, N).T
    return out


def timed(f, reps=3):
    f(); cp.cuda.Device().synchronize()
    t = time.time()
    for _ in range(reps):
        r = f()
    cp.cuda.Device().synchronize()
    return r, (time.time() - t) / reps


Y_gemm, t_gemm = timed(lambda: G @ X)
Y_fft, t_fft = timed(lambda: fft_apply(X))
err = float(cp.linalg.norm(Y_fft - Y_gemm) / cp.linalg.norm(Y_gemm))
emax = float(cp.abs(Y_fft - Y_gemm).max() / cp.abs(Y_gemm).max())
print(json.dumps(dict(L_cells=L, N=N, gemm_s=round(t_gemm, 4), fft_s=round(t_fft, 4), speedup=round(t_gemm / t_fft, 2),
                      rel_err_fro=err, rel_err_max=emax, chunk=a.chunk)))
