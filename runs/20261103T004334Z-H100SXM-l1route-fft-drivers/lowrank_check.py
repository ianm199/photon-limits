"""Singular values of Delta = G - T, T the symmetric block Toeplitz part of G (central pairs)."""
import sys, json, time
import numpy as np

g, L = sys.argv[1], int(sys.argv[2])
N = L * L
G = np.fromfile(g, dtype="<c16").reshape(L, L, L, L)
c = (L - 1) / 2.0
ker = np.empty((2 * L - 1, 2 * L - 1), dtype=np.complex128)
for di in range(-(L - 1), L):
    lo, hi = max(di, 0), min(L - 1, L - 1 + di)
    ia = int(np.clip(round(c + di / 2), lo, hi))
    for dj in range(-(L - 1), L):
        lo, hi = max(dj, 0), min(L - 1, L - 1 + dj)
        ja = int(np.clip(round(c + dj / 2), lo, hi))
        ker[di + L - 1, dj + L - 1] = G[ia, ja, ia - di, ja - dj]
sym = np.abs(ker - ker[::-1, ::-1]).max()
ker = 0.5 * (ker + ker[::-1, ::-1])
I = np.arange(L)
D = ker[(I[:, None, None, None] - I[None, None, :, None]) + L - 1, (I[None, :, None, None] - I[None, None, None, :]) + L - 1]
Gm = G.reshape(N, N)
Dm = Gm - D.reshape(N, N)
del D
asym = np.abs(Gm - Gm.T).max()
gn = np.linalg.norm(Gm, 2) if N <= 2000 else None
t = time.time()
k = int(sys.argv[3]) if len(sys.argv) > 3 else 0
if k:
    rng = np.random.default_rng(0)
    Y = Dm @ (rng.normal(size=(N, k)) + 1j * rng.normal(size=(N, k)))
    Y = Dm @ (Dm.conj().T @ Y)
    Q, _ = np.linalg.qr(Y)
    s = np.linalg.svd(Q.conj().T @ Dm, compute_uv=False)
    out_extra = dict(rand_k=k, resid_fro=float(np.linalg.norm(Dm - Q @ (Q.conj().T @ Dm)) / np.linalg.norm(Gm)))
else:
    s = np.linalg.svd(Dm, compute_uv=False)
    out_extra = {}
gmax = np.abs(Gm).max()
fro = np.linalg.norm(Gm)
out = dict(L=L, N=N, kernel_asym=float(sym), G_asym=float(asym), max_abs_G=float(gmax), G_fro=float(fro),
           delta_max_over_maxG=float(np.abs(Dm).max() / gmax), svd_s=round(time.time() - t, 1),
           s0_over_Gfro=float(s[0] / fro))
for tol in (1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13):
    # rank r such that the tail Frobenius norm of Delta is below tol * ||G||_F
    tail = np.sqrt(np.cumsum((s ** 2)[::-1]))[::-1]
    r = int(np.argmax(tail < tol * fro)) if (tail < tol * fro).any() else N
    out[f"rank_fro_{tol:g}"] = r
out["s_over_Gfro_at"] = {k: float(s[k] / fro) for k in (10, 25, 50, 100, 200, 400, 800) if k < len(s)}
out.update(out_extra)
print(json.dumps(out))
