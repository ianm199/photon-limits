"""Checks gcd/fast_gpu.Slot (cuDSS HPD through nvmath's low-level bindings) on a complex Hermitian
matrix: residuals at several right-hand-side widths, a matrix that is not positive definite, and a
refactorization after that failure."""
import numpy as np, scipy.sparse as sp, cupy as cp, cupyx.scipy.sparse as cps
import fast_gpu


class Pat:
    def __init__(self, H):
        H = sp.csr_array(H); self.n, self.nnz = H.shape[0], H.nnz
        self.indptr, self.indices = cp.asarray(H.indptr.astype(np.int32)), cp.asarray(H.indices.astype(np.int32))
        self.v = cp.asarray(H.data)
    def assemble_conj(self, d): return self.v.copy()


n = 2000
rng = np.random.default_rng(0)
M = sp.random(n, n, density=0.003, random_state=1) + 1j * sp.random(n, n, density=0.003, random_state=2)
H = sp.csr_array((M + M.conj().T) + 8 * sp.eye(n))
Hd = cps.csr_matrix(H)
pat = Pat(H)
s = fast_gpu.Slot(pat)
def res(X, Bm, scale=1.0): return float(cp.linalg.norm(scale * (Hd @ X) - Bm) / cp.linalg.norm(Bm))
print("PD factor ok:", s.factor(pat.v))
for m in (1, 7, 300):
    Bm = cp.asarray(rng.standard_normal((n, m)) + 1j * rng.standard_normal((n, m)))
    print("width", m, "residual", res(s.solve(Bm), Bm))
print("indefinite factor ok:", s.factor(cp.asarray((H - 20 * sp.eye(n)).tocsr().data)))
print("2H after failure ok:", s.factor(2 * pat.v))
Bm = cp.asarray(rng.standard_normal((n, 3)) + 0j)
print("2H residual", res(s.solve(Bm), Bm, 2.0))
assert s.factor(2 * pat.v) is True
