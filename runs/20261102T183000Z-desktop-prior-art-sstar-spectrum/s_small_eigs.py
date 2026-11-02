"""Smallest eigenvalues of the dense-LDOS dual slack S(y) by shift-invert Lanczos (large N)."""
import json, sys, time
import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla
sys.path.insert(0, sys.argv[1])
import ldos_ipm as L

spec_path, g_path, y_path, k = sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
t = time.time()
spec, G, E, g, chi = L.load_instance(spec_path, g_path)
pr = L.Problem(G, E, g, chi, spec["rho_vac"])
N = pr.N
ys = np.load(y_path)
nz = spec["normalization"]
ym = ys[2 * N]
yi = np.concatenate([ys[0:2 * N:2] - ym * nz["w_re"], ys[1:2 * N:2] - ym * nz["w_im"], [ym * nz["kappa"]]])
S = pr.At(yi) - pr.F0
del pr, G
top = spla.eigsh(S, k=1, which="LA", return_eigenvectors=False)[0]
c = sla.cho_factor(S, lower=True, check_finite=False)
n = S.shape[0]
op = spla.LinearOperator((n, n), matvec=lambda v: sla.cho_solve(c, v, check_finite=False), dtype=np.complex128)
inv = spla.eigsh(op, k=k, which="LA", return_eigenvectors=False)
w = np.sort(1.0 / inv)
out = {"N": N, "lam_max": float(top), "k": k, "secs": round(time.time() - t, 1)}
for thr in [1e-10, 1e-8, 1e-7, 1e-6, 1e-5]:
    out[f"n_below_{thr:g}"] = int((w < thr * top).sum())
out["kth_smallest_rel"] = float(f"{w[-1]/top:.2e}")
out["smallest_12_rel"] = [float(f"{x/top:.2e}") for x in w[:12]]
print(json.dumps(out))
