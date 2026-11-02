"""Spectrum of the dual slack S(y) at a converged IPM dual (dense LDOS family)."""
import json, sys, time
import numpy as np
sys.path.insert(0, sys.argv[1])  # bounds/ipm
import ldos_ipm as L

spec_path, g_path, y_path = sys.argv[2:5]
spec, G, E, g, chi = L.load_instance(spec_path, g_path)
pr = L.Problem(G, E, g, chi, spec["rho_vac"])
N = pr.N
ys = np.load(y_path)
nz = spec["normalization"]
ym = ys[2 * N]
a = ys[0:2 * N:2] - ym * nz["w_re"]
b = ys[1:2 * N:2] - ym * nz["w_im"]
yi = np.concatenate([a, b, [ym * nz["kappa"]]])
S = pr.At(yi) - pr.F0
t = time.time()
w = np.linalg.eigvalsh(S)
top = w[-1]
out = {"N": N, "lam_min": w[0], "lam_max": top, "eig_s": round(time.time() - t, 1)}
for thr in [1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2]:
    out[f"n_below_{thr:g}"] = int((w < thr * top).sum())
out["smallest_20_rel"] = [float(f"{x/top:.2e}") for x in w[:20]]
q = np.quantile(w / top, [0.01, 0.05, 0.1, 0.25, 0.5])
out["quantiles_rel_1_5_10_25_50pct"] = [float(f"{x:.2e}") for x in q]
out["imchi_over_abs2"] = chi.imag / abs(chi) ** 2
print(json.dumps(out))
