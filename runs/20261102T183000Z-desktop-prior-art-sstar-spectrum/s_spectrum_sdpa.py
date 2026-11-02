"""Spectrum of the SDP-block dual slack S(y) = sum y_i F_i - F_0 at a converged IPM dual (SDPA file)."""
import json, sys, time
import numpy as np
sys.path.insert(0, sys.argv[1])  # bounds/ipm
import sdpa_ipm as P

t = time.time()
pr = P.Problem(*P.read_sdpa(sys.argv[2]))
y = np.load(sys.argv[3])
S = pr.At(y[pr.keep - 1]) - pr.F0
w = np.linalg.eigvalsh(S)
top = w[-1]
out = {"n": pr.n, "lam_min": w[0], "lam_max": top, "secs": round(time.time() - t, 1)}
for thr in [1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2]:
    out[f"n_below_{thr:g}"] = int((w < thr * top).sum())
out["smallest_12_rel"] = [float(f"{x/top:.2e}") for x in w[:12]]
out["quantiles_rel_1_5_10_25_50pct"] = [float(f"{x:.2e}") for x in np.quantile(w / top, [0.01, 0.05, 0.1, 0.25, 0.5])]
print(json.dumps(out))
