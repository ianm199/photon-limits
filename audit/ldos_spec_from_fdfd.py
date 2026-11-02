#!/usr/bin/env python3
"""Writes a dense-ldos-v1 spec + G file from the independent FDFD (audit/ldos_forward.py).

Usage: ldos_spec_from_fdfd.py L_CELLS D_CELLS CHI_RE CHI_IM OUT_DIR NAME [LN_R]
Normalization theta = 0 (w_re = 0, w_im = 1); kappa = 2 h^H A^-1 h from the
Schur complement, so F_nu is positive definite.
"""
import hashlib, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ldos_forward as lf
L, d, cr, ci, out, name = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
if len(sys.argv) > 7:
    lf.LN_R = float(sys.argv[7])
m = lf.Ldos(L=L, d=d)
chi = complex(cr, ci); N = L * L
E = m.scale * m.Ei; g = m.gs; rho_vac = m.Pvac * m.scale ** 2
os.makedirs(out, exist_ok=True)
gpath = os.path.join(out, name + ".G.c128")
m.G.astype("<c16").tofile(gpath)
gsha = hashlib.sha256(open(gpath, "rb").read()).hexdigest()
# F_nu = -sum_j Herm(-i K_j) + kappa e_s e_s^T, K = [chi^-1 I - G, -E]
K = np.hstack([np.eye(N) / chi - m.G, -E[:, None]])
Kf = np.vstack([K, np.zeros((1, N + 1))])
H = -0.5 * ((-1j * Kf) + (-1j * Kf).conj().T)
A, h = H[:N, :N], H[:N, N]
kappa = float(2 * (h.conj() @ np.linalg.solve(A, h)).real) * 1.0001 + 1e-6
spec = {"format": "dense-ldos-v1", "name": name, "n_px": N, "g_sha256": gsha, "g_file": os.path.abspath(gpath),
        "chi": {"re": cr, "im": ci},
        "incident_field": {"re": [float(v) for v in E.real], "im": [float(v) for v in E.imag]},
        "source_coupling": {"re": [float(v) for v in g.real], "im": [float(v) for v in g.imag]},
        "rho_vac": float(rho_vac), "normalization": {"theta": 0.0, "w_re": 0.0, "w_im": 1.0, "kappa": kappa},
        "sense": {"scale": float(m.scale), "offset": 1.0}, "identity_direction_index": 2 * N + 1,
        "provenance": f"audit/ldos_spec_from_fdfd.py L={L} d={d} chi={chi} lnR={lf.LN_R}",
        "P_vac_unit_source": float(m.Pvac)}
json.dump(spec, open(os.path.join(out, name + ".spec.json"), "w"))
print(json.dumps({"kappa": kappa, "P_vac": m.Pvac, "scale": m.scale, "lambda_min_A": float(np.linalg.eigvalsh(A)[0])}))
