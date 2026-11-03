#!/usr/bin/env python3
"""dense-ldos-v1 spec + G from audit/ldos_forward.py with every geometry knob exposed.

Same normalization as audit/ldos_spec_from_fdfd.py (theta = 0, kappa from the
Schur complement). Lengths are in wavelengths; cell counts are rounded at the
given resolution, with the design starting int(d * res) cells after the source.
"""
import argparse, hashlib, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ldos_forward as lf

ap = argparse.ArgumentParser()
ap.add_argument("--L", type=float, default=1.0)
ap.add_argument("--d", type=float, default=0.2)
ap.add_argument("--res", type=int, default=40)
ap.add_argument("--chi", type=complex, default=5 + 1e-4j)
ap.add_argument("--gap", type=float, default=0.5, help="vacuum between design/source and PML")
ap.add_argument("--pml", type=float, default=0.5)
ap.add_argument("--ln-r", type=float, default=-30.0)
ap.add_argument("--L-cells", type=int, help="override the design side in cells")
ap.add_argument("--d-cells", type=int, help="override the source gap in cells")
ap.add_argument("--out", required=True)
ap.add_argument("--name", required=True)
a = ap.parse_args()
lf.LN_R = a.ln_r
Lc = a.L_cells if a.L_cells else int(round(a.L * a.res))
dc = a.d_cells if a.d_cells is not None else int(a.d * a.res + 1e-9)
m = lf.Ldos(L=Lc, d=dc, res=a.res, margin=int(round(a.gap * a.res)), npml=int(round(a.pml * a.res)))
chi, N = a.chi, Lc * Lc
E = m.scale * m.Ei; g = m.gs; rho_vac = m.Pvac * m.scale ** 2
os.makedirs(a.out, exist_ok=True)
gpath = os.path.join(a.out, a.name + ".G.c128")
m.G.astype("<c16").tofile(gpath)
K = np.hstack([np.eye(N) / chi - m.G, -E[:, None]])
Kf = np.vstack([K, np.zeros((1, N + 1))])
H = -0.5 * ((-1j * Kf) + (-1j * Kf).conj().T)
A, h = H[:N, :N], H[:N, N]
kappa = float(2 * (h.conj() @ np.linalg.solve(A, h)).real) * 1.0001 + 1e-6
spec = {"format": "dense-ldos-v1", "name": a.name, "n_px": N,
        "g_sha256": hashlib.sha256(open(gpath, "rb").read()).hexdigest(), "g_file": os.path.abspath(gpath),
        "chi": {"re": chi.real, "im": chi.imag},
        "incident_field": {"re": [float(v) for v in E.real], "im": [float(v) for v in E.imag]},
        "source_coupling": {"re": [float(v) for v in g.real], "im": [float(v) for v in g.imag]},
        "rho_vac": float(rho_vac), "normalization": {"theta": 0.0, "w_re": 0.0, "w_im": 1.0, "kappa": kappa},
        "sense": {"scale": float(m.scale), "offset": 1.0}, "identity_direction_index": 2 * N + 1,
        "provenance": f"audit/ldos_spec_knobs.py {vars(a)} L_cells={Lc} d_cells={dc}",
        "P_vac_unit_source": float(m.Pvac)}
json.dump(spec, open(os.path.join(a.out, a.name + ".spec.json"), "w"))
print(json.dumps({"name": a.name, "N": N, "L_cells": Lc, "d_cells": dc, "kappa": kappa, "P_vac": m.Pvac}))
