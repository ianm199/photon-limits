"""Aux SDP T* = max tr X (base pixel constraints) and binary-design floors on a
coarse-grid LDOS geometry (same scaling rules as build_coarse.py).

Usage: python3 rmath/aux_coarse.py --res 20 --L-cells 20 --imchi 1e-4 --workdir DIR --out FILE.json [--threads 4]
"""
import argparse, json, time
import numpy as np
import qc  # noqa: F401
import ldos
import ldos_qc as L
import designs
from ldos_study import describe_X

ap = argparse.ArgumentParser()
ap.add_argument("--res", type=int, required=True)
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--imchi", type=float, required=True)
ap.add_argument("--workdir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--threads", type=int, default=4)
a = ap.parse_args()
t0 = time.time()
f = a.res / 40
geom = ldos.LdosGeometry(L_cells=a.L_cells, d_cells=round(8 * f), res=a.res, margin_cells=round(20 * f),
                         pml_cells=round(20 * f))
prob = ldos.build_problem(geom)
chi = complex(5.0, a.imchi)
v, m = designs.search(prob, chi, "norm2", starts=4)
ve, me = designs.search(prob, chi, "eta", starts=4)
Pe = L.forward(prob, chi, me)
res = dict(res=a.res, L_cells=a.L_cells, L=a.L_cells / a.res, imchi=a.imchi,
           design_max_norm2=dict(trace=1 + v, eta=L.eta_of(prob, L.forward(prob, chi, m))),
           design_max_eta=dict(eta=ve, trace=1 + float(np.vdot(Pe, Pe).real)))
cons = L.constraints(prob, chi, ("base",))
ax = L.aux_sdp(prob, chi, cons, a.workdir, a.threads)
res["aux"] = {k: ax[k] for k in ("R_dual", "lambda_min_S", "R_certified", "primal")}
res["aux_log_tail"] = ax["log_tail"][:3]
res["aux_X"] = describe_X(prob, chi, ax["X"])
res["seconds"] = round(time.time() - t0, 1)
json.dump(res, open(a.out, "w"), indent=1)
print(json.dumps({k: res[k] for k in ("L", "imchi", "design_max_norm2", "design_max_eta", "aux", "seconds")}))
