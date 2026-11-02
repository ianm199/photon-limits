#!/usr/bin/env python3
"""Checks the 1 lambda dense LDOS instance (instances/dense/ldos-L1.*) against
the independent FDFD in ldos_forward.py: G, E_inc, g_src, rho_vac, scale, and
eta of test designs from a full solve against 1 + scale * rho_sca(file data).
Also reports eta of each test design at d = 8 and d = 9 cells."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ldos_forward import Ldos
ROOT = os.path.dirname(HERE)
spec = json.load(open(os.path.join(ROOT, "instances/dense/ldos-L1.spec.json")))
N = 1600
rd = lambda f, n: np.fromfile(os.path.join(ROOT, "instances/dense", f), dtype="<c16", count=n)
Gf = rd("ldos-L1.G.c128", N * N).reshape(N, N); Ef = rd("ldos-L1.Ei.c128", N); gf = rd("ldos-L1.gsrc.c128", N)
m = Ldos(L=40, d=8)
rel = lambda a, b: float(np.max(np.abs(a - b)) / np.max(np.abs(b)))
out = dict(G_rel=rel(Gf, m.G), Ei_rel=rel(Ef, m.scale * m.Ei), gsrc_rel=rel(gf, m.gs),
           scale_mine=m.scale, scale_file=spec["scale"], rho_vac_file=spec["rho_vac"],
           rho_vac_mine_scaled=m.Pvac * m.scale ** 2)
chi = 5 + 1e-4j; rng = np.random.default_rng(4)
m9 = Ldos(L=40, d=9)
des = {"random": (rng.random(N) < .5) * 1.0, "full": np.ones(N), "half_near": np.repeat([1.0, 0.0], N // 2)}
rows = {}
for name, mk in des.items():
    ef, _ = m.eta_full(mk, chi)
    D = chi * mk; E = np.linalg.solve(np.eye(N) - Gf * D[None, :], Ef); P = D * E
    eta_file = 1 + spec["scale"] * (-0.5 * (gf @ P).real) / spec["rho_vac"]
    rows[name] = dict(eta_full_solve=ef, eta_file_data=float(eta_file), eta_d9=m9.eta_full(mk, chi)[0])
out["designs"] = rows
print(json.dumps(out, indent=1))
