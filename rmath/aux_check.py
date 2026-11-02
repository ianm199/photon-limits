"""Maps a real aux-SDP dual (LDOS, base constraints) to per-pixel complex
multipliers mu and evaluates the complex-Hermitian R(mu) of direction.py.
Also describes the aux maximizer X.
Usage: python3 rmath/aux_check.py --L-cells 20 --imchi 1e-4 --sol aux.sol"""
import argparse, json
import numpy as np
import ldos_qc as L
import direction
import qc
from ldos_study import describe_X

ap = argparse.ArgumentParser()
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--imchi", type=float, required=True)
ap.add_argument("--sol", required=True)
a = ap.parse_args()
prob, chi = L.build(a.L_cells, a.imchi)
N = prob.G.shape[0]
n = 2 * N + 1
y, X = qc.read_csdp_sol(a.sol, [n])
X = X[1]
kappa = y[0]
ar, ai = y[1::2][:N], y[2::2][:N]          # multipliers of base_re, base_im (pixel order)
mu = ar + 1j * ai
d = direction.Direction(prob.G, prob.E_i, chi)
f, _ = d.value_grad(mu)
out = dict(R_real_aux=float(kappa), R_complex_at_aux_mu=f, mu_abs_range=[float(abs(mu).min()), float(abs(mu).max())],
           lambda_min_complex_form=d.certify(mu, kappa))
out["X"] = describe_X(prob, chi, X)
print(json.dumps(out, indent=1))
for s in (1 + 1e-6, 1 + 1e-5, 1 + 1e-4):
    f, _ = d.value_grad(mu * s)
    print("scaled mu by", s, "complex R", f)
