#!/usr/bin/env python3
"""Checks the phase-equality rows of g1-modeconv-60x96-im against the forward model.

Layout (rmath/build_g1_im.py): F_1..F_800 inequalities, F_801..F_1200 the
equalities Im(conj(y_i) z_i) = 0, F_1201 = Q-bar, F_1202 = trace direction.
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "verify2"))
import g1_forward, verify2
from g1_file_check import quad_forms
m, nb, sizes, c, ent, _ = verify2.read_sdpa(sys.argv[1])
cv = g1_forward.Converter()
N = len(cv.design); rng = np.random.default_rng(11)
designs = {"julia": np.loadtxt(os.path.join(os.path.dirname(HERE), "runs/20261101T234000Z-cpu-g1-original-julia-physicalbounds-scs/julia_lbfgs_theta_purity.txt")),
           "random_gray": rng.random(N), "uniform_0.3": np.full(N, 0.3), "binary": (rng.random(N) < .5) * 1.0}
out = {}
for name, th in designs.items():
    f, u = cv.purity(th); z = u[cv.design]; y = th * z
    x = np.r_[y.real, y.imag, 1 / 256]
    q = quad_forms(ent, m, x)
    eq = q[801:1201]; pe = (np.conj(y) * z).imag
    sc = float(np.max(np.abs(np.conj(y) * z)))
    # a complex-theta "design" (lossy pixel) must violate the equality
    out[name] = dict(purity=f, file_purity=q[0] / q[1201], eq_max_rel=float(np.max(np.abs(eq)) / sc),
                     eq_minus_formula_rel=float(np.max(np.abs(eq - pe)) / sc), ineq_max=float(q[1:801].max()))
# sign/orientation check: theta with a small imaginary part (lossy) should give eq = Im(theta)|z|^2 != 0
th = rng.random(N) * (1 + 0.05j)
chi_th = th
f, u = cv.purity(th.real)
print(json.dumps(out, indent=1))
