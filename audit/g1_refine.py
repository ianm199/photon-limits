#!/usr/bin/env python3
"""Grid sensitivity of the mode-converter model: one physical design at h, h/2.

Evaluates (1) the 400 px Julia design upsampled 2x2 on the 1600 px grid
(h = 1/120) and (2) the 1600 px designs found by G5a, with the independent
forward model in g1_forward.py. Usage: g1_refine.py [theta_1600.txt ...]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import g1_forward
ROOT = os.path.dirname(HERE)
th400 = np.loadtxt(os.path.join(ROOT, "runs/20261101T234000Z-cpu-g1-original-julia-physicalbounds-scs/julia_lbfgs_theta_purity.txt"))
out = {}
t = time.time(); c60 = g1_forward.Converter(n=60); out["julia_400px_at_h60"] = c60.purity(th400)[0]
t = time.time(); c120 = g1_forward.Converter(n=120); out["setup_h120_s"] = time.time() - t
N2 = len(c120.design); out["design_pixels_h120"] = N2
# pixel k of the 400 px design is column-major (rows fastest) over a 20 x 20 square
sq = th400.reshape(20, 20, order="F")
up = np.kron(sq, np.ones((2, 2)))
t = time.time(); out["julia_400px_upsampled_at_h120"] = c120.purity(up.ravel(order="F"))[0]; out["solve_h120_s"] = time.time() - t
for p in sys.argv[1:]:
    th = np.loadtxt(p)
    out[os.path.relpath(p, ROOT) + "@h120"] = c120.purity(th)[0]
    # and the 1600 px design downsampled to 400 px by 2x2 averaging, then rounded
    sq2 = th.reshape(40, 40, order="F")
    dn = sq2.reshape(20, 2, 20, 2).mean(axis=(1, 3))
    out[os.path.relpath(p, ROOT) + "_down2_avg@h60"] = c60.purity(dn.ravel(order="F"))[0]
print(json.dumps(out, indent=1))
