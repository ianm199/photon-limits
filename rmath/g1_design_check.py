"""Checks the per-pixel equality Im(conj(y_i) z_i) = 0 and the G1 inequalities
on a G1 design (theta per pixel, one per line).
Usage: python3 rmath/g1_design_check.py THETA_FILE"""
import sys
import numpy as np
import qc  # noqa: F401
import g1_small

theta = np.array([float(l) for l in open(sys.argv[1])])
p, P, Q, As, nd = g1_small.setup(60)
Eqs = g1_small.im_constraints(p, nd)
pur, x = g1_small.design(p, theta)
print("purity", pur, "trace", float(x @ x), "xQx", float(x @ (Q @ x)))
print("max x^T A_i x", max(float(x @ (A @ x)) for A in As))
print("max |Im(conj(y_i) z_i)| (scaled)", max(abs(float(x @ (E @ x))) for E in Eqs),
      "relative to max |y_i||z_i|", max(abs(float(x @ (E @ x))) for E in Eqs) / max(1e-300, float(np.max(np.abs(x)) ** 2)))
