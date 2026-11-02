"""Checks whether a design (theta per pixel, one per line) is feasible for the
QCQP behind each b_factor variant of the G1 mode converter, and prints its purity.

Usage: python3 builder/design_check.py runs/<julia run>/julia_lbfgs_theta_purity.txt
"""
# Checks whether the Julia L-BFGS design (purity 0.966) is feasible for the
# QCQP behind each b_factor variant.
import sys, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import modeconv as mc
theta = np.array([float(l) for l in open(sys.argv[1])])
p = mc.paper_mode_converter()
ph = p.phys
n = len(theta)
z = np.linalg.solve(np.eye(n) + ph.G_design * theta[None, :], ph.b_design)
y = theta * z
zt = ph.b_target + ph.G_target @ y
alpha = 1 / np.linalg.norm(zt)
print("purity", abs(np.vdot(p.c, zt))**2 / np.linalg.norm(zt)**2, "alpha", alpha, "||y||*alpha", np.linalg.norm(y)*alpha)
x = np.concatenate([(y*alpha).real, (y*alpha).imag, [alpha]])
for bf in (2.0, 1.0):
    P, Q, A, nd = mc.construct_matrices(ph, p.c, b_factor=bf)
    vals = []
    for rows, cols, v in A:
        vals.append(np.sum(v * x[rows] * x[cols]))
    vals = np.array(vals)
    print(f"b_factor={bf}: xQx={x@Q@x:.12f} xPx={x@P@x:.12f} max x^T A_i x = {vals.max():.3e}, #violated(>1e-12)={np.sum(vals>1e-12)}, sum(-xAx)={-vals.sum():.4e}")
