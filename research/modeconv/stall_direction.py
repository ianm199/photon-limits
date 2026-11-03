"""What direction does a stalled mode-converter relaxation run off along?

Solves an SDPA file with ipm/sdpa_ipm.py (rows pinned with --fix-zero), takes the top eigenvectors
of the last X, and reports for the dominant one, x = (u, v, alpha) with y = u + i v: alpha^2,
the output power x^T Q x, the largest physics row x^T A_i x, and the phase residuals
Im(conj(y_i) z_i), z = alpha b - G y, whose sum is the net power the pixels emit. A direction
with alpha ~ 0, no output and a nonzero phase residual is a self-sustained (gain) mode, which the
per-real-coordinate relaxation allows and the phase equality forbids.

Usage: research/modeconv/stall_direction.py FILE.dat-s FILE.json --fix-zero I J --iters 120
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
sys.path.insert(0, os.path.join(ROOT, "ipm"))
import modeconv as mc  # noqa: E402
from sdpa_ipm import Problem, read_sdpa, solve  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sdpa")
    ap.add_argument("meta")
    ap.add_argument("--fix-zero", type=int, nargs="*", default=[])
    ap.add_argument("--iters", type=int, default=120)
    a = ap.parse_args()
    f = json.load(open(a.meta))["formulation"]
    pr = Problem(*read_sdpa(a.sdpa), fix_zero=a.fix_zero)
    X, xl, y, hist = solve(pr, max_iter=a.iters)
    w, V = np.linalg.eigh(X)
    p = mc.paper_mode_converter(n=f["grid_points_per_wavelength"], d_size=f["design_side_wavelengths"])
    bs = f["b_scale"]
    G, b = p.phys.G_design, p.phys.b_design * bs
    npx = p.design_count
    Qrow = pr.D[0][1] if pr.D else None
    out = dict(iters=len(hist), last=hist[-1], trace_X=float(np.trace(X)), top_eigs=[float(v) for v in w[-4:][::-1]])
    for r in range(2):
        x = V[:, -1 - r]
        yv = x[:npx] + 1j * x[npx:2 * npx]
        al = x[-1]
        z = al * b - G @ yv
        ph = np.imag(np.conj(yv) * z)
        phys = pr.A(np.outer(x, x))
        out[f"eigvec{r}"] = dict(eig=float(w[-1 - r]), alpha2=float(al ** 2),
                                 output_power=float(x @ Qrow @ x) if Qrow is not None else None,
                                 physics_row_max=float(phys[:2 * npx].max()),
                                 phase_residual_sum=float(ph.sum()), phase_residual_absmax=float(np.abs(ph).max()),
                                 y_norm2=float(np.vdot(yv, yv).real))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
