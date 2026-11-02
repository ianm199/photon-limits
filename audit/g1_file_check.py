#!/usr/bin/env python3
"""Checks a G1 SDPA file term by term against the independent forward model.

For each test design theta, the physical point is x = (Re y, Im y, a) with
y = theta * z on the design pixels (z from audit/g1_forward.py, unit source)
and a = 1 / b_scale. If the file encodes the physics, then for every design:
  x^T F_801 x = ||w||^2            (weighted output power, Q-bar)
  x^T F_0 x   = |c^H w|^2          (power in mode 2, P-bar)
  x^T F_i x   = -theta_i (1 - theta_i) (Re or Im z_i)^2   (i <= 2N; <= 0)
and for the phase-equality file, the extra rows give Im(conj(y_i) z_i) = 0.

Usage: g1_file_check.py FILE.dat-s B_SCALE [n]
"""

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "verify2"))
import g1_forward  # noqa: E402
import verify2  # noqa: E402


def quad_forms(ent, m, x):
    mat, i, j, v = ent["mat"], ent["i"] - 1, ent["j"] - 1, ent["v"]
    sdp = ent["blk"] == 1
    w = np.where(i == j, 1.0, 2.0) * v * x[np.minimum(i, len(x) - 1)] * x[np.minimum(j, len(x) - 1)]
    return np.bincount(mat[sdp], weights=w[sdp], minlength=m + 1)


def main():
    path, b_scale = sys.argv[1], float(sys.argv[2])
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    m, nb, sizes, c, ent, _ = verify2.read_sdpa(path)
    cv = g1_forward.Converter(n=n)
    N = len(cv.design)
    rng = np.random.default_rng(7)
    julia = os.path.join(os.path.dirname(HERE), "runs/20261101T234000Z-cpu-g1-original-julia-physicalbounds-scs/julia_lbfgs_theta_purity.txt")
    designs = {}
    if N == 400:
        designs["julia_lbfgs"] = np.loadtxt(julia)
    designs.update({"uniform_0.5": np.full(N, 0.5), "all_1": np.ones(N), "random_a": rng.random(N),
                    "random_b": rng.random(N), "binary_random": (rng.random(N) < 0.5).astype(float)})
    for extra in sys.argv[4:]:
        designs[os.path.basename(extra)] = np.loadtxt(extra)
    out = {}
    for name, th in designs.items():
        f, u = cv.purity(th)
        z = u[cv.design]
        y = th * z
        wout = cv.w * u[cv.out]
        x = np.r_[y.real, y.imag, 1.0 / b_scale]
        q = quad_forms(ent, m, x)
        nd = 2 * N
        cons = q[1:nd + 1]
        zr = np.r_[z.real, z.imag]
        thr = np.r_[th, th]
        expect = -thr * (1 - thr) * zr ** 2
        scale_c = float(np.max(np.abs(np.r_[y.real, y.imag] * zr)))
        row = dict(purity_forward=f, xFnormx=q[nd + 1], w2=float(np.vdot(wout, wout).real),
                   xF0x=q[0], cw2=float(abs(np.vdot(cv.c, wout)) ** 2),
                   purity_from_file=q[0] / q[nd + 1],
                   cons_max=float(cons.max()), cons_violated=int(np.sum(cons > 1e-12 * scale_c)),
                   cons_vs_identity_maxrel=float(np.max(np.abs(cons - expect)) / scale_c))
        if m > nd + 2:  # extra equality rows (phase constraint file)
            extra = q[nd + 3:] if m >= nd + 3 else np.array([])
            pe = (y.conj() * z).imag
            row["extra_rows"] = int(len(extra))
            row["extra_max_abs"] = float(np.max(np.abs(extra))) if len(extra) else None
            row["extra_scale"] = float(np.max(np.abs(y.conj() * z)))
        out[name] = row
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
