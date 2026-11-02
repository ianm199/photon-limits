#!/usr/bin/env python3
"""Timing instances for the sparse-ldos mode at any size.

Usage: make_synth_sparse_spec.py L_CELLS IMCHI OUT_SPEC.json OUT_Y.txt

Same geometry as the G4/G5b LDOS family (h = 1/40, 20 PML and 20 margin
cells, the source 8 cells from the design square), with the incident field
and rho_vac from a direct solve of the spec's own operator. The dual is the
normalization alone (y_m = 1, kappa = 2e9), strictly feasible but far from
optimal: the certified value is meaningless, the factorization and residual
costs are those of a real instance of that size.
"""
import json
import math
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def profile(n, npml, h, omega, half):
    pos = np.arange(n) + (0.5 if half else 0.0)
    smax = -(3 + 1) * math.log(1e-8) / (2 * npml * h)
    depth = np.maximum(npml - pos, 0) + np.maximum(pos - (n - 1 - npml), 0)
    depth = np.clip(depth / npml, 0, 1)
    return 1.0 / (1 + 1j * smax * depth**3 / omega)


def operator(px_i, px_h, py_i, py_h, inv_h2, w2):
    def axis(pi, ph):
        n = len(pi)
        cp = pi * ph
        cm = np.concatenate([[0], pi[1:] * ph[:-1]])
        main = -(cp + cm)
        return sp.diags([main, cp[:-1], cm[1:]], [0, 1, -1], shape=(n, n)) * inv_h2
    Lx, Ly = axis(px_i, px_h), axis(py_i, py_h)
    nx, ny = len(px_i), len(py_i)
    lap = sp.kron(Lx, sp.identity(ny)) + sp.kron(sp.identity(nx), Ly)
    return (-lap - w2 * sp.identity(nx * ny)).tocsc()


def main():
    L, imchi = int(sys.argv[1]), float(sys.argv[2])
    h, npml, margin, d = 0.025, 20, 20, 8
    omega = 2 * math.pi
    x0 = npml + margin + d
    nx, ny = x0 + L + margin + npml, npml + margin + L + margin + npml
    y0 = npml + margin
    src = (x0 - d, y0 + L // 2)
    prof = {k: profile(n, npml, h, omega, half) for k, n, half in
            [("inv_s_x_int", nx, False), ("inv_s_x_half", nx, True), ("inv_s_y_int", ny, False), ("inv_s_y_half", ny, True)]}
    M = operator(prof["inv_s_x_int"], prof["inv_s_x_half"], prof["inv_s_y_int"], prof["inv_s_y_half"], 1 / h**2, omega**2)
    b = np.zeros(nx * ny, complex)
    s_flat = src[0] * ny + src[1]
    b[s_flat] = 1j * omega / h**2
    E = spla.splu(M).solve(b)
    pix = np.array([(x0 + i) * ny + (y0 + j) for i in range(L) for j in range(L)])
    scale = 1.0 / np.max(np.abs(E[pix]))
    Ei = scale * E[pix]
    rho = -0.5 * E[s_flat].real
    cx = lambda v: {"re": [float(x) for x in v.real], "im": [float(x) for x in v.imag]}
    spec = {
        "format": "sparse-ldos-v1",
        "name": f"synth-ldos-L{L}-imchi{imchi:g}",
        "grid": {"nx": nx, "ny": ny, "inv_h2": 1 / h**2, "omega_sq": omega**2, **{k: cx(v) for k, v in prof.items()}},
        "design": {"x0": x0, "y0": y0, "lx": L, "ly": L},
        "source": {"ix": src[0], "iy": src[1]},
        "chi": {"re": 5.0, "im": imchi},
        "incident_field": cx(Ei),
        "rho_vac": float(rho),
        "normalization": {"w_re": 0.0, "w_im": 1.0, "kappa": 2e9},
        "sense": {"scale": float(scale), "offset": 1},
        "provenance": "certifier/scripts/make_synth_sparse_spec.py (timing instance)",
    }
    json.dump(spec, open(sys.argv[3], "w"))
    y = np.zeros(2 * L * L + 1)
    y[-1] = 1.0
    np.savetxt(sys.argv[4], y)


if __name__ == "__main__":
    main()
