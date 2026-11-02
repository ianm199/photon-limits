#!/usr/bin/env python3
"""Write a sparse-ldos-v1 spec (certifier/README.md, "sparse-ldos mode").

Usage: make_sparse_spec.py DENSE_SPEC.json GRID.json OUT.json

DENSE_SPEC is a dense-ldos-v1 spec (chi, incident field, rho_vac,
normalization, sense). GRID is the grid description that came with the dense
G (instances/dense/*.spec.json): FDFD dimensions, PML cells, h, the source
cell and the design square. The script writes the stretched-coordinate PML
profile 1/s at integer and half-integer points, with s = 1 + i sigma / omega,
sigma = sigma_max (depth / npml)^3 and sigma_max = -(order + 1) ln R / (2 npml h),
order 3 and R = 1e-8, as the grid description states. The certifier reads
those arrays as data; it does not recompute the profile.
"""
import json
import math
import sys

import numpy as np


def profile(n, npml, h, omega, half):
    pos = np.arange(n) + (0.5 if half else 0.0)
    smax = -(3 + 1) * math.log(1e-8) / (2 * npml * h)
    depth = np.maximum(npml - pos, 0) + np.maximum(pos - (n - 1 - npml), 0)
    depth = np.clip(depth / npml, 0, 1)
    inv = 1.0 / (1 + 1j * smax * depth**3 / omega)
    return {"re": [float(v) for v in inv.real], "im": [float(v) for v in inv.imag]}


def main():
    dense = json.load(open(sys.argv[1]))
    grid = json.load(open(sys.argv[2]))
    g, geo = grid["grid"], grid["geometry"]
    if "pml" in g and "order 3" not in g["pml"] or "R = 1e-8" not in g.get("pml", "R = 1e-8"):
        sys.exit("unsupported PML description: " + g["pml"])
    nx, ny = g["fdfd_dims"]
    h = g["h"]
    npml = g["pml_cells"]
    omega = 2 * math.pi
    L = geo["L_cells"]
    if dense["n_px"] != L * L:
        sys.exit("n_px does not match the design square")
    out = {
        "format": "sparse-ldos-v1",
        "name": dense.get("name", "") + "-sparse",
        "grid": {
            "nx": nx,
            "ny": ny,
            "inv_h2": 1.0 / (h * h),
            "omega_sq": omega * omega,
            "inv_s_x_int": profile(nx, npml, h, omega, False),
            "inv_s_x_half": profile(nx, npml, h, omega, True),
            "inv_s_y_int": profile(ny, npml, h, omega, False),
            "inv_s_y_half": profile(ny, npml, h, omega, True),
        },
        "design": {"x0": geo["design_first_cell"][0], "y0": geo["design_first_cell"][1], "lx": L, "ly": L},
        "source": {"ix": geo["source_cell"][0], "iy": geo["source_cell"][1]},
        "chi": dense["chi"],
        "incident_field": dense["incident_field"],
        "rho_vac": dense["rho_vac"],
        "normalization": {k: dense["normalization"][k] for k in ("w_re", "w_im", "kappa")},
        "sense": dense["sense"],
        "identity_direction_index": 2 * dense["n_px"] + 1,
        "provenance": f"certifier/scripts/make_sparse_spec.py from {sys.argv[1]} and {sys.argv[2]}",
    }
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)


if __name__ == "__main__":
    main()
