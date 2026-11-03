"""Does a mode-converter G_design have the Toeplitz-plus-low-rank shape the LDOS FFT products use?

G_design = free-space kernel on the design pixels (Toeplitz in pixel offsets) + the waveguide
correction from eliminating the background. Reports ||G - T|| / ||G|| for the best Toeplitz fit,
the free-space part's own Toeplitz error, and the numerical rank of G_design - free space at
1e-14, 1e-10 and 1e-6 of ||G_design||_2.

Usage: research/modeconv/toeplitz_check.py CASE [CASE ...]
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
import modeconv as mc  # noqa: E402
from modeconv_scale_design import problem  # noqa: E402


def toeplitz_rel(G, rc):
    dr = rc[:, 0][:, None] - rc[:, 0][None, :]
    dc = rc[:, 1][:, None] - rc[:, 1][None, :]
    k = ((dr - dr.min()) * (dc.max() - dc.min() + 1) + (dc - dc.min())).ravel()
    cnt = np.bincount(k)
    mean = (np.bincount(k, G.real.ravel()) + 1j * np.bincount(k, G.imag.ravel())) / np.maximum(cnt, 1)
    return float(np.linalg.norm(G - mean[k].reshape(G.shape)) / np.linalg.norm(G))


def main():
    for case in sys.argv[1:]:
        p = problem(case)
        rc = p.phys.design_idx
        pos = p.grid.pos(rc)
        free = p.grid.k ** 2 * mc.generate_op(pos, pos, p.grid.k, p.grid.h, mc.kernel2d) * p.params["contrast"]
        s = np.linalg.svd(p.phys.G_design - free, compute_uv=False)
        sg = np.linalg.norm(p.phys.G_design, 2)
        print(json.dumps(dict(case=case, pixels=p.design_count, G_design_vs_toeplitz=toeplitz_rel(p.phys.G_design, rc),
                              free_space_vs_toeplitz=toeplitz_rel(free, rc),
                              remainder_rank={f"{t:g}": int(np.sum(s > t * sg)) for t in (1e-14, 1e-10, 1e-6)})))


if __name__ == "__main__":
    main()
