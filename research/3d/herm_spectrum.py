"""Extremes of Herm(chi^-1 - G0) on the ball: spherical-wave blocks against voxel instances.

  herm_spectrum.py --R 0.2 --lmax 16 --nrad 32 64 [--npz VOXEL.npz ...]

The global dual's l1 range is set by the most negative eigenvalue of Herm U, so a spurious mode
there moves the bound. Prints, for each (l, sector), the smallest eigenvalue and the share of its
eigenvector in the inner half of the radius, and the same extremes for each voxel instance.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sphere_bound as sb  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, required=True)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--lmax", type=int, default=16)
    ap.add_argument("--nrad", type=int, nargs="+", default=[32, 64])
    ap.add_argument("--npz", nargs="*", default=[])
    a = ap.parse_args()
    for nrad in a.nrad:
        rows = []
        for l in range(1, a.lmax + 1):
            for sector in ("M", "N"):
                G, _ = sb.blocks(l, sector, a.R, nrad)
                n = len(G)
                U = np.eye(n) / a.chi - G
                d, V = np.linalg.eigh(0.5 * (U + U.conj().T))
                v = np.abs(V[:, 0]) ** 2
                shell = np.arange(n) % nrad
                rows.append({"l": l, "sector": sector, "dmin": float(d[0]), "d2": float(d[1]), "dmax": float(d[-1]),
                             "inner_half_weight": float(v[shell < nrad // 2].sum())})
        rows.sort(key=lambda r: r["dmin"])
        print(json.dumps({"case": "sphere", "nrad": nrad, "lowest": rows[:6]}))
    for f in a.npz:
        z = np.load(f)
        G = z["G"]
        U = np.eye(len(G)) / a.chi - G
        d = np.linalg.eigvalsh(0.5 * (U + U.conj().T))
        print(json.dumps({"case": "voxel", "npz": os.path.basename(f), "N": len(G), "dmin": [float(x) for x in d[:6]],
                          "dmax": float(d[-1])}))


if __name__ == "__main__":
    main()
