"""Scan the spherical-wave dual over (l1, l2): where is its minimum, and where is it finite?

  sphere_scan.py --R 0.2 --lmax 16 --nrad 32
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
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--lmax", type=int, default=16)
    ap.add_argument("--nrad", type=int, default=32)
    a = ap.parse_args()
    bl = sb.build(a.R, a.d, a.chi, a.lmax, a.nrad, "tangential")
    D, beta, gam = sb.dual_fn(bl, a.chi, "radiative")
    # Feasible l1 range at each l2: eigenvalues of Herm U over all blocks bound it.
    d_all = np.concatenate([np.linalg.eigvalsh(0.5 * ((np.eye(len(b["u"])) / a.chi - b["G"])
                                                      + (np.eye(len(b["u"])) / a.chi - b["G"]).conj().T)) for b in bl])
    print(json.dumps({"herm_u_eig_min": float(d_all.min()), "herm_u_eig_max": float(d_all.max()),
                      "beta": beta, "gamma": gam}))
    best = (np.inf, None)
    for l2 in np.concatenate([-np.logspace(-6, 2, 9), np.logspace(-8, 4, 49)]):
        lo, hi = -1e9, 1e9
        # Dg = beta + l2 gam - l1 d > 0 for every eigenvalue d.
        c = beta + l2 * gam
        for dv in (d_all.min(), d_all.max()):
            if dv > 0:
                hi = min(hi, c / dv)
            elif dv < 0:
                lo = max(lo, c / dv)
        if lo >= hi:
            continue
        l1s = np.linspace(lo, hi, 4003)[1:-1]
        vals = np.array([D((x, l2)) for x in l1s])
        i = int(np.argmin(vals))
        if np.isfinite(vals[i]):
            print(json.dumps({"l2": float(l2), "l1_range": [float(lo), float(hi)], "l1_best": float(l1s[i]),
                              "eta_best": 1 + float(vals[i]), "finite_frac": float(np.isfinite(vals).mean())}))
            if vals[i] < best[0]:
                best = (vals[i], (float(l1s[i]), float(l2)))
    print(json.dumps({"scan_best_eta": 1 + float(best[0]), "at": best[1]}))


if __name__ == "__main__":
    main()
