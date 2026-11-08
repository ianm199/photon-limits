"""Gate for the resonance extrapolation: the 3.70 layered sphere, whose spectrum is known exactly.

  floor_gate.py --res 400 600 800 1000 1200 1400 --freqs 0.992 ... 1.008

Writes the exact multilayer-Mie value at each f (case "exact") and the BOR FDFD value at each
(res, f) as case "validate" records, the format floor_peaks.py reads. Every interface is a sphere,
so the BOR error here comes only from the curved-surface averaging and the Yee grid.
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
import bor_design as b  # noqa: E402
import layered_design as ld  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=float, nargs="+", default=[400])
    ap.add_argument("--freqs", type=float, nargs="+", default=[1.0])
    a = ap.parse_args()
    R, d, chi = 0.3, 0.1, 10 + 0.01j
    cut = np.zeros(512, bool)
    for lo, hi in b.LAYERED[R]:
        cut[lo:hi] = True
    for f in a.freqs:
        b.emit({"case": "exact", "f": f, "eta_rad": float(ld.Layered(R * f, d * f, chi, 512, 50).eta(cut)[0])})
    for res in a.res:
        for f in a.freqs:
            g = b.scaled(f, 1 / res, R, d)
            eps = b.eps_aniso(g, b.shells_ind(R * f, b.LAYERED[R]), 1 + chi)
            ev = b.evaluate(g, eps)
            b.emit({"case": "validate", "f": f, "h": g.h, "res": round(1 / g.h, 3), "n": g.n, "eta_rad": ev["eta_rad"],
                    "factor_s": round(ev["factor_s"], 2)})


if __name__ == "__main__":
    main()
