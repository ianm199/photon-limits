"""Purity and transmission of saved mode-converter designs.

Transmission is output power on the target line relative to the straight waveguide (design
pixels inside the waveguide slab set to 1, the rest 0), which carries mode 1 through unchanged.

Usage: research/modeconv/transmission.py CASE THETA [CASE THETA ...]
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
from modeconv_scale_design import problem, purity, read_theta, solve  # noqa: E402


def straight_waveguide(p):
    rows = p.phys.design_idx[:, 0] * p.grid.h
    return (np.abs(rows - p.params["height"] / 2) <= p.params["wg_width"] / 2).astype(float)


def reference_power(p):
    zo = solve(p, straight_waveguide(p))[2]
    return float(np.vdot(zo, zo).real)


def transmission(p, th, p_ref=None):
    zt = solve(p, th)[2]
    return float(np.vdot(zt, zt).real / (p_ref if p_ref is not None else reference_power(p)))


def main():
    args = sys.argv[1:]
    cache = {}
    for case, path in zip(args[::2], args[1::2]):
        if case not in cache:
            p = problem(case)
            cache[case] = (p, reference_power(p))
            wg = straight_waveguide(p)
            print(json.dumps(dict(case=case, straight_waveguide_pixels=int(wg.sum()), purity_straight=purity(p, wg),
                                  reference_power=cache[case][1])))
        p, p_ref = cache[case]
        th = read_theta(path)
        print(json.dumps(dict(case=case, theta=path, purity=purity(p, th), transmission=transmission(p, th, p_ref),
                              binary=bool(np.all((th == 0) | (th == 1))))))


if __name__ == "__main__":
    main()
