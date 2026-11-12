"""Carry a certified dual from a coarse grid to the K-times finer grid of the same instance.

builder/ldos_field.py --refine K splits every design pixel into K x K fine pixels. This script
gives each fine pixel its coarse pixel's multiplier, rescaled so the Lagrangian keeps its
physical value, then picks the overall scale and the (s, s) entry that minimize the fine-grid
bound for that multiplier pattern (both in closed form, from three sparse solves). The result is
a candidate dual for the fine instance. `certify sparse-ldos` on the fine spec decides whether
it is feasible, so a certified value is an upper bound on the fine-grid problem that needed no
fine-grid solve.

Scaling. With amplitude a (sense.scale) and physical multipliers gamma_hat, gamma = gamma_hat / a^3
per unit of constrained area, so gamma_fine = gamma_coarse (a_c / a_f)^3 / K^2.

Usage: env/sparse.sh research/grid/dual_transfer.py --coarse-spec C.json --coarse-y Y.npy
           --fine-spec F.json --factor 3 --out Y_fine.npy [--margin 1e-6]
Prints one JSON line with the coarse bound and the uncertified fine value.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "lowerbound"))
from bound_seed import dual_point  # noqa: E402


def build_y(a, b, sigma, nz):
    """The dual vector with pixel multipliers (a, b) and (s, s) entry sigma."""
    ym = sigma / nz["kappa"]
    y = np.empty(2 * a.size + 1)
    y[0:-1:2] = a + ym * nz["w_re"]
    y[1:-1:2] = b + ym * nz["w_im"]
    y[-1] = ym
    return y


def sigma_min(spec, a, b):
    """The smallest (s, s) entry that keeps F PSD on null(L), if its (u, P) block is PD there."""
    nz = spec["normalization"]
    y = build_y(a, b, 1.0, nz)
    return 1.0 - dual_point(spec, y)[2]["q_min"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coarse-spec", required=True)
    ap.add_argument("--coarse-y", required=True)
    ap.add_argument("--fine-spec", required=True)
    ap.add_argument("--factor", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--margin", type=float, default=1e-6)
    args = ap.parse_args()
    cs, fs = json.load(open(args.coarse_spec)), json.load(open(args.fine_spec))
    yc = np.load(args.coarse_y)
    K = args.factor
    Lc, Lf = cs["design"]["lx"], fs["design"]["lx"]
    assert Lf == K * Lc and cs["design"]["ly"] == Lc and fs["design"]["ly"] == Lf
    nzc, nzf = cs["normalization"], fs["normalization"]
    ymc = yc[-1]
    a_c = yc[0:-1:2] - ymc * nzc["w_re"]
    b_c = yc[1:-1:2] - ymc * nzc["w_im"]
    amp = (cs["sense"]["scale"] / fs["sense"]["scale"]) ** 3 / K**2
    fine_to_coarse = (np.arange(Lf)[:, None] // K * Lc + np.arange(Lf)[None, :] // K).ravel()
    a1, b1 = amp * a_c[fine_to_coarse], amp * b_c[fine_to_coarse]

    # sigma_min(theta) = alpha theta + beta + gamma / theta for multipliers theta (a1, b1)
    th = np.array([0.5, 1.0, 2.0])
    sig = np.array([sigma_min(fs, t * a1, t * b1) for t in th])
    alpha, beta, gamma = np.linalg.solve(np.stack([th, np.ones(3), 1 / th], axis=1), sig)
    theta = float(np.sqrt(gamma / alpha)) if alpha > 0 and gamma > 0 else 1.0
    sigma = sigma_min(fs, theta * a1, theta * b1)
    yf = build_y(theta * a1, theta * b1, sigma * (1 + args.margin), nzf)
    np.save(args.out, yf)

    def eta(spec, s):
        return spec["sense"]["offset"] + spec["sense"]["scale"] * s

    print(json.dumps(dict(
        coarse_bound=eta(cs, nzc["kappa"] * ymc), fine_value_theta1=eta(fs, float(sig[1])),
        theta=theta, fine_value=eta(fs, float(sigma)), fine_value_with_margin=eta(fs, float(sigma) * (1 + args.margin)),
        fit=[float(alpha), float(beta), float(gamma)], out=args.out)))


if __name__ == "__main__":
    main()
