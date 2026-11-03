"""Best designs under a transmission floor: maximize purity subject to T(theta) >= tau, where T is
output power relative to the straight waveguide (as builder/modeconv_floor.py defines it).

L-BFGS-B on -purity + beta * max(0, log tau - log T)^2 with beta raised 1e2 .. 1e6, from a
start design (or the straight waveguide, or a seed). `--binarize` then runs the penalty
continuation of modeconv_scale_design.py binarize with the floor term kept, and keeps the best
thresholded design that meets the floor. Every reported design is re-evaluated by a fresh solve.

The straight waveguide is mirror-symmetric, so purity and its gradient vanish there; `--jitter J`
adds J * (uniform - 1/2) from `--seed` to the start, clipped to [0, 1].

Usage: research/modeconv/floor_design.py --case 60x96-d2 --tau 0.1 [--theta F | --seed S | --straight]
       [--jitter J] [--binarize] [--maxfun 1500] --out OUT.txt
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from modeconv_scale_design import log_transmission, objective, problem, purity, read_theta, solve, write_theta  # noqa: E402
from transmission import reference_power, straight_waveguide, transmission  # noqa: E402


def stored_ratio(p, th):
    """S = ||y||^2 / ||z_t||^2, the quantity the --cap row of builder/modeconv_floor.py bounds."""
    _, z, zt = solve(p, th)
    y = th * z
    return float(np.vdot(y, y).real / np.vdot(zt, zt).real)


def penalized(p, tau, p_ref, beta, bin_beta=0.0):
    lt = np.log(tau * p_ref)

    def fg(th):
        f, g = objective(p, th)  # -1e4 purity
        lT, gT = log_transmission(p, th)
        v = max(0.0, lt - lT)
        f = f + 1e4 * beta * v * v
        g = g - 1e4 * beta * 2 * v * gT
        if bin_beta:
            f += bin_beta * float(np.sum(th * (1 - th)))
            g = g + bin_beta * (1 - 2 * th)
        return f, g
    return fg


def run(fg, th, maxfun):
    r = minimize(fg, th, jac=True, method="L-BFGS-B", bounds=[(0.0, 1.0)] * len(th),
                 options=dict(maxcor=20, ftol=1e-15, gtol=1e-12, maxiter=100000, maxfun=maxfun))
    return r.x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--tau", type=float, required=True)
    ap.add_argument("--theta")
    ap.add_argument("--seed", type=int)
    ap.add_argument("--straight", action="store_true")
    ap.add_argument("--jitter", type=float, default=0.0)
    ap.add_argument("--maxfun", type=int, default=1500)
    ap.add_argument("--binarize", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.time()
    p = problem(a.case)
    p_ref = reference_power(p)
    if a.theta:
        th, start = read_theta(a.theta), a.theta
    elif a.straight:
        th, start = straight_waveguide(p), "straight waveguide"
    else:
        th, start = np.random.default_rng(a.seed).random(p.design_count), f"seed {a.seed}"
    if a.jitter:
        th = np.clip(th + a.jitter * (np.random.default_rng(a.seed).random(len(th)) - 0.5), 0.0, 1.0)
        start += f", jitter {a.jitter:g} seed {a.seed}"
    rows = [dict(stage="start", purity=purity(p, th), T=transmission(p, th, p_ref))]
    for beta in (1e2, 1e4, 1e6):
        th = run(penalized(p, a.tau, p_ref, beta), th, a.maxfun // 3)
        rows.append(dict(stage=f"floor beta {beta:g}", purity=purity(p, th), T=transmission(p, th, p_ref)))
    best_gray = th.copy()
    out = dict(case=a.case, tau=a.tau, start=start, pixels=len(th), P_ref=p_ref,
               purity_gray=purity(p, best_gray), T_gray=transmission(p, best_gray, p_ref),
               S_gray=stored_ratio(p, best_gray))
    write_theta(a.out, best_gray)
    if a.binarize:
        best, best_th = -1.0, None
        for bb in (1.0, 4.0, 16.0, 64.0, 256.0, 1024.0):
            th = run(penalized(p, a.tau, p_ref, 1e6, bb), th, a.maxfun // 6)
            tb = (th > 0.5).astype(float)
            pb, Tb = purity(p, tb), transmission(p, tb, p_ref)
            rows.append(dict(stage=f"binarize {bb:g}", purity_relaxed=purity(p, th), purity=pb, T=Tb))
            if Tb >= a.tau and pb > best:
                best, best_th = pb, tb
        if best_th is not None:
            out |= dict(purity_binary=purity(p, best_th), T_binary=transmission(p, best_th, p_ref),
                        S_binary=stored_ratio(p, best_th))
            write_theta(a.out.replace(".txt", "-binary.txt"), best_th)
        else:
            out |= dict(purity_binary=None, T_binary=None)
    out |= dict(stages=rows, seconds=round(time.time() - t0, 1))
    with open(a.out + ".json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "stages"}))


if __name__ == "__main__":
    main()
