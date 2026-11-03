"""How much polarization can a real design hold per unit output? Maximizes S(theta) = ||y||^2 / ||z_t||^2
(the trace of the normalized SDP point, less alpha^2) over theta in [0, 1]^n with the transmission floor
T(theta) >= tau as a penalty.

S is a lower bound on the relaxation's largest trace at that floor (the aux value). If real designs
reach S comparable to the relaxation's runaway trace, the large-trace directions are physical
(high-Q resonances) and no physics constraint can remove them; if S stays small, they are a
relaxation artifact.

Usage: research/modeconv/stored_energy.py --case 20x32-d3 --tau 0.1 --starts 4 --maxfun 2000
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from modeconv_scale_design import log_transmission, problem, solve  # noqa: E402
from transmission import reference_power, straight_waveguide  # noqa: E402


def log_stored(p, theta):
    """log ||y||^2 and its gradient in theta, y = theta * z, (I + G Theta) z = b."""
    ph = p.phys
    lu, z, _ = solve(p, theta)
    y = theta * z
    f = np.vdot(y, y).real
    w = theta * y  # d||y||^2 / d conj(z) restricted to the Theta z dependence, times 1/2
    q = sla.lu_solve(lu, w, trans=2)
    r = ph.G_design.conj().T @ q
    g = 2 * theta * np.abs(z) ** 2 - 2 * np.real(np.conj(r) * z)
    return np.log(f), g / f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--tau", type=float, default=0.1)
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--maxfun", type=int, default=2000)
    ap.add_argument("--gradcheck", action="store_true")
    ap.add_argument("--first-start", type=int, default=0)
    ap.add_argument("--out", help="write the best design here")
    a = ap.parse_args()
    p = problem(a.case)
    p_ref = reference_power(p)
    lt = np.log(a.tau * p_ref)
    if a.gradcheck:
        th = np.random.default_rng(0).uniform(0.2, 0.8, p.design_count)
        f, g = log_stored(p, th)
        worst = 0.0
        for k in np.random.default_rng(1).choice(len(th), 6, replace=False):
            e = np.zeros_like(th)
            e[k] = 1e-6
            fd = (log_stored(p, th + e)[0] - log_stored(p, th - e)[0]) / 2e-6
            worst = max(worst, abs(fd - g[k]) / max(1.0, abs(fd)))
        print(json.dumps(dict(gradcheck_max_rel=worst)))
        return

    def fg(th, beta):
        fs, gs = log_stored(p, th)
        ft, gt = log_transmission(p, th)
        v = max(0.0, lt - ft)
        return -(fs - ft) + beta * v * v, -(gs - gt) - beta * 2 * v * gt

    rows = []
    best = (-1.0, None)
    for s in range(a.first_start, a.first_start + a.starts):
        rng = np.random.default_rng(s)
        th = rng.random(p.design_count) if s else np.clip(straight_waveguide(p) + 0.1 * (rng.random(p.design_count) - 0.5), 0, 1)
        t0 = time.time()
        for beta in (1.0, 100.0, 1e4):
            th = minimize(fg, th, args=(beta,), jac=True, method="L-BFGS-B", bounds=[(0.0, 1.0)] * len(th),
                          options=dict(maxcor=20, ftol=1e-15, gtol=1e-12, maxfun=a.maxfun // 3)).x
        _, z, zt = solve(p, th)
        y = th * z
        S = float(np.vdot(y, y).real / np.vdot(zt, zt).real)
        T = float(np.vdot(zt, zt).real / p_ref)
        rows.append(dict(start=s, S=S, T=T, binary_fraction=float(np.mean((th < 1e-3) | (th > 1 - 1e-3))),
                         seconds=round(time.time() - t0, 1)))
        print(json.dumps(rows[-1]), flush=True)
        if S > best[0]:
            best = (S, th.copy())
    if a.out:
        np.savetxt(a.out, best[1])
    print(json.dumps(dict(case=a.case, tau=a.tau, pixels=p.design_count, S_max=max(r["S"] for r in rows))))


if __name__ == "__main__":
    main()
