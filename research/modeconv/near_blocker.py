"""Near-blocker probe: can a physical design reach purity -> 1 by steering a nearly blocked output?

At a design that nearly blocks the output, z_t is small, and a small change of theta moves z_t
along the Jacobian J = dz_t/dtheta. If J reaches the target mode c, a design whose output is
s * c plus a residual much smaller than s has purity near 1, whatever its transmission.

Usage: research/modeconv/near_blocker.py --case 60x96-d2 --theta BLOCKER.txt [--s 1e-3 ...]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
from scipy.optimize import least_squares

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
from modeconv_scale_design import problem, read_theta, solve, write_theta  # noqa: E402


def jac(p, theta):
    """z_t and J = dz_t/dtheta (complex, nt x n)."""
    ph = p.phys
    lu, z, zt = solve(p, theta)
    # dz_t/dtheta_j = (G_t - G_t Theta (I + G_d Theta)^-1 G_d) e_j z_j
    # rows of G_t Theta (I + G_d Theta)^-1: solve (I + G_d Theta)^T u = Theta G_t^T
    U = sla.lu_solve(lu, (theta[:, None] * ph.G_target.T), trans=1)
    K = ph.G_target - U.T @ ph.G_design
    return zt, z, K * z[None, :]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--theta", required=True)
    ap.add_argument("--s", type=float, nargs="+", default=[1e-2, 1e-3])
    ap.add_argument("--max-nfev", type=int, default=60)
    ap.add_argument("--out")
    a = ap.parse_args()
    p = problem(a.case)
    th0 = read_theta(a.theta)
    c = p.c
    zt0, _, J = jac(p, th0)
    open_zt = solve(p, np.zeros_like(th0))[2]
    sv = np.linalg.svd(np.vstack([np.hstack([J.real]), np.hstack([J.imag])]), compute_uv=False)
    rep = dict(case=a.case, pixels=len(th0), start=a.theta,
               out_power_open=float(np.vdot(open_zt, open_zt).real),
               out_power_start=float(np.vdot(zt0, zt0).real),
               purity_start=float(abs(np.vdot(c, zt0)) ** 2 / np.vdot(zt0, zt0).real),
               jac_sv=[float(sv[0]), float(sv[60]), float(sv[100]), float(sv[119]), float(sv[121])],
               runs=[])
    # target direction: J reaches c?  least-squares coefficient residual
    Jr = np.vstack([J.real, J.imag])
    cr = np.concatenate([c.real, c.imag])
    coef, *_ = np.linalg.lstsq(Jr, cr, rcond=None)
    rep["c_in_range_resid"] = float(np.linalg.norm(Jr @ coef - cr))
    for s in a.s:
        t0 = time.time()

        def res(th):
            _, _, zt = solve(p, th)
            proj = np.vdot(c, zt)
            perp = zt - c * proj
            return np.concatenate([perp.real, perp.imag, [abs(proj) - s]]) / s

        def jfun(th):
            zt, _, J = jac(p, th)
            proj = np.vdot(c, zt)
            dproj = c.conj() @ J
            Jp = J - np.outer(c, dproj)
            dabs = np.real(np.conj(proj) * dproj) / max(abs(proj), 1e-300)
            return np.vstack([Jp.real, Jp.imag, dabs[None, :]]) / s

        r = least_squares(res, th0, jac=jfun, bounds=(0.0, 1.0), method="trf", max_nfev=a.max_nfev,
                          xtol=1e-14, ftol=1e-14, gtol=1e-14)
        _, _, zt = solve(p, r.x)
        pur = float(abs(np.vdot(c, zt)) ** 2 / np.vdot(zt, zt).real)
        row = dict(s=s, purity=pur, out_power=float(np.vdot(zt, zt).real),
                   transmission_rel_open=float(np.vdot(zt, zt).real / np.vdot(open_zt, open_zt).real),
                   nfev=int(r.nfev), seconds=round(time.time() - t0, 1),
                   theta_minmax=[float(r.x.min()), float(r.x.max())])
        rep["runs"].append(row)
        print(json.dumps(row), flush=True)
        if a.out:
            write_theta(f"{a.out}-s{s:g}.txt", r.x)
    print(json.dumps({k: v for k, v in rep.items() if k != "runs"}))


if __name__ == "__main__":
    main()
