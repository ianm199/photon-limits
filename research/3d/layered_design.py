"""Layered-sphere designs for the 2008.08168 ball: an exact physical floor under the zone bounds.

  layered_design.py --R 0.3 --levels 16 32 64 128 256 [--restarts 8] [--model-check 64]

A design fills a subset of N equal-thickness radial cells of the ball with chi. A radial-only
pattern does not mix harmonics, so each (l, polarization) scatters independently and the exact
multilayer Mie coefficients follow from one log-derivative recursion outward through the layers.
The radiated enhancement of the tangential dipole at R + d is the outgoing-multipole sum of
sphere_bound.mie_radiated with those coefficients. Every value is the radiated power of a buildable
structure, truncated only in the multipole sum (checked against a larger nmax).

The recursion: in a layer of index n and permittivity eps the Riccati radial function is
u = psi(n k r) + c chi(n k r). Across an interface u'/(p u) is continuous, with p = 1 for TE (b)
and p = eps for TM (a). Greedy single-cell flips from several starts on the coarsest grid; the best
masks are split in two and re-searched at each finer level.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.special import spherical_jn, spherical_yn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sphere_bound as sb  # noqa: E402

K, RHO0 = sb.K, sb.RHO0
RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def riccati(n, rho):
    """psi, psi', chi, chi' with psi = rho j_n(rho), chi = rho y_n(rho), derivatives in rho."""
    j, dj = spherical_jn(n, rho), spherical_jn(n, rho, derivative=True)
    y, dy = spherical_yn(n, rho), spherical_yn(n, rho, derivative=True)
    return rho * j, j + rho * dj, rho * y, y + rho * dy


class Layered:
    """Exact multipole response of an N-cell layered ball to a tangential dipole at R + d."""

    def __init__(self, R, d, chi, ncell, nmax):
        self.ncell = ncell
        self.n = np.arange(1, nmax + 1)
        self.eps = np.array([1.0 + 0j, 1.0 + complex(chi)])
        self.idx = np.sqrt(self.eps)
        r = np.linspace(0.0, R, ncell + 1)[1:]                         # edges 1..N
        self.T = [riccati(self.n[None, :], (self.idx[s] * K * r)[:, None]) for s in (0, 1)]
        x = K * R
        psi, dpsi, ch, dch = riccati(self.n, x)
        self.out = (psi, dpsi, psi + 1j * ch, dpsi + 1j * dch)          # psi, psi', xi, xi' at kR
        x0 = K * (R + d)
        self.x0 = x0
        j0, dj0 = spherical_jn(self.n, x0), spherical_jn(self.n, x0, derivative=True)
        h0 = j0 + 1j * spherical_yn(self.n, x0)
        dh0 = dj0 + 1j * spherical_yn(self.n, x0, derivative=True)
        self.j0, self.h0 = j0, h0
        self.Dj0, self.Dh0 = j0 + x0 * dj0, h0 + x0 * dh0                # [x j]', [x h]'

    def coeffs(self, mask):
        """(a_n, b_n) for a boolean cell mask, innermost cell first."""
        mats = np.asarray(mask, dtype=int)
        cuts = np.flatnonzero(np.diff(mats)) + 1                         # edges where the material changes
        starts = np.concatenate([[0], cuts])
        ends = np.concatenate([cuts, [self.ncell]])
        Q = {}
        for s0, e0 in zip(starts, ends):
            s = mats[s0]
            nk, p = self.idx[s] * K, {"te": 1.0, "tm": self.eps[s]}
            psi, dpsi, ch, dch = self.T[s]
            for pol in ("te", "tm"):
                if s0 == 0:
                    num, den = dpsi[e0 - 1], psi[e0 - 1]
                else:
                    L = p[pol] * Q[pol] / nk
                    i = s0 - 1                                           # edge s0 sits at row s0 - 1
                    c = (dpsi[i] - L * psi[i]) / (L * ch[i] - dch[i])
                    num, den = dpsi[e0 - 1] + c * dch[e0 - 1], psi[e0 - 1] + c * ch[e0 - 1]
                Q[pol] = nk * num / den / p[pol]
        psi, dpsi, xi, dxi = self.out
        Lb, La = Q["te"] / K, Q["tm"] / K
        b = (dpsi - Lb * psi) / (dxi - Lb * xi)
        a = (dpsi - La * psi) / (dxi - La * xi)
        return a, b

    def eta(self, mask):
        """(radiated, total) decay rate over vacuum."""
        a, b = self.coeffs(mask)
        w = 2 * self.n + 1
        rad = 0.75 * np.sum(w * (np.abs(self.j0 - b * self.h0) ** 2 + np.abs((self.Dj0 - a * self.Dh0) / self.x0) ** 2))
        tot = 1 - 0.75 * np.real(np.sum(w * (b * self.h0**2 + a * (self.Dh0 / self.x0) ** 2)))
        return float(rad), float(tot)


def greedy(md, W, max_sweeps=60):
    cur = md.eta(W)[0] if W.any() else 1.0
    sweeps, improved = 0, True
    while improved and sweeps < max_sweeps:
        improved, sweeps = False, sweeps + 1
        for c in range(md.ncell):
            W[c] = ~W[c]
            v = md.eta(W)[0] if W.any() else 1.0
            if v > cur + 1e-12:
                cur, improved = v, True
            else:
                W[c] = ~W[c]
    return cur, W, sweeps


def checks(a):
    md = Layered(a.R, a.d, a.chi, 64, a.nmax)
    _, an, bn = sb.mie_ldos.mie_coefficients(sb.K * a.R, np.sqrt(1 + complex(a.chi)), a.nmax)
    full = np.ones(64, dtype=bool)
    af, bf = md.coeffs(full)
    rng = np.random.default_rng(1)
    W = rng.random(64) < 0.5
    real = Layered(a.R, a.d, complex(a.chi).real, 64, a.nmax)
    rad_r, tot_r = real.eta(W)
    big = Layered(a.R, a.d, a.chi, 64, a.nmax + 30)
    emit({"case": "layered-check",
          "homogeneous_vs_mie_coeff_err": float(max(np.abs(af - an).max(), np.abs(bf - bn).max())),
          "homogeneous_vs_mie_radiated_rel": md.eta(full)[0] / sb.mie_radiated(a.R, a.R + a.d, complex(a.chi), "tangential") - 1,
          "vacuum_eta_minus_1": md.eta(np.zeros(64, dtype=bool))[0] - 1,
          "real_chi_random_mask_total_vs_radiated_rel": tot_r / rad_r - 1,
          "nmax_plus_30_change_rel": big.eta(W)[0] / md.eta(W)[0] - 1,
          "random_mask_eta_rad": md.eta(W)[0]})


def model_check(a, W):
    """The same layered mask in the l <= 24 Galerkin model (one polar band): residual and agreement."""
    import sphere_design as sd
    n = len(W)
    md = sd.Model(a.R, a.d, complex(a.chi), 24, n, [(0.0, np.pi)], 64)
    eta_m, P = md.solve(W[None, :], True)
    emit({"case": "layered-model-check", "ncell": n, "eta_exact": Layered(a.R, a.d, a.chi, n, a.nmax).eta(W)[0],
          "eta_model_l24": eta_m, "model_residual_abs": abs(md.residual(P))})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--nmax", type=int, default=50)
    ap.add_argument("--levels", type=int, nargs="+", default=[16, 32, 64, 128, 256])
    ap.add_argument("--restarts", type=int, default=12)
    ap.add_argument("--keep", type=int, default=3, help="masks carried to each finer level")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--model-check", type=int, default=64, help="level whose best mask is re-solved in the l <= 24 model (0: skip)")
    a = ap.parse_args()
    checks(a)
    rng = np.random.default_rng(a.seed)
    n0 = a.levels[0]
    starts = [np.zeros(n0, dtype=bool), np.ones(n0, dtype=bool)] + [rng.random(n0) < 0.5 for _ in range(a.restarts)]
    pool = []
    for lev, n in enumerate(a.levels):
        t = time.perf_counter()
        md = Layered(a.R, a.d, a.chi, n, a.nmax)
        if lev:
            starts = [np.repeat(W, n // len(W)) for _, W in pool]
        res = []
        for i, W in enumerate(starts):
            v, W, sw = greedy(md, W.copy())
            res.append((v, W))
            emit({"case": "layered-restart", "ncell": n, "start": i, "eta_rad": v, "fill": float(W.mean()), "sweeps": sw})
        res.sort(key=lambda x: -x[0])
        pool = res[: a.keep]
        v, W = pool[0]
        emit({"case": "layered-level", "ncell": n, "eta_rad_best": v, "eta_total_best": md.eta(W)[1],
              "fill": float(W.mean()), "mask": W.astype(int).tolist(), "seconds": round(time.perf_counter() - t, 1)})
        if n == a.model_check:
            model_check(a, W)
    v, W = pool[0]
    emit({"case": "layered-design", "R": a.R, "d": a.d, "chi": str(a.chi), "nmax": a.nmax, "ncell": len(W),
          "eta_rad_best": v, "mask": W.astype(int).tolist()})


if __name__ == "__main__":
    main()
