"""Axisymmetric designs for the 2008.08168 ball in the spherical-wave model: the floor under the bounds.

  sphere_design.py --R 0.3 --lmax 16 --nrad 16 --band-edges-deg 0 4 8 ... 180 [--restarts 8]

A design fills a union of zones (radial cell x polar band) with chi. In the l <= lmax model its
polarization solves P = chi Pi_W (E + G P), Pi_W the summed band overlaps on the filled cells, and
its radiated enhancement is 1 - sum_m mult Re(g P)/(2 rho0) - beta sum_m mult |P|^2 (only the
excited m = +/-1 blocks carry the source). Any design is a feasible point of the true problem, so
every bound must sit above every design here up to the model's truncation error (Pi_W is a
compressed indicator, exact as lmax grows). Greedy single-zone flips from several starts.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sphere_bound as sb  # noqa: E402
import sphere_zones as sz  # noqa: E402

K, RHO0 = sb.K, sb.RHO0
RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, required=True)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--lmax", type=int, default=16)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--band-edges-deg", type=float, nargs="+", required=True)
    ap.add_argument("--restarts", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    edges = np.linspace(0.0, a.R, a.nrad + 1)
    be = np.radians(np.asarray(a.band_edges_deg))
    bands = list(zip(be[:-1], be[1:]))
    nb = len(bands)
    U, E, g, mult = sz.block(1, a.lmax, edges, a.R, a.d, a.chi, "tangential")
    _, Os = sz.overlaps(1, a.lmax, bands)
    n = len(U)
    A = Os[0].shape[0]
    G = np.eye(n) / a.chi - U
    beta = K * a.chi.imag / abs(a.chi) ** 2 / (2 * RHO0)
    # Pi for each zone (band b, cell c): O_b (x) e_c e_c^T.
    pis = {}
    for b in range(nb):
        for c in range(a.nrad):
            Dc = np.zeros(a.nrad)
            Dc[c] = 1.0
            pis[(b, c)] = np.kron(Os[b], np.diag(Dc))

    def eta(W):
        if not W.any():
            return 1.0
        Pw = sum(pis[(b, c)] for b, c in zip(*np.nonzero(W)))
        P = np.linalg.solve(np.eye(n) - a.chi * Pw @ G, a.chi * Pw @ E)
        return 1 - mult * float(np.real(g @ P)) / (2 * RHO0) - mult * beta * float(np.real(np.vdot(P, P)))

    full = np.ones((nb, a.nrad), dtype=bool)
    emit({"case": "design-reference", "filled_ball_eta_rad": eta(full), "n": n, "zones": nb * a.nrad})
    rng = np.random.default_rng(a.seed)
    best_all = (-np.inf, None)
    for rs in range(a.restarts):
        W = rng.random((nb, a.nrad)) < (0.5 if rs else 0.0)
        cur = eta(W)
        improved = True
        sweeps = 0
        while improved and sweeps < 50:
            improved = False
            sweeps += 1
            for b in range(nb):
                for c in range(a.nrad):
                    W[b, c] = ~W[b, c]
                    v = eta(W)
                    if v > cur + 1e-12:
                        cur, improved = v, True
                    else:
                        W[b, c] = ~W[b, c]
        emit({"case": "design-restart", "restart": rs, "eta_rad": cur, "fill": float(W.mean()), "sweeps": sweeps,
              "mask": W.astype(int).tolist()})
        if cur > best_all[0]:
            best_all = (cur, W.copy())
    emit({"case": "sphere-design", "R": a.R, "d": a.d, "chi": str(a.chi), "lmax": a.lmax, "nrad": a.nrad,
          "bands_deg": a.band_edges_deg, "eta_rad_best": best_all[0], "mask": best_all[1].astype(int).tolist()})


if __name__ == "__main__":
    main()
