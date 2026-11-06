"""Axisymmetric designs for the 2008.08168 ball in the spherical-wave model: the floor under the bounds.

  sphere_design.py --R 0.3 --lmax 16 --nrad 16 --band-edges-deg 0 4 8 ... 180 [--restarts 8]

A design fills a union of zones (radial cell x polar band) with chi. Its polarization is the
Galerkin solution in the l <= lmax model, P = chi (Pi_W G P + c_W), with Pi_W the summed band
overlaps on the filled cells and c_W = S^H Pi_W E taken from a larger source expansion. Its
radiated enhancement is 1 - mult Re(g P)/(2 rho0) - mult beta |P|^2 (only m = +/-1 carries the
source). Pi_W is a compressed indicator, so Pi_W^2 != Pi_W and P need not satisfy the model's own
constraints: a value here is a design estimate. --check-trace re-evaluates a saved mask on finer
bases and reports the global residual P^H (U P - E) / P^H U P, which is zero for a physical
solution. Greedy single-zone flips from several starts.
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


class Model:
    """The m = 1 block of the l <= lmax, nrad-cell model with per-zone source and overlap pieces."""

    def __init__(self, R, d, chi, lmax, nrad, bands, lsrc):
        self.nrad = nrad
        edges = np.linspace(0.0, R, nrad + 1)
        self.U, self.E, self.g, self.mult = sz.block(1, lmax, edges, R, d, chi, "tangential")
        self.n = len(self.U)
        self.chi = chi
        self.G = np.eye(self.n) / chi - self.U
        self.beta = K * chi.imag / abs(chi) ** 2 / (2 * RHO0)
        _, self.Os = sz.overlaps(1, lmax, bands)
        Orect = sz.overlaps_rect(1, lmax, lsrc, bands, "iso")
        Ebig = sz.source_vec(1, lsrc, edges, R, d, "tangential")
        A = self.Os[0].shape[0]
        self.cb = [O @ Ebig.reshape(O.shape[1], nrad) for O in Orect]              # (A, nrad) per band
        self.tb = [O @ self.E.reshape(A, nrad) for O in self.Os]

    def solve(self, Wc, corrected=True):
        """(eta, P) for a cell-level mask Wc (bands x nrad)."""
        Pw = sum(np.kron(O, np.diag(w.astype(float))) for O, w in zip(self.Os, Wc))
        c = sum((cb if corrected else tb) * w[None, :] for cb, tb, w in zip(self.cb, self.tb, Wc)).reshape(-1)
        P = np.linalg.solve(np.eye(self.n) - self.chi * Pw @ self.G, self.chi * c)
        eta = 1 - self.mult * float(np.real(self.g @ P)) / (2 * RHO0) - self.mult * self.beta * float(np.real(np.vdot(P, P)))
        return eta, P

    def residual(self, P):
        """P^H (U P - E) / P^H U P: zero when P solves the material equation on the filled set."""
        UP = self.U @ P
        return complex(np.vdot(P, UP - self.E) / np.vdot(P, UP))


def check_trace(a):
    rec = [json.loads(l) for l in open(a.check_trace) if '"case": "sphere-design"' in l][-1]
    W = np.array(rec["mask"], dtype=bool)
    be = np.radians(rec["bands_deg"])
    bands = list(zip(be[:-1], be[1:]))
    n0 = rec["nrad"]
    emit({"case": "design-check-source", "trace": a.check_trace, "lmax": rec["lmax"], "nrad": n0,
          "eta_rad_saved": rec["eta_rad_best"], "fill": float(W.mean())})
    mie = sb.mie_radiated(rec["R"], rec["R"] + rec["d"], complex(rec["chi"]), "tangential")
    for spec in a.grid:
        lmax, nrad = (int(x) for x in spec.split("x"))
        assert nrad % n0 == 0, "nrad must refine the saved cells"
        lsrc = a.source_lmax or max(lmax + 32, 64)
        t = time.perf_counter()
        md = Model(rec["R"], rec["d"], complex(rec["chi"]), lmax, nrad, bands, lsrc)
        Wc = W[:, (np.arange(nrad) * n0) // nrad]
        eta_c, P_c = md.solve(Wc, True)
        eta_t, P_t = md.solve(Wc, False)
        eta_full, P_full = md.solve(np.ones_like(Wc), True)
        res = md.residual(P_c)
        emit({"case": "design-check", "lmax": lmax, "nrad": nrad, "source_lmax": lsrc,
              "eta_rad": eta_c, "eta_rad_truncated_source": eta_t,
              "global_residual_re": res.real, "global_residual_im": res.imag,
              "filled_ball_eta_rad": eta_full, "filled_ball_vs_mie": eta_full / mie - 1,
              "filled_ball_residual": abs(md.residual(P_full)), "seconds": round(time.perf_counter() - t, 1)})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--lmax", type=int, default=16)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--band-edges-deg", type=float, nargs="+", default=None)
    ap.add_argument("--restarts", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--source-lmax", type=int, default=None, help="default max(lmax + 32, 64)")
    ap.add_argument("--check-trace", default=None, help="re-evaluate the saved best mask in this trace.jsonl")
    ap.add_argument("--grid", nargs="+", default=["16x16", "24x32", "32x32", "48x64"], help="LMAXxNRAD per check")
    a = ap.parse_args()
    if a.check_trace:
        check_trace(a)
        return
    if not a.band_edges_deg:
        raise SystemExit("--band-edges-deg is required for a design search")
    be = np.radians(np.asarray(a.band_edges_deg))
    bands = list(zip(be[:-1], be[1:]))
    nb = len(bands)
    md = Model(a.R, a.d, a.chi, a.lmax, a.nrad, bands, a.source_lmax or max(a.lmax + 32, 64))

    def eta(W):
        return md.solve(W)[0] if W.any() else 1.0

    full = np.ones((nb, a.nrad), dtype=bool)
    emit({"case": "design-reference", "filled_ball_eta_rad": eta(full), "n": md.n, "zones": nb * a.nrad})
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
    res = md.residual(md.solve(best_all[1])[1]) if best_all[1].any() else 0j
    emit({"case": "sphere-design", "R": a.R, "d": a.d, "chi": str(a.chi), "lmax": a.lmax, "nrad": a.nrad,
          "bands_deg": a.band_edges_deg, "eta_rad_best": best_all[0], "global_residual_abs": abs(res),
          "mask": best_all[1].astype(int).tolist()})


if __name__ == "__main__":
    main()
