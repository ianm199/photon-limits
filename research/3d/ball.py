"""Phase A1/A2 instance: a voxelized ball with a point dipole outside it (arXiv 2008.08168 Fig. 2).

  ball.py --R 0.25 --d 0.1 --res 16 --orient radial --chi 10+0.01j [--exact-trials 1]

The dipole sits on a Yee node a distance d above the ball's surface: an Ez node for a radial
dipole, an Ex node for a tangential one. The ball's center is placed exactly R + d below it. A
voxel (Yee cell (i, j, k) with Ex(i+1/2, j, k), Ey(i, j+1/2, k), Ez(i, j, k+1/2)) belongs to the
ball when the centroid of its three components, (i + 1/6, j + 1/6, k + 1/6) h, lies within R.

Saves the problem as .npz (G0, incident field, source coupling, normalization, and each voxel's
centroid radius over R for shell constraints). The exactness check compares the total and the
radiated enhancement of random binary designs, computed the way the SDP objective computes them,
with independent FDFD solves (radiated = source power - absorption in the material).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "builder"))
import ldos3d as L  # noqa: E402
from x2 import green_problem  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def absorption_weight(chi, h, rho_vac, scale):
    """alpha with radiated enhancement = total enhancement - scale * alpha * sum |P_j|^2 in the
    normalized units of the SDP: absorption = (omega/2) h^3 Im(chi)/|chi|^2 sum |P|^2."""
    return 0.5 * L.OMEGA * h**3 * chi.imag / abs(chi) ** 2 / (rho_vac * scale)


def build_ball(R, d, res, orient, margin_wl, npml, rule="centroid"):
    h = 1.0 / res
    pad = int(round(margin_wl / h)) + npml
    Lb = int(math.ceil(2 * R / h)) + 2
    up = int(math.ceil(d / h)) + 2
    dims = (Lb + 2 * pad, Lb + 2 * pad, Lb + up + 2 * pad)
    c_s = 2 if orient == "radial" else 0
    i_s, j_s = pad + Lb // 2, pad + Lb // 2
    # Source node height: the ball top (center + R) sits d below it.
    k_s = pad + Lb + int(math.ceil(d / h))
    s = L.unknown(dims, c_s, i_s, j_s, k_s)
    off = np.zeros(3)
    off[c_s] = 0.5
    src = (np.array([i_s, j_s, k_s]) + off) * h
    C = src - np.array([0.0, 0.0, R + d])
    lo = np.floor(C / h - R / h - 2).astype(int)
    hi = np.ceil(C / h + R / h + 2).astype(int)
    vox, rr = [], []
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            for k in range(lo[2], hi[2] + 1):
                r = np.linalg.norm((np.array([i, j, k]) + 1 / 6) * h - C)
                if rule == "inside":
                    # Every component of the voxel within R: no material sits outside the ball.
                    comps = (np.array([i, j, k]) + 0.5 * np.eye(3)) * h
                    ok = bool(np.all(np.linalg.norm(comps - C, axis=1) < R))
                else:
                    ok = r < R
                if ok:
                    vox.append((i, j, k))
                    rr.append(r / R)
    idx = np.array([L.unknown(dims, c, *v) for c in range(3) for v in vox])
    assert s not in set(idx.tolist())
    p = green_problem(dims, h, npml, idx, s, len(vox))
    p.vox_r = np.array(rr)
    p.center, p.src_pos = C, src
    return p


def exactness(p, chi, rng, trials):
    N, V = p.G.shape[0], p.nvox
    alpha = absorption_weight(chi, p.h, p.rho_vac, p.scale)
    out = []
    for _ in range(trials):
        mask = np.tile(rng.random(V) < 0.5, 3)
        D = np.where(mask, chi, 0)
        E = np.linalg.solve(np.eye(N) - p.G * D[None, :], p.E_i)
        P = D * E
        eta_tot = 1 + p.scale * (-0.5 * float(np.real(p.g_src @ P))) / p.rho_vac
        eta_rad = eta_tot - p.scale * alpha * float(np.sum(np.abs(P) ** 2))
        chi_vec = np.zeros(p.M0.shape[0], dtype=np.complex128)
        chi_vec[p.idx[mask]] = chi
        f = L.Factor(L.material_operator(p.M0, chi_vec), "mkl")
        rho, Ef = L.point_source_ldos(f, p.dims, p.h, p.s)
        f.free()
        absorbed = 0.5 * L.OMEGA * p.h**3 * chi.imag * float(np.sum(np.abs(Ef[p.idx[mask]]) ** 2))
        tot_f = rho / p.rho_vac_unscaled
        rad_f = (rho - absorbed) / p.rho_vac_unscaled
        out.append(dict(eta_total=eta_tot, eta_total_fdfd=tot_f, total_relerr=eta_tot / tot_f - 1,
                        eta_rad=eta_rad, eta_rad_fdfd=rad_f, rad_relerr=eta_rad / rad_f - 1, fill=float(mask.mean())))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, required=True, help="ball radius, wavelengths")
    ap.add_argument("--d", type=float, default=0.1, help="dipole to surface, wavelengths")
    ap.add_argument("--res", type=int, default=16)
    ap.add_argument("--orient", choices=["radial", "tangential"], default="radial")
    ap.add_argument("--chi", type=complex, nargs="+", default=[10 + 0.01j])
    ap.add_argument("--margin", type=float, default=0.5)
    ap.add_argument("--npml", type=int, default=12)
    ap.add_argument("--exact-trials", type=int, default=1)
    ap.add_argument("--rule", choices=["centroid", "inside"], default="centroid",
                    help="voxel membership: centroid within R, or all three components within R")
    a = ap.parse_args()
    os.makedirs(os.path.join(RUN_DIR, "instances"), exist_ok=True)
    p = build_ball(a.R, a.d, a.res, a.orient, a.margin, a.npml, a.rule)
    name = f"ball-R{a.R:g}-d{a.d:g}-r{a.res}-{a.orient}" + ("" if a.rule == "centroid" else f"-{a.rule}")
    np.savez(os.path.join(RUN_DIR, "instances", name + "-problem.npz"), G=p.G, E_i=p.E_i, g_src=p.g_src,
             scale=p.scale, rho_vac=p.rho_vac, rho_vac_unscaled=p.rho_vac_unscaled, idx=p.idx, s=p.s,
             dims=np.array(p.dims), h=p.h, nvox=p.nvox, npml=a.npml, vox_r=p.vox_r, R=a.R, d=a.d)
    emit({"case": "ball-build", "name": name, "R": a.R, "d": a.d, "res": a.res, "orient": a.orient,
          "rule": a.rule, "voxels": p.nvox, "complex_unknowns": p.G.shape[0], "fdfd_unknowns": p.M0.shape[0],
          "volume_ratio": p.nvox * p.h**3 / (4 / 3 * math.pi * a.R**3), "build_s": round(p.build_s, 2),
          "factor_s": p.factor_s, "solve_s": p.solve_s, "peak_gb": p.peak_gb, "resid": p.resid,
          "threads": os.environ.get("OMP_NUM_THREADS")})
    rng = np.random.default_rng(0)
    for chi in a.chi:
        for r in exactness(p, chi, rng, a.exact_trials):
            emit({"case": "ball-exact", "name": name, "chi": str(chi), **r})


if __name__ == "__main__":
    main()
