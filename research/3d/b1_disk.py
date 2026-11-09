"""B1: a thin-disk design region with the dipole inside it, for the GaP nanoantenna instances.

  b1_disk.py --lam-nm 640 --h-nm 50 --layers 1 [--diam-nm 440] [--thick-nm 50] [--keepouts-nm 0 25]
             [--orient x] [--chi 9] [--margin 0.25] [--npml 12] [--exact-trials 1]

The region is a cylinder of diameter diam and thickness thick, centred on an x- (or y-) directed
point dipole, in vacuum. Units: wavelength 1, so h = h_nm / lam_nm. A voxel is the Yee cell
(i, j, k) with Ex((i+1/2)h, jh, kh), Ey(ih, (j+1/2)h, kh), Ez(ih, jh, (k+1/2)h) (x2.py's grouping).
The dipole sits on the Ex (or Ey) unknown of voxel (0, 0, 0), the middle layer, so it is at
mid-height when layers is odd.

Voxel (i, j, k) owns the cell [ih, (i+1)h] x [(j-1/2)h, (j+1/2)h] x [(k-1/2)h, (k+1/2)h] for an
x dipole (x and y swapped for a y dipole), so the dipole is at its centre. A voxel is in the
region when its cell meets the disk, so the voxel union contains the disk. layers * h must be
at least thick for the region to contain the device.

The source voxel is always removed: the dipole sits in air. A keep-out of d nm also removes
every voxel with a component closer than d to the dipole. G0 is built once for the smallest
keep-out; larger keep-outs are row-and-column subsets of it. Each keep-out is saved as an
x2-format problem .npz, so global_dual.py, voxel_ipm.py and x6.py run on it unchanged.

Before saving, checks the dense model against independent FDFD forward solves on a random
binary design and on two hand designs: the full disk, and the disk split by a one-voxel slit
through the dipole, perpendicular to it (Mignuzzi's slit geometry at the grid's resolution).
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
# research/3d/select.py shadows the standard library select module, which subprocess (imported by
# x2) needs, so subprocess is imported before this directory goes on the path.
sys.path = [d for d in sys.path if os.path.abspath(d or ".") != HERE]
import subprocess  # noqa: E402,F401
sys.path.insert(0, HERE)
import x2  # noqa: E402

L = x2.L
RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def region(h, R, layers, orient):
    """Voxel offsets (i, j, k) whose cells meet the disk, and each voxel's three component
    positions relative to the dipole, shape (V, 3, 3)."""
    n = int(math.ceil(R / h)) + 1
    kh = (layers - 1) // 2
    vox, comp = [], []
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            # Cell in the dipole-aligned frame: u along the dipole, w across it.
            u0, u1 = i * h - h / 2, i * h + h / 2
            w0, w1 = j * h - h / 2, j * h + h / 2
            du = max(u0, 0.0, -u1)
            dw = max(w0, 0.0, -w1)
            if du * du + dw * dw > R * R:
                continue
            for k in range(-kh, layers - kh):
                # Lattice indices of the voxel: the dipole edge is at (+1/2)h along its axis.
                vox.append((i, j, k) if orient == "x" else (j, i, k))
    vox = np.array(vox)
    s = np.array([0.5, 0.0, 0.0]) if orient == "x" else np.array([0.0, 0.5, 0.0])
    for c in range(3):
        p = vox.astype(float)
        p[:, c] += 0.5
        comp.append((p - s) * h)
    return vox, np.stack(comp, axis=1)


def subset(p, keep, V):
    """Problem restricted to the voxels where keep is true, renormalized like green_problem."""
    sel = np.concatenate([np.flatnonzero(keep) + c * V for c in range(3)])
    q = x2.Prob()
    q.G = p.G[np.ix_(sel, sel)]
    q.g_src = p.g_src[sel]
    E = p.E_i[sel] / p.scale
    q.scale = 1.0 / np.max(np.abs(E))
    q.E_i = E * q.scale
    q.rho_vac_unscaled = p.rho_vac_unscaled
    q.rho_vac = p.rho_vac_unscaled * q.scale**2
    q.idx, q.s, q.dims, q.h, q.nvox, q.M0 = p.idx[sel], p.s, p.dims, p.h, int(keep.sum()), p.M0
    return q, sel


def dense_eta(p, chi, mask):
    D = np.where(np.tile(mask, 3), chi, 0)
    P = D * np.linalg.solve(np.eye(len(D)) - p.G * D[None, :], p.E_i)
    return 1 - 0.5 * p.scale / p.rho_vac * float(np.real(p.g_src @ P))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lam-nm", type=float, required=True)
    ap.add_argument("--h-nm", type=float, required=True)
    ap.add_argument("--layers", type=int, required=True)
    ap.add_argument("--diam-nm", type=float, default=440.0)
    ap.add_argument("--thick-nm", type=float, default=50.0)
    ap.add_argument("--keepouts-nm", type=float, nargs="+", default=[0.0])
    ap.add_argument("--orient", choices=["x", "y"], default="x")
    ap.add_argument("--chi", type=complex, default=9 + 0j)
    ap.add_argument("--margin", type=float, default=0.25)
    ap.add_argument("--npml", type=int, default=12)
    ap.add_argument("--exact-trials", type=int, default=1)
    ap.add_argument("--name", default="b1")
    a = ap.parse_args()
    lam = a.lam_nm
    h = a.h_nm / lam
    R = a.diam_nm / 2 / lam
    vox, comp = region(h, R, a.layers, a.orient)
    dist = np.linalg.norm(comp, axis=2) * lam               # nm, (V, 3)
    src_vox = np.all(vox == 0, axis=1)
    kos = sorted(a.keepouts_nm)
    keep0 = ~src_vox & (dist.min(axis=1) >= kos[0])
    vox_b = vox[keep0]

    n = int(math.ceil(R / h)) + 1
    kh = (a.layers - 1) // 2
    mg = int(round(a.margin / h))
    pad = mg + a.npml
    dims = (2 * n + 1 + 2 * pad, 2 * n + 1 + 2 * pad, a.layers + 2 * pad)
    off = np.array([pad + n, pad + n, pad + kh])
    idx = np.array([L.unknown(dims, c, *(off + v)) for c in range(3) for v in vox_b])
    s = L.unknown(dims, 0 if a.orient == "x" else 1, *off)
    emit({"case": "b1-region", "lam_nm": lam, "h_nm": a.h_nm, "h_wl": h, "layers": a.layers,
          "thick_region_nm": a.layers * a.h_nm, "contains_thickness": a.layers * a.h_nm >= a.thick_nm - 1e-9,
          "diam_nm": a.diam_nm, "voxels_in_disk": len(vox), "voxels_built": len(vox_b), "fdfd_dims": dims,
          "fdfd_unknowns": 3 * int(np.prod(dims)), "orient": a.orient, "chi": str(a.chi)})
    p = x2.green_problem(dims, h, a.npml, idx, s, len(vox_b))
    emit({"case": "b1-build", "build_s": round(p.build_s, 1), "factor_s": p.factor_s, "solve_s": p.solve_s,
          "peak_gb": p.peak_gb, "resid": p.resid, "recip_relerr": float(np.linalg.norm(p.G - p.G.T) / np.linalg.norm(p.G)),
          "rho_vac_over_continuum": p.rho_vac_unscaled / L.RHO_VAC_CONTINUUM})

    chi = a.chi
    rng = np.random.default_rng(0)
    d_b = dist[keep0]
    vb = vox_b
    ax = 0 if a.orient == "x" else 1
    outdir = os.path.join(RUN_DIR, "instances")
    os.makedirs(outdir, exist_ok=True)
    for ko in kos:
        keep = d_b.min(axis=1) >= ko
        q, sel = subset(p, keep, len(vb))
        V = q.nvox
        dmin = float(d_b[keep].min())
        name = f"{a.name}-lam{lam:g}-h{a.h_nm:g}-L{a.layers}-d{a.diam_nm:g}-ko{ko:g}-{a.orient}"
        designs = {"full_disk": np.ones(V, bool),
                   # Slit: the column of cells through the dipole, along the axis across the dipole.
                   "split_disk": vb[keep][:, ax] != 0}
        for t in range(a.exact_trials):
            designs[f"random{t}"] = rng.random(V) < 0.5
        for dn, mask in designs.items():
            eta = dense_eta(q, chi, mask)
            rec = {"case": "b1-design", "name": name, "design": dn, "chi": str(chi), "voxels": int(mask.sum()),
                   "eta_dense": eta}
            if ko == kos[0]:
                rec["eta_fdfd"] = x2.forward_purcell(q, chi, np.tile(mask, 3))
                rec["eta_relerr"] = eta / rec["eta_fdfd"] - 1
            emit(rec)
        path = os.path.join(outdir, name + "-problem.npz")
        np.savez(path, G=q.G, E_i=q.E_i, g_src=q.g_src, scale=q.scale, rho_vac=q.rho_vac,
                 rho_vac_unscaled=q.rho_vac_unscaled, idx=q.idx, s=q.s, dims=np.array(q.dims), h=q.h, nvox=V,
                 npml=a.npml, vox=vb[keep], dist_nm=d_b[keep], lam_nm=lam)
        emit({"case": "b1-instance", "name": name, "keepout_nm": ko, "dmin_nm": dmin, "voxels": V,
              "complex_unknowns": 3 * V, "path": os.path.relpath(path, RUN_DIR)})


if __name__ == "__main__":
    main()
