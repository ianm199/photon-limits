"""Radiated-power enhancement of an axisymmetric structure in the R = 0.3 lambda ball, computed with Meep.

  mpirun -np N python meep_eta.py --case vacuum|mie|layered|mask --res 200 [--src off|r0|circ|circ0]

Independent check of bor_design.py (BOR FDFD) with Meep's cylindrical FDTD and its own subpixel
averaging. Units lambda = 1. A dipole on the axis at z = R + d, perpendicular to the axis, drives
only m = +-1; the y -> -y mirror makes each order carry half the x-dipole power, so eta for x
equals eta for the m = +1 circular dipole (x + i y) = e^{i phi} (rho^ + i phi^).

Each run does a vacuum solve and a structure solve on the same cell, source and monitors, and
reports eta_rad = outgoing flux (structure) / outgoing flux (vacuum) on three boxes, plus
eta_tot = LDOS (structure) / LDOS (vacuum) from dft_ldos. Narrowband Gaussian source at f = 1,
DFT at f = 1.

Sources (m = +1):
  off   Er at r = 1.5 / res (the Meep tutorial's workaround for meep issue #2704)
  r0    Er at r = 0
  circ  Er and Ep = 1j * Er at r = 1.5 / res (the circular combination e^{i phi}(rho^ + i phi^))
  circ0 Er and Ep = 1j * Er at r = 0

Material: eps = 11 + 0.01i at f = 1 as epsilon 11 with D_conductivity = 2 pi f 0.01 / 11, since
Meep's conductivity gives eps(omega) = eps (1 + i sigma_D / omega).

Mask geometry (bor_design.mask_ind): mask[I, J] covers rho in [I p, (I+1) p],
z in [(J - NJ) p, (J - NJ + 1) p] with NJ = mask.shape[1] // 2, clipped to r < R. Built as a
Sphere(R, eps 11) followed by vacuum Blocks for the off pixels that touch the ball (runs merged
along z), so later vacuum blocks override the sphere and the sphere clips every on pixel.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np
import meep as mp

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()
FREQ = 1.0
EPS_R, EPS_I = 11.0, 0.01
LAYER_CUTS = [(184, 321), (352, 384), (416, 512)]   # layered_design.py optimum, 512 radial cells of R
BOXES = [(0.34, -0.34, 0.48), (0.38, -0.38, 0.52), (0.42, -0.42, 0.56)]


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    if mp.am_master():
        with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)


def material():
    return mp.Medium(epsilon=EPS_R, D_conductivity=2 * math.pi * FREQ * EPS_I / EPS_R)


def geometry(a):
    mat = material()
    R = a.R
    if a.case == "vacuum":
        return [], None
    if a.case == "mie":
        return [mp.Sphere(radius=R, material=mat)], None
    if a.case == "layered":
        # outermost first; each later sphere overrides the inside of the previous one
        edges = sorted({R * e / 512 for c in LAYER_CUTS for e in c}, reverse=True)
        geo, inside = [], False
        for r in edges:
            on = any(abs(r - R * hi / 512) < 1e-12 for lo, hi in LAYER_CUTS)
            geo.append(mp.Sphere(radius=r, material=mat if on else mp.air))
        return geo, None
    if a.case == "stair":
        return stair_geometry(a, mat)
    z = np.load(a.mask)
    mask, p = z["mask"].astype(bool), float(z["p"])
    if a.flipz:
        mask = mask[:, ::-1]
    assert abs(float(z["R"]) - R) < 1e-12 and abs(float(z["d"]) - a.d) < 1e-12
    NI, NJ2 = mask.shape
    NJ = NJ2 // 2
    geo = [mp.Sphere(radius=R, material=mat)]
    vac = mp.Medium(epsilon=1)
    nblk = 0
    for i in range(NI):
        r_near = i * p
        j_lo = np.arange(NJ2) - NJ
        z_near = np.clip(0.0, j_lo * p, (j_lo + 1) * p)
        col = (~mask[i]) & (r_near**2 + z_near**2 < R**2)
        j = 0
        while j < NJ2:
            if not col[j]:
                j += 1
                continue
            j1 = j
            while j1 < NJ2 and col[j1]:
                j1 += 1
            z0, z1 = (j - NJ) * p, (j1 - NJ) * p
            geo.append(mp.Block(center=mp.Vector3((i + 0.5) * p, 0, 0.5 * (z0 + z1)),
                                size=mp.Vector3(p + 2 * a.pad, mp.inf, z1 - z0 + 2 * a.pad), material=vac))
            nblk += 1
            j = j1
    return geo, {"mask": a.mask, "p": p, "shape": list(mask.shape), "vacuum_blocks": nblk,
                 "fill_on": int(mask.sum())}


def stair_cells(a):
    """Material sub-cells of side q = p / N of the staircased mask (bor_design.mask_ind_stair): a boolean
    array over rho in [i q, (i+1) q], z in [(j - NQ) q, (j - NQ + 1) q]."""
    z = np.load(a.mask)
    mask, p = z["mask"].astype(bool), float(z["p"])
    n, R = a.stair, a.R
    q = p / n
    NI, NJ2 = mask.shape
    NJ = NJ2 // 2
    sub = np.repeat(np.repeat(mask, n, 0), n, 1)
    i = np.arange(NI * n)[:, None]
    j = np.arange(NJ2 * n)[None, :] - NJ * n
    if a.stair_rule == "inner":
        zf = np.maximum(np.abs(j * q), np.abs((j + 1) * q))
        keep = ((i + 1) * q) ** 2 + zf**2 <= R * R + 1e-15
    else:
        keep = ((i + 0.5) * q) ** 2 + ((j + 0.5) * q) ** 2 < R * R
    return sub & keep, q, NJ * n


def stair_geometry(a, mat):
    """Non-overlapping material Blocks: z runs per sub-column, merged across columns with equal runs.

    Each block is padded by --pad on every side: Meep treats a grid point on the shared face of two
    touching blocks as outside both, so unpadded one-cell-wide blocks read as vacuum."""
    cells, q, NQ = stair_cells(a)
    runs = []
    for i in range(cells.shape[0]):
        col = cells[i]
        j = 0
        while j < len(col):
            if not col[j]:
                j += 1
                continue
            j1 = j
            while j1 < len(col) and col[j1]:
                j1 += 1
            runs.append((i, j, j1))
            j = j1
    # merge runs (i, j, j1), (i+1, j, j1), ... into one block
    by = {}
    for i, j, j1 in runs:
        by.setdefault((j, j1), []).append(i)
    geo = []
    for (j, j1), cols in by.items():
        cols.sort()
        s = cols[0]
        for k in range(1, len(cols) + 1):
            if k == len(cols) or cols[k] != cols[k - 1] + 1:
                e = cols[k - 1] + 1
                geo.append(mp.Block(center=mp.Vector3(0.5 * (s + e) * q, 0, (0.5 * (j + j1) - NQ) * q),
                                    size=mp.Vector3((e - s) * q + 2 * a.pad, mp.inf, (j1 - j) * q + 2 * a.pad), material=mat))
                if k < len(cols):
                    s = cols[k]
    return geo, {"mask": a.mask, "q": q, "stair": a.stair, "rule": a.stair_rule, "blocks": len(geo),
                 "cells_on": int(cells.sum())}


def indicator(a):
    """Material indicator f(rho, z) of the case, as bor_design.py defines it."""
    R = a.R
    if a.case == "stair":
        cells, q, NQ = stair_cells(a)

        def fs(r, zz):
            i = np.floor(r / q).astype(int)
            j = np.floor(zz / q).astype(int) + NQ
            ok = (i >= 0) & (i < cells.shape[0]) & (j >= 0) & (j < cells.shape[1])
            out = np.zeros(r.shape, bool)
            out[ok] = cells[i[ok], j[ok]]
            return out
        return fs
    if a.case == "mask":
        z = np.load(a.mask)
        mask, p = z["mask"].astype(bool), float(z["p"])
        if a.flipz:
            mask = mask[:, ::-1]
        NI, NJ2 = mask.shape
        NJ = NJ2 // 2

    def f(r, zz):
        inb = r**2 + zz**2 < R**2
        if a.case == "mie":
            return inb
        if a.case == "layered":
            rad = np.hypot(r, zz)
            out = np.zeros(rad.shape, bool)
            for lo, hi in LAYER_CUTS:
                out |= (rad >= R * lo / 512) & (rad < R * hi / 512)
            return out
        I = np.floor(r / p).astype(int)
        J = np.floor(zz / p).astype(int) + NJ
        ok = (I >= 0) & (I < NI) & (J >= 0) & (J < NJ2)
        out = np.zeros(r.shape, bool)
        out[ok] = mask[I[ok], J[ok]]
        return out & inb
    return f


def exact_material_volume(a, n=4000):
    """2 pi int rho drho dz of the material indicator, by midpoint sampling (for the eps check)."""
    R = a.R
    rr = (np.arange(n) + 0.5) / n * R
    zz = -R + (np.arange(2 * n) + 0.5) / n * R
    Rg, Zg = np.meshgrid(rr, zz, indexing="ij")
    return float(2 * math.pi * np.sum(Rg * indicator(a)(Rg, Zg)) * (R / n) ** 2)


def sources(a, res):
    zs = a.R + a.d
    src = mp.GaussianSource(FREQ, fwidth=a.fwidth)
    r = 0.0 if a.src in ("r0", "circ0") else 1.5 / res
    out = [mp.Source(src, component=mp.Er, center=mp.Vector3(r, 0, zs))]
    if a.src in ("circ", "circ0"):
        out.append(mp.Source(src, component=mp.Ep, center=mp.Vector3(r, 0, zs), amplitude=1j * a.m))
    return out, r


def material_function(a):
    """The case's indicator as one Meep material function, so subpixel averaging integrates the
    real indicator over each voxel instead of combining overlapping or touching objects."""
    f = indicator(a)
    mat = material()

    def fn(p):
        return mat if f(np.array([abs(p.x)]), np.array([p.z]))[0] else mp.air
    return fn


def run_one(a, res, geo):
    sr = a.rin + a.dpml
    sz = 2 * (a.zin + a.dpml)
    srcs, r_src = sources(a, res)
    sim = mp.Simulation(
        cell_size=mp.Vector3(sr, 0, sz), resolution=res, dimensions=mp.CYLINDRICAL, m=a.m,
        boundary_layers=[mp.PML(a.dpml, direction=mp.R, side=mp.High), mp.PML(a.dpml, direction=mp.Z)],
        sources=srcs, force_complex_fields=True, eps_averaging=not a.no_avg,
        Courant=a.courant, subpixel_tol=a.subpixel_tol, subpixel_maxeval=a.subpixel_maxeval,
        **({"material_function": geo} if callable(geo) else {"geometry": geo}))
    mons = []
    for rs, zb, zt in BOXES:
        regs = [mp.FluxRegion(center=mp.Vector3(rs / 2, 0, zt), size=mp.Vector3(rs, 0, 0), weight=+1),
                mp.FluxRegion(center=mp.Vector3(rs / 2, 0, zb), size=mp.Vector3(rs, 0, 0), weight=-1),
                mp.FluxRegion(center=mp.Vector3(rs, 0, 0.5 * (zb + zt)), size=mp.Vector3(0, 0, zt - zb), weight=+1)]
        mons.append(sim.add_flux(FREQ, a.df, a.nfreq, *regs))
    t = time.time()
    sim.init_sim()
    vol = None
    if geo:
        # the built geometry against the bor_design.py indicator at random points (material lookup, no grid)
        rng = np.random.default_rng(1)
        pr = rng.random(a.npts) * a.R
        pz = (2 * rng.random(a.npts) - 1) * a.R
        f = indicator(a)
        ind = f(pr, pz)
        dl = 2.0 / res
        far = np.ones(a.npts, bool)
        for dr_, dz_ in [(dl, 0), (-dl, 0), (0, dl), (0, -dl), (dl, dl), (dl, -dl), (-dl, dl), (-dl, -dl)]:
            far &= f(np.abs(pr + dr_), pz + dz_) == ind
        ev = np.array([np.real(sim.get_epsilon_point(mp.Vector3(r_, 0, z_), frequency=0)) for r_, z_ in zip(pr, pz)])
        got = ev > 0.5 * (1 + EPS_R)
        vol = {"points": a.npts, "mismatch_all": int(np.sum(got != ind)), "far_points": int(far.sum()), "mismatch_far": int(np.sum((got != ind) & far)), "material_points": int(ind.sum()),
               "eps_values": sorted(set(np.round(ev, 6).tolist()))[:4]}
    sim.run(mp.dft_ldos(FREQ, a.df, a.nfreq),
            until_after_sources=mp.stop_when_dft_decayed(tol=a.tol, minimum_run_time=a.tmin,
                                                         maximum_run_time=a.tmax))
    c = a.nfreq // 2
    spec = [np.asarray(mp.get_fluxes(mn), float) for mn in mons]
    fl = [float(s[c]) for s in spec]
    ldos_spec = np.asarray(sim.ldos_data, float)
    ldos = float(ldos_spec[c])
    # vacuum power of the ring current A delta(r - r0) delta(z - z0) e^{i phi} (rho^ [+ i phi^]) in Meep's
    # flux convention Re(E* x H): current moment pi A r0 (x + i y) [doubled for circ], P = k^2 |I|^2 / (6 pi)
    A = abs(srcs[0].src.fourier_transform(FREQ))
    P_an = math.pi * (2 * math.pi * FREQ) ** 2 * A**2 * r_src**2 / 3 * (4 if a.src == "circ" else 1)
    # source work as in the Meep cylindrical tutorial: -Re(F J*) 2 pi r0 / res^2
    try:
        W = float(-np.real(np.asarray(sim.ldos_Fdata)[c] * np.conj(np.asarray(sim.ldos_Jdata)[c])) * 2 * math.pi * r_src / res**2)
    except Exception as e:  # noqa: BLE001
        W = repr(e)
    freqs = np.asarray(mp.get_flux_freqs(mons[1]), float)
    out = dict(flux=fl, ldos=ldos, freqs=freqs.tolist(), flux_spec=spec[1].tolist(), ldos_spec=ldos_spec.tolist(), src_amp=A, power_analytic_vacuum=P_an, source_work=W, meep_time=float(sim.meep_time()), wall=round(time.time() - t, 1),
               r_src=r_src, grid=[int(round(sr * res)), int(round(sz * res))], geometry_check=vol)
    sim.reset_meep()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["vacuum", "mie", "layered", "mask", "stair"], required=True)
    ap.add_argument("--res", type=float, nargs="+", default=[200])
    ap.add_argument("--src", choices=["off", "r0", "circ", "circ0"], default="off")
    ap.add_argument("--m", type=int, default=1)
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--mask")
    ap.add_argument("--rin", type=float, default=0.6)
    ap.add_argument("--zin", type=float, default=0.75)
    ap.add_argument("--dpml", type=float, default=0.5)
    ap.add_argument("--fwidth", type=float, default=0.2)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--tmin", type=float, default=20)
    ap.add_argument("--tmax", type=float, default=3000)
    ap.add_argument("--courant", type=float, default=0.5)
    ap.add_argument("--no-avg", action="store_true")
    ap.add_argument("--npts", type=int, default=4000)
    ap.add_argument("--nfreq", type=int, default=1, help="odd; DFT frequencies centered on f = 1")
    ap.add_argument("--df", type=float, default=0.0, help="DFT frequency span")
    ap.add_argument("--matfunc", action="store_true", help="mask and stair cases: one material function instead of Blocks")
    ap.add_argument("--subpixel-tol", type=float, default=1e-4)
    ap.add_argument("--subpixel-maxeval", type=int, default=100000)
    ap.add_argument("--pad", type=float, default=1e-7,
                    help="grow every Block by this on each side (lambda): Meep reads a grid point on the shared face of two touching Blocks as outside both; 0 turns padding off")
    ap.add_argument("--stair", type=int, default=2, help="stair case: sub-cell side p / N")
    ap.add_argument("--stair-rule", choices=["inner", "center"], default="inner")
    ap.add_argument("--flipz", action="store_true", help="mirror the mask z -> -z (orientation test)")
    a = ap.parse_args()
    if mp.am_master():
        os.makedirs(RUN_DIR, exist_ok=True)
    mat = material()
    emit({"case": "setup", "meep": mp.__version__, "args": vars(a), "nproc": mp.count_processors(),
          "eps_at_f": str(complex(mat.epsilon(FREQ)[0, 0]))})
    geo, info = geometry(a)
    vol_exact = exact_material_volume(a) if a.case != "vacuum" else None
    emit({"case": "geometry", "objects": len(geo), "info": info, "material_volume_exact": vol_exact})
    for res in a.res:
        vac = run_one(a, res, [])
        rec = {"case": f"vacuum-{a.case}" if a.case != "vacuum" else "vacuum", "res": res, **vac}
        rec["box_spread_rel"] = (max(vac["flux"]) - min(vac["flux"])) / np.mean(vac["flux"])
        emit(rec)
        if a.case == "vacuum":
            continue
        st = run_one(a, res, material_function(a) if a.matfunc else geo)
        eta = [s / v for s, v in zip(st["flux"], vac["flux"])]
        emit({"case": a.case, "res": res, "src": a.src, "eta_rad_boxes": eta, "eta_rad": eta[1],
              "eta_tot_ldos": st["ldos"] / vac["ldos"], "eta_abs_ldos_minus_flux": st["ldos"] / vac["ldos"] - eta[1],
              "box_spread_rel": (max(eta) - min(eta)) / eta[1],
              "geometry_check": st["geometry_check"],
              "freqs": st["freqs"], "eta_rad_spec": (np.array(st["flux_spec"]) / np.array(vac["flux_spec"])).tolist(),
              "eta_tot_spec": (np.array(st["ldos_spec"]) / np.array(vac["ldos_spec"])).tolist(),
              "meep_time": st["meep_time"], "wall": st["wall"], "vac_wall": vac["wall"], "grid": st["grid"]})


if __name__ == "__main__":
    main()
