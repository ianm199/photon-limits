"""X1: does the 3D Yee FDFD builder give the right LDOS? (docs/3d-plan.md)

  x1.py mie-check                       # Mie series against the coupled-dipole limit, no FDFD
  x1.py sphere --res 10 16 --chi 5+0.1j --orient radial --backend pardiso [--sym-check]

Every case writes one JSON record to $RUN_DIR/trace.jsonl as soon as it finishes,
with sizes, phase timings, peak memory and the compared values.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import resource
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "builder"))
import ldos3d as L  # noqa: E402
from mie_ldos import coupled_dipole, mie_ldos  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3),
           "maxrss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def mie_check(_):
    """Small spheres far from the dipole: the Mie excess Gamma/Gamma0 - 1 must approach the
    coupled-dipole excess as a -> 0 at fixed r0/a, for both orientations and both losses."""
    for chi in (5 + 0.1j, 12 + 0.1j, 5.0, 12.0):
        for a in (0.02, 0.01, 0.005):
            for ratio in (3, 5, 10):
                r0 = ratio * a
                mr, mt, nt = mie_ldos(a, r0, chi)
                cr, ct = coupled_dipole(a, r0, chi)
                emit({"case": "mie-check", "chi": str(chi), "a": a, "r0_over_a": ratio, "terms": nt,
                      "mie_radial": mr, "cd_radial": cr, "mie_tangential": mt, "cd_tangential": ct,
                      "excess_relerr_radial": (mr - cr) / (cr - 1) if cr != 1 else None,
                      "excess_relerr_tangential": (mt - ct) / (ct - 1) if ct != 1 else None})
    # A reference point at the X1 sphere size, for the record.
    for chi in (5 + 0.1j, 12 + 0.1j):
        mr, mt, nt = mie_ldos(0.25, 0.35, chi)
        emit({"case": "mie-ref", "chi": str(chi), "a": 0.25, "r0": 0.35, "terms": nt,
              "mie_radial": mr, "mie_tangential": mt})


def mie_scan(_):
    """Mie only: how fast Gamma/Gamma0 moves with the radius at a fixed 0.1 lambda gap. A staircased
    sphere has an effective radius about h/2 off, so a steep curve means a hard reference."""
    for chi in (5 + 0.1j, 12 + 0.1j, 2 + 0.1j):
        for a in np.round(np.arange(0.20, 0.3001, 0.005), 4):
            mr, mt, nt = mie_ldos(float(a), float(a) + 0.1, chi)
            emit({"case": "mie-scan", "chi": str(chi), "a": float(a), "radial": mr, "tangential": mt})


def _gb(kb):
    return None if kb is None else round(kb / 2**20, 3)


def _resid(M, fac, s):
    b = np.zeros(M.shape[0], dtype=np.complex128)
    b[s] = 1.0
    x = fac.solve(b)
    return float(np.linalg.norm(M @ x - b) / np.linalg.norm(b))


def _geometry(dims, h, c0, orient, a, gap):
    """Source index, sphere center and material mask. The z-dipole sits on the Ez point nearest
    the payload midpoint shifted by (a + gap)/2 along the axis. With a/h and gap/h integers the
    sphere's offset from the grid is the same at every resolution."""
    axis = np.array([0.0, 0, 1]) if orient == "radial" else np.array([1.0, 0, 0])
    target = np.array([c0, c0, c0 + 0.5]) * h + 0.5 * (a + gap) * axis
    ix, iy, iz = np.rint(target / h - np.array([0, 0, 0.5])).astype(int)
    s = L.unknown(dims, 2, ix, iy, iz)
    pos = L.positions(dims, h)
    C = pos[s] - (a + gap) * axis
    return s, (ix, iy, iz), np.linalg.norm(pos - C, axis=1) < a


def _mie(orient, a, r0, chi):
    mr, mt, nt = mie_ldos(a, r0, chi)
    return (mr if orient == "radial" else mt), nt


def sphere_res(res, chis, orients, a, gap, margin_wl, npml, backend, sym_check):
    """One vacuum factorization per resolution, one material factorization per (orient, chi)."""
    h = 1.0 / res
    payload = int(math.ceil((2 * a + gap) / h)) + 4
    mg = int(round(margin_wl / h))
    n = payload + 2 * (mg + npml)
    dims = (n, n, n)
    c0 = n // 2
    t = time.perf_counter()
    M0 = L.vacuum_operator(dims, h, npml)
    assemble_s = time.perf_counter() - t
    f0 = L.Factor(M0, backend)
    geo = {o: _geometry(dims, h, c0, o, a, gap) for o in orients}
    vac = {}
    for o, (s, (ix, iy, iz), inside) in geo.items():
        rho_vac, _ = L.point_source_ldos(f0, dims, h, s)
        vac[o] = dict(rho_vac=rho_vac, rho_vac_relerr=rho_vac / L.RHO_VAC_CONTINUUM - 1, resid_vac=_resid(M0, f0, s))
        if sym_check:
            idx = np.array([L.unknown(dims, c, ix + i, iy + j, iz + k) for c in range(3)
                            for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
            G = L.green_block(f0, idx)
            ev = np.linalg.eigvalsh((G - G.conj().T) / 2j)
            vac[o].update(recip_relerr=float(np.linalg.norm(G - G.T) / np.linalg.norm(G)),
                          asym_min_eig_rel=float(ev[0] / ev[-1]))
    base = dict(case="sphere", res=res, a=a, gap=gap, a_cells=a / h, gap_cells=gap / h, margin_cells=mg,
                npml=npml, dims=n, unknowns=3 * n**3, backend=backend, threads=os.environ.get("OMP_NUM_THREADS"),
                assemble_s=round(assemble_s, 3), nnz=M0.nnz, factor_vac_s=round(f0.factor_s, 3), fill_vac=f0.fill,
                peak_gb_vac=_gb(f0.peak_kb), perturbed_vac=f0.perturbed)
    f0.free()
    for o, (s, _, inside) in geo.items():
        for chi in chis:
            M1 = L.material_operator(M0, np.where(inside, complex(chi), 0.0))
            f1 = L.Factor(M1, backend)
            rho, _ = L.point_source_ldos(f1, dims, h, s)
            rec = dict(base, chi=str(chi), orient=o, material_unknowns=int(inside.sum()),
                       staircase_volume_ratio=float(inside.sum() / 3 * h**3 / (4 / 3 * math.pi * a**3)), **vac[o])
            rec.update(factor_mat_s=round(f1.factor_s, 3), fill_mat=f1.fill, peak_gb_mat=_gb(f1.peak_kb),
                       perturbed_mat=f1.perturbed, resid_mat=_resid(M1, f1, s))
            f1.free()
            purcell = rho / vac[o]["rho_vac"]
            mie, nt = _mie(o, a, a + gap, chi)
            # How far the reference moves if the effective radius is off by h/2 (staircasing).
            jitter = max(abs(_mie(o, a + d, a + gap, chi)[0] - mie) for d in (-h / 2, h / 2))
            rec.update(rho=rho, purcell=purcell, mie=mie, mie_terms=nt, purcell_relerr=purcell / mie - 1,
                       excess_relerr=(purcell - 1) / (mie - 1) - 1, mie_jitter_half_h=jitter,
                       mie_jitter_rel_excess=jitter / abs(mie - 1))
            emit(rec)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("mie-check")
    sub.add_parser("mie-scan")
    sp_ = sub.add_parser("sphere")
    sp_.add_argument("--res", type=int, nargs="+", required=True)
    sp_.add_argument("--chi", type=complex, nargs="+", default=[5 + 0.1j])
    sp_.add_argument("--orient", nargs="+", default=["radial"], choices=["radial", "tangential"])
    sp_.add_argument("--a", type=float, default=0.25)
    sp_.add_argument("--gap", type=float, default=0.1)
    sp_.add_argument("--margin", type=float, default=0.25, help="vacuum between payload and PML, wavelengths")
    sp_.add_argument("--npml", type=int, nargs="+", default=[12])
    sp_.add_argument("--backend", nargs="+", default=["mkl"])
    sp_.add_argument("--sym-check", action="store_true")
    a = ap.parse_args()
    if a.cmd in ("mie-check", "mie-scan"):
        {"mie-check": mie_check, "mie-scan": mie_scan}[a.cmd](a)
        return
    for res in a.res:
        for npml in a.npml:
            for be in a.backend:
                sphere_res(res, a.chi, a.orient, a.a, a.gap, a.margin, npml, be, a.sym_check)


if __name__ == "__main__":
    main()
