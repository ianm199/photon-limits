"""Check a sparse-ldos spec against a forward solve that shares no code with the
builders or the certifier.

The spec's fields define the certified problem, and both checkers read them as data.
This script tests that the fields describe one physical problem:

1. The grid arrays give a Helmholtz operator M (the documented stencil, rebuilt here).
2. incident_field is a constant multiple of M^-1 applied to the source cell, on the
   design pixels.
3. The vacuum power of the source is close to the continuum value omega / 8.
4. For a binary design, the enhancement from a direct solve of the full structure
   equals the value the spec's objective gives at that design's lifted point, and the
   lifted point satisfies L z = 0 and every pixel constraint.

Usage: python audit/spec_check.py --spec S.json [--seed 0] [--fill 0.5]
           [--tamper source|rho|scale|field]
Prints one JSON object and exits 1 when a check misses its tolerance.
"""
import argparse
import json
import sys

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu


def cplx(obj):
    return np.asarray(obj["re"], dtype=float) + 1j * np.asarray(obj["im"], dtype=float)


def axis_matrix(inv_s_int, inv_s_half):
    """Tridiagonal -d/dx (1/s) d/dx / s on one axis, before the 1/h^2 factor."""
    p, q = cplx(inv_s_int), cplx(inv_s_half)
    n = len(p)
    c_plus = p * q
    c_minus = np.zeros(n, dtype=complex)
    c_minus[1:] = p[1:] * q[:-1]
    return sp.diags([c_plus + c_minus, -c_plus[:-1], -c_minus[1:]], [0, 1, -1],
                    format="csc")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--fill", type=float, default=0.5)
    ap.add_argument("--tamper", choices=["source", "rho", "scale", "field"])
    ap.add_argument("--tol", type=float, default=1e-8)
    args = ap.parse_args()

    spec = json.load(open(args.spec))
    if spec.get("format") != "sparse-ldos-v1":
        sys.exit(f"not a sparse-ldos-v1 spec: {spec.get('format')}")
    g, d, s = spec["grid"], spec["design"], spec["source"]
    nx, ny = g["nx"], g["ny"]
    inv_h2, omega_sq = g["inv_h2"], g["omega_sq"]
    omega = np.sqrt(omega_sq)
    chi = spec["chi"]["re"] + 1j * spec["chi"]["im"]
    e_inc = cplx(spec["incident_field"])
    rho_vac = spec["rho_vac"]
    scale, offset = spec["sense"]["scale"], spec["sense"]["offset"]
    src_ix, src_iy = s["ix"], s["iy"]

    if args.tamper == "source":
        src_iy += 1
    elif args.tamper == "rho":
        rho_vac *= 1.001
    elif args.tamper == "scale":
        scale *= 1.001
    elif args.tamper == "field":
        e_inc = e_inc * (1 + 1e-5)

    dx = axis_matrix(g["inv_s_x_int"], g["inv_s_x_half"])
    dy = axis_matrix(g["inv_s_y_int"], g["inv_s_y_half"])
    n = nx * ny
    m = ((sp.kron(dx, sp.identity(ny)) + sp.kron(sp.identity(nx), dy)) * inv_h2
         - omega_sq * sp.identity(n)).tocsc()

    src = src_ix * ny + src_iy
    ii, jj = np.meshgrid(np.arange(d["lx"]), np.arange(d["ly"]), indexing="ij")
    pix = ((d["x0"] + ii) * ny + (d["y0"] + jj)).ravel()
    npx = pix.size
    if e_inc.size != npx:
        sys.exit(f"incident_field has {e_inc.size} entries, design has {npx}")

    rhs = np.zeros(n, dtype=complex)
    rhs[src] = 1j * omega * inv_h2
    e0 = splu(m).solve(rhs)

    # 2. incident field against the vacuum solve
    ratio = e_inc / e0[pix]
    amp = ratio[np.argmax(np.abs(e_inc))]
    field_err = float(np.max(np.abs(ratio - amp)) / abs(amp))

    # 3. vacuum power against the continuum line-source value
    p_vac = -0.5 * e0[src].real
    vac_rel = float(p_vac / (omega / 8) - 1)

    # 4. a binary design, solved directly
    rng = np.random.default_rng(args.seed)
    mask = rng.random(npx) < args.fill
    diag = np.zeros(n, dtype=complex)
    diag[pix[mask]] = omega_sq * chi
    e = splu((m - sp.diags(diag)).tocsc()).solve(rhs)
    eta_direct = float(e[src].real / e0[src].real)

    # the same design as a point z = (u, P, s = 1) of the spec's problem
    p = np.where(mask, chi * amp * e[pix], 0)
    u = amp * (e - e0)
    lifted = np.zeros(n, dtype=complex)
    lifted[pix] = omega_sq * p
    null_res = float(np.linalg.norm(m @ u - lifted) / np.linalg.norm(lifted))
    eta_spec = float(offset + scale * (-u[src].real / (2 * rho_vac)))
    con = np.conj(p) * (p / chi - u[pix] - e_inc)
    con_res = float(np.max(np.abs(con)) / np.max(np.abs(p)) ** 2)
    eta_err = abs(eta_spec - eta_direct) / max(abs(eta_direct - 1), 1e-300)

    out = {
        "spec": args.spec,
        "tamper": args.tamper,
        "grid": [nx, ny],
        "design_cells": [d["lx"], d["ly"]],
        "pixels": int(npx),
        "source_to_nearest_pixel_cells": int(min(abs(src_ix - d["x0"]),
                                                 abs(src_ix - (d["x0"] + d["lx"] - 1)))
                                             if not d["x0"] <= src_ix < d["x0"] + d["lx"]
                                             else 0),
        "source_row_in_design": src_iy - d["y0"],
        "chi": [chi.real, chi.imag],
        "amp": [float(amp.real), float(amp.imag)],
        "sense_scale_over_amp": float(scale / abs(amp)),
        "rho_vac_over_amp2_pvac": float(rho_vac / (abs(amp) ** 2 * p_vac)),
        "incident_field_rel_err": field_err,
        "vacuum_power_vs_continuum": vac_rel,
        "design_fill": float(mask.mean()),
        "eta_direct": eta_direct,
        "eta_spec": eta_spec,
        "eta_rel_err_of_excess": float(eta_err),
        "null_space_residual": null_res,
        "pixel_constraint_residual": con_res,
    }
    ok = (field_err < args.tol and eta_err < args.tol and null_res < args.tol
          and con_res < args.tol and abs(vac_rel) < 0.02)
    out["pass"] = bool(ok)
    print(json.dumps(out))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
