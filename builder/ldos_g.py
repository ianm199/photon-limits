"""Dense Green's matrix and problem spec for the G4/G5b/G6a LDOS family.

Writes, for one design size L (in cells at lambda/40):
  <out>/<name>.G.c128       raw little-endian complex128, N x N, row-major:
                            entry (i, j) = G0[i, j] = omega^2 (M^-1)[design_i, design_j]
  <out>/<name>.Ei.c128      incident field on the design, N complex128, normalized max|E_i| = 1
  <out>/<name>.gsrc.c128    G0[source, design_j], N complex128
  <out>/<name>.spec.json    geometry, chi, grid, ordering, objective and normalization, sha256s

G is computed row tile by row tile from a sparse LU of M^T and written through a
memory map, so peak memory is the LU plus one tile, not 2 G. A sample of entries is
checked against columns from a separate LU of M.

Usage: python3 builder/ldos_g.py --L-cells 20 --imchi 1e-4 --out DIR [--name NAME]
       [--tile 512] [--check 32]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos  # noqa: E402

OMEGA = ldos.OMEGA


def sha256_path(path, chunk=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def kappa_rule(gpath, N, E_i, imchi, tile=2048):
    """theta = 0 normalization: (P, P) block Q = (Im chi/|chi|^2) I + Im G (G is complex
    symmetric, so Asym G = Im G, real symmetric), (P, s) column b = -(i/2) E_i.
    kappa = 2 b^H Q^-1 b makes the Schur complement b^H Q^-1 b > 0, so F_nu is
    positive definite; at L = 0.5 and 1 it gives R within 1.5% of the optimum
    from a full eigendecomposition. One real Cholesky of Q, filled tile by tile."""
    import scipy.linalg as sla
    chi = complex(5.0, imchi)
    lq = imchi / abs(chi) ** 2
    mm = np.memmap(gpath, dtype="<c16", mode="r", shape=(N, N))
    Q = np.empty((N, N))
    for i0 in range(0, N, tile):
        i1 = min(N, i0 + tile)
        Q[i0:i1] = mm[i0:i1].imag
    del mm
    Q[np.diag_indices(N)] += lq
    c = sla.cho_factor(Q, lower=True, overwrite_a=True, check_finite=False)
    bQb = 0.25 * (E_i.real @ sla.cho_solve(c, E_i.real) + E_i.imag @ sla.cho_solve(c, E_i.imag))
    return 2.0 * float(bQb), lq


def grid_layout(geom):
    p, mg, Lc, dc = geom.pml_cells, geom.margin_cells, geom.L_cells, geom.d_cells
    x0 = p + mg + dc
    nx = x0 + Lc + mg + p
    ny = p + mg + Lc + mg + p
    y0 = p + mg
    src = (x0 - dc, y0 + Lc // 2 + geom.src_row_offset)
    design = [(x0 + i, y0 + j) for i in range(Lc) for j in range(Lc)]
    return nx, ny, src, design


def write_all(geom, imchi, out, name, tile, check, instance_json=None, kappa_for=()):
    t0 = time.time()
    h = geom.h
    nx, ny, src, design = grid_layout(geom)
    idx = lambda ix, iy: ix * ny + iy  # noqa: E731
    N = len(design)
    M = ldos.vacuum_operator(nx, ny, h, geom.pml_cells)
    lu = spla.splu(M)
    luT = spla.splu(M.T.tocsc())
    rows = np.array([idx(*q) for q in design])
    s_idx = idx(*src)
    os.makedirs(out, exist_ok=True)
    gpath = os.path.join(out, name + ".G.c128")
    mm = np.memmap(gpath, dtype="<c16", mode="w+", shape=(N, N))
    # Row tiles from M^T: (M^-1)[i, :] = (M^-T e_i)^T, written contiguously.
    for i0 in range(0, N, tile):
        i1 = min(N, i0 + tile)
        rhs = np.zeros((nx * ny, i1 - i0), dtype=np.complex128)
        rhs[rows[i0:i1], np.arange(i1 - i0)] = 1.0
        sol = luT.solve(rhs)
        mm[i0:i1, :] = OMEGA**2 * sol[rows, :].T
        del rhs, sol
    mm.flush()
    del mm
    # source column: incident field and the source row of G0 (reciprocity: use M^-T rows)
    e = np.zeros(nx * ny, dtype=np.complex128)
    e[s_idx] = 1.0
    col_s = lu.solve(e)
    rowT = lu.solve(e, trans="T")            # (M^-1)[source, :] = (M^-T e_s)^T
    E_raw = 1j * OMEGA * col_s[rows] / h**2
    scale = 1.0 / float(np.max(np.abs(E_raw)))
    E_i = E_raw * scale
    rho_vac = -0.5 * float(np.real(1j * OMEGA * col_s[s_idx] / h**2)) * scale**2
    g_src = OMEGA**2 * rowT[rows]
    E_i.astype("<c16").tofile(os.path.join(out, name + ".Ei.c128"))
    g_src.astype("<c16").tofile(os.path.join(out, name + ".gsrc.c128"))
    t_write = time.time() - t0

    # Spot check by an independent route: the field of a unit source at design
    # pixel j from the LU of M itself (column route), read at pixel i.
    rng = np.random.default_rng(20261102)
    picks = rng.integers(0, N, size=(check, 2))
    mm = np.memmap(gpath, dtype="<c16", mode="r", shape=(N, N))
    worst = 0.0
    for i, j in picks:
        e = np.zeros(nx * ny, dtype=np.complex128)
        e[rows[j]] = 1.0
        f = lu.solve(e)                      # M^-1 e_j: column j
        ref = OMEGA**2 * f[rows[i]]
        worst = max(worst, abs(mm[i, j] - ref) / max(abs(ref), 1e-300))
    del mm
    spec = dict(
        name=name,
        family="2D TM LDOS bound, arXiv 2504.10469 App. A, pixel-level QCQP (G4 dense form)",
        units="c = eps0 = mu0 = 1, wavelength 1, omega = 2 pi",
        grid=dict(h=h, cells_per_wavelength=geom.res, fdfd_dims=[nx, ny], pml_cells=geom.pml_cells,
                  pml="stretched coordinate, polynomial order 3, R = 1e-8, s = 1 + i sigma/omega",
                  margin_cells=geom.margin_cells, flat_index="ix * ny + iy"),
        geometry=dict(L_cells=geom.L_cells, L_wavelengths=geom.L_cells * h, d_cells=geom.d_cells,
                      source_cell=list(src), design_first_cell=list(design[0]),
                      source_convention="8 cells from the source cell to the nearest design pixel center; source on design row L_cells // 2",
                      source_row=geom.source_row, mirror_symmetric=geom.mirror_symmetric),
        chi=[5.0, imchi],
        design_pixel_order="k = i * L_cells + j for design cell (x0 + i, y0 + j): i along x, j along y",
        G=dict(file=os.path.basename(gpath), dtype="complex128 little-endian", shape=[N, N], order="row-major",
               definition="G[i, j] = omega^2 (M^-1)[design_i, design_j], M = -lap_h - omega^2 with PML",
               sha256=sha256_path(gpath), spot_check=dict(samples=int(check), max_rel_err=worst,
                                                          method="G written from LU(M^T) rows; checked against LU(M) columns")),
        E_i=dict(file=name + ".Ei.c128", sha256=sha256_path(os.path.join(out, name + ".Ei.c128")),
                 definition="i omega (M^-1)[design, source] / h^2 times scale"),
        g_src=dict(file=name + ".gsrc.c128", sha256=sha256_path(os.path.join(out, name + ".gsrc.c128")),
                   definition="G0[source, design_j] = omega^2 (M^-1)[source, design_j]"),
        scale=scale, rho_vac=rho_vac,
        qcqp=dict(
            variable="w = (P_1..P_N, s), complex P, real s = 1",
            pixel_constraint_j="conj(P_j) (P_j / chi - (G P)_j - E_i,j s) = 0, Re and Im parts",
            objective="maximize eta = 1 + scale * Re(s * (-1/2) g_src . P) / rho_vac",
            sdpa_real_ordering="x = (Re P_1..Re P_N, Im P_1..Im P_N, s); SDPA constraint k = 2j-1 is Re C_j, 2j is Im C_j (j 1-based), last is the normalization",
            normalization=("-sum_j (cos theta Im C_j + sin theta Re C_j) + kappa |s|^2 = kappa; "
                           "theta = 0 makes its (P, P) block (Im chi / |chi|^2) I + Asym(G) >= (Im chi / |chi|^2) I, "
                           "positive definite for any L, and kappa > b^H A^-1 b (b its (P, s) column) makes the whole form positive definite"),
            sense="eta = scale * c^T y + 1 in the G4 files (sense.scale = scale, sense.offset = 1)",
        ),
        timing_seconds=round(t_write, 1),
    )
    if instance_json:
        inst = json.load(open(instance_json))
        f_ = inst.get("formulation", {})
        spec["sdpa_instance"] = dict(name=inst["name"], sdpa_sha256=inst["sha256"], m=inst["dims"]["m"],
                                     block_sizes=inst["dims"]["block_sizes"], theta=f_.get("theta"),
                                     kappa=f_.get("kappa"), sense=inst["sense"],
                                     identity_direction_index=inst["identity_direction_index"])
    with open(os.path.join(out, name + ".spec.json"), "w") as f:
        json.dump(spec, f, indent=2)
    # One spec per extra loss value: G does not depend on chi, only the spec does.
    for ic in kappa_for:
        t1 = time.time()
        kappa, lq = kappa_rule(gpath, N, E_i, ic)
        sp_ = json.loads(json.dumps(spec))
        sp_["chi"] = [5.0, ic]
        sp_["normalization_direction"] = dict(
            theta=0.0, kappa=kappa, rule="kappa = 2 b^H Q^-1 b, Q = (Im chi/|chi|^2) I + Im G, b = -(i/2) E_i",
            lambda_min_Q_lower=lq, note="the certifier proves lambda_min(F_nu) itself (y = 0 gate)",
            seconds=round(time.time() - t1, 1))
        tag = f"imchi{-int(round(math.log10(ic)))}"
        with open(os.path.join(out, f"{name}-{tag}.spec.json"), "w") as f:
            json.dump(sp_, f, indent=2)
        print(json.dumps(dict(spec=f"{name}-{tag}", kappa=kappa, seconds=sp_["normalization_direction"]["seconds"])))
    print(json.dumps(dict(name=name, N=N, seconds=round(t_write, 1), spot_max_rel_err=worst,
                          G_sha256=spec["G"]["sha256"], scale=scale, rho_vac=rho_vac)))


def main():
    ap = argparse.ArgumentParser()
    ldos.add_size_args(ap)
    ap.add_argument("--imchi", type=float, default=1e-4)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name")
    ap.add_argument("--tile", type=int, default=512)
    ap.add_argument("--check", type=int, default=32)
    ap.add_argument("--instance-json", help="SDPA instance metadata this G belongs to (records theta, kappa, sha)")
    ap.add_argument("--kappa-for", type=float, nargs="*", default=[],
                    help="loss values for which to write a theta = 0 spec with the kappa rule")
    a = ap.parse_args()
    geom = ldos.LdosGeometry(L_cells=ldos.cells_from_args(a))
    name = a.name or f"ldos-L{geom.L_cells}cells"
    write_all(geom, a.imchi, a.out, name, a.tile, a.check, a.instance_json, a.kappa_for)


if __name__ == "__main__":
    main()
