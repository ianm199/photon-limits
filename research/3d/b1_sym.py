"""B1 with the three mirror symmetries: the GaP disk instance split into eight irrep blocks.

  b1_sym.py --lam-nm 640 --h-nm 16.666667 [--diam-nm 440] [--thick-nm 50] [--keepout-nm 0]
            [--chi 9] [--margin 0.25] [--npml 12] [--full-check] [--name b1s]

Geometry. An x-directed dipole sits at the centre of a disk of diameter diam and thickness
thick, in vacuum (wavelength 1, h = h_nm / lam_nm). The FDFD box is exactly symmetric under
x -> -x, y -> -y and z -> -z about the dipole:
  - Along each axis the box keeps integer nodes 0..n-1 and half nodes 1/2..n-3/2, symmetric
    about (n-1)/2. The PEC wall of ldos3d drops half node -1/2; this builder also drops half
    node n-1/2, which sits deep in the PML: the E unknowns there are removed and the forward
    difference that would put H there is zeroed (the backward difference drops it too).
  - n is even along x (the dipole's Ex sits on a half node) and odd along y and z.
  The PML profile of ldos3d is already symmetric about (n-1)/2.

Region. Design unknowns are single Yee components. A component is in the region when its cell
(the cube of side h centred on it) meets the disk and it is at least keepout from the dipole.
This rule is mirror symmetric. Per-component constraints do not depend on any grouping of
components into voxels, so this region is all the per-component bound needs.

Symmetry. A mirror g = (gx, gy, gz) maps a component of type c at r to type c at g r, with sign
g_c (E is a polar vector). G0 commutes with these signed permutations, and the dipole field is
odd under x and even under y and z. For each irrep eps in {+1, -1}^3 and each orbit compatible
with it there is one adapted unit vector u with u[g j0] = chi_eps(g) s_g(j0) / sqrt(|orbit|).
In that basis G0 is block diagonal, G_eps = U_eps^T G0 U_eps, and
  G_eps[:, orbit O] = sqrt(|O|) U_eps^T G0[:, j0(O)],
so only one column per orbit is solved for. The per-component SDP is invariant under the
group, so orbit-constant multipliers lose nothing, and with them the dual matrix splits into
eight blocks of the dense-ldos form (research/3d/sym_ipm.py).

Checks before saving: the operator commutes with every mirror; the source field lies in its
irrep; each G_eps is complex symmetric; symmetric designs scored by the eps0 block match FDFD
forward solves on the same operator; with --full-check, every column is solved and the block
reconstruction is compared with the full G0 (small instances only).
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg  # noqa: F401  (sp.linalg.norm)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "builder"))
import ldos3d as L  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()
GROUP = list(itertools.product((1, -1), repeat=3))
IRREPS = list(itertools.product((1, -1), repeat=3))
EPS0 = (-1, 1, 1)


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def _deriv(n, h, s, forward):
    e = np.ones(n)
    if forward:
        D = sp.diags([-e, e[:-1]], [0, 1], shape=(n, n)).tolil()
        D[n - 1, :] = 0
    else:
        D = sp.diags([e, -e[:-1]], [0, -1], shape=(n, n)).tolil()
        D[:, n - 1] = 0
    return sp.diags(1 / s) @ D.tocsr() / h


def sym_operator(dims, h, npml, omega=L.OMEGA):
    """Curl-curl operator on the symmetric box, and the mask of kept E unknowns."""
    nx, ny, nz = dims
    Ix, Iy, Iz = (sp.identity(n, format="csr") for n in dims)

    def ops(forward):
        d = [_deriv(n, h, L._pml_stretch(n, npml, h, omega, forward), forward) for n in dims]
        return (sp.kron(sp.kron(d[0], Iy), Iz), sp.kron(sp.kron(Ix, d[1]), Iz), sp.kron(sp.kron(Ix, Iy), d[2]))

    def curl(Dx, Dy, Dz):
        return sp.bmat([[None, -Dz, Dy], [Dz, None, -Dx], [-Dy, Dx, None]])

    n3 = 3 * nx * ny * nz
    M = (curl(*ops(False)) @ curl(*ops(True)) - omega**2 * sp.identity(n3)).tocsr()
    ix, iy, iz = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ix, iy, iz = ix.ravel(), iy.ravel(), iz.ravel()
    keep = np.concatenate([ix != nx - 1, iy != ny - 1, iz != nz - 1])
    kept = np.flatnonzero(keep)
    return M[kept][:, kept].tocsc(), kept


def half_positions(dims):
    """(3N, 4) int array: component type and twice the position relative to the box centre."""
    nx, ny, nz = dims
    ix, iy, iz = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    base = np.stack([2 * ix.ravel(), 2 * iy.ravel(), 2 * iz.ravel()], axis=1) - (np.array(dims) - 1)
    out = []
    for c in range(3):
        p = base.copy()
        p[:, c] += 1
        out.append(np.c_[np.full(len(p), c), p])
    return np.concatenate(out)


def signed_perm(comp, g):
    """For components (rows of [type, 2x, 2y, 2z]) the image under mirror g: index map and sign."""
    img = comp.copy()
    img[:, 1:] *= np.array(g)
    sign = np.array(g)[comp[:, 0]]
    return img, sign


class Index:
    """Row lookup in a [type, 2x, 2y, 2z] table by a packed integer key."""

    def __init__(self, comp):
        self.off = int(np.abs(comp[:, 1:]).max()) + 1
        k = self.key(comp)
        self.order = np.argsort(k)
        self.sorted = k[self.order]

    def key(self, rows):
        rows = np.asarray(rows, dtype=np.int64)
        b = 2 * self.off + 1
        return ((rows[:, 0] * b + rows[:, 1] + self.off) * b + rows[:, 2] + self.off) * b + rows[:, 3] + self.off

    def __call__(self, rows):
        k = self.key(rows)
        i = np.searchsorted(self.sorted, k)
        assert np.all(i < len(self.sorted)) and np.all(self.sorted[np.minimum(i, len(self.sorted) - 1)] == k)
        return self.order[i]


def mirror_matrix(comp, g):
    """R_g as a sparse signed permutation on the components comp (which must be closed under g)."""
    img, sign = signed_perm(comp, g)
    idx = Index(comp)(img)
    n = len(comp)
    return sp.csr_matrix((sign.astype(float), (idx, np.arange(n))), shape=(n, n))


def orbits(comp):
    """Orbit id per region component, a representative per orbit (all coordinates >= 0), and sizes."""
    key = np.c_[comp[:, 0], np.abs(comp[:, 1:])]
    uniq, oid = np.unique(key, axis=0, return_inverse=True)
    oid = oid.ravel()
    rep_idx = Index(comp)(uniq)
    size = np.bincount(oid, minlength=len(uniq))
    return oid, rep_idx, size


def adapted_basis(comp, oid, rep_idx, size):
    """For each irrep: the sparse U_eps (N x n_eps, columns ordered by orbit) and its orbit ids."""
    idx = Index(comp)
    reps = comp[rep_idx]
    out = {}
    for eps in IRREPS:
        rows, cols, vals, orbs = [], [], [], []
        for o, r in enumerate(reps):
            c = r[0]
            stab = [a for a in range(3) if r[1 + a] == 0]
            # Compatible when every stabilizing mirror acts trivially: chi_eps(sigma_a) s_a(c) = 1.
            if any(eps[a] * (-1 if c == a else 1) != 1 for a in stab):
                continue
            col = len(orbs)
            orbs.append(o)
            seen = {}
            for g in GROUP:
                img = r.copy()
                img[1:] *= np.array(g)
                j = idx([img])[0]
                chi = np.prod([eps[a] for a in range(3) if g[a] == -1])
                s = np.prod([-1 if (g[a] == -1 and c == a) else 1 for a in range(3)])
                v = chi * s / math.sqrt(size[o])
                if j in seen:
                    assert seen[j] == v
                    continue
                seen[j] = v
                rows.append(j)
                cols.append(col)
                vals.append(v)
        U = sp.csr_matrix((vals, (rows, cols)), shape=(len(comp), len(orbs)))
        out[eps] = (U, np.array(orbs, dtype=np.int64))
    return out


def green_columns(M, cols, rows, batch=256, label="green-progress"):
    """M^-1[rows, cols] by batched solves."""
    t = time.perf_counter()
    f = L.Factor(M, "mkl")
    out = np.empty((len(rows), len(cols)), dtype=np.complex128)
    resid = None
    for b0 in range(0, len(cols), batch):
        cb = cols[b0:b0 + batch]
        rhs = np.zeros((M.shape[0], len(cb)), dtype=np.complex128)
        rhs[cb, np.arange(len(cb))] = 1.0
        X = f.solve(rhs)
        if resid is None:
            resid = float(np.linalg.norm(M @ X - rhs) / np.linalg.norm(rhs))
        out[:, b0:b0 + len(cb)] = X[rows]
        print(json.dumps({"case": label, "columns_done": b0 + len(cb), "columns": len(cols),
                          "seconds": round(time.perf_counter() - t, 1)}), flush=True)
    info = dict(factor_s=f.factor_s, solve_s=f.solve_s, peak_gb=(f.peak_kb or 0) / 2**20, resid=resid,
                build_s=round(time.perf_counter() - t, 1))
    return out, f, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lam-nm", type=float, required=True)
    ap.add_argument("--h-nm", type=float, required=True)
    ap.add_argument("--diam-nm", type=float, default=440.0)
    ap.add_argument("--thick-nm", type=float, default=50.0)
    ap.add_argument("--keepout-nm", type=float, default=0.0)
    ap.add_argument("--chi", type=complex, default=9 + 0j)
    ap.add_argument("--margin", type=float, default=0.25)
    ap.add_argument("--npml", type=int, default=12)
    ap.add_argument("--full-check", action="store_true", help="also solve every column (small instances)")
    ap.add_argument("--random-designs", type=int, default=1)
    ap.add_argument("--no-design-fdfd", action="store_true",
                    help="score the symmetric designs on the eps0 block only, without FDFD re-solves")
    ap.add_argument("--batch", type=int, default=256, help="right-hand sides per FDFD solve")
    ap.add_argument("--name", default="b1s")
    a = ap.parse_args()
    lam, hn = a.lam_nm, a.h_nm
    h = hn / lam
    Rh = a.diam_nm / 2 / hn            # disk radius in cells
    Th = a.thick_nm / hn               # thickness in cells
    pad = int(round(a.margin / h)) + a.npml
    mxy = int(math.ceil(Rh + 0.5)) + 1 + pad
    mz = int(math.ceil(Th / 2 + 0.5)) + 1 + pad
    dims = (2 * mxy, 2 * mxy + 1, 2 * mz + 1)
    t = time.perf_counter()
    M, kept = sym_operator(dims, h, a.npml)
    comp_all = half_positions(dims)[kept]
    s = Index(comp_all)([[0, 0, 0, 0]])[0]

    # Region: cell meets the disk, strictly inside the slab, outside the keep-out, not the source.
    r = comp_all[:, 1:] / 2.0
    du = np.maximum(np.abs(r[:, 0]) - 0.5, 0)
    dw = np.maximum(np.abs(r[:, 1]) - 0.5, 0)
    dist_nm = np.linalg.norm(r, axis=1) * hn
    inreg = ((du**2 + dw**2 <= Rh**2) & (np.abs(r[:, 2]) - 0.5 < Th / 2 - 1e-9)
             & (dist_nm >= a.keepout_nm) & (dist_nm > 0))
    reg = np.flatnonzero(inreg)
    comp = comp_all[reg]
    N = len(reg)
    oid, rep_idx, size = orbits(comp)
    n_orb = len(size)
    basis = adapted_basis(comp, oid, rep_idx, size)
    # Operator symmetry on the whole kept set.
    sym_err = 0.0
    nrm = sp.linalg.norm(M)
    for g in GROUP[1:]:
        R = mirror_matrix(comp_all, g)
        sym_err = max(sym_err, sp.linalg.norm(M @ R - R @ M) / nrm)
    emit({"case": "b1s-region", "lam_nm": lam, "h_nm": hn, "dims": dims, "fdfd_unknowns": int(M.shape[0]),
          "region_components": N, "by_type": np.bincount(comp[:, 0], minlength=3).tolist(), "orbits": n_orb,
          "orbit_sizes": {int(k): int(v) for k, v in zip(*np.unique(size, return_counts=True))},
          "block_sizes": {str(e): int(basis[e][1].size) for e in IRREPS}, "dmin_nm": float(dist_nm[reg].min()),
          "z_extent_nm": float((np.abs(r[reg, 2]).max() + 0.5) * hn), "operator_sym_err": sym_err,
          "setup_s": round(time.perf_counter() - t, 1)})

    cols = np.r_[s, reg[rep_idx]]
    rows = np.r_[s, reg]
    Minv, fac, info = green_columns(M, cols, rows, batch=a.batch)
    emit({"case": "b1s-build", **info})
    w = L.OMEGA
    Grep = w**2 * Minv[1:, 1:]                       # G0[region, reps]
    E = 1j * w * Minv[1:, 0] / h**3
    scale = 1.0 / np.max(np.abs(E))
    E = E * scale
    rho_u = -0.5 * float(np.real(1j * w * Minv[0, 0] / h**3))
    rho_vac = rho_u * scale**2
    # Source row M^-1[s, j] for every region j, from the representatives: g_x s_g(j0) M^-1[s, j0].
    g_src = np.empty(N, dtype=np.complex128)
    for g in GROUP:
        img, sign = signed_perm(comp[rep_idx], g)
        j = Index(comp)(img)
        g_src[j] = w**2 * g[0] * sign * Minv[0, 1:]
    # Source field symmetry: R_g E = g_x E.
    src_err = 0.0
    for g in GROUP[1:]:
        R = mirror_matrix(comp, g)
        src_err = max(src_err, np.linalg.norm(R @ E - g[0] * E) / np.linalg.norm(E))
    blocks = {}
    for eps in IRREPS:
        U, orbs = basis[eps]
        Ge = (U.T @ Grep[:, orbs]) * np.sqrt(size[orbs])[None, :]
        Ee, ge = U.T @ E, U.T @ g_src
        blocks[eps] = (Ge, Ee, ge, orbs, U)
    emit({"case": "b1s-blocks", "src_irrep_err": src_err,
          "block_sym_err": max(float(np.linalg.norm(b[0] - b[0].T) / np.linalg.norm(b[0])) for b in blocks.values()),
          "E_off_eps0": max(float(np.linalg.norm(blocks[e][1])) for e in IRREPS if e != EPS0),
          "g_off_eps0": max(float(np.linalg.norm(blocks[e][2])) for e in IRREPS if e != EPS0),
          "rho_vac_over_continuum": rho_u / L.RHO_VAC_CONTINUUM})

    fac.free()
    chi = a.chi
    out = os.path.join(RUN_DIR, f"{a.name}-lam{lam:g}-h{hn:g}-d{a.diam_nm:g}-ko{a.keepout_nm:g}-sym.npz")
    save = dict(scale=scale, rho_vac=rho_vac, rho_vac_unscaled=rho_u, h=h, lam_nm=lam, h_nm=hn, chi=chi,
                n_orb=n_orb, orbit_size=size, comp=comp, oid=oid, rep_idx=rep_idx, irreps=np.array(IRREPS),
                eps0=np.array(EPS0), dims=np.array(dims), npml=a.npml)
    for k, eps in enumerate(IRREPS):
        Ge, Ee, ge, orbs, _ = blocks[eps]
        save[f"G{k}"], save[f"orb{k}"] = Ge, orbs
        if eps == EPS0:
            save["E0"], save["g0"], save["k0"] = Ee, ge, k
    np.savez(out, **save)
    emit({"case": "b1s-instance", "path": os.path.relpath(out, RUN_DIR), "components": N, "orbits": n_orb})

    # Symmetric designs: only the eps0 block carries the field.
    Ge0, Ee0, ge0, orbs0, U0 = blocks[EPS0]
    rng = np.random.default_rng(0)
    designs = {"full_region": np.ones(n_orb, bool),
               # Slit: drop every component whose cell meets the plane x = 0.
               "split_disk": np.abs(comp[rep_idx, 1]) > 1}
    for k in range(a.random_designs):
        designs[f"random{k}"] = rng.random(n_orb) < 0.5
    for dn, om in designs.items():
        D = np.where(om[orbs0], chi, 0)
        P = D * np.linalg.solve(np.eye(len(D)) - Ge0 * D[None, :], Ee0)
        eta = 1 - 0.5 * scale / rho_vac * float(np.real(ge0 @ P))
        if a.no_design_fdfd:
            emit({"case": "b1s-design", "design": dn, "components": int(om[oid].sum()), "eta_block": eta})
            continue
        chi_vec = np.zeros(M.shape[0], dtype=np.complex128)
        chi_vec[reg[om[oid]]] = chi
        f = L.Factor(L.material_operator(M, chi_vec), "mkl")
        rhs = np.zeros(M.shape[0], dtype=np.complex128)
        rhs[s] = 1.0 / h**3
        Ef = 1j * w * f.solve(rhs)
        f.free()
        eta_f = -0.5 * float(np.real(Ef[s])) / rho_u
        emit({"case": "b1s-design", "design": dn, "components": int(om[oid].sum()), "eta_block": eta,
              "eta_fdfd": eta_f, "eta_relerr": eta / eta_f - 1})

    if a.full_check:
        Mfull, _, finfo = green_columns(M, np.r_[s, reg], np.r_[s, reg], label="full-progress")
        Gf = w**2 * Mfull[1:, 1:]
        Grec = sum(blocks[e][4] @ (blocks[e][0] @ blocks[e][4].T.toarray()) for e in IRREPS)
        gf = w**2 * Mfull[0, 1:]
        emit({"case": "b1s-full-check", "G_rec_relerr": float(np.linalg.norm(Grec - Gf) / np.linalg.norm(Gf)),
              "g_src_relerr": float(np.linalg.norm(g_src - gf) / np.linalg.norm(gf)),
              "G_full_vs_reps_relerr": float(np.linalg.norm(Gf[:, rep_idx] - Grep) / np.linalg.norm(Grep)), **finfo})
        np.savez(os.path.join(RUN_DIR, f"{a.name}-full-problem.npz"), G=Gf, E_i=E, g_src=g_src, scale=scale,
                 rho_vac=rho_vac, rho_vac_unscaled=rho_u, h=h, oid=oid)


if __name__ == "__main__":
    main()
