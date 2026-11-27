"""Design-field instance for the sparse LDOS interior-point solver.

The dense form (builder/ldos_g.py) has variables w = (P, s) and the dense
Green's matrix G. This builder writes the same SDP in the coordinates
w' = (E_D, s), E_D the total field on the design cells. The exterior field is
eliminated exactly: with the design field fixed, the background equations
M_bb E_b = f_b s - M_bD E_D have a unique solution, so

  P = A E_D + a s,  A = (M_DD - M_Db Y) / omega^2,  a = M_Db h / omega^2,
  Y = M_bb^-1 M_bQ,  h = M_bb^-1 f_b,

where Q is the set of design cells with a background neighbour. A is the
5-point stencil plus one dense Q x Q block. The map T: (E_D, s) -> (P, s) is
invertible with inverse E_D = G P + E_i s, so every dense form F has the
field-coordinate form T^H F T, and the SDP is the same.

Writes <out>/<name>.json and raw little-endian arrays:
  U    the N x (N+1) matrix [A a] in CSR (rowptr i64, col i64, val c128)
  r    the objective row over (E_D, s): g.P = r . w' (idx i64, val c128)
  xy   design cell grid coordinates (i, j), i64

With --dense-spec it also checks A G = I, A E_i + a = 0, r_D G = g and
r_D E_i + r_s = 0 against the dense instance files, and copies the dense
spec's normalization and sense so that y is interchangeable.

Usage: pod/py.sh builder/ldos_field.py --L-cells 20 --imchi 1e-2 --out DIR
       [--name NAME] [--dense-spec ipm/specs/ldos-L0p5-imchi2.json] [--refine 3]
"""

from __future__ import annotations

import os

# SuperLU calls BLAS on tiny supernodes, so extra BLAS threads only spin: with more threads than free
# cores the factorization and the triangular solves slow down by 10x or more, and extra threads never
# help. A fixed thread count also keeps the rounding order, and so the output bytes, fixed.
# These variables take effect only if numpy is not yet imported.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import argparse
import dataclasses
import hashlib
import json
import math
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ldos  # noqa: E402  (problem definition only: grid, PML, operator)

OMEGA = ldos.OMEGA


def grid_layout(geom):
    """Same layout as builder/ldos_g.py: design pixel k = i * L_cells + j."""
    p, mg, Lc, dc = geom.pml_cells, geom.margin_cells, geom.L_cells, geom.d_cells
    x0 = p + mg + dc
    nx = x0 + Lc + mg + p
    ny = p + mg + Lc + mg + p
    y0 = p + mg
    src = (x0 - dc, y0 + Lc // 2 + geom.src_row_offset)
    design = [(x0 + i, y0 + j) for i in range(Lc) for j in range(Lc)]
    return nx, ny, src, design


def build(geom, chunk=256):
    t0 = time.time()
    h = geom.h
    nx, ny, src, design = grid_layout(geom)
    Ng = nx * ny
    idx = lambda ix, iy: ix * ny + iy  # noqa: E731
    D = np.array([idx(*q) for q in design])
    N = len(D)
    s_idx = idx(*src)
    M = ldos.vacuum_operator(nx, ny, h, geom.pml_cells).tocsr()

    # Incident field and normalization exactly as builder/ldos_g.py.
    lu = spla.splu(M.tocsc())
    e = np.zeros(Ng, dtype=np.complex128)
    e[s_idx] = 1.0
    col_s = lu.solve(e)
    E_raw = 1j * OMEGA * col_s[D] / h**2
    scale = 1.0 / float(np.max(np.abs(E_raw)))
    E_i = E_raw * scale
    E_i_src = 1j * OMEGA * col_s[s_idx] / h**2 * scale
    rho_vac = -0.5 * float(np.real(1j * OMEGA * col_s[s_idx] / h**2)) * scale**2
    del lu

    in_d = np.zeros(Ng, dtype=bool)
    in_d[D] = True
    bg = np.flatnonzero(~in_d)
    pos_bg = -np.ones(Ng, dtype=np.int64)
    pos_bg[bg] = np.arange(len(bg))
    M_bb = M[bg][:, bg].tocsc()
    M_Db = M[D][:, bg].tocsr()          # nonzero only in rows Q
    M_DD = M[D][:, D].tocsr()
    q_rows = np.flatnonzero(np.diff(M_Db.indptr) > 0)   # pixel indices of Q
    M_bQ = M[bg][:, D[q_rows]].tocsc()

    lub = spla.splu(M_bb)
    f_b = np.zeros(len(bg), dtype=np.complex128)
    f_b[pos_bg[s_idx]] = 1j * OMEGA / h**2 * scale
    hvec = lub.solve(f_b)
    # Only rows of Y touched by M_Db (the background ring) and the source row are kept.
    ring = np.unique(M_Db.indices)
    keep = np.r_[ring, pos_bg[s_idx]]
    nq = len(q_rows)
    Yk = np.empty((len(keep), nq), dtype=np.complex128)
    for c0 in range(0, nq, chunk):
        c1 = min(nq, c0 + chunk)
        rhs = M_bQ[:, c0:c1].toarray()
        Yk[:, c0:c1] = lub.solve(rhs)[keep]
    Y_ring, Y_src = Yk[:-1], Yk[-1]
    M_Dring = M_Db[:, ring]
    dense_QQ = (M_Dring[q_rows] @ Y_ring) / OMEGA**2          # nq x nq, subtracted
    a = (M_Db @ hvec) / OMEGA**2

    A = (M_DD / OMEGA**2).tolil()
    A = A.tocoo()
    rows = [A.row, np.repeat(q_rows, nq)]
    cols = [A.col, np.tile(q_rows, nq)]
    vals = [A.data, -dense_QQ.ravel()]
    nz = np.flatnonzero(a)
    rows.append(nz)
    cols.append(np.full(len(nz), N))
    vals.append(a[nz])
    U = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N + 1)).tocsr()
    U.sum_duplicates()
    U.sort_indices()
    # Objective: g.P = (G0 P)(src) = E(src) - E_i(src) s, with E(src) = h(src) s - Y(src, :) E_Q.
    r_idx = np.r_[q_rows, N]
    r_val = np.r_[-Y_src, hvec[pos_bg[s_idx]] - E_i_src]
    xy = np.array([(q[0] - design[0][0], q[1] - design[0][1]) for q in design], dtype=np.int64)
    info = dict(N=N, n_q=int(nq), grid_cells=Ng, background_cells=int(len(bg)), nnz_U=int(U.nnz),
                seconds=round(time.time() - t0, 2))
    return dict(U=U, r_idx=r_idx, r_val=r_val, xy=xy, E_i=E_i, scale=scale, rho_vac=rho_vac,
                layout=dict(nx=nx, ny=ny, src=list(src), design_first_cell=list(design[0])), info=info)


def check_dense(inst, spec):
    """Max errors of the identities that make (E_D, s) -> (P, s) the inverse of E_D = G P + E_i s."""
    N = spec["n_px"]
    raw = open(spec["g_file"], "rb").read()
    assert hashlib.sha256(raw).hexdigest() == spec["g_sha256"], "G sha256"
    G = np.frombuffer(raw, dtype="<c16").reshape(N, N)
    E = np.array(spec["incident_field"]["re"]) + 1j * np.array(spec["incident_field"]["im"])
    g = np.array(spec["source_coupling"]["re"]) + 1j * np.array(spec["source_coupling"]["im"])
    U = inst["U"]
    A = U[:, :N]
    a = U[:, N].toarray().ravel()
    AG = A @ G
    AG[np.diag_indices(N)] -= 1.0
    rD = np.zeros(N, dtype=np.complex128)
    rD[inst["r_idx"][:-1]] = inst["r_val"][:-1]
    r_s = inst["r_val"][-1]
    out = dict(
        AG_minus_I_max=float(np.abs(AG).max()),
        A_Ei_plus_a_max=float(np.abs(A @ E + a).max()),
        A_Ei_plus_a_rel=float(np.abs(A @ E + a).max() / np.abs(a).max()),
        rG_minus_g_rel=float(np.abs(rD @ G - g).max() / np.abs(g).max()),
        rE_plus_rs=float(abs(rD @ E + r_s)),
        Ei_vs_spec_max=float(np.abs(inst["E_i"] - E).max()),
        scale_rel=abs(inst["scale"] - spec["sense"]["scale"]) / spec["sense"]["scale"],
        rho_vac_rel=abs(inst["rho_vac"] - spec["rho_vac"]) / spec["rho_vac"],
        G_norm_max=float(np.abs(G).max()),
        A_norm_max=float(np.abs(U.data).max()),
    )
    return out


def write(inst, out, name, chi, spec=None, check=None, geom=None):
    os.makedirs(out, exist_ok=True)
    U = inst["U"]
    files = {}

    def dump(key, arr, dtype):
        path = os.path.join(out, f"{name}.{key}.bin")
        np.ascontiguousarray(arr, dtype=dtype).tofile(path)
        files[key] = dict(file=os.path.basename(path), dtype=np.dtype(dtype).str, len=int(np.size(arr)),
                          sha256=hashlib.sha256(open(path, "rb").read()).hexdigest())

    dump("U_rowptr", U.indptr, "<i8")
    dump("U_col", U.indices, "<i8")
    dump("U_val", U.data, "<c16")
    dump("r_idx", inst["r_idx"], "<i8")
    dump("r_val", inst["r_val"], "<c16")
    dump("xy", inst["xy"].ravel(), "<i8")
    meta = dict(
        format="ldos-design-field-v1",
        name=name,
        N=int(U.shape[0]),
        L_cells=int(np.sqrt(U.shape[0])),
        chi=dict(re=chi.real, im=chi.imag),
        rho_vac=inst["rho_vac"],
        scale=inst["scale"],
        coordinates="w' = (E_D (pixel order k = i * L_cells + j), s); P = U w'",
        pixel_constraint="conj(u_j . w') (v_j . w') = 0, Re and Im parts, v_j = u_j / chi - e_j",
        objective="eta = 1 + scale * Re(conj(s) * (-1/2) r . w') / rho_vac",
        layout=inst["layout"],
        **({} if geom is None else dict(source_row=geom.source_row, mirror_symmetric=geom.mirror_symmetric,
                                        geometry=dataclasses.asdict(geom))),
        **(dict(sym_y_edge=True) if ldos.SYM_Y_EDGE else {}),
        build=inst["info"],
        files=files,
    )
    if spec is not None:
        meta["normalization"] = spec["normalization"]
        meta["sense"] = spec["sense"]
        meta["dense_spec"] = dict(name=spec["name"], g_sha256=spec["g_sha256"])
    else:
        meta["sense"] = dict(scale=inst["scale"], offset=1.0)
        meta["normalization"] = dict(theta=0.0, w_re=0.0, w_im=1.0, kappa=1100.0,
                                     note="placeholder: no dense spec, so y is not tied to a certifiable instance")
    if check is not None:
        meta["dense_check"] = check
    with open(os.path.join(out, name + ".json"), "w") as f:
        json.dump(meta, f, indent=1)
    return meta


def main():
    ap = argparse.ArgumentParser()
    ldos.add_size_args(ap)
    ap.add_argument("--imchi", type=float, default=1e-2)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name")
    ap.add_argument("--dense-spec", help="dense-ldos-v1 spec (ipm/specs) to check against and copy normalization from")
    ap.add_argument("--refine", type=int, default=1,
                    help="odd factor: build the same physical instance on a grid this many times finer")
    a = ap.parse_args()
    base = ldos.LdosGeometry(L_cells=ldos.cells_from_args(a))
    geom = ldos.refined(base, a.refine)
    chi = complex(5.0, a.imchi)
    inst = build(geom)
    spec = check = None
    if a.dense_spec:
        spec = json.load(open(a.dense_spec))
        assert spec["n_px"] == inst["U"].shape[0]
        assert abs(spec["chi"]["im"] - a.imchi) < 1e-15 * max(1, a.imchi)
        check = check_dense(inst, spec)
    size = f"L{base.L_cells}" + (f"x{a.refine}" if a.refine > 1 else "")
    name = a.name or f"field-{size}-imchi{-int(round(math.log10(a.imchi)))}"
    meta = write(inst, a.out, name, chi, spec, check, geom)
    print(json.dumps(dict(name=name, build=meta["build"], dense_check=check)))


if __name__ == "__main__":
    main()
