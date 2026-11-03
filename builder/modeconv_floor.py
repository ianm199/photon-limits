"""Mode converter with a transmission floor: purity bound over designs that pass at least tau of
the straight waveguide's output power.

Purity |c^H z_t|^2 / ||z_t||^2 is a ratio. In design squares of 2/3 wavelength and up, a design
can nearly block the output, so purity alone admits designs with output power near zero, and
the relaxation's trace tr X (excitation per unit output) has no useful bound. This variant adds
one constraint that every design with output power P(theta) >= tau * P_ref satisfies, where
P_ref is the output power of the straight waveguide (design pixels inside the waveguide slab at
contrast 1, the rest 0):

    alpha^2 = X_aa <= K = 1 / (tau * P_ref)      (output normalized by tr(Q X) = 1)

because a physical design at unit output has alpha = 1 / ||z_t(theta)|| in the b_scale units of
the file. Rows, in SDPA order:

    1..nd      physics constraints, as g1-modeconv-60x96 (A_i on block 1, LP slack e_i), c = 0
    (--phase)  one equality per pixel, Im(conj(y_i) z_i) = 0, block 1 only, c = 0
    next       normalization Q, c = 1
    next       floor: E_aa on block 1, LP slack e_{nd+1}, c = K
    last       trace row nu: I on block 1, ones on the LP block, c = R

The phase equality holds for every design, because a pixel has one real contrast theta_i, so
conj(y_i) z_i = theta_i |z_i|^2 is real (docs/r-reduction.md, C2). Without it the relaxation lets
the real and imaginary parts of a pixel take different theta, which acts like gain: it admits
polarization with no excitation and no output, and tr X is then unbounded even with the floor.

The LP block has nd + 2 positions: nd pixel slacks, the floor slack and the slack of row nu.
The auxiliary problem is max tr(F_nu X) over the same rows without row nu. A dual z of it,
padded with z_nu = 0 and passed to `certifier/bin/certify --trace-dual`, proves
tr(F_nu X) <= c^T z / (1 - rho), so a certificate on NAME.dat-s needs no assumed R. The aux rows
match the main rows except for c, and c enters only through K, so an aux dual at a smaller tau
is also a trace dual at every larger tau. `solve-aux` builds it in memory and solves it with
ipm/sdpa_ipm.py; `build --aux-file` also writes it as NAME-aux.dat-s.

Usage (builder/env.sh python3 builder/modeconv_floor.py ...):
  build --n 60 --d-size 2/3 --tau 0.1 --phase --name NAME [--aux-file] [--out instances/floor]
  solve-aux --n 60 --d-size 2/3 --tau 0.1 --phase --out RUN [--x0 10]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build import EMBEDDING_NOTE  # noqa: E402
from modeconv_scale import Data, stream_sdpa  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def straight_waveguide(p):
    rows = p.phys.design_idx[:, 0] * p.grid.h
    return (np.abs(rows - p.params["height"] / 2) <= p.params["wg_width"] / 2).astype(float)


def output_power(p, theta):
    """||z_t||^2 of a design, in the units of p (b already scaled)."""
    ph = p.phys
    z = np.linalg.solve(np.eye(len(theta)) + ph.G_design * theta[None, :], ph.b_design)
    zt = ph.b_target + ph.G_target @ (theta * z)
    return float(np.vdot(zt, zt).real)


def auto_b_scale(n, d_size):
    """Power of two that puts ||b_target|| * b_scale near 0.42, the G1 value."""
    d = Data(n, d_size, 1.0)
    return float(2.0 ** round(math.log2(0.42 / np.linalg.norm(d.p.phys.b_target))))


def lp_vec(size, pos):
    v = np.zeros(size)
    v[pos] = 1.0
    return v


def phase_rows(d: Data):
    """x^T C_i x = Im(conj(y_i) z_i) = u_i Im z_i - v_i Re z_i, with x = (u, v, alpha), y = u + i v and
    z = alpha b - G y. C_i = Sym(e_{u_i} g1^T) + Sym(e_{v_i} g2^T)."""
    ph = d.p.phys
    Gr, Gi = ph.G_design.real, ph.G_design.imag
    br, bi = ph.b_design.real, ph.b_design.imag
    npx, N = d.nd // 2, d.N
    for i in range(npx):
        g1 = np.concatenate([-Gi[i], -Gr[i], [bi[i]]])
        g2 = np.concatenate([Gr[i], -Gi[i], [-br[i]]])
        M = sp.lil_matrix((N, N))
        M[i, :] = g1 / 2
        M[npx + i, :] += g2 / 2
        M = sp.csr_matrix(M)
        yield sp.csr_matrix(M + M.T)


def layout(d: Data, K, phase, cap=None, kind="main", R=1e8):
    """(c, block_sizes, matrices F_0, F_1, ...) of the main or aux problem.

    LP block: nd pixel slacks, the floor slack, the cap slack (with cap), and for the main problem
    the slack of the trace row nu, which is last.
    """
    N, nd = d.N, d.nd
    neq = nd // 2 if phase else 0
    n_lp = nd + 1 + (cap is not None) + (kind == "main")
    c = [0.0] * (nd + neq) + [1.0, K] + ([cap] if cap is not None else []) + ([R] if kind == "main" else [])

    def mats():
        if kind == "main":
            yield {1: sp.csr_matrix(d.P)}
        else:
            yield {1: sp.identity(N, format="csr"), 2: np.ones(n_lp)}
        for i in range(nd):
            yield {1: d.A(i), 2: lp_vec(n_lp, i)}
        if phase:
            for C in phase_rows(d):
                yield {1: C}
        yield {1: sp.csr_matrix(d.Q)}
        yield {1: sp.csr_matrix(([1.0], ([N - 1], [N - 1])), shape=(N, N)), 2: lp_vec(n_lp, nd)}
        if cap is not None:
            yield {1: sp.diags(np.r_[np.ones(nd), 0.0]).tocsr(), 2: lp_vec(n_lp, nd + 1)}
        if kind == "main":
            yield {1: sp.identity(N, format="csr"), 2: np.ones(n_lp)}

    return np.array(c), [N, -n_lp], mats()


def arrays(d: Data, K, phase, kind="aux", R=1e8, cap=None):
    """(m, block_sizes, c, entries) of the main or aux problem, as sdpa_ipm.read_sdpa returns them."""
    c, sizes, mats = layout(d, K, phase, cap, kind, R)
    chunks = []
    for k, blocks in enumerate(mats):
        for b, blk in blocks.items():
            if b == 1:
                a = sp.triu(sp.csr_matrix(blk)).tocoo()
                a.sum_duplicates()
                nz = a.data != 0
                i, j, v = a.row[nz] + 1, a.col[nz] + 1, a.data[nz]
            else:
                v = np.asarray(blk, dtype=np.float64)
                i = np.flatnonzero(v) + 1
                j, v = i, v[i - 1]
            chunks.append(np.column_stack([np.full(len(v), k), np.full(len(v), b), i, j, v]).astype(np.float64))
    return len(c), sizes, c, np.vstack(chunks)


def setup(a):
    d_size = float(Fraction(a.d_size))
    b_scale = a.b_scale or auto_b_scale(a.n, d_size)
    d = Data(a.n, d_size, b_scale)
    p_ref = output_power(d.p, straight_waveguide(d.p))
    return d, d_size, b_scale, p_ref, 1.0 / (a.tau * p_ref)


def cmd_solve_aux(a):
    sys.path.insert(0, os.path.join(ROOT, "ipm"))
    import hashlib
    from sdpa_ipm import Problem, solve
    t0 = time.time()
    d, d_size, b_scale, p_ref, K = setup(a)
    pr = Problem(*arrays(d, K, a.phase, "aux", cap=a.cap))
    t_build = time.time() - t0
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        X, xl, y, hist = solve(pr, max_iter=a.max_iter, x0=a.x0, s0=a.x0, log=log, time_limit=a.time_limit,
                               on_iter=lambda it, y: np.save(os.path.join(a.out, "y_last.npy"), y))
    np.save(os.path.join(a.out, "y.npy"), y)
    res = dict(problem="aux", n=a.n, d_size=a.d_size, tau=a.tau, phase=a.phase, cap=a.cap, b_scale=b_scale, P_ref=p_ref, K=K,
               N=pr.n, m=pr.m, setup_s=round(t_build, 1), iters=len(hist), wall_s=round(time.time() - t0, 1),
               final=hist[-1], dual_raw=float(pr.b @ y), trace_X=float(np.trace(X)),
               y_sha256=hashlib.sha256(open(os.path.join(a.out, "y.npy"), "rb").read()).hexdigest())
    with open(os.path.join(a.out, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res))


def write_json(path, meta):
    with open(path, "w") as f:
        json.dump(meta, f, indent=2)
        f.write("\n")


def cmd_build(a):
    t0 = time.time()
    d, d_size, b_scale, p_ref, K = setup(a)
    p = d.p
    neq = d.nd // 2 if a.phase else 0
    os.makedirs(a.out, exist_ok=True)
    rows, cols = p.params["grid_dims"]
    geom = dict(grid_points_per_wavelength=a.n, design_side_wavelengths=d_size, design_pixels=p.design_count,
                grid_dims=[rows, cols], b_scale=b_scale, b_factor=1.0, tau=a.tau, P_ref=p_ref, K=K,
                phase_equalities=neq, cap=a.cap)
    desc = (f"Upper bound on mode-conversion purity |c^H z_t|^2 / ||z_t||^2 over designs whose output power is at "
            f"least tau = {a.tau:g} of the straight waveguide's, for the 2D mode converter of Angeris, Diamandis, "
            f"Vuckovic, Boyd (arXiv 2204.05243, Sec. 4.2): 1 x 1.6 wavelength domain, h = 1/{a.n} ({rows} x {cols} "
            f"grid points), waveguide contrast 10 of width 1/4, {p.design_count}-pixel design square of side "
            f"{a.d_size} wavelength with contrast in [0, 10], mode-1 line source at x = 0, purity into mode 2 on the "
            f"line x = 1.6. Corrected physics constraint (b_factor = 1). Rows: physics, "
            f"{'per-pixel phase equalities, ' if neq else ''}normalization tr(QX) = 1, floor X_aa <= K, "
            f"{'cap ||y||^2 <= M per unit output, ' if a.cap is not None else ''}trace row nu (tr X + LP slacks <= R)."
            + (f" Design class: stored polarization ||y||^2 at most M = {a.cap:g} times the output power."
               if a.cap is not None else ""))
    formulation = dict(
        variables=(f"y_1..y_nd = lambda_i >= 0 (physics), y_nd+1..y_nd+{neq} free (phase equalities), "
                   f"y_nd+{neq + 1} = lambda_Q (free, tr(QX) = 1), y_nd+{neq + 2} = kappa >= 0 (floor X_aa <= K), "
                   + (f"y_nd+{neq + 3} = kappa_cap >= 0 (cap), " if a.cap is not None else "")
                   + f"y_last = mu >= 0 (trace row)"),
        cap_row=("tr(E_y X) <= M with E_y the identity on the y coordinates: ||y||^2 <= M ||z_t||^2. A restriction on "
             "the design class (stored polarization per unit output, a Q cap), not a law of physics."
             if a.cap is not None else "not included"),
        phase_equality="Im(conj(y_i) z_i) = u_i Im z_i - v_i Re z_i = 0 per pixel" if neq else "not included",
        sdp_variable="X approximates x x^T with x = (y_re, y_im, alpha)",
        constraint_i="x^T A_i x = y_i^2 + y_i (G_d y)_i - b_i y_i alpha <= 0",
        floor=("alpha^2 <= K = 1/(tau P_ref): a design at unit output power has alpha = 1/||z_t(theta)||, so every "
               "design with ||z_t(theta)||^2 >= tau P_ref satisfies it. P_ref is ||z_t||^2 of the straight waveguide."),
        trace_bound_R=a.R,
        trace_bound_note=("R is not assumed: certify with --trace-dual from a dual of the -aux file, which proves "
                          "tr(F_nu X) <= R over the rows without nu. Without it, a certificate is a bound only "
                          "when y_nu = 0 and correction.applied = false."),
        embedding="real coordinates [Re; Im]; theta relaxed independently per real coordinate", **geom)
    out = {}
    for kind in ("main", "aux") if a.aux_file else ("main",):
        name = a.name if kind == "main" else a.name + "-aux"
        path = os.path.join(a.out, name + ".dat-s")
        c, blocks, mats = layout(d, K, a.phase, a.cap, kind, a.R)
        comments = [name, f"SDPA y-problem: minimize c^T y s.t. sum_i y_i F_i - F_0 PSD; see {name}.json"]
        digest, nnz = stream_sdpa(path, blocks, c, mats, comments)
        meta = dict(name=name, description=desc if kind == "main" else
                    "Auxiliary trace problem of " + a.name + ": max tr(F_nu X) over its rows without nu. A dual "
                    "of it is a --trace-dual for " + a.name + ".",
                    source="builder/modeconv_floor.py from builder/modeconv.py (PhysicalBounds.jl d211344, "
                           "WaveOperators.jl 2a5c2f4)",
                    sense=dict(scale=1.0, offset=0.0,
                               note="physical_bound = upper bound on purity over designs with transmission >= tau"
                               if kind == "main" else "upper bound on tr(F_nu X)"),
                    identity_direction_index=len(c) if kind == "main" else d.nd + neq + 2,
                    expected=dict(value=None, source=""), formulation=formulation)
        if kind == "aux":
            meta["identity_direction_role"] = "constraint"
            meta["note"] = ("identity_direction_index points at the floor row, which is a constraint of this "
                            "problem; the aux problem has no trace row")
        meta["dims"] = dict(m=len(c), block_sizes=blocks, nnz_entries=nnz)
        meta["sha256"] = meta["sdpa_sha256"] = digest
        meta["file_bytes"] = os.path.getsize(path)
        meta["embedding"] = EMBEDDING_NOTE
        write_json(os.path.join(a.out, name + ".json"), meta)
        out[kind] = dict(name=name, sha256=digest, nnz=nnz, file_bytes=meta["file_bytes"])
    print(json.dumps(dict(geom, nd=d.nd, N=d.N, files=out, seconds=round(time.time() - t0, 1))))


def common(s):
    s.add_argument("--n", type=int, required=True, help="grid points per wavelength")
    s.add_argument("--d-size", required=True, help="design side in wavelengths, e.g. 2/3")
    s.add_argument("--tau", type=float, required=True, help="transmission floor, relative to the straight waveguide")
    s.add_argument("--b-scale", type=float, help="default: power of two with ||b_target|| b_scale near 0.42")
    s.add_argument("--phase", action="store_true", help="add the per-pixel phase equalities")
    s.add_argument("--cap", type=float, help="design-class cap M: ||y||^2 <= M ||z_t||^2")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("build")
    common(s)
    s.add_argument("--aux-file", action="store_true", help="also write NAME-aux.dat-s")
    s.add_argument("--R", type=float, default=1e8,
                   help="c of the trace row; the -aux dual must prove a value at or below it")
    s.add_argument("--name", required=True)
    s.add_argument("--out", default=os.path.join(ROOT, "instances", "floor"))
    s = sub.add_parser("solve-aux")
    common(s)
    s.add_argument("--out", required=True)
    s.add_argument("--x0", type=float, default=10.0)
    s.add_argument("--max-iter", type=int, default=200)
    s.add_argument("--time-limit", type=float)
    a = ap.parse_args()
    {"build": cmd_build, "solve-aux": cmd_solve_aux}[a.cmd](a)


if __name__ == "__main__":
    main()
