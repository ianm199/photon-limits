"""Broadband mode converter: does a joint relaxation over K frequencies bound the 1 lambda square
without the stored-energy cap?

One design theta is shared by K frequencies k_f. Each frequency has its own polarization and field,
x_f = (u_f, v_f, alpha_f) with y_f = u_f + i v_f and z_f = alpha_f b_f - G_f y_f, normalized to unit
output at that frequency. Rows, for every f:
  physics rows y_r (z_r - y_r) >= 0 per real coordinate, phase equalities Im(conj y_i z_i) = 0,
  tr(Q_f X_ff) = 1, and the floor alpha_f^2 <= 1/(tau P_ref,f).
For every pair f < g and pixel i, the shared theta gives four real equalities:
  y_f,i z_g,i - y_g,i z_f,i = 0 and y_f,i conj(z_g,i) - z_f,i conj(y_g,i) = 0 (real and imaginary
  parts), since y_f,i = theta_i z_f,i at every frequency.
The objective is band-averaged purity, (1/K) sum_f tr(P_f X_ff).

The cross-frequency rows touch only the off-diagonal blocks X_fg. So a single-frequency recession
direction D, placed in one diagonal block with zeros elsewhere, satisfies every row and leaves the
objective unchanged. This script tests that prediction: it solves the joint relaxation with
ipm/sdpa_ipm.py and reports how the runaway part of X splits across frequency blocks.

Usage: research/modeconv/broadband.py --n 10 --d-size 1 --tau 0.1 --k-rel 1 1.02 [--check-design]
       [--eps 1e-9 --write DIR/NAME]   (writes NAME.dat-s, NAME.json and NAME.y.npy for certifier/ and verify2/)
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

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
sys.path.insert(0, os.path.join(ROOT, "ipm"))
import modeconv as mc  # noqa: E402
import sdpa_ipm  # noqa: E402
from modeconv_floor import output_power, straight_waveguide  # noqa: E402
from sdpa_write import _fmt  # noqa: E402


def freq_data(n, d_size, k, b_scale):
    p = mc.paper_mode_converter(n=n, d_size=d_size, k=k)
    p.phys.b_design = p.phys.b_design * b_scale
    p.phys.b_target = p.phys.b_target * b_scale
    P, Q, A_raw, nd = mc.construct_matrices(p.phys, p.c, b_factor=1.0)
    ph = p.phys
    # linear forms of Re z_i and Im z_i over (u, v, alpha)
    Rz = np.hstack([-ph.G_design.real, ph.G_design.imag, ph.b_design.real[:, None]])
    Iz = np.hstack([-ph.G_design.imag, -ph.G_design.real, ph.b_design.imag[:, None]])
    return dict(p=p, P=P, Q=Q, A_raw=A_raw, nd=nd, Rz=Rz, Iz=Iz, p_ref=output_power(p, straight_waveguide(p)))


def sym_from_terms(N, terms):
    """sum over (row a, vector l, offset o) of Sym(e_a l^T), with l placed at columns o .. o + len(l)."""
    rows, cols, vals = [], [], []
    for a, l, o in terms:
        idx = np.flatnonzero(l)
        rows += [np.full(len(idx), a), idx + o]
        cols += [idx + o, np.full(len(idx), a)]
        vals += [l[idx] / 2, l[idx] / 2]
    M = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N)).tocsr()
    M.sum_duplicates()
    return M


def build(n, d_size, tau, k_rel):
    K = len(k_rel)
    k0 = 2 * math.pi
    d0 = mc.paper_mode_converter(n=n, d_size=d_size)
    b_scale = float(2.0 ** round(math.log2(0.42 / np.linalg.norm(d0.phys.b_target))))
    F = [freq_data(n, d_size, k0 * r, b_scale) for r in k_rel]
    nd = F[0]["nd"]
    npx, N1 = nd // 2, nd + 1
    N = K * N1
    off = [f * N1 for f in range(K)]
    mats, c, kinds = [], [], []
    n_lp = K * nd + K + 1  # pixel slacks, floor slacks, slack of the trace row

    def lp(pos):
        v = np.zeros(n_lp)
        v[pos] = 1.0
        return v

    def embed(M, f):
        M = sp.coo_matrix(M)
        return sp.csr_matrix((M.data, (M.row + off[f], M.col + off[f])), shape=(N, N))

    F0 = sum(embed(sp.csr_matrix(Fd["P"]), f) for f, Fd in enumerate(F)) / K
    for f, Fd in enumerate(F):
        for i in range(nd):
            r, cc, v = Fd["A_raw"][i]
            Ai = sp.csr_matrix((v, (r, cc)), shape=(N1, N1))
            mats.append({1: embed(0.5 * (Ai + Ai.T), f), 2: lp(f * nd + i)})
            c.append(0.0)
            kinds.append(("physics", f))
        for i in range(npx):
            u, vv = off[f] + i, off[f] + npx + i
            mats.append({1: sym_from_terms(N, [(u, Fd["Iz"][i], off[f]), (vv, -Fd["Rz"][i], off[f])])})
            c.append(0.0)
            kinds.append(("phase", f))
    for f in range(K):
        for g in range(f + 1, K):
            A, B = F[f], F[g]
            for i in range(npx):
                u1, v1, u2, v2 = off[f] + i, off[f] + npx + i, off[g] + i, off[g] + npx + i
                rows = [
                    [(u1, B["Rz"][i], off[g]), (v1, -B["Iz"][i], off[g]), (u2, -A["Rz"][i], off[f]), (v2, A["Iz"][i], off[f])],
                    [(u1, B["Iz"][i], off[g]), (v1, B["Rz"][i], off[g]), (u2, -A["Iz"][i], off[f]), (v2, -A["Rz"][i], off[f])],
                    [(u1, B["Rz"][i], off[g]), (v1, B["Iz"][i], off[g]), (u2, -A["Rz"][i], off[f]), (v2, -A["Iz"][i], off[f])],
                    [(v1, B["Rz"][i], off[g]), (u1, -B["Iz"][i], off[g]), (u2, -A["Iz"][i], off[f]), (v2, A["Rz"][i], off[f])],
                ]
                for t in rows:
                    mats.append({1: sym_from_terms(N, t)})
                    c.append(0.0)
                    kinds.append(("coupling", f, g))
    for f, Fd in enumerate(F):
        mats.append({1: embed(sp.csr_matrix(Fd["Q"]), f)})
        c.append(1.0)
        kinds.append(("Q", f))
        a = off[f] + nd
        mats.append({1: sp.csr_matrix(([1.0], ([a], [a])), shape=(N, N)), 2: lp(K * nd + f)})
        c.append(1.0 / (tau * Fd["p_ref"]))
        kinds.append(("floor", f))
    # trace row nu (tr X + LP slacks <= R), last: the solve pins its multiplier at 0, so a certificate with
    # no correction does not depend on R; it gives the certifier its positive definite identity direction
    mats.append({1: sp.identity(N, format="csr"), 2: np.ones(n_lp)})
    c.append(1e8)
    kinds.append(("trace", -1))
    chunks = []
    for k, blocks in enumerate([{1: F0}] + mats):
        for b, blk in blocks.items():
            if b == 1:
                t = sp.triu(sp.csr_matrix(blk)).tocoo()
                t.sum_duplicates()
                nz = t.data != 0
                i, j, v = t.row[nz] + 1, t.col[nz] + 1, t.data[nz]
            else:
                v = np.asarray(blk)
                i = np.flatnonzero(v) + 1
                j, v = i, v[i - 1]
            chunks.append(np.column_stack([np.full(len(v), k), np.full(len(v), b), i, j, v]).astype(float))
    return F, kinds, (len(c), [N, -n_lp], np.array(c), np.vstack(chunks)), dict(N1=N1, K=K, npx=npx, b_scale=b_scale)


def write_sdpa(path, m, sizes, c, ent):
    """SDPA text with entries in matrix, block, row, column order; returns its sha256."""
    import hashlib
    order = np.lexsort((ent[:, 3], ent[:, 2], ent[:, 1], ent[:, 0]))
    lines = [str(m), str(len(sizes)), " ".join(str(b) for b in sizes), " ".join(_fmt(float(v)) for v in c)]
    lines += [f"{int(r[0])} {int(r[1])} {int(r[2])} {int(r[3])} {_fmt(float(r[4]))}" for r in ent[order]]
    data = ("\n".join(lines) + "\n").encode()
    with open(path, "wb") as f:
        f.write(data)
    return hashlib.sha256(data).hexdigest()


def design_point(F, theta):
    """x = (x_1, ..., x_K) of a real design, each block normalized to unit output."""
    xs = []
    for Fd in F:
        ph = Fd["p"].phys
        z = np.linalg.solve(np.eye(len(theta)) + ph.G_design * theta[None, :], ph.b_design)
        y = theta * z
        zt = ph.b_target + ph.G_target @ y
        s = 1 / np.linalg.norm(zt)
        xs.append(np.concatenate([y.real, y.imag, [1.0]]) * s)
    return np.concatenate(xs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--d-size", required=True)
    ap.add_argument("--tau", type=float, default=0.1)
    ap.add_argument("--k-rel", type=float, nargs="+", default=[1.0, 1.02])
    ap.add_argument("--max-iter", type=int, default=200)
    ap.add_argument("--x0", type=float, default=100.0)
    ap.add_argument("--check-design", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--eps", type=float, default=0.0, help="solve against C + eps I, so F(y) >= eps I")
    ap.add_argument("--write", help="DIR/NAME: write the instance and y for the checkers")
    a = ap.parse_args()
    t0 = time.time()
    F, kinds, arr, info = build(a.n, float(Fraction(a.d_size)), a.tau, a.k_rel)
    pr = sdpa_ipm.Problem(*arr, fix_zero=[arr[0]], eps=a.eps)
    out = dict(n=a.n, d_size=a.d_size, tau=a.tau, k_rel=a.k_rel, **info, m=pr.m, terms=len(pr.R), dense=len(pr.D),
               build_s=round(time.time() - t0, 1))
    kind_names = np.array([k[0] for k in kinds])[pr.keep - 1]
    if a.check_design:
        th = np.random.default_rng(0).random(F[0]["p"].design_count)
        x = design_point(F, th)
        r = pr.A(np.outer(x, x))
        out["design_rows"] = {kn: float(np.abs(r[kind_names == kn]).max()) if kn != "physics" else float(r[kind_names == kn].max())
                              for kn in ("physics", "phase", "coupling") if np.any(kind_names == kn)}
        out["design_rows"]["Q_minus_1"] = float(np.abs(r[kind_names == "Q"] - 1).max())
    X, xl, y, hist = sdpa_ipm.solve(pr, max_iter=a.max_iter, x0=a.x0, s0=a.x0)
    N1, K = info["N1"], info["K"]
    w, V = np.linalg.eigh(X)
    v = V[:, -1]
    out |= dict(iters=len(hist), stop=hist[-1].get("stop"), dobj=hist[-1]["dobj"], pobj=hist[-1]["pobj"],
                pinf=hist[-1]["pinf"], trace_by_block=[float(np.trace(X[f * N1:(f + 1) * N1, f * N1:(f + 1) * N1])) for f in range(K)],
                top_eig=float(w[-1]), top_vec_block_weight=[float(np.sum(v[f * N1:(f + 1) * N1] ** 2)) for f in range(K)],
                top_vec_alpha2=[float(v[f * N1 + N1 - 1] ** 2) for f in range(K)], seconds=round(time.time() - t0, 1))
    if a.write:
        m, sizes, c, ent = arr
        sha = write_sdpa(a.write + ".dat-s", m, sizes, c, ent)
        meta = dict(name=os.path.basename(a.write), sdpa_sha256=sha, sha256=sha, sense=dict(scale=1.0, offset=0.0),
                    identity_direction_index=m,
                    note=("Band-averaged purity over the k_rel frequencies, one shared design. The last row is a "
                          "trace row with placeholder R = 1e8; a certificate is a bound only with y_nu = 0 and "
                          "correction.applied = false."),
                    description=f"research/modeconv/broadband.py --n {a.n} --d-size {a.d_size} --tau {a.tau} --k-rel {a.k_rel}")
        with open(a.write + ".json", "w") as f:
            json.dump(meta, f, indent=1)
        yf = np.zeros(m)
        yf[pr.keep - 1] = y
        np.save(a.write + ".y.npy", yf)
        out["written"] = dict(sdpa=a.write + ".dat-s", sha256=sha)
    print(json.dumps(out))
    if a.out:
        with open(a.out, "w") as f:
            json.dump(out | dict(trace=hist), f)


if __name__ == "__main__":
    main()
