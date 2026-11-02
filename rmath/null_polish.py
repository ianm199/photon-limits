"""Strictly feasible certificate by a null-space polish (no identity direction).

At an approximate optimum y, each block of F(y) = sum y_i F_i - F_0 has a few
near-zero eigenvalues (at most -delta) and then a gap. Collect the near-null
eigenvectors V_b of every matrix block and the near-zero entries of every
diagonal (LP) block. The primal optimum lives on that subspace,
X*_b = V_b W_b V_b^T. Solve the linear equations
    V_b^T (sum_i yhat_i F_i)_b V_b = m_b I     (matrix blocks)
    (sum_i yhat_i F_i)_b[jj]        = m_LP      (near-zero LP entries)
for the least-norm yhat, with per-kind margins m. Then F(y + t yhat) raises
every near-null eigenvalue by t m_b to first order, and
    c^T yhat = sum_i yhat_i tr(F_i X*) = sum_b m_b tr X*_b,
for ANY solution yhat, by primal feasibility tr(F_i X*) = c_i. So the
polish costs t (m_SDP tr X*_SDP + m_LP sum of LP slacks) instead of R delta.

It needs only the near-null vectors (Lanczos, or the solver's low-rank
factor) and k^2 adjoint applications A^*(v_a v_b^T).

Usage: python3 rmath/null_polish.py --sdpa X.dat-s --y Y [--k-tol 1e-8] [--margin 1e-10] [--lp-margin 1e-14]
       --out Y2.npy [--X csdp.sol] [--meta X.json]
"""
import argparse
import json

import numpy as np
import scipy.linalg as sla

import qc  # noqa: F401
from sdpa_read import read_sdpa
from schur_repair import load_y


def eval_blocks(data, y, with_f0=True):
    out = []
    for b, size in enumerate(data.block_sizes):
        if size < 0:
            acc = -data.blocks[0][b].copy() if with_f0 else np.zeros(-size)
            for i in range(data.m):
                if y[i] != 0.0:
                    acc = acc + y[i] * data.blocks[i + 1][b]
        else:
            acc = -data.blocks[0][b].tocsr() if with_f0 else 0 * data.blocks[0][b].tocsr()
            for i in range(data.m):
                if y[i] != 0.0:
                    acc = acc + y[i] * data.blocks[i + 1][b]
            acc = acc.toarray()
        out.append(acc)
    return out


def block_lmin(blocks, sizes):
    vals = []
    for B, s in zip(blocks, sizes):
        vals.append(float(B.min()) if s < 0 else float(sla.eigh(B, eigvals_only=True, subset_by_index=[0, 0])[0]))
    return vals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdpa", required=True)
    ap.add_argument("--y", required=True)
    ap.add_argument("--k-tol", type=float, default=1e-8)
    ap.add_argument("--margin", type=float, default=1e-10)
    ap.add_argument("--lp-margin", type=float, default=1e-14)
    ap.add_argument("--X")
    ap.add_argument("--meta")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    data = read_sdpa(a.sdpa)
    sizes = data.block_sizes
    y = load_y(a.y)
    # Diagonal blocks first: an entry below its margin is raised through a
    # variable whose diagonal-block column is a unit vector there (a sign
    # multiplier with zero cost). Its matrix-block part moves F by lp-margin
    # times a bounded matrix, which the matrix-block polish then absorbs.
    lp_fix = 0
    F = eval_blocks(data, y)
    for b, s in enumerate(sizes):
        if s >= 0:
            continue
        unit = {}
        for i in range(data.m):
            col = data.blocks[i + 1][b]
            nz = np.flatnonzero(col)
            if len(nz) == 1 and data.c[i] == 0.0 and col[nz[0]] > 0:
                unit.setdefault(int(nz[0]), (i, float(col[nz[0]])))
        for j in np.flatnonzero(F[b] < a.lp_margin):
            if int(j) in unit:
                i, coef = unit[int(j)]
                y[i] += (a.lp_margin - F[b][j]) / coef * (1 + 1e-6)
                lp_fix += 1
    F = eval_blocks(data, y)
    rows, rhs, info = [], [], []
    target = []
    for b, s in enumerate(sizes):
        if s < 0:
            idx = np.flatnonzero(F[b] < a.k_tol)
            for j in idx:
                rows.append(("lp", b, j))
                rhs.append(max(0.0, -float(F[b][j])) + a.lp_margin)
            target.append(a.lp_margin)
            info.append(dict(block=b + 1, kind="lp", k=len(idx), min=float(F[b].min())))
        else:
            w, U = np.linalg.eigh(F[b])
            k = int(np.sum(w < a.k_tol))
            need = max(0.0, -float(w[0])) + a.margin
            V = U[:, :k]
            iu = np.triu_indices(k)
            for p, q in zip(*iu):
                rows.append(("sdp", b, (p, q), V))
                rhs.append(need if p == q else 0.0)
            target.append(a.margin)
            info.append(dict(block=b + 1, kind="sdp", k=k, eig_low=[float(v) for v in w[:k + 2]]))
    # B[r, i] = row r of the restricted operator applied to e_i
    Bm = np.zeros((len(rows), data.m))
    Vcache = {}
    for i in range(data.m):
        r = 0
        for b, s in enumerate(sizes):
            Fi = data.blocks[i + 1][b]
            if s < 0:
                sel = [t[2] for t in rows if t[0] == "lp" and t[1] == b]
                Bm[r:r + len(sel), i] = Fi[sel] if len(sel) else []
                r += len(sel)
            else:
                Vb = next((t[3] for t in rows if t[0] == "sdp" and t[1] == b), None)
                if Vb is None:
                    continue
                k = Vb.shape[1]
                M = Vb.T @ (Fi @ Vb)
                iu = np.triu_indices(k)
                Bm[r:r + len(iu[0]), i] = M[iu]
                r += len(iu[0])
    rhs = np.array(rhs)
    yhat, *_ = np.linalg.lstsq(Bm, rhs, rcond=None)
    eq_res = float(np.abs(Bm @ yhat - rhs).max())
    A = eval_blocks(data, yhat, with_f0=False)
    delta = max(0.0, -min(block_lmin(F, sizes)))
    # each block must end at or above its own margin
    def ok(t):
        lm = block_lmin([Fb + t * Ab for Fb, Ab in zip(F, A)], sizes)
        return all(l >= 0.999 * m for l, m in zip(lm, target)), lm
    lo, hi = 0.0, 1.0
    while not ok(hi)[0]:
        lo, hi = hi, hi * 2
        if hi > 1e12:
            raise SystemExit("polish direction does not reach the margins")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if ok(mid)[0]:
            hi = mid
        else:
            lo = mid
    t = hi * (1 + 1e-6)
    y2 = y + t * yhat
    out = dict(lp_entries_raised=lp_fix, blocks=info, eq_residual=eq_res, cT_yhat=float(data.c @ yhat), delta=delta,
               margins=target, t=t, block_lmin_after=ok(t)[1], cTy=float(data.c @ load_y(a.y)),
               cTy_polished=float(data.c @ y2), cost_cTy=float(data.c @ y2 - data.c @ load_y(a.y)))
    if a.X:
        _, X = qc.read_csdp_sol(a.X, sizes)
        tr = {b: float(np.trace(X[b]) if sizes[b - 1] > 0 else np.sum(X[b])) for b in X}
        out["trace_X_star_by_block"] = tr
        out["predicted_cost_upper"] = sum(tr[b + 1] * (delta + target[b]) for b in range(len(sizes)))
    if a.meta:
        meta = json.load(open(a.meta))
        f = meta.get("formulation", {})
        R = f.get("certification_cost_R") or f.get("trace_bound_R")
        out["identity_direction_R"] = R
        out["identity_direction_cost_R_delta"] = (R or 0) * delta
        out["scale"] = meta["sense"]["scale"]
    np.save(a.out, y2)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
