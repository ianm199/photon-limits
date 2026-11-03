"""Strictly feasible certificate by the null-space polish of rmath/null_polish.py, sized for the G5a instances
(n up to 7321, 1e8 entries), with an option to pin variables at zero.

Same method as rmath/null_polish.py: collect the near-null eigenvectors V of the SDP block of F(y) and the
near-zero LP entries, solve V^T A(yhat) V = (delta + margin) I and the LP rows for the least-norm yhat, and move
y' = y + t yhat with t the smallest step (bisection) that leaves every block at or above its margin. The
certifier then proves F(y') PSD with no identity-direction repair.

Differences from rmath/null_polish.py:
- F(y) = sum_i y_i F_i - F_0 is one sparse matrix-vector product with all F_i stacked, so a 7321 block costs
  seconds instead of a growing sum of 7320 sparse matrices.
- The step test is a Cholesky of F_b - 0.999 m I, not an eigensolve.
- --zero I (1-based, repeatable) fixes y_I = 0 and removes it from yhat. With the trace multiplier pinned at
  zero, the certificate never uses the redundant trace constraint, so the bound holds whatever R the file
  carries. LP entries that only that variable touches stay exactly 0 and are left out of the margins.

Usage: python3 null_polish_fast.py --sdpa X.dat-s --y Y --out Y2.npy [--zero NU] [--k-tol 1e-8]
       [--margin 1e-10] [--lp-margin 1e-14] [--max-k 400]
"""
import argparse
import json
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp


def read_sdpa(path):
    with open(path, "rb") as f:
        raw = f.read()
    pos = 0
    head = []
    while len(head) < 4:
        end = raw.index(b"\n", pos)
        line = raw[pos:end].decode()
        pos = end + 1
        if line.startswith(('"', "*")):
            continue
        head.append(line)
    m = int(head[0].split()[0])
    sizes = [int(t) for t in head[2].replace(",", " ").split()]
    c = np.array([float(t) for t in head[3].replace(",", " ").split()])
    vals = np.array(raw[pos:].split(), dtype=np.float64).reshape(-1, 5)
    del raw
    return m, sizes, c, vals


def stacked(m, sizes, vals):
    """Per block: a sparse matrix whose column k is vec(F_k) (k = 0..m), full symmetric, row-major."""
    out = []
    mat = vals[:, 0].astype(np.int64)
    blk = vals[:, 1].astype(np.int64)
    ii = vals[:, 2].astype(np.int64) - 1
    jj = vals[:, 3].astype(np.int64) - 1
    v = vals[:, 4]
    for b, s in enumerate(sizes, start=1):
        sel = blk == b
        k, i, j, x = mat[sel], ii[sel], jj[sel], v[sel]
        if s < 0:
            out.append(sp.csr_matrix((x, (i, k)), shape=(-s, m + 1)))
        else:
            off = i != j
            rows = np.concatenate([i * s + j, (j * s + i)[off]])
            cols = np.concatenate([k, k[off]])
            data = np.concatenate([x, x[off]])
            out.append(sp.csr_matrix((data, (rows, cols)), shape=(s * s, m + 1)))
    return out


def apply(S, sizes, y, with_f0=True):
    w = np.concatenate([[-1.0 if with_f0 else 0.0], y])
    res = []
    for Sb, s in zip(S, sizes):
        r = Sb @ w
        res.append(r if s < 0 else r.reshape(s, s))
    return res


def pd_at_least(B, s, mval):
    if s < 0:
        return bool(B.min() >= mval)
    try:
        sla.cholesky(B - mval * np.eye(B.shape[0]), lower=True, check_finite=False)
        return True
    except np.linalg.LinAlgError:
        return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdpa", required=True)
    ap.add_argument("--y", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--zero", type=int, action="append", default=[])
    ap.add_argument("--k-tol", type=float, default=1e-8)
    ap.add_argument("--margin", type=float, default=1e-10)
    ap.add_argument("--lp-margin", type=float, default=1e-14)
    ap.add_argument("--max-k", type=int, default=400,
                    help="give up when the SDP block has more near-null directions than this")
    a = ap.parse_args()
    t0 = time.time()
    m, sizes, c, vals = read_sdpa(a.sdpa)
    S = stacked(m, sizes, vals)
    del vals
    y0 = np.load(a.y) if a.y.endswith(".npy") else np.loadtxt(a.y)
    y0 = y0.astype(np.float64).ravel()
    y = y0.copy()
    zero = [z - 1 for z in a.zero]
    for z in zero:
        y[z] = 0.0
    keep = np.ones(m, dtype=bool)
    keep[zero] = False
    F = apply(S, sizes, y)
    t_read = time.time() - t0
    rows_B, rhs, info, targets, lp_skip = [], [], [], [], {}
    for b, s in enumerate(sizes):
        if s < 0:
            Sb = S[b][:, 1:]
            touch = np.asarray((Sb[:, keep] != 0).sum(axis=1)).ravel()
            dead = np.flatnonzero(touch == 0)
            lp_skip[b] = dead
            live = np.setdiff1d(np.arange(-s), dead)
            idx = live[F[b][live] < a.k_tol]
            if len(idx):
                rows_B.append(Sb[idx].toarray())
                rhs.extend(np.maximum(0.0, -F[b][idx]) + a.lp_margin)
            dead_vals = F[b][dead]
            info.append(dict(block=b + 1, kind="lp", k=int(len(idx)), min_live=float(F[b][live].min()),
                             pinned_entries=int(len(dead)), pinned_max_abs=float(np.abs(dead_vals).max()) if len(dead) else 0.0))
            targets.append(a.lp_margin)
        else:
            w, U = np.linalg.eigh(F[b])
            k = int(np.sum(w < a.k_tol))
            if k > a.max_k:
                print(json.dumps(dict(status="gave_up", block=b + 1, k=k, max_k=a.max_k, lambda_min=float(w[0]),
                                      seconds=round(time.time() - t0, 1))))
                raise SystemExit(3)
            need = max(0.0, -float(w[0])) + a.margin
            V = U[:, :k]
            Sb = S[b][:, 1:].tocsc()
            iu = np.triu_indices(k)
            B = np.zeros((len(iu[0]), m))
            # column i: V^T F_i V on the upper triangle, F_i from its stacked column
            for i in range(m):
                col = Sb[:, i]
                if col.nnz == 0:
                    continue
                r, cc = np.divmod(col.indices, s)
                Mi = (V[r].T * col.data) @ V[cc]
                B[:, i] = Mi[iu]
            rows_B.append(B)
            rhs.extend([need if p == q else 0.0 for p, q in zip(*iu)])
            info.append(dict(block=b + 1, kind="sdp", k=k, eig_low=[float(x) for x in w[:k + 2]]))
            targets.append(a.margin)
    rhs = np.array(rhs)
    if len(rhs):
        Bm = np.vstack(rows_B)
        Bm[:, ~keep] = 0.0
        yhat, *_ = np.linalg.lstsq(Bm, rhs, rcond=None)
        yhat[~keep] = 0.0
        eq_res = float(np.abs(Bm @ yhat - rhs).max())
    else:  # already above every margin
        yhat, eq_res = np.zeros(m), 0.0
    A = apply(S, sizes, yhat, with_f0=False)

    def blocks_at(t):
        out = []
        for b, s in enumerate(sizes):
            Fb = F[b] + t * A[b]
            if s < 0 and len(lp_skip[b]):
                Fb = np.delete(Fb, lp_skip[b])
            out.append(Fb)
        return out

    def ok(t):
        return all(pd_at_least(Fb, s, 0.999 * mv) for Fb, s, mv in zip(blocks_at(t), sizes, targets))

    lo, hi = 0.0, 1.0
    while not ok(hi):
        lo, hi = hi, hi * 2
        if hi > 1e12:
            raise SystemExit("polish direction does not reach the margins")
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if ok(mid):
            hi = mid
        else:
            lo = mid
    t = hi * (1 + 1e-6)
    y2 = y + t * yhat
    np.save(a.out, y2)
    out = dict(zeroed=a.zero, y_zeroed_values=[float(y0[z]) for z in zero], blocks=info, eq_residual=eq_res,
               cT_yhat=float(c @ yhat), t=t, cTy_input=float(c @ y0), cTy_after_zeroing=float(c @ y),
               cTy_polished=float(c @ y2), margins=targets, seconds=round(time.time() - t0, 1),
               read_seconds=round(t_read, 1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
