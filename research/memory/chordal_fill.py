"""Chordal fill of the design-field LDOS sparsity pattern.

The design-field dual slack S_f (docs/sparse-ldos-ipm.md) has the 13-point
stencil pattern on the Lc x Lc design grid, plus one dense block on the outer
two rings Q u Q2 and the homogenizing coordinate s. Every constraint and the
objective touch X_f only on that pattern E, so a completion-based IPM stores
X_f on a chordal extension of E: the fill pattern of a Cholesky factor of S_f.
This script measures that fill with CHOLMOD (nested dissection and AMD) on a
diagonally dominant matrix with the pattern, and reports:

  nnz_L         entries of the factor (complex: 16 bytes each)
  max_col       largest column count, about the largest clique
  chol_flops    sum of column counts squared (real-equivalent: x4 for complex)
  solve_flops   2 nnz_L per right-hand side (x4 for complex)

Usage: sparse-ipm/run.sh research/memory/chordal_fill.py --L 1 2 3 4 5 7 10
"""

import argparse
import json
import time

import numpy as np
import scipy.sparse as sp
from sksparse.cholmod import cholesky


def pattern(Lc):
    N = Lc * Lc
    idx = np.arange(N).reshape(Lc, Lc)
    rows, cols = [], []
    for di in range(-2, 3):
        for dj in range(-2, 3):
            if abs(di) + abs(dj) > 2:
                continue
            a = idx[max(0, -di):Lc - max(0, di), max(0, -dj):Lc - max(0, dj)]
            b = idx[max(0, di):Lc - max(0, -di) or None, max(0, dj):Lc - max(0, -dj) or None]
            rows.append(a.ravel())
            cols.append(b.ravel())
    ring = np.zeros((Lc, Lc), bool)
    ring[:2, :] = ring[-2:, :] = ring[:, :2] = ring[:, -2:] = True
    q = np.concatenate([idx[ring], [N]])
    qi, qj = np.meshgrid(q, q, indexing="ij")
    rows.append(qi.ravel())
    cols.append(qj.ravel())
    r = np.concatenate(rows)
    c = np.concatenate(cols)
    n = N + 1
    A = sp.coo_matrix((np.ones(len(r)), (r, c)), shape=(n, n)).tocsc()
    A = (A + A.T)
    A.data[:] = -1.0 / A.getnnz(axis=0).max()
    A = A + sp.identity(n) * 2.0
    return A.tocsc(), len(q)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=float, nargs="+", default=[1, 2, 3])
    ap.add_argument("--res", type=int, default=40)
    ap.add_argument("--ordering", nargs="+", default=["nesdis", "amd"])
    a = ap.parse_args()
    for L in a.L:
        Lc = int(round(L * a.res))
        A, nq = pattern(Lc)
        n = A.shape[0]
        for ordm in a.ordering:
            t0 = time.time()
            Lf, _perm = cholesky(sp.triu(A).tocsc(), lower=False, order=ordm, supernodal_mode="supernodal")
            Lf = Lf.T.tocsc()
            t1 = time.time()
            cc = np.diff(Lf.indptr)
            rec = dict(L=L, Lc=Lc, n=n, dense_block=nq, nnz_E=int(A.nnz), ordering=ordm,
                       nnz_L=int(Lf.nnz), nnz_L_per_n=round(Lf.nnz / n, 1), max_col=int(cc.max()),
                       chol_flops=float((cc.astype(float) ** 2).sum()), solve_flops_per_rhs=2.0 * Lf.nnz,
                       complex_GB=round(Lf.nnz * 16 / 1e9, 3), dense_X_GB=round(16 * n * n / 1e9, 2),
                       seconds=round(t1 - t0, 2))
            print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
