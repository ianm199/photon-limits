"""Mirror-symmetry reduction of the design-field LDOS SDP for the completion IPM.

With an odd L_cells and the source on the middle design row, the field-form
instance is nearly invariant under the row mirror j -> Lc - 1 - j (pixel
k = i * Lc + j). The two outer PML edges of M differ (no q_{-1} term at the low
edge), which leaves a real asymmetry in U that grows with size: 6.5e-6 of max|U|
at 401 cells. `mirror_blocks` averages U and r over the mirror, so the reduced
problem is the averaged instance, and writes it in the even/odd basis

    even: (e_j + e_p(j)) / sqrt 2 for pairs j < p(j), e_j for pixels on the axis, s
    odd:  (e_j - e_p(j)) / sqrt 2 for pairs.

An optimal X can be taken invariant, so X = Qe Xe Qeᵀ + Qo Xo Qoᵀ, and constraints j
and p(j) coincide on such X. Each block is a field.FieldProblem.block over the
orbit constraints (pairs first, then axis pixels), so the completion IPM runs
its usual operators per block and sums them (cipm.solve with a list).

The full dual is y_j = y_p(j) = yhat_j / 2 for a pair orbit and y_j = yhat_j on the
axis, with the same t; `expand` returns it. It is feasible for the averaged
instance; the certifier checks it against the full one, where the asymmetry can
leave negative eigenvalues once the dual is tight.

  completion/run.sh completion/mirror.py --inst instances/field/field-sym-L21-imchi2.json
runs the dense checks of the reduction.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402

import field as F  # noqa: E402


def mirror_perm(N):
    Lc = int(round(N ** 0.5))
    assert Lc * Lc == N
    k = np.arange(N)
    i, j = divmod(k, Lc)
    return i * Lc + (Lc - 1 - j)


class Mirror:
    def __init__(self, meta, U, r, eps):
        N = meta["N"]
        assert meta["L_cells"] % 2 == 1, "the mirror needs an odd L_cells (source on the axis)"
        p = mirror_perm(N)
        pc = np.concatenate([p, [N]])
        U = sp.csr_matrix(U)
        Um = U[p][:, pc]
        self.asym_U = float(abs(Um - U).max() / abs(U).max())
        self.asym_r = float(np.abs(r[pc] - r).max() / np.abs(r).max())
        Us = (0.5 * (U + Um)).tocsr()
        rs = 0.5 * (r + r[pc])
        self.full = F.FieldProblem(meta, Us, rs, eps)
        pairs = np.array([j for j in range(N) if j < p[j]], dtype=np.int64)
        fixed = np.array([j for j in range(N) if j == p[j]], dtype=np.int64)
        self.N, self.p, self.pairs, self.fixed = N, p, pairs, fixed
        self.orbits = np.concatenate([pairs, fixed])
        Np, Nf = len(pairs), len(fixed)
        h = 1 / np.sqrt(2)
        ne, no = Np + Nf + 1, Np
        rows = np.concatenate([pairs, p[pairs], fixed, [N]])
        cols = np.concatenate([np.arange(Np), np.arange(Np), Np + np.arange(Nf), [ne - 1]])
        vals = np.concatenate([np.full(2 * Np, h), np.ones(Nf + 1)])
        self.Qe = sp.csr_matrix((vals, (rows, cols)), shape=(N + 1, ne))
        self.Qo = sp.csr_matrix((np.concatenate([np.full(Np, h), np.full(Np, -h)]),
                                 (np.concatenate([pairs, p[pairs]]), np.concatenate([np.arange(Np), np.arange(Np)]))),
                                shape=(N + 1, no))
        fp = self.full
        self.blocks = []
        for Q, has_s in ((self.Qe, True), (self.Qo, False)):
            Ub = (fp.U[self.orbits] @ Q).tocsr()
            Ub.eliminate_zeros()
            Pb = (fp.P[self.orbits] @ Q).tocsr()
            Pb.eliminate_zeros()
            F0b = (Q.T @ fp.F0 @ Q).tocsr()
            F0b.eliminate_zeros()
            Idb = (Q.T @ fp.Id @ Q).tocsr()
            Idb.eliminate_zeros()
            self.blocks.append(F.FieldProblem.block(fp.chi, Ub, Pb, F0b, Idb, eps, has_s))

    def expand(self, yhat):
        """Reduced (a, b, t) over orbits to the full (a, b, t) over pixels."""
        N, No, Np = self.N, len(self.orbits), len(self.pairs)
        scale = np.concatenate([np.full(Np, 0.5), np.ones(No - Np)])
        a, b = np.zeros(N), np.zeros(N)
        for out, part in ((a, yhat[:No]), (b, yhat[No:2 * No])):
            out[self.orbits] = part * scale
            out[self.p[self.orbits]] = part * scale
        return np.concatenate([a, b, [yhat[2 * No]]])

    def lift(self, Xs):
        """Qe Xe Qeᵀ + Qo Xo Qoᵀ for dense blocks."""
        return sum(np.asarray(Q @ (Q @ X).conj().T).conj().T for Q, X in zip((self.Qe, self.Qo), Xs))


def checks(mi, rng):
    fp, (be, bo) = mi.full, mi.blocks
    No = len(mi.orbits)
    out = dict(N=mi.N, orbits=No, n_even=be.n, n_odd=bo.n, asym_U=mi.asym_U, asym_r=mi.asym_r,
               F0_odd_nnz=int(bo.F0.nnz))
    # dual: Qᵀ A*(expand(yhat)) Q is block diagonal with blocks A*_b(yhat)
    yh = rng.standard_normal(2 * No + 1)
    Sf = fp.At(mi.expand(yh)).toarray()
    Q = np.hstack([mi.Qe.toarray(), mi.Qo.toarray()])
    Sq = Q.T @ Sf @ Q
    ne = be.n
    blk = np.zeros_like(Sq)
    blk[:ne, :ne] = be.At(yh).toarray()
    blk[ne:, ne:] = bo.At(yh).toarray()
    out["At_blockdiag_err"] = float(np.abs(Sq - blk).max() / np.abs(Sq).max())
    # C and Id
    Cq = Q.T @ fp.C.toarray() @ Q
    blk[:] = 0
    blk[:ne, :ne] = be.C.toarray()
    blk[ne:, ne:] = bo.C.toarray()
    out["C_blockdiag_err"] = float(np.abs(Cq - blk).max() / np.abs(Cq).max())
    # primal: A(lift(X)) at orbit rows and at mirrored rows equals the sum of block A
    Xs = []
    for bpr in (be, bo):
        Z = rng.standard_normal((bpr.n, bpr.n)) + 1j * rng.standard_normal((bpr.n, bpr.n))
        Xs.append(Z @ Z.conj().T)
    Af = fp.A(mi.lift(Xs))
    Ab = be.A(Xs[0]) + bo.A(Xs[1])
    N = mi.N
    o, po = mi.orbits, mi.p[mi.orbits]
    sel = np.concatenate([o, N + o, [2 * N]])
    selp = np.concatenate([po, N + po, [2 * N]])
    out["A_orbit_err"] = float(np.abs(Af[sel] - Ab).max() / np.abs(Af).max())
    out["A_mirror_rows_err"] = float(np.abs(Af[selp] - Ab).max() / np.abs(Af).max())
    # Schur matrix: block sum against the full dense Schur matrix restricted to orbits
    W = []
    for bpr in (be, bo):
        Z = rng.standard_normal((bpr.n, bpr.n)) + 1j * rng.standard_normal((bpr.n, bpr.n))
        W.append(np.linalg.inv(Z @ Z.conj().T + bpr.n * np.eye(bpr.n)))
    Mb = be.schur(Xs[0], W[0])[0] + bo.schur(Xs[1], W[1])[0]
    Mf = fp.schur(mi.lift(Xs), mi.lift(W))[0]
    # The reduced constraint matrix of orbit l is the average of the full F_l and F_p(l)
    # in the Q basis, so Mb[k, l] = (Mf[o_k, o_l] + Mf[o_k, p(o_l)]) / 2.
    Mexp = 0.5 * (Mf[np.ix_(sel, sel)] + Mf[np.ix_(sel, selp)])
    out["schur_err"] = float(np.abs(Mexp - Mb).max() / np.abs(Mb).max())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inst", required=True)
    ap.add_argument("--eps", type=float, default=1e-10)
    a = ap.parse_args()
    meta, U, r = F.load(a.inst)
    mi = Mirror(meta, U, r, a.eps)
    print(json.dumps(checks(mi, np.random.default_rng(3)), indent=1))


if __name__ == "__main__":
    main()
