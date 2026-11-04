"""Supernodal chordal structure shared by the dual factor and the primal completion.

One symbolic analysis of the design-field pattern E gives a fill-reducing,
postordered permutation and a chordal extension E' (the Cholesky fill of E,
optionally widened by relaxed supernode amalgamation). On E':

- S (pattern E) has a supernodal Cholesky factor S = L Lᴴ with no fill beyond E'.
- A partial Hermitian matrix X_E' with positive definite clique blocks has a
  maximum-determinant completion X̂ whose inverse X̂⁻¹ = L D Lᴴ has the
  pattern of E'. Each supernode's columns of L come from its own clique block.

Both factors are stored as per-supernode dense blocks (|C| × k), so products
with S⁻¹ or X̂ are block triangular solves (BLAS 3 on many right sides).

E' itself is held as a CSC matrix with the full Hermitian pattern in the
original order; `pos` maps supernodal blocks to its data array.
"""

from __future__ import annotations

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from sksparse.cholmod import CholeskyFactor, symbfact


RELAX = {
    # (largest merged width, allowed share of explicit zeros), checked in order; CHOLMOD's defaults
    "cholmod": ((4, 1.0), (16, 0.8), (48, 0.1), (None, 0.05)),
    # fewer, wider supernodes: fewer kernel launches per block solve on a GPU
    "wide": ((16, 1.0), (64, 0.5), (256, 0.2), (None, 0.05)),
    # merges only small supernodes and leaves the large cliques as they are
    "leaf": ((8, 1.0), (32, 0.3), (None, -1.0)),
}


def _relax_ok(k_merged, extra, total, rule):
    for kmax, share in RELAX[rule]:
        if kmax is None or k_merged <= kmax:
            return extra <= share * total
    return False


def _tree_relax(sn, n, rule):
    """Relaxed amalgamation over the supernodal elimination tree: a child merges into its
    parent (adjacent or not) when the merged dense trapezoid passes `rule`. Returns the new
    supernodes and the column order (old indices) that keeps every merged supernode contiguous
    and the tree postordered."""
    ns = len(sn)
    snode_of = np.empty(n, dtype=np.int64)
    for s, (f, k, _a) in enumerate(sn):
        snode_of[f:f + k] = s
    par = [int(snode_of[a[0]]) if len(a) else -1 for (_f, _k, a) in sn]
    cols = [list(range(f, f + k)) for (f, k, _a) in sn]
    alpha = [a for (_f, _k, a) in sn]
    group = list(range(ns))            # group representative of each supernode
    kids = [[] for _ in range(ns)]
    for s in range(ns):
        if par[s] >= 0:
            kids[par[s]].append(s)
    ent = lambda k, a: k * (k + 1) // 2 + k * a  # noqa: E731
    for p in range(ns):                 # children come before parents
        kp, ap = len(cols[p]), len(alpha[p])
        for c in sorted(kids[p], key=lambda c: len(cols[c])):
            kc, ac = len(cols[c]), len(alpha[c])
            k = kp + kc
            extra = ent(k, ap) - ent(kp, ap) - ent(kc, ac)
            if _relax_ok(k, extra, ent(k, ap), rule):
                cols[p] = cols[c] + cols[p]
                cols[c] = []
                group[c] = p
                kp = k

    roots = [s for s in range(ns) if group[s] == s and (par[s] < 0)]
    # parent of a surviving group: the group that absorbed its tree parent
    def rep(s):
        while group[s] != s:
            s = group[s]
        return s
    gpar = {s: (rep(par[s]) if par[s] >= 0 else -1) for s in range(ns) if group[s] == s}
    gkids = {s: [] for s in gpar}
    for s, p in gpar.items():
        if p >= 0:
            gkids[p].append(s)
    order, new = [], []
    stack = [(r, False) for r in sorted(roots, reverse=True)]
    while stack:
        s, done = stack.pop()
        if done:
            new.append(s)
            order.extend(sorted(cols[s]))
            continue
        stack.append((s, True))
        for c in sorted(gkids[s], reverse=True):
            stack.append((c, False))
    old2new = np.empty(n, dtype=np.int64)
    old2new[np.asarray(order)] = np.arange(n)
    out, f = [], 0
    for s in new:
        k = len(cols[s])
        out.append((f, k, np.sort(old2new[alpha[s]])))
        f += k
    return out, np.asarray(order)


class Supernodal:
    def __init__(self, E, order="metis", relax="cholmod"):
        """E: square sparse pattern (any values; symmetrized, diagonal added)."""
        n = E.shape[0]
        B = sp.csc_matrix(E, dtype=float)
        B.data[:] = 1.0
        B = ((B + B.T) != 0).astype(float)
        deg = np.asarray(B.sum(axis=0)).ravel()
        Aw = (-B / (deg.max() + 1.0) + sp.identity(n) * 2.0).tocsc()
        perm = np.asarray(CholeskyFactor(Aw, order=order).perm).copy()
        Ap = Aw[perm][:, perm].tocsc()
        count, _h, parent, post, Lpat = symbfact(Ap, return_factor=True)
        post = np.asarray(post)
        if not np.array_equal(post, np.arange(n)):
            perm = perm[post]
            Ap = Aw[perm][:, perm].tocsc()
            count, _h, parent, post, Lpat = symbfact(Ap, return_factor=True)
            assert np.array_equal(np.asarray(post), np.arange(n)), "postorder"
        Lpat = sp.csc_matrix(Lpat)
        if Lpat[0:1, :].nnz > Lpat[:, 0:1].nnz and n > 1:   # upper factor returned: transpose
            Lpat = Lpat.T.tocsc()
        Lpat.sort_indices()
        parent = np.asarray(parent)
        count = np.asarray(count)
        self.n, self.perm = n, perm
        self.iperm = np.empty(n, dtype=np.int64)
        self.iperm[perm] = np.arange(n)
        eta = [Lpat.indices[Lpat.indptr[j]:Lpat.indptr[j + 1]] for j in range(n)]
        eta = [e[e > j] for j, e in zip(range(n), eta)]
        # fundamental supernodes, then relaxed amalgamation with the next one
        sn = []   # list of (f, k, alpha)
        for j in range(n):
            if j and parent[j - 1] == j and count[j - 1] == count[j] + 1 and sn[-1][0] + sn[-1][1] == j:
                f, k, _ = sn[-1]
                sn[-1] = (f, k + 1, eta[j])
            else:
                sn.append((j, 1, eta[j]))
            if relax:
                while len(sn) >= 2:
                    (fs, ks, als), (ft, kt, alt) = sn[-2], sn[-1]
                    if not (fs + ks == ft and len(als) and als[0] == ft):
                        break
                    if not np.all(np.isin(als, np.concatenate([np.arange(ft, ft + kt), alt]))):
                        break
                    k = ks + kt
                    old = ks * (ks + 1) // 2 + ks * len(als) + kt * (kt + 1) // 2 + kt * len(alt)
                    new = k * (k + 1) // 2 + k * len(alt)
                    if not _relax_ok(k, new - old, new, relax):
                        break
                    sn[-2:] = [(fs, k, alt)]
        if relax in ("wide", "leaf"):
            sn, order = _tree_relax(sn, n, relax)
            perm = perm[order]
            self.perm = perm
            self.iperm[perm] = np.arange(n)
        self.ns = len(sn)
        self.f = np.array([s[0] for s in sn])
        self.k = np.array([s[1] for s in sn])
        self.alpha = [np.asarray(s[2], dtype=np.int64) for s in sn]
        self.C = [np.concatenate([np.arange(f, f + k), a]) for f, k, a in zip(self.f, self.k, self.alpha)]
        snode_of = np.empty(n, dtype=np.int64)
        for s, (f, k) in enumerate(zip(self.f, self.k)):
            snode_of[f:f + k] = s
        self.snode_of = snode_of
        self.par = np.array([snode_of[a[0]] if len(a) else -1 for a in self.alpha])
        self.rel = []
        for s in range(self.ns):
            p = self.par[s]
            if p < 0:
                self.rel.append(np.zeros(0, dtype=np.int64))
                continue
            assert p > s
            r = np.searchsorted(self.C[p], self.alpha[s])
            assert np.array_equal(self.C[p][r], self.alpha[s]), "extension is not chordal"
            self.rel.append(r)
        self.nchild = np.bincount(self.par[self.par >= 0], minlength=self.ns)
        self.nnz_lower = int(sum(k * (k + 1) // 2 + k * len(a) for k, a in zip(self.k, self.alpha)))
        self.max_clique = int(max(len(c) for c in self.C))
        self._build_pattern()

    def _build_pattern(self):
        """Full Hermitian E' as CSC in the original order, plus the gather map from
        supernodal blocks (|C| x k, column-major) to its data array."""
        n, perm = self.n, self.perm
        rows, cols = [], []
        for s in range(self.ns):
            C, f, k = self.C[s], self.f[s], self.k[s]
            for c in range(k):
                rows.append(C[c:])
                cols.append(np.full(len(C) - c, f + c))
        rl = np.concatenate(rows)
        cl = np.concatenate(cols)
        off = rl != cl
        rp = np.concatenate([rl, cl[off]])
        cp = np.concatenate([cl, rl[off]])
        r, c = perm[rp], perm[cp]
        nnz = len(r)
        M = sp.coo_matrix((np.arange(1, nnz + 1, dtype=np.float64), (r, c)), shape=(n, n)).tocsc()
        M.sort_indices()
        assert M.nnz == nnz
        self.E = sp.csc_matrix((np.zeros(nnz, dtype=np.complex128), M.indices.copy(), M.indptr.copy()), shape=(n, n))
        ids = M.data.astype(np.int64) - 1          # entry id at each CSC position
        pos_of_id = np.empty(nnz, dtype=np.int64)
        pos_of_id[ids] = np.arange(nnz)
        # transpose map: position of (j, i) for the entry at position of (i, j)
        T = sp.coo_matrix((np.arange(1, nnz + 1, dtype=np.float64), (c, r)), shape=(n, n)).tocsc()
        T.sort_indices()
        tid = T.data.astype(np.int64) - 1
        self.tpos = np.empty(nnz, dtype=np.int64)
        self.tpos = pos_of_id[tid]                  # at CSC position q: (i,j) there, T has (j,i)'s id
        self.colof = np.repeat(np.arange(n), np.diff(M.indptr))
        self.keys = self.colof.astype(np.int64) * n + self.E.indices.astype(np.int64)  # sorted: CSC order
        # gather positions of full blocks X[C, nu] in supernodal order
        lookup = sp.csc_matrix((np.arange(1, nnz + 1, dtype=np.float64), M.indices, M.indptr), shape=(n, n))
        self.pos = []
        for s in range(self.ns):
            C, f, k = self.C[s], self.f[s], self.k[s]
            rr = np.repeat(perm[C][None, :], k, axis=0).ravel()
            cc = np.repeat(perm[np.arange(f, f + k)], len(C))
            p = np.asarray(lookup[rr, cc]).ravel().astype(np.int64) - 1
            assert (p >= 0).all()
            self.pos.append(p)                       # (k, |C|) row-major = block column-major

    # ---- data on E' -------------------------------------------------------
    def herm(self, d):
        return 0.5 * (d + np.conj(d[self.tpos]))

    def from_sparse(self, H):
        """Entries of a sparse matrix on E' (zeros elsewhere)."""
        H = sp.csc_matrix(H)
        return np.asarray(H[self.E.indices, self.colof]).ravel().astype(np.complex128)

    def as_sparse(self, d):
        return sp.csc_matrix((d, self.E.indices, self.E.indptr), shape=(self.n, self.n))

    def gather_cols(self, Z, j0, j1, out):
        """out[E' entries in columns j0:j1] = Z[row, col - j0] (Z dense n x (j1-j0), original order)."""
        a, b = self.E.indptr[j0], self.E.indptr[j1]
        out[a:b] = Z[self.E.indices[a:b], self.colof[a:b] - j0]

    def block(self, d, s):
        return d[self.pos[s]].reshape(self.k[s], -1).T

    def cliques(self, d):
        """Yield (s, Y) with Y = X[C_s, C_s] for the partial matrix d, root first."""
        held = {}
        left = self.nchild.copy()
        for s in range(self.ns - 1, -1, -1):
            k = self.k[s]
            B = self.block(d, s)
            m = B.shape[0]
            Y = np.empty((m, m), dtype=np.complex128)
            Y[:, :k] = B
            Y[:k, k:] = B[k:].conj().T
            p = self.par[s]
            if p >= 0:
                r = self.rel[s]
                Y[k:, k:] = held[p][np.ix_(r, r)]
                left[p] -= 1
                if left[p] == 0:
                    del held[p]
            if self.nchild[s]:
                held[s] = Y
            yield s, Y

    # ---- factors ------------------------------------------------------------
    def cholesky(self, d):
        """Supernodal multifrontal Cholesky of the Hermitian matrix with entries d on E'.
        Returns per-supernode blocks [L11; L21] (|C| x k), or None when not positive definite."""
        L = [None] * self.ns
        upd = {}
        for s in range(self.ns):
            k = self.k[s]
            B = self.block(d, s)
            m = B.shape[0]
            F = np.zeros((m, m), dtype=np.complex128)
            F[:, :k] = B
            F[:k, k:] = B[k:].conj().T
            for r, U in upd.pop(s, ()):
                F[np.ix_(r, r)] += U
            try:
                L11 = np.linalg.cholesky(F[:k, :k])
            except np.linalg.LinAlgError:
                return None
            if m > k:
                L21 = sla.solve_triangular(L11, F[k:, :k].conj().T, lower=True, check_finite=False).conj().T
                L[s] = np.vstack([L11, L21])
                upd.setdefault(self.par[s], []).append((self.rel[s], F[k:, k:] - L21 @ L21.conj().T))
            else:
                L[s] = L11
        return L

    def inverse_factor(self, d):
        """Max-determinant completion of the partial matrix d: X̂⁻¹ = L D Lᴴ with unit
        lower L on E'. Returns (L blocks, D) or None if a clique block is not PD."""
        L = [None] * self.ns
        D = np.empty(self.n)
        for s, Y in self.cliques(d):
            k, f = self.k[s], self.f[s]
            m = Y.shape[0]
            if m > k:
                try:
                    ca = sla.cho_factor(Y[k:, k:], lower=True, check_finite=False)
                except np.linalg.LinAlgError:
                    return None
                Z = sla.cho_solve(ca, Y[k:, :k], check_finite=False)
                Sm = Y[:k, :k] - Y[:k, k:] @ Z
            else:
                Sm = Y[:k, :k]
            try:
                R = np.linalg.cholesky(0.5 * (Sm + Sm.conj().T)[::-1, ::-1])
            except np.linalg.LinAlgError:
                return None
            Up = R[::-1, ::-1]                               # Sm = Up Upᴴ, Up upper
            Lt = sla.solve_triangular(Up, np.eye(k, dtype=np.complex128), lower=False, check_finite=False).conj().T
            lam = np.diagonal(Lt).copy()
            L11 = Lt / lam[None, :]
            D[f:f + k] = np.abs(lam) ** 2
            L[s] = np.vstack([L11, -Z @ L11]) if m > k else L11
        return L, D

    # ---- solves (permuted order inside, original order outside) --------------
    def _fwd(self, L, Z, unit):
        for s in range(self.ns):
            f, k = self.f[s], self.k[s]
            blk = L[s]
            zn = sla.solve_triangular(blk[:k], Z[f:f + k], lower=True, unit_diagonal=unit, check_finite=False)
            Z[f:f + k] = zn
            if blk.shape[0] > k:
                Z[self.alpha[s]] -= blk[k:] @ zn

    def _bwd(self, L, Z, unit):
        for s in range(self.ns - 1, -1, -1):
            f, k = self.f[s], self.k[s]
            blk = L[s]
            zn = Z[f:f + k]
            if blk.shape[0] > k:
                zn = zn - blk[k:].conj().T @ Z[self.alpha[s]]
            Z[f:f + k] = sla.solve_triangular(blk[:k], zn, lower=True, trans="C", unit_diagonal=unit, check_finite=False)

    def chol_solve(self, L, B):
        """(L Lᴴ)⁻¹ B for a Cholesky factor from `cholesky`."""
        Z = np.ascontiguousarray(B[self.perm], dtype=np.complex128)
        self._fwd(L, Z, False)
        self._bwd(L, Z, False)
        out = np.empty_like(Z)
        out[self.perm] = Z
        return out

    def xhat_solve(self, LD, B):
        """X̂ B = L⁻ᴴ D⁻¹ L⁻¹ B for (L, D) from `inverse_factor`."""
        L, D = LD
        Z = np.ascontiguousarray(B[self.perm], dtype=np.complex128)
        self._fwd(L, Z, True)
        Z /= D[:, None]
        self._bwd(L, Z, True)
        out = np.empty_like(Z)
        out[self.perm] = Z
        return out


def max_step_cliques(sym, d, dd):
    """Largest alpha with every clique block of d + alpha dd positive definite."""
    best = np.inf
    gen_d = sym.cliques(d)
    gen_dd = sym.cliques(dd)
    for (s, Y), (_s2, Yd) in zip(gen_d, gen_dd):
        try:
            Lc = np.linalg.cholesky(Y)
        except np.linalg.LinAlgError:
            return 0.0
        T = sla.solve_triangular(Lc, Yd, lower=True, check_finite=False)
        T = sla.solve_triangular(Lc, T.conj().T, lower=True, check_finite=False)
        T = 0.5 * (T + T.conj().T)
        lam = sla.eigh(T, eigvals_only=True, subset_by_index=[0, 0], check_finite=False)[0]
        if lam < 0:
            best = min(best, -1.0 / lam)
    return best


def positions(sym, a, b):
    """Positions in E' data of the entries X[a, b] (all must lie on E')."""
    n, keys = sym.n, sym.keys
    k = np.asarray(b, dtype=np.int64) * n + np.asarray(a, dtype=np.int64)
    p = np.minimum(np.searchsorted(keys, k), len(keys) - 1)
    assert (keys[p] == k).all(), "entry outside E'"
    return p
