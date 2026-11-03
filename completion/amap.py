"""The constraint map A on E' data as one sparse matrix plus one dense block product.

A(X)_j = (V X Uᴴ)_jj. Rows of U on the boundary ring Q carry a dense Q x Q block, so
the pairs of entries of v_j and u_j number about |Q|³ in total. Split U and V by
position into the Q x Q block (D) and the rest (s). The D-D pairs are
diag(V_QQ X_QQ U_QQᴴ), one dense product; every other pair is a fixed coefficient
on one entry of E', collected once into a sparse N x nnz(E') matrix.
"""

import numpy as np
import scipy.sparse as sp


class AMap:
    def __init__(self, pr, sym, q_min_row_nnz=20):
        N, n = pr.N, pr.n
        U = pr.U.tocsr()
        V = pr.V.tocsr()
        rnz = np.diff(U.indptr)
        Q = np.nonzero(rnz > q_min_row_nnz)[0]
        inQ = np.zeros(max(n, N), bool)          # indexed by constraint row and by coordinate
        inQ[Q] = True
        keys = sym.colof.astype(np.int64) * n + sym.E.indices.astype(np.int64)

        def pos(a, b):                       # E' data position of X[a, b]
            k = b.astype(np.int64) * n + a.astype(np.int64)
            p = np.searchsorted(keys, k)
            assert (p < len(keys)).all() and (keys[np.minimum(p, len(keys) - 1)] == k).all(), "pair outside E'"
            return p

        rows, cols, vals = [], [], []
        for j in range(N):
            ua, uv = U.indices[U.indptr[j]:U.indptr[j + 1]], U.data[U.indptr[j]:U.indptr[j + 1]]
            va, vv = V.indices[V.indptr[j]:V.indptr[j + 1]], V.data[V.indptr[j]:V.indptr[j + 1]]
            a, b = np.meshgrid(va, ua, indexing="ij")
            c = vv[:, None] * np.conj(uv)[None, :]
            if inQ[j]:
                keep = ~(inQ[a] & inQ[b])
                a, b, c = a[keep], b[keep], c[keep]
            rows.append(np.full(a.size, j))
            cols.append(pos(a.ravel(), b.ravel()))
            vals.append(c.ravel())
        self.M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                               shape=(N, len(keys)))
        self.Q = Q
        qa, qb = np.meshgrid(Q, Q, indexing="ij")
        self.posQQ = pos(qa.ravel(), qb.ravel()).reshape(len(Q), len(Q))
        self.UQ = U[Q][:, Q].toarray()
        self.VQ = V[Q][:, Q].toarray()
        self.has_s = getattr(pr, "has_s", True)
        self.pos_ss = int(pos(np.array([n - 1]), np.array([n - 1]))[0]) if self.has_s else None
        self.N = N

    def __call__(self, d):
        c = self.M @ d
        XQ = d[self.posQQ]
        c[self.Q] += np.sum((self.VQ @ XQ) * np.conj(self.UQ), axis=1)
        return np.concatenate([c.real, c.imag, [d[self.pos_ss].real if self.has_s else 0.0]])

    def adjoint_data(self, y, sym):
        """A*(y) = Herm(Uᴴ diag(a - ib) V) + t e_s e_sᵀ as data on E'. The coefficient of
        X[b, a] in A(X)_j is the coefficient of (a, b) in Uᴴ diag(γ) V, so the sparse part is
        Mᵀγ read through the transpose map."""
        N = self.N
        gam = y[:N] - 1j * y[N:2 * N]
        Y = (self.M.T @ gam)[sym.tpos]
        Y[self.posQQ] += (self.UQ.conj().T * gam[self.Q][None, :]) @ self.VQ
        d = sym.herm(Y)
        if self.has_s:
            d[self.pos_ss] += y[2 * N]
        return d
