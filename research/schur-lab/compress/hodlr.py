"""Symmetric HODLR matrix built from a dense matrix by truncated SVD of the off-diagonal blocks, with a
recursive Woodbury solver. A prototype for measuring storage, solve error and preconditioner quality.

A = [[Aa, U V^T], [V U^T, Ab]] = D + Z K Z^T, D = blkdiag(Aa, Ab), Z = blkdiag(U, V), K = [[0, I], [I, 0]]
A^-1 = D^-1 - D^-1 Z (K + Z^T D^-1 Z)^-1 Z^T D^-1.
"""
import numpy as np
import scipy.linalg as sla


class Node:
    __slots__ = ("lo", "hi", "kids", "D", "Dc", "U", "V", "Ya", "Yb", "Clu", "rank")


def split_ranges(n, leaf):
    """Index tree over 0..n-1 by midpoint bisection down to leaves of at most `leaf` indices."""
    def rec(lo, hi):
        nd = Node()
        nd.lo, nd.hi, nd.kids = lo, hi, None
        if hi - lo > leaf:
            mid = (lo + hi) // 2
            nd.kids = (rec(lo, mid), rec(mid, hi))
        return nd
    return rec(0, n)


def tree_from_pixels(nodes, N, leaf_cons):
    """Index tree for 2N+1 constraints (Re/Im interleaved per permuted pixel, t last) from the pixel tree of tree.py."""
    def rec(i):
        nd = Node()
        p = nodes[i]
        nd.lo, nd.hi = 2 * p["lo"], 2 * p["hi"] + (1 if p["hi"] == N else 0)
        nd.kids = None
        if p["kids"] is not None and nd.hi - nd.lo > leaf_cons:
            nd.kids = (rec(p["kids"][0]), rec(p["kids"][1]))
        return nd
    return rec(0)


def truncate(B, tol, mode, norm, maxrank=None):
    u, s, vt = sla.svd(B, full_matrices=False, lapack_driver="gesdd", check_finite=False)
    ref = s[0] if mode == "rel" else norm
    k = int((s > tol * ref).sum())
    if maxrank is not None:
        k = min(k, maxrank)
    k = max(k, 0)
    r = np.sqrt(s[:k])
    return u[:, :k] * r, (vt[:k].T) * r, k


def build(A, root, tol, mode="rel", norm=None, maxrank=None, symmetrize=True):
    """Fill the tree under `root` from dense A. Returns total stored floats."""
    if symmetrize:
        A = 0.5 * (A + A.T)
    if norm is None:
        norm = float(np.linalg.norm(A, 1))
    stats = dict(floats=0, ranks={})

    def rec(nd, depth):
        if nd.kids is None:
            nd.D = np.array(A[nd.lo:nd.hi, nd.lo:nd.hi])
            stats["floats"] += nd.D.size
            return
        a, b = nd.kids
        rec(a, depth + 1)
        rec(b, depth + 1)
        U, V, k = truncate(A[a.lo:a.hi, b.lo:b.hi], tol, mode, norm, maxrank)
        nd.U, nd.V, nd.rank = U, V, k
        stats["floats"] += U.size + V.size
        stats["ranks"].setdefault(depth, []).append(k)

    rec(root, 0)
    return stats


def factor(nd):
    """Compute the Woodbury data bottom-up. Must be called after build."""
    if nd.kids is None:
        try:
            nd.Dc = sla.cho_factor(nd.D, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            nd.Dc = ("lu", sla.lu_factor(nd.D, check_finite=False))
        return
    a, b = nd.kids
    factor(a)
    factor(b)
    nd.Ya = solve(a, nd.U) if nd.rank else np.zeros((a.hi - a.lo, 0))
    nd.Yb = solve(b, nd.V) if nd.rank else np.zeros((b.hi - b.lo, 0))
    k = nd.rank
    C = np.zeros((2 * k, 2 * k))
    C[:k, :k] = nd.U.T @ nd.Ya
    C[k:, k:] = nd.V.T @ nd.Yb
    C[:k, k:] = np.eye(k)
    C[k:, :k] = np.eye(k)
    nd.Clu = sla.lu_factor(C, check_finite=False) if k else None


def solve(nd, B):
    """Solve A X = B for the sub-block under nd; B is (n_nd, m)."""
    if nd.kids is None:
        if isinstance(nd.Dc[0], str):
            return sla.lu_solve(nd.Dc[1], B, check_finite=False)
        return sla.cho_solve(nd.Dc, B, check_finite=False)
    a, b = nd.kids
    na = a.hi - a.lo
    Xa = solve(a, B[:na])
    Xb = solve(b, B[na:])
    k = nd.rank
    if k == 0:
        return np.concatenate([Xa, Xb])
    t = np.concatenate([nd.U.T @ Xa, nd.V.T @ Xb])
    s = sla.lu_solve(nd.Clu, t, check_finite=False)
    return np.concatenate([Xa - nd.Ya @ s[:k], Xb - nd.Yb @ s[k:]])


def matvec(nd, X):
    if nd.kids is None:
        return nd.D @ X
    a, b = nd.kids
    na = a.hi - a.lo
    return np.concatenate([matvec(a, X[:na]) + nd.U @ (nd.V.T @ X[na:]),
                           matvec(b, X[na:]) + nd.V @ (nd.U.T @ X[:na])])


def to_dense(nd):
    n = nd.hi - nd.lo
    H = np.zeros((n, n))
    def rec(x, o):
        if x.kids is None:
            H[x.lo - o:x.hi - o, x.lo - o:x.hi - o] = x.D
            return
        a, b = x.kids
        rec(a, o); rec(b, o)
        H[a.lo - o:a.hi - o, b.lo - o:b.hi - o] = x.U @ x.V.T
        H[b.lo - o:b.hi - o, a.lo - o:a.hi - o] = x.V @ x.U.T
    rec(nd, nd.lo)
    return H


def pcg(Mv, prec, b, tol=1e-8, maxit=500):
    x = np.zeros_like(b)
    r = b.copy()
    z = prec(r)
    p = z.copy()
    rz = r @ z
    nb = np.linalg.norm(b)
    for it in range(1, maxit + 1):
        Ap = Mv(p)
        al = rz / (p @ Ap)
        x += al * p
        r -= al * Ap
        if np.linalg.norm(r) <= tol * nb:
            return x, it
        z = prec(r)
        rz2 = r @ z
        p = z + (rz2 / rz) * p
        rz = rz2
    return x, -maxit


def refine(Mv, prec, b, tol=1e-8, maxit=50):
    """Stationary iteration x += H^-1 (b - M x); returns (x, iterations or -maxit, residual history tail)."""
    x = prec(b)
    nb = np.linalg.norm(b)
    for it in range(1, maxit + 1):
        r = b - Mv(x)
        rn = np.linalg.norm(r) / nb
        if rn <= tol:
            return x, it - 1, rn
        x = x + prec(r)
        if rn > 1e8:
            return x, -it, rn
    return x, -maxit, np.linalg.norm(b - Mv(x)) / nb
