"""Matrix-free symmetric HODLR: built from products M Omega only, then used as a PCG preconditioner for the exact M.

peel(apply, root, tol) fills a hodlr.Node tree level by level from the top (peeling, symmetric case). At depth l, every
sibling pair (a, b) gets M[a, b] ~ U V^T from a randomized range finder on the left rows (Omega on all right children at once,
contributions of the levels above subtracted using the factors already built) and one projection batch with the bases
on the left children. The probe width K grows by half until every block's numerical rank (singular values of its sketch above
tol times the largest) plus an oversampling p fits in K. Leaves are probed with local unit vectors. Every column passed to
apply(X) is charged as one product; the caller converts products to builds. factor_spd() factors the result and shifts
the leaf diagonals until the HODLR is positive definite, so it can precondition CG.
"""
import os, sys
import numpy as np
import scipy.linalg as sla

LAB = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(LAB, "..", "compress"))
sys.path.insert(0, os.path.join(LAB, ".."))
import hodlr  # noqa: E402


def _levels(root):
    out = {}

    def rec(nd, d):
        if nd.kids is not None:
            out.setdefault(d, []).append(nd)
            rec(nd.kids[0], d + 1)
            rec(nd.kids[1], d + 1)
    rec(root, 0)
    return out


def _known(root, X, maxdepth):
    """Apply the off-diagonal blocks of all nodes at depth < maxdepth (no leaf diagonals) to X (n x K)."""
    out = np.zeros_like(X)

    def rec(nd, d):
        if nd.kids is None or d >= maxdepth:
            return
        a, b = nd.kids
        if getattr(nd, "rank", None) is not None and nd.rank > 0:
            out[a.lo:a.hi] += nd.U @ (nd.V.T @ X[b.lo:b.hi])
            out[b.lo:b.hi] += nd.V @ (nd.U.T @ X[a.lo:a.hi])
        rec(a, d + 1)
        rec(b, d + 1)
    rec(root, 0)
    return out


class Counter:
    def __init__(self, apply):
        self._apply = apply
        self.products = 0
        self.calls = 0

    def __call__(self, X):
        self.products += X.shape[1]
        self.calls += 1
        return self._apply(X)


def peel(apply, root, tol, p=10, k0=16, seed=0):
    """Fill `root` (a hodlr tree) from products. Returns dict(products, by_level, floats, ranks).
    Per level: (1) adaptive randomized range finder for the left rows of every sibling block, with Omega on the right
    children, K growing by half until rank(tol) + p fits; (2) one projection batch with the orthonormal bases on the left
    children, which reads M[b, a] Q_a = M[a, b]^T Q_a, so M[a, b] ~ Q_a (M[b, a] Q_a)^T."""
    cnt = apply if isinstance(apply, Counter) else Counter(apply)
    rng = np.random.default_rng(seed)
    lv = _levels(root)
    n = root.hi - root.lo
    by_level = {}
    for d in sorted(lv):
        nodes = lv[d]
        Yb = np.zeros((n, 0))
        cap = max(min(nd.kids[0].hi - nd.kids[0].lo, nd.kids[1].hi - nd.kids[1].lo) for nd in nodes)
        K = 0
        step = k0
        while True:
            newK = min(step, cap - K)
            if newK > 0:
                wb = np.zeros((n, newK))
                for nd in nodes:
                    b = nd.kids[1]
                    wb[b.lo:b.hi] = rng.standard_normal((b.hi - b.lo, newK))
                Yb = np.hstack([Yb, cnt(wb) - _known(root, wb, d)])
                K += newK
            ok = True
            bases = []
            for nd in nodes:
                a, b = nd.kids
                u, s1, _ = sla.svd(Yb[a.lo:a.hi], full_matrices=False, check_finite=False)
                r = int((s1 > tol * s1[0]).sum()) if s1[0] > 0 else 0
                bases.append((u[:, :r], r))
                if r + p > K and K < min(a.hi - a.lo, b.hi - b.lo):
                    ok = False
            if ok or K >= cap:
                break
            step = max(k0, K // 2)
        R = max(r for _, r in bases)
        if R > 0:
            P = np.zeros((n, R))
            for nd, (Q, r) in zip(nodes, bases):
                a = nd.kids[0]
                P[a.lo:a.hi, :r] = Q
            Z = cnt(P) - _known(root, P, d)
        for nd, (Q, r) in zip(nodes, bases):
            a, b = nd.kids
            if r == 0:
                nd.U, nd.V, nd.rank = np.zeros((a.hi - a.lo, 0)), np.zeros((b.hi - b.lo, 0)), 0
            else:
                nd.U, nd.V, nd.rank = Q, Z[b.lo:b.hi, :r], r
        by_level[d] = dict(K=K, R=R, ranks=[r for _, r in bases])
    # leaves: local unit vectors
    leaves = []

    def lrec(nd):
        if nd.kids is None:
            leaves.append(nd)
        else:
            lrec(nd.kids[0]); lrec(nd.kids[1])
    lrec(root)
    maxl = max(l.hi - l.lo for l in leaves)
    Es = np.zeros((n, maxl))
    for l in leaves:
        for j in range(l.hi - l.lo):
            Es[l.lo + j, j] = 1.0
    Y = cnt(Es) - _known(root, Es, 10 ** 6)
    for l in leaves:
        w = l.hi - l.lo
        D = Y[l.lo:l.hi, :w]
        l.D = 0.5 * (D + D.T)
    fl = 0
    rk = {}
    def srec(nd, d):
        nonlocal fl
        if nd.kids is None:
            fl += nd.D.size
            return
        fl += nd.U.size + nd.V.size
        rk.setdefault(d, []).append(nd.rank)
        srec(nd.kids[0], d + 1); srec(nd.kids[1], d + 1)
    srec(root, 0)
    return dict(products=cnt.products, by_level=by_level, floats=fl, ranks={int(k): v for k, v in rk.items()})


def leaf_diag(root):
    out = np.zeros(root.hi - root.lo)

    def rec(nd):
        if nd.kids is None:
            out[nd.lo - root.lo:nd.hi - root.lo] = np.diag(nd.D)
        else:
            rec(nd.kids[0]); rec(nd.kids[1])
    rec(root)
    return out


def factor_pd(nd):
    """Woodbury factorization like hodlr.factor, plus a definiteness check by inertia.
    H = D + Z K Z^T with K = [[0, I], [I, 0]] (inertia (k, k)); H is positive definite iff both children are and
    C = K + Z^T D^-1 Z has exactly k negative eigenvalues. Returns True when H is positive definite."""
    if nd.kids is None:
        try:
            nd.Dc = sla.cho_factor(nd.D, lower=True, check_finite=False)
            return True
        except np.linalg.LinAlgError:
            nd.Dc = ("lu", sla.lu_factor(nd.D, check_finite=False))
            return False
    a, b = nd.kids
    pa = factor_pd(a)
    pb = factor_pd(b)
    k = nd.rank
    nd.Ya = hodlr.solve(a, nd.U) if k else np.zeros((a.hi - a.lo, 0))
    nd.Yb = hodlr.solve(b, nd.V) if k else np.zeros((b.hi - b.lo, 0))
    if not k:
        nd.Clu = None
        return pa and pb
    C = np.zeros((2 * k, 2 * k))
    C[:k, :k] = nd.U.T @ nd.Ya
    C[k:, k:] = nd.V.T @ nd.Yb
    C[:k, k:] = np.eye(k)
    C[k:, :k] = np.eye(k)
    try:
        ev = np.linalg.eigvalsh(0.5 * (C + C.T))
        pd = int((ev < 0).sum()) == k
    except np.linalg.LinAlgError:
        pd = False
    nd.Clu = sla.lu_factor(C, check_finite=False)
    return pa and pb and pd


def factor_spd(root, s_grid=(0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0)):
    """Make the HODLR positive definite by adding s * diag to the leaf diagonals; smallest s of the grid that works.
    Returns (s, tries)."""
    leaves = []

    def rec(nd):
        if nd.kids is None:
            leaves.append(nd)
        else:
            rec(nd.kids[0]); rec(nd.kids[1])
    rec(root)
    D0 = [l.D.copy() for l in leaves]
    for i, s in enumerate(s_grid):
        for l, d0 in zip(leaves, D0):
            l.D = d0 + s * np.diag(np.diag(d0))
        if factor_pd(root):
            return s, i + 1
    return None, len(s_grid)
