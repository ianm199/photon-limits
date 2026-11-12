"""Exact flip scoring for binary LDOS designs.

A = M(f) - w^2 chi diag(mask) on the design pixels, w = 2 pi f, eta = Im x_s / Im x0_s with
x = A^-1 e_s. Flipping a set S of pixels changes A by -sum_j d_j e_j e_j^T with
d_j = +w^2 chi when pixel j turns on and -w^2 chi when it turns off. With
G = (A^-1) restricted to design x design, lam_j = (A^-1)_{s j} and x_j on the design,

    x_s' = x_s + lam_S^T D (I - G_SS D)^-1 x_S        (Woodbury, exact),

so every single flip costs O(1) and every pair O(1) once G is known. Accepting a move
updates G, x and lam by the same rank-|S| formula. G costs one sparse LU and N solves.
"""

from __future__ import annotations

import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "builder"))
import ldos  # noqa: E402


class Geometry:
    """Index sets of the offset/axis instance with L_cells design cells (builder/ldos_topopt.Grid)."""

    def __init__(self, L_cells):
        g = ldos.LdosGeometry(L_cells=L_cells)
        p, mg, dc = g.pml_cells, g.margin_cells, g.d_cells
        x0 = p + mg + dc
        self.g, self.L = g, L_cells
        self.nx, self.ny = x0 + L_cells + mg + p, p + mg + L_cells + mg + p
        y0 = p + mg
        self.n = self.nx * self.ny
        self.s = (x0 - dc) * self.ny + y0 + L_cells // 2
        self.idx = np.array([(x0 + i) * self.ny + y0 + j for i in range(L_cells) for j in range(L_cells)])
        self._cache = {}

    def vacuum(self, f):
        """M(f) and Im x0_s(f), cached per frequency."""
        if f not in self._cache:
            M = ldos.vacuum_operator(self.nx, self.ny, self.g.h, self.g.pml_cells, omega=ldos.OMEGA * f)
            es = np.zeros(self.n, complex)
            es[self.s] = 1.0
            self._cache[f] = (M, spla.spsolve(M, es)[self.s].imag)
        return self._cache[f]

    def lu(self, chi, mask, f):
        M, _ = self.vacuum(f)
        d = np.zeros(self.n, complex)
        d[self.idx] = (ldos.OMEGA * f) ** 2 * chi * mask
        return spla.splu((M - sp.diags(d)).tocsc())

    def eta(self, chi, mask, f=1.0):
        es = np.zeros(self.n, complex)
        es[self.s] = 1.0
        return self.lu(chi, mask, f).solve(es)[self.s].imag / self.vacuum(f)[1]


def peak(geom, chi, mask, f0=1.0, span=3e-3, coarse=25, tol=1e-7):
    """Frequency and height of the largest eta within f0 +- span, and Q from the half width."""
    fs = np.linspace(f0 - span, f0 + span, coarse)
    es = np.array([geom.eta(chi, mask, f) for f in fs])
    k = int(np.argmax(es))
    lo, hi = fs[max(k - 1, 0)], fs[min(k + 1, coarse - 1)]
    gr = (5**0.5 - 1) / 2
    a, b = lo, hi
    c, d = b - gr * (b - a), a + gr * (b - a)
    ec, ed = geom.eta(chi, mask, c), geom.eta(chi, mask, d)
    while b - a > tol:
        if ec > ed:
            b, d, ed = d, c, ec
            c = b - gr * (b - a)
            ec = geom.eta(chi, mask, c)
        else:
            a, c, ec = c, d, ed
            d = a + gr * (b - a)
            ed = geom.eta(chi, mask, d)
    fp = (a + b) / 2
    ep = geom.eta(chi, mask, fp)
    # half width at half maximum on the low side, by bisection on eta(f) = ep / 2
    w = 1e-6
    while geom.eta(chi, mask, fp - w) > ep / 2 and w < span:
        w *= 2
    lo_w, hi_w = w / 2, w
    for _ in range(12):
        mid = (lo_w + hi_w) / 2
        if geom.eta(chi, mask, fp - mid) > ep / 2:
            lo_w = mid
        else:
            hi_w = mid
    hw = (lo_w + hi_w) / 2
    return dict(f_peak=float(fp), eta_peak=float(ep), Q=float(fp / (2 * hw)), eta_at_f0=float(geom.eta(chi, mask, f0)))


class Exact:
    def __init__(self, geom, chi, mask, f=1.0, block=400, log=None, cand=0):
        """cand > 0 keeps only the `cand` pixels with the largest first-order sensitivity
        |lam_j x_j| as flip candidates (chosen again at every refresh), so G is cand x cand.
        Flip indices passed to and returned by the methods are positions in self.c."""
        self.geom, self.chi, self.f, self.cand = geom, chi, f, cand
        self.mask = np.asarray(mask, bool).copy()
        self.block, self.log = block, log or (lambda *a, **k: None)
        self.w2chi = (ldos.OMEGA * f) ** 2 * chi
        self.im_x0 = geom.vacuum(f)[1]
        self.moves_since_refresh = 0
        self.refresh()

    def refresh(self):
        """Recompute x, lam and G from a fresh LU of the current mask."""
        t0 = time.time()
        gm = self.geom
        lu = gm.lu(self.chi, self.mask, self.f)
        es = np.zeros(gm.n, complex)
        es[gm.s] = 1.0
        x = lu.solve(es)
        lam = lu.solve(es, trans="T")
        xd, ld = x[gm.idx], lam[gm.idx]
        if self.cand and self.cand < len(gm.idx):
            self.c = np.sort(np.argpartition(-np.abs(xd * ld), self.cand)[: self.cand])
        else:
            self.c = np.arange(len(gm.idx))
        self.xs, self.x, self.lam = x[gm.s], xd[self.c].copy(), ld[self.c].copy()
        N = len(self.c)
        rows = gm.idx[self.c]
        if getattr(self, "G", None) is None or self.G.shape[0] != N:
            self.G = np.empty((N, N), complex)
        for a in range(0, N, self.block):
            b = min(N, a + self.block)
            B = np.zeros((gm.n, b - a), complex)
            B[rows[a:b], np.arange(b - a)] = 1.0
            self.G[:, a:b] = lu.solve(B)[rows, :]
        self.moves_since_refresh = 0
        self.log(phase="refresh", seconds=round(time.time() - t0, 1), eta=self.eta())

    def eta(self):
        return float(self.xs.imag / self.im_x0)

    def d(self):
        """Diagonal change per pixel if flipped: +w^2 chi to turn on, -w^2 chi to turn off."""
        return np.where(self.mask[self.c], -self.w2chi, self.w2chi)

    def single(self):
        """Exact eta after each single flip."""
        d = self.d()
        return (self.xs + d * self.lam * self.x / (1 - d * np.diagonal(self.G))).imag / self.im_x0

    def set_eta(self, S):
        """Exact eta after flipping the pixels in S together."""
        S = np.asarray(S)
        D = np.diag(self.d()[S])
        y = np.linalg.solve(np.eye(len(S)) - self.G[np.ix_(S, S)] @ D, self.x[S])
        return float((self.xs + self.lam[S] @ (D @ y)).imag / self.im_x0)

    def best_pairs(self, top=20, rows=None, cols=None, block=256):
        """The `top` pairs (j, k), j in rows, k in cols, with the largest exact eta after flipping both."""
        N = len(self.c)
        rows = np.arange(N) if rows is None else np.asarray(rows)
        cols = np.arange(N) if cols is None else np.asarray(cols)
        d = self.d()
        a = 1 - d * np.diagonal(self.G)
        u, v = self.lam * d, self.x
        best = []
        for s0 in range(0, len(rows), block):
            J = rows[s0:s0 + block]
            Gjk = self.G[np.ix_(J, cols)]
            Gkj = self.G[np.ix_(cols, J)].T
            det = a[J, None] * a[None, cols] - Gjk * Gkj * d[J, None] * d[None, cols]
            num = (u[J, None] * (a[None, cols] * v[J, None] + Gjk * (d * v)[None, cols])
                   + u[None, cols] * (a[J, None] * v[None, cols] + Gkj * (d * v)[J, None]))
            e = (self.xs + num / det).imag / self.im_x0
            e[J[:, None] == cols[None, :]] = -np.inf
            flat = np.argpartition(e.ravel(), -top)[-top:]
            for t in flat:
                r, c = divmod(int(t), len(cols))
                best.append((float(e[r, c]), int(J[r]), int(cols[c])))
        best.sort(reverse=True)
        out, seen = [], set()
        for e, j, k in best:
            key = (min(j, k), max(j, k))
            if key not in seen:
                seen.add(key)
                out.append((e, j, k))
        return out[:top]

    def apply(self, S):
        """Flip the pixels in S and update x, lam and G exactly (rank-|S| update)."""
        S = np.asarray(S)
        D = np.diag(self.d()[S])
        C = D @ np.linalg.inv(np.eye(len(S)) - self.G[np.ix_(S, S)] @ D)
        GS, GSr = self.G[:, S].copy(), self.G[S, :].copy()
        cx, lc = C @ self.x[S], self.lam[S] @ C
        self.xs = self.xs + self.lam[S] @ cx
        self.x = self.x + GS @ cx
        self.lam = self.lam + lc @ GSr
        left = GS @ C
        for a in range(0, len(self.c), 1024):
            self.G[a:a + 1024] += left[a:a + 1024] @ GSr
        self.mask[self.c[S]] ^= True
        self.moves_since_refresh += 1


def mask_str(mask):
    return "".join("1" if b else "0" for b in mask)


def mask_from(s):
    return np.frombuffer(s.encode(), dtype="S1") == b"1"


def modes(geom, chi, mask, f0=1.0, k=6):
    """Resonances nearest f0: (frequency, Q) pairs from K v = w^2 (I + chi mask) v, PML frozen at f = 1."""
    M, _ = geom.vacuum(1.0)
    K = (M + ldos.OMEGA**2 * sp.identity(geom.n)).tocsc()
    b = np.ones(geom.n, complex)
    b[geom.idx] += chi * np.asarray(mask, float)
    lam = spla.eigs(K, k=k, M=sp.diags(b).tocsc(), sigma=(ldos.OMEGA * f0) ** 2, which="LM", return_eigenvectors=False)
    w = np.sqrt(lam)
    out = [(float(v.real / ldos.OMEGA), float(abs(v.real / (2 * v.imag))) if v.imag != 0 else float("inf")) for v in w]
    return sorted(out, key=lambda t: abs(t[0] - f0))


def best_mode(geom, chi, mask, f0=1.0, k=8, window=6e-3):
    """The resonance within f0 +- window with the largest eta at its frequency: dict(f, Q, eta)."""
    best = None
    for f, q in modes(geom, chi, mask, f0, k):
        if abs(f - f0) <= window and q > 20:
            e = geom.eta(chi, mask, f)
            if best is None or e > best["eta"]:
                best = dict(f=f, Q=q, eta=float(e))
    return best
