"""Matrix-free Newton step study (track 2): shared pieces.

Run under the sparse environment, one process at a time, niced and with pinned threads:

    OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 nice -n 10 completion/run.sh research/schur-lab/mf_<x>.py ...

Everything here works on the dense M saved by the dataset, so a preconditioned CG
iteration costs one dense product in the lab. The cost that counts for the real
method is the number of M v products (one M v is 0.14 of building M on one CPU
thread, 0.09 per vector in a batch of 8; research/schur-lab/README.md).
"""

from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

LAB = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, LAB)
import load  # noqa: E402

MFDIR = os.path.join(load.DATA, "mf")
os.makedirs(MFDIR, exist_ok=True)

# Cost of one M v and of one vector of a batched M V, in units of building M (bench_cost.py, one thread).
MV_OVER_BUILD = 0.14
MVB_OVER_BUILD = 0.09
FLOOR = 3e-11        # completion/cipm.py --refine-abs
REFINE_REL = 1e-3    # completion/cipm.py --refine-rel


class Sys:
    """One saved Newton system with M in memory and the scalars the tolerances need."""

    def __init__(self, size, it):
        self.s = load.System(size, it, mmap=False)
        self.size, self.it = size, self.s.it
        self.M = np.asarray(self.s.M)
        self.m = self.M.shape[0]
        self.nb = 1.0 + float(np.linalg.norm(self.s.ip.pr.b))
        top = self.s.meta["top"]
        self.pinf, self.mu, self.gap = top["pinf"], top["mu"], top["gap"]
        v = self.s.vecs
        self.rhs, self.rhs_pred, self.dy, self.dy_pred = v["rhs"], v["rhs_pred"], v["dy"], v["dy_pred"]
        self.roles = load.iterations(size)[self.it]
        self.r_direct = float(np.linalg.norm(self.rhs - self.M @ self.dy))
        self.r_direct_pred = float(np.linalg.norm(self.rhs_pred - self.M @ self.dy_pred))

    def targets(self, b):
        """Absolute residual norms ||r|| the named stopping rules ask for, for right side b."""
        nbb = float(np.linalg.norm(b))
        t = {f"rel{e}": 10.0 ** -e * nbb for e in (6, 8, 10)}
        t["ipm0.1"] = max(0.1 * self.pinf, FLOOR) * self.nb          # infeasibility keeps contracting
        t["ipm1e-3"] = max(REFINE_REL * self.pinf, FLOOR) * self.nb  # the solver's own refinement rule
        t["direct"] = max(self.r_direct if b is self.rhs else self.r_direct_pred, FLOOR * self.nb)
        t["op"] = min(max(0.1 * self.pinf, 1e-8) * self.nb, 1e-3 * nbb)   # the rule of the end-to-end runs (mf_solve.py)
        return t


def pcg(M, b, Pinv=None, targets=None, cap=3000, check_every=1):
    """Preconditioned CG from x = 0 for SPD M. Pinv(r) applies the preconditioner inverse.
    Records the first iteration whose TRUE residual meets each target (the recurrence residual drifts
    when cond(M) is large; a crossing is re-checked against b - M x and the recurrence is reset if it
    lied). Returns dict(iters={name: it or None}, hist=[recurrence ||r||], true_final, x)."""
    n = len(b)
    x = np.zeros(n)
    r = b.copy()
    z = Pinv(r) if Pinv else r.copy()
    p = z.copy()
    rz = r @ z
    names = list(targets) if targets else []
    need = {k: targets[k] for k in names}
    got = {k: None for k in names}
    hist = [float(np.linalg.norm(r))]
    best_true = hist[0]
    stale = 0
    for k in range(1, cap + 1):
        q = M @ p
        pq = p @ q
        if not pq > 0:
            break
        al = rz / pq
        x += al * p
        r -= al * q
        rn = float(np.linalg.norm(r))
        hist.append(rn)
        if names and rn <= max(need.values()) * 1.0 or (k % 200 == 0):
            rt = b - M @ x
            tn = float(np.linalg.norm(rt))
            if tn < best_true * 0.999:
                best_true, stale = tn, 0
            for nme in names:
                if got[nme] is None and tn <= need[nme]:
                    got[nme] = k
            r = rt                                   # reliable update: continue from the true residual
            rn = tn
            if all(got[nme] is not None for nme in names) and names:
                break
            stale += 1
            if stale > 300 or (tn <= min(need.values()) * 0.5 and not names):
                break
        z = Pinv(r) if Pinv else r
        rz2 = r @ z
        if not rz2 > 0:
            break
        p = z + (rz2 / rz) * p
        rz = rz2
    rt = b - M @ x
    return dict(iters=got, hist=hist, true_final=float(np.linalg.norm(rt)), x=x, k=len(hist) - 1)


# ---- preconditioners ----------------------------------------------------------------------

def jacobi(M):
    d = np.diag(M).copy()
    return lambda r: r / d


def patch_blocks(sysm, p):
    """Index lists of square p x p pixel patches: Re and Im rows of each patch together; t is its own block."""
    geo = load.geometry(sysm.size)
    xy = geo["xy"]
    N = len(xy)
    ij = np.asarray(xy, dtype=int)
    key = (ij[:, 0] // p) * (ij[:, 1].max() // p + 1) + ij[:, 1] // p
    out = []
    for kk in np.unique(key):
        pix = np.where(key == kk)[0]
        out.append(np.concatenate([pix, pix + N]))
    out.append(np.array([2 * N]))
    return out


def block_jacobi(M, blocks):
    facs = []
    for idx in blocks:
        B = M[np.ix_(idx, idx)]
        facs.append((idx, sla.cho_factor(B, lower=True, check_finite=False)))

    def apply(r):
        z = np.empty_like(r)
        for idx, f in facs:
            z[idx] = sla.cho_solve(f, r[idx], check_finite=False)
        return z

    return apply


def nystrom(apply_B, m, k, q=0, seed=0):
    """Randomized Nystrom of SPD B (given by products) with k sketch vectors and q power steps.
    Returns (U, lam) with B ~ U diag(lam) U^T, and the number of products used."""
    rng = np.random.default_rng(seed)
    Om = np.linalg.qr(rng.standard_normal((m, k)))[0]
    prods = 0
    Y = apply_B(Om)
    prods += k
    for _ in range(q):
        Om = np.linalg.qr(Y)[0]
        Y = apply_B(Om)
        prods += k
    nu = np.finfo(float).eps * np.linalg.norm(Y, 2)
    Yn = Y + nu * Om
    C = sla.cholesky(Om.T @ Yn, lower=False, check_finite=False)
    Bm = sla.solve_triangular(C, Yn.T, trans="T", lower=False, check_finite=False).T
    Uu, sv, _ = np.linalg.svd(Bm, full_matrices=False)
    lam = np.maximum(sv ** 2 - nu, 0.0)
    return Uu, lam, prods


def flatten_top(U, lam, k):
    """Preconditioner inverse that maps the captured top-k spectrum to its smallest captured value:
    P^-1 = U diag(lam_k / lam) U^T + (I - U U^T)."""
    Uk, lk = U[:, :k], lam[:k]
    s = lk[-1] / lk

    def apply(r):
        c = Uk.T @ r
        return r - Uk @ c + Uk @ (s * c)

    return apply


def compose(*stages):
    """Left-to-right product of symmetric scalings is not generally SPD; use only the forms built in the scripts."""
    raise NotImplementedError


def save(name, obj):
    with open(os.path.join(MFDIR, name), "w") as f:
        json.dump(obj, f, indent=1)


def cpu_s():
    return time.process_time()


def pcg_defl(M, b, Pinv=None, targets=None, cap=3000, Z=None, MZ=None, keep=0):
    """PCG that deflates the columns of Z (MZ = M Z): x0 = Z E^-1 Z^T b and every search direction is made
    M-orthogonal to Z (E = Z^T M Z). With keep > 0 it also returns up to `keep` of its own search directions
    (and M times them), the Krylov space a later solve with the same M can recycle. Costs one extra M v
    for x0 when Z is given. Same stopping logic and counts as pcg()."""
    n = len(b)
    names = list(targets)
    need = dict(targets)
    got = {k: None for k in names}
    extra = 0
    if Z is not None and Z.shape[1]:
        sc = np.linalg.norm(Z, axis=0)
        Zn, MZn = Z / sc, MZ / sc
        Uq, sq, Vqt = np.linalg.svd(Zn, full_matrices=False)       # drop directions that lost independence
        kk = sq > 1e-7 * sq[0]
        T = Vqt[kk].T / sq[kk]
        Zs, MZs = Uq[:, kk], MZn @ T
        E = Zs.T @ MZs
        E = 0.5 * (E + E.T)
        w, V = np.linalg.eigh(E)
        keepi = w > 1e-13 * w.max()
        V, w = V[:, keepi], w[keepi]
        Zs, MZs = Zs @ V, MZs @ V

        def proj(v):
            return Zs @ ((MZs.T @ v) / w)

        x = Zs @ ((Zs.T @ b) / w)
        r = b - M @ x
        extra = 1
    else:
        def proj(v):
            return 0.0
        x = np.zeros(n)
        r = b.copy()
    z = Pinv(r) if Pinv else r.copy()
    p = z - proj(z)
    rz = r @ z
    hist = [float(np.linalg.norm(r))]
    best_true = hist[0]
    stale = 0
    P, MP = [], []
    for k in range(1, cap + 1):
        q = M @ p
        pq = p @ q
        if not pq > 0:
            break
        if keep and len(P) < keep:
            P.append(p.copy())
            MP.append(q.copy())
        al = rz / pq
        x += al * p
        r -= al * q
        rn = float(np.linalg.norm(r))
        hist.append(rn)
        if rn <= max(need.values()) or (k % 200 == 0):
            rt = b - M @ x
            tn = float(np.linalg.norm(rt))
            if tn < best_true * 0.999:
                best_true, stale = tn, 0
            for nme in names:
                if got[nme] is None and tn <= need[nme]:
                    got[nme] = k + extra
            r = rt
            if all(got[nme] is not None for nme in names):
                break
            stale += 1
            if stale > 300:
                break
        z = Pinv(r) if Pinv else r
        rz2 = r @ z
        if not rz2 > 0:
            break
        p = z - proj(z) + (rz2 / rz) * p
        rz = rz2
    rt = b - M @ x
    out = dict(iters=got, hist=hist, true_final=float(np.linalg.norm(rt)), x=x, k=len(hist) - 1 + extra)
    if keep:
        out["P"] = np.array(P).T
        out["MP"] = np.array(MP).T
    return out
