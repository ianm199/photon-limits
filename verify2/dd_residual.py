"""A posteriori double-double residual of verify2's own block LDL^H witness.

Traversal follows sparse_kernels.residual_rowsums; no factorization or
assembly is done here. Error radii are propagated with outward arithmetic.
"""

import numpy as np
from numba import njit, prange

from dd_bounds import (abs1, add_up, mul_up, dd_add, cdd_add, cdd_mul,
                       environment_ok, environment_probes, check_fp_environment)
from sparse_kernels import block_herm_into


@njit
def block_acc(acc, err, A, B, berr):
    """acc += A B; A is exact, B has entrywise complex 1-norm radii berr."""
    for r in range(2):
        for c in range(2):
            e = 2 * r + c
            o = 4 * e
            for q in range(2):
                a, b = 4 * (2 * r + q), 4 * (2 * q + c)
                ph, pl, qh, ql, ep = cdd_mul(
                    A[a], A[a + 1], A[a + 2], A[a + 3],
                    B[b], B[b + 1], B[b + 2], B[b + 3])
                # This multiplication carries an earlier underflow loss
                # through the outer X factor, just like every other error.
                ep = add_up(ep, mul_up(abs1(A, a), berr[b // 4]))
                rh, rl, ih, il, ea = cdd_add(
                    acc[o], acc[o + 1], acc[o + 2], acc[o + 3], ph, pl, qh, ql)
                acc[o], acc[o + 1], acc[o + 2], acc[o + 3] = rh, rl, ih, il
                err[e] = add_up(err[e], add_up(ep, ea))


@njit(parallel=True)
def _rowsums(nn, Lp, Li, Lx, lnz, Xrp, Xrc, Xrq, D, Hcp, Hri, Hv, Hd,
             sigma, nchunks, probes):
    rows = np.zeros((nchunks, 2 * nn))
    rows_r = np.zeros((nchunks, 2 * nn))
    tmax = np.zeros(nchunks, np.int64)
    for ch in prange(nchunks):
        if not environment_ok(probes):
            rows[ch, :] = np.inf
            continue
        acc = np.zeros((nn, 16))
        err = np.zeros((nn, 4))
        T = np.zeros(nn, np.int64)
        mark = -np.ones(nn, np.int64)
        touched = np.zeros(nn, np.int64)
        v = np.zeros(16)
        ve = np.zeros(4)
        zero = np.zeros(4)
        xh = np.zeros(16)
        for j in range(ch, nn, nchunks):
            mark[j] = j
            touched[0] = j
            nt = 1
            T[j] = 3
            for e in range(4):
                o = 4 * e
                rh, rl, ih, il, er = cdd_add(
                    D[j, o], D[j, o + 1], D[j, o + 2], D[j, o + 3],
                    -Hd[j, o], -Hd[j, o + 1], -Hd[j, o + 2], -Hd[j, o + 3])
                acc[j, o], acc[j, o + 1], acc[j, o + 2], acc[j, o + 3] = rh, rl, ih, il
                err[j, e] = er
            for o in (0, 12):
                h, l, er = dd_add(acc[j, o], acc[j, o + 1], sigma, 0.0)
                acc[j, o], acc[j, o + 1] = h, l
                err[j, o // 4] = add_up(err[j, o // 4], er)

            # Unique strictly lower H entries, with no earlier contribution.
            for p in range(Hcp[j], Hcp[j + 1]):
                i = Hri[p]
                mark[i] = j
                touched[nt] = i
                nt += 1
                for t in range(16):
                    acc[i, t] = -Hv[p, t]
                for e in range(4):
                    err[i, e] = 0.0
                T[i] = 1

            # The unit diagonal of X supplies X_ij D_j.
            for p in range(Lp[j], Lp[j] + lnz[j]):
                i = Li[p]
                if mark[i] != j:
                    mark[i] = j
                    touched[nt] = i
                    nt += 1
                    for t in range(16):
                        acc[i, t] = 0.0
                    for e in range(4):
                        err[i, e] = 0.0
                    T[i] = 0
                block_acc(acc[i], err[i], Lx[p], D[j], zero)
                T[i] += 2

            for r in range(Xrp[j], Xrp[j + 1]):
                k, pjk = Xrc[r], Xrq[r]
                block_herm_into(xh, Lx[pjk], 0)
                for t in range(16):
                    v[t] = 0.0
                for e in range(4):
                    ve[e] = 0.0
                block_acc(v, ve, D[k], xh, zero)
                lo, hi = Lp[k], Lp[k] + lnz[k]
                while lo < hi:
                    mid = (lo + hi) // 2
                    if Li[mid] < j:
                        lo = mid + 1
                    else:
                        hi = mid
                for p in range(lo, Lp[k] + lnz[k]):
                    i = Li[p]
                    if mark[i] != j:
                        mark[i] = j
                        touched[nt] = i
                        nt += 1
                        for t in range(16):
                            acc[i, t] = 0.0
                        for e in range(4):
                            err[i, e] = 0.0
                        T[i] = 0
                    block_acc(acc[i], err[i], Lx[p], v, ve)
                    T[i] += 2

            for tt in range(nt):
                i = touched[tt]
                tmax[ch] = max(tmax[ch], T[i])
                for a in range(2):
                    for b in range(2):
                        e = 2 * a + b
                        rv = abs1(acc[i], 4 * e)
                        bound = add_up(rv, err[i, e])
                        rows[ch, 2 * i + a] = add_up(rows[ch, 2 * i + a], bound)
                        rows_r[ch, 2 * i + a] = add_up(rows_r[ch, 2 * i + a], rv)
                        if i != j:
                            rows[ch, 2 * j + b] = add_up(rows[ch, 2 * j + b], bound)
                            rows_r[ch, 2 * j + b] = add_up(rows_r[ch, 2 * j + b], rv)
    return rows, rows_r, tmax


def residual_rowsums(*args):
    check_fp_environment()
    rows, rows_r, tmax = _rowsums(*args, environment_probes())
    if not np.all(np.isfinite(rows)) or not np.all(np.isfinite(rows_r)):
        raise ValueError("non-finite residual bound or invalid worker FP environment")
    # Each chunk already has outward row sums. Reduce them outward too.
    total, computed = np.zeros(rows.shape[1]), np.zeros(rows.shape[1])
    for row, row_r in zip(rows, rows_r):
        total = np.nextafter(total + row, np.inf)
        computed = np.nextafter(computed + row_r, np.inf)
    if not np.all(np.isfinite(total)):
        raise ValueError("residual row sum overflow")
    check_fp_environment()
    return total, computed, tmax
