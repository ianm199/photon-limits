"""Numba kernels for verify2's sparse-ldos mode.

Matrices are stored by 2x2 blocks ("nodes"). A complex double-double number
is 4 binary64 values (re_hi, re_lo, im_hi, im_lo); a block is 16 values, entry
(r, c) at offset 4 (2 r + c).

Trusted: two_sum, two_prod, dd_add, dd_mul, cdd_mul, cdd_add, block_* and
residual_rowsums (README.md, "Sparse mode", has their error bounds). The
factorizations only produce a witness and are not trusted.
"""

import numpy as np
from numba import njit, prange

SPLIT = 134217729.0  # 2^27 + 1, Veltkamp splitting
U = 2.0 ** -53


# ---------------------------------------------------------------- error-free transformations

@njit(inline="always")
def two_sum(a, b):
    s = a + b
    bb = s - a
    e = (a - (s - bb)) + (b - bb)
    return s, e


@njit(inline="always")
def two_prod(a, b):
    p = a * b
    c = SPLIT * a
    ah = c - (c - a)
    al = a - ah
    c = SPLIT * b
    bh = c - (c - b)
    bl = b - bh
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl
    return p, e


@njit(inline="always")
def dd_add(ah, al, bh, bl):
    s, e = two_sum(ah, bh)
    f = e + (al + bl)
    return two_sum(s, f)


@njit(inline="always")
def dd_mul(ah, al, bh, bl):
    p, e = two_prod(ah, bh)
    f = e + (ah * bl + al * bh)
    return two_sum(p, f)


@njit(inline="always")
def cdd_mul(xrh, xrl, xih, xil, yrh, yrl, yih, yil):
    a, b = dd_mul(xrh, xrl, yrh, yrl)
    c, d = dd_mul(xih, xil, yih, yil)
    rh, rl = dd_add(a, b, -c, -d)
    a, b = dd_mul(xrh, xrl, yih, yil)
    c, d = dd_mul(xih, xil, yrh, yrl)
    ih, il = dd_add(a, b, c, d)
    return rh, rl, ih, il


@njit(inline="always")
def cdd_add(xrh, xrl, xih, xil, yrh, yrl, yih, yil):
    rh, rl = dd_add(xrh, xrl, yrh, yrl)
    ih, il = dd_add(xih, xil, yih, yil)
    return rh, rl, ih, il


# ---------------------------------------------------------------- 2x2 double-double blocks

@njit(inline="always")
def block_mul_acc(acc, ao, A, Ao, B, Bo, sign):
    """acc[ao:ao+16] += sign * A[Ao] @ B[Bo] (2x2 complex dd blocks)."""
    for r in range(2):
        for c in range(2):
            o = ao + 4 * (2 * r + c)
            for q in range(2):
                a = Ao + 4 * (2 * r + q)
                b = Bo + 4 * (2 * q + c)
                ph, pl, qh, ql = cdd_mul(A[a], A[a + 1], A[a + 2], A[a + 3],
                                         B[b], B[b + 1], B[b + 2], B[b + 3])
                if sign < 0:
                    ph, pl, qh, ql = -ph, -pl, -qh, -ql
                acc[o], acc[o + 1], acc[o + 2], acc[o + 3] = cdd_add(
                    acc[o], acc[o + 1], acc[o + 2], acc[o + 3], ph, pl, qh, ql)


@njit(inline="always")
def block_mul_acc_tracked(acc, Pm, A, Ao, B, Bo):
    """block_mul_acc with sign +1 that also adds |partial sum|_1 (hi parts) to
    Pm[e] before each addition into entry e, for the summation error bound."""
    for r in range(2):
        for c in range(2):
            e = 2 * r + c
            o = 4 * e
            for q in range(2):
                a = Ao + 4 * (2 * r + q)
                b = Bo + 4 * (2 * q + c)
                ph, pl, qh, ql = cdd_mul(A[a], A[a + 1], A[a + 2], A[a + 3],
                                         B[b], B[b + 1], B[b + 2], B[b + 3])
                Pm[e] += abs(acc[o]) + abs(acc[o + 2])
                acc[o], acc[o + 1], acc[o + 2], acc[o + 3] = cdd_add(
                    acc[o], acc[o + 1], acc[o + 2], acc[o + 3], ph, pl, qh, ql)


@njit(inline="always")
def block_herm_into(dst, B, Bo):
    """dst[0:16] = B[Bo]^H."""
    for r in range(2):
        for c in range(2):
            s = Bo + 4 * (2 * c + r)
            d = 4 * (2 * r + c)
            dst[d] = B[s]
            dst[d + 1] = B[s + 1]
            dst[d + 2] = -B[s + 2]
            dst[d + 3] = -B[s + 3]


@njit(inline="always", error_model="numpy")
def dd_div(ah, al, bh, bl):
    q1 = ah / bh
    ph, pl = dd_mul(q1, 0.0, bh, bl)
    rh, rl = dd_add(ah, al, -ph, -pl)
    q2 = rh / bh
    return two_sum(q1, q2)


@njit(error_model="numpy")
def herm_inverse(D, Do, out):
    """out[0:16] = inverse of the Hermitian 2x2 block D[Do] (lower triangle read)."""
    d11h, d11l = D[Do], D[Do + 1]
    d22h, d22l = D[Do + 12], D[Do + 13]
    rh, rl, ih, il = D[Do + 8], D[Do + 9], D[Do + 10], D[Do + 11]  # d21
    ah, al = dd_mul(d11h, d11l, d22h, d22l)
    bh, bl = dd_mul(rh, rl, rh, rl)
    ch, cl = dd_mul(ih, il, ih, il)
    bh, bl = dd_add(bh, bl, ch, cl)
    deth, detl = dd_add(ah, al, -bh, -bl)
    for k in range(16):
        out[k] = 0.0
    out[0], out[1] = dd_div(d22h, d22l, deth, detl)
    out[12], out[13] = dd_div(d11h, d11l, deth, detl)
    # (2,1) entry = -d21 / det, (1,2) = -conj(d21) / det
    out[8], out[9] = dd_div(-rh, -rl, deth, detl)
    out[10], out[11] = dd_div(-ih, -il, deth, detl)
    out[4], out[5] = out[8], out[9]
    out[6], out[7] = -out[10], -out[11]


# ---------------------------------------------------------------- symbolic analysis

@njit
def etree_counts(nn, Hrp, Hci):
    """Elimination tree and column counts of the block factor (Hrp/Hci: strictly lower rows)."""
    parent = -np.ones(nn, np.int64)
    flag = -np.ones(nn, np.int64)
    lnz = np.zeros(nn, np.int64)
    for k in range(nn):
        flag[k] = k
        for p in range(Hrp[k], Hrp[k + 1]):
            i = Hci[p]
            while flag[i] != k:
                if parent[i] == -1:
                    parent[i] = k
                lnz[i] += 1
                flag[i] = k
                i = parent[i]
    return parent, lnz


# ---------------------------------------------------------------- witness: double-double block LDL^H

@njit(error_model="numpy")
def factor_dd(nn, Hrp, Hci, Hv, Hd, sigma, parent, Lp, Li, Lx, D):
    """Up-looking block LDL^H of H - sigma I in double-double. Not trusted.

    Fills Li/Lx (columns of X, rows ascending) and D. Returns the number of
    stored blocks per column.
    """
    Y = np.zeros((nn, 16))
    Dinv = np.zeros((nn, 16))
    flag = -np.ones(nn, np.int64)
    pattern = np.zeros(nn, np.int64)
    lnz = np.zeros(nn, np.int64)
    z = np.zeros(16)
    xkj = np.zeros(16)
    zh = np.zeros(16)
    Dk = np.zeros(16)
    for k in range(nn):
        top = nn
        flag[k] = k
        for p in range(Hrp[k], Hrp[k + 1]):
            i = Hci[p]
            block_herm_into(zh, Hv[p], 0)
            for t in range(16):
                Y[i, t] = zh[t]
            ln = 0
            while flag[i] != k:
                pattern[ln] = i
                ln += 1
                flag[i] = k
                i = parent[i]
            while ln > 0:
                top -= 1
                ln -= 1
                pattern[top] = pattern[ln]
        for t in range(16):
            Dk[t] = Hd[k, t]
        Dk[0], Dk[1] = dd_add(Dk[0], Dk[1], -sigma, 0.0)
        Dk[12], Dk[13] = dd_add(Dk[12], Dk[13], -sigma, 0.0)
        for tt in range(top, nn):
            j = pattern[tt]
            for t in range(16):
                z[t] = Y[j, t]
                Y[j, t] = 0.0
            for p in range(Lp[j], Lp[j] + lnz[j]):
                i = Li[p]
                block_mul_acc(Y[i], 0, Lx[p], 0, z, 0, -1)
            # x_kj = z^H Dinv_j
            block_herm_into(zh, z, 0)
            for t in range(16):
                xkj[t] = 0.0
            block_mul_acc(xkj, 0, zh, 0, Dinv[j], 0, 1)
            block_mul_acc(Dk, 0, xkj, 0, z, 0, -1)
            q = Lp[j] + lnz[j]
            Li[q] = k
            for t in range(16):
                Lx[q, t] = xkj[t]
            lnz[j] += 1
        # D_k is Hermitian: keep d11, d22 real and d21; set d12 = conj(d21).
        Dk[2] = 0.0
        Dk[3] = 0.0
        Dk[14] = 0.0
        Dk[15] = 0.0
        Dk[4], Dk[5], Dk[6], Dk[7] = Dk[8], Dk[9], -Dk[10], -Dk[11]
        for t in range(16):
            D[k, t] = Dk[t]
        herm_inverse(D[k], 0, Dinv[k])
    return lnz


# ---------------------------------------------------------------- trusted: residual bound

@njit(inline="always")
def mod1(A, o):
    return abs(A[o]) + abs(A[o + 2])


@njit(parallel=True)
def residual_rowsums(nn, Lp, Li, Lx, lnz, Xrp, Xrc, Xrq, D, Hcp, Hri, Hv, Hd, sigma, nchunks):
    """Upper bounds on the row sums of |R|, R = X D X^H - (H - sigma I), exactly.

    X: unit block-lower (diagonal blocks I, not stored), columns Lp/Li/Lx with
    lnz[j] blocks each, rows ascending. Xrp/Xrc/Xrq: its rows (column index and
    position in Lx). H: strictly lower blocks by column (Hcp/Hri/Hv) and
    diagonal blocks Hd. Returns (rowsum[nchunks, 2 nn] of the bounds, the same for |computed R| alone,
    max terms per entry).
    Every (i, j) that receives a product or an H entry is visited, so every
    other entry of R is exactly 0.
    """
    rows = np.zeros((nchunks, 2 * nn))
    rows_r = np.zeros((nchunks, 2 * nn))
    tmax = np.zeros(nchunks, np.int64)
    wmax = np.zeros((nchunks, 2))
    u2 = U * U
    for ch in prange(nchunks):
        acc = np.zeros((nn, 16))
        W = np.zeros((nn, 4))
        Pm = np.zeros((nn, 4))
        T = np.zeros(nn, np.int64)
        mark = -np.ones(nn, np.int64)
        touched = np.zeros(nn, np.int64)
        v = np.zeros(16)
        V = np.zeros(4)
        xh = np.zeros(16)
        neg = np.zeros(16)
        for j in range(ch, nn, nchunks):
            nt = 0
            # diagonal block: D_j - H_jj + sigma I
            mark[j] = j
            touched[nt] = j
            nt += 1
            for t in range(16):
                acc[j, t] = D[j, t]
                neg[t] = -Hd[j, t]
            for e in range(4):
                W[j, e] = mod1(D[j], 4 * e) + mod1(Hd[j], 4 * e)
                Pm[j, e] = mod1(D[j], 4 * e)
            T[j] = 2
            for e in range(4):
                o = 4 * e
                acc[j, o], acc[j, o + 1], acc[j, o + 2], acc[j, o + 3] = cdd_add(
                    acc[j, o], acc[j, o + 1], acc[j, o + 2], acc[j, o + 3],
                    neg[o], neg[o + 1], neg[o + 2], neg[o + 3])
            for o in (0, 12):
                Pm[j, o // 4] += abs(acc[j, o]) + abs(acc[j, o + 2])
                acc[j, o], acc[j, o + 1] = dd_add(acc[j, o], acc[j, o + 1], sigma, 0.0)
            W[j, 0] += sigma
            W[j, 3] += sigma
            T[j] += 1
            # -H_ij below the diagonal
            for p in range(Hcp[j], Hcp[j + 1]):
                i = Hri[p]
                if mark[i] != j:
                    mark[i] = j
                    touched[nt] = i
                    nt += 1
                    for t in range(16):
                        acc[i, t] = 0.0
                    for e in range(4):
                        W[i, e] = 0.0
                        Pm[i, e] = 0.0
                    T[i] = 0
                for t in range(16):
                    neg[t] = -Hv[p, t]
                for e in range(4):
                    o = 4 * e
                    Pm[i, e] += abs(acc[i, o]) + abs(acc[i, o + 2])
                    acc[i, o], acc[i, o + 1], acc[i, o + 2], acc[i, o + 3] = cdd_add(
                        acc[i, o], acc[i, o + 1], acc[i, o + 2], acc[i, o + 3],
                        neg[o], neg[o + 1], neg[o + 2], neg[o + 3])
                    W[i, e] += mod1(Hv[p], o)
                T[i] += 1
            # k = j: X_ij D_j for the stored rows of column j
            for p in range(Lp[j], Lp[j] + lnz[j]):
                i = Li[p]
                if mark[i] != j:
                    mark[i] = j
                    touched[nt] = i
                    nt += 1
                    for t in range(16):
                        acc[i, t] = 0.0
                    for e in range(4):
                        W[i, e] = 0.0
                        Pm[i, e] = 0.0
                    T[i] = 0
                block_mul_acc_tracked(acc[i], Pm[i], Lx[p], 0, D[j], 0)
                for a in range(2):
                    for b in range(2):
                        s = 0.0
                        for q in range(2):
                            s += mod1(Lx[p], 4 * (2 * a + q)) * mod1(D[j], 4 * (2 * q + b))
                        W[i, 2 * a + b] += s
                T[i] += 2
            # k < j with X_jk stored: v = D_k X_jk^H, then X_ik v for rows i >= j of column k
            for r in range(Xrp[j], Xrp[j + 1]):
                k = Xrc[r]
                pjk = Xrq[r]
                block_herm_into(xh, Lx[pjk], 0)
                for t in range(16):
                    v[t] = 0.0
                block_mul_acc(v, 0, D[k], 0, xh, 0, 1)
                for q in range(2):
                    for b in range(2):
                        s = 0.0
                        for pp in range(2):
                            s += mod1(D[k], 4 * (2 * q + pp)) * mod1(Lx[pjk], 4 * (2 * b + pp))
                        V[2 * q + b] = s
                # rows of column k from j on (rows are ascending)
                lo = Lp[k]
                hi = Lp[k] + lnz[k]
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
                            W[i, e] = 0.0
                            Pm[i, e] = 0.0
                        T[i] = 0
                    block_mul_acc_tracked(acc[i], Pm[i], Lx[p], 0, v, 0)
                    for a in range(2):
                        for b in range(2):
                            s = 0.0
                            for q in range(2):
                                s += mod1(Lx[p], 4 * (2 * a + q)) * V[2 * q + b]
                            W[i, 2 * a + b] += s
                    T[i] += 2
            # bound every touched entry and add it to its row and, mirrored, to its column's row
            for tt in range(nt):
                i = touched[tt]
                Ti = T[i]
                if Ti > tmax[ch]:
                    tmax[ch] = Ti
                c_fac = 2.0 * u2 * (1.0 + 2.0 ** -30) * (1.0 + 4.0 * U)
                c_abs = Ti * 2.0 ** -1060
                for a in range(2):
                    for b in range(2):
                        e = 2 * a + b
                        o = 4 * e
                        rv = (abs(acc[i, o]) + abs(acc[i, o + 2])) * (1.0 + 4.0 * U)
                        if W[i, e] > wmax[ch, 0]:
                            wmax[ch, 0] = W[i, e]
                        if Pm[i, e] > wmax[ch, 1]:
                            wmax[ch, 1] = Pm[i, e]
                        bound = rv + c_fac * (43.0 * W[i, e] + 3.01 * Pm[i, e]) + c_abs
                        rows[ch, 2 * i + a] += bound
                        rows_r[ch, 2 * i + a] += rv
                        if i != j:
                            rows[ch, 2 * j + b] += bound
                            rows_r[ch, 2 * j + b] += rv
    return rows, rows_r, tmax, wmax
