"""verify2 sparse-ldos: re-prove a field-form LDOS bound, independently of certifier/.

Usage:
  verify2/env.sh python3 verify2/sparse_ldos.py --spec S.json --y Y [--out R.json] [--threads N]

Exit code 0 means certified, 2 means refused. README.md ("Sparse mode") has
the derivation and the guarantee.
"""

import argparse
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

U = 2.0 ** -53


def log(t0, msg):
    print(f"[{time.time() - t0:8.2f} s] {msg}", file=sys.stderr, flush=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def frac_up(x):
    f = float(x)
    if Fraction(f) < x:
        f = math.nextafter(f, math.inf)
    return f


def frac_down(x):
    f = float(x)
    if Fraction(f) > x:
        f = math.nextafter(f, -math.inf)
    return f


def read_y(path):
    if path.endswith(".npy"):
        y = np.load(path, allow_pickle=False)
        if y.dtype not in (np.float64, np.float32) or y.ndim != 1:
            raise ValueError("y must be a 1-D float64 or float32 .npy vector")
        return y.astype(np.float64)
    with open(path) as f:
        return np.array([float(t) for t in f.read().replace(",", " ").split()], np.float64)


class Refused(Exception):
    pass


# ---------------------------------------------------------------- instance

def load_spec(path):
    """Spec numbers are kept as decimal text; binary64 data is float(text), sense is exact."""
    with open(path) as f:
        spec = json.load(f, parse_float=str, parse_int=str)
    if spec.get("format") != "sparse-ldos-v1":
        raise Refused(f"format {spec.get('format')!r} is not sparse-ldos-v1")
    return spec


def f64(t):
    v = float(t)
    if not math.isfinite(v):
        raise Refused(f"non-finite value {t!r} in spec")
    return v


def arr(obj, n, what):
    re = np.array([f64(t) for t in obj["re"]])
    im = np.array([f64(t) for t in obj["im"]])
    if re.shape != (n,) or im.shape != (n,):
        raise Refused(f"{what} must have {n} entries")
    return re, im


def operator_m(g):
    """The PML Helmholtz operator M as binary64 values, in the spec's operation order.

    Returns the diagonal and the four neighbor coefficients (complex), each
    (nx, ny); a missing neighbor has coefficient 0 and is not used.
    """
    nx, ny = int(g["nx"]), int(g["ny"])
    inv_h2, w2 = f64(g["inv_h2"]), f64(g["omega_sq"])

    def axis(n, key):
        pr, pi = arr(g[f"inv_s_{key}_int"], n, f"inv_s_{key}_int")
        qr, qi = arr(g[f"inv_s_{key}_half"], n, f"inv_s_{key}_half")
        cpr = pr * qr - pi * qi
        cpi = pr * qi + pi * qr
        cmr = np.zeros(n)
        cmi = np.zeros(n)
        cmr[1:] = pr[1:] * qr[:-1] - pi[1:] * qi[:-1]
        cmi[1:] = pr[1:] * qi[:-1] + pi[1:] * qr[:-1]
        return cpr, cpi, cmr, cmi

    xpr, xpi, xmr, xmi = axis(nx, "x")
    ypr, ypi, ymr, ymi = axis(ny, "y")
    X = lambda a: a[:, None] * np.ones((1, ny))
    Y = lambda a: np.ones((nx, 1)) * a[None, :]
    with np.errstate(all="raise"):
        sxr = X(xpr) + X(xmr)
        sxi = X(xpi) + X(xmi)
        syr = Y(ypr) + Y(ymr)
        syi = Y(ypi) + Y(ymi)
        dr = (sxr + syr) * inv_h2 - w2
        di = (sxi + syi) * inv_h2
        east = -(X(xpr) * inv_h2) - 1j * (X(xpi) * inv_h2)   # (ix, iy) -> (ix + 1, iy)
        west = -(X(xmr) * inv_h2) - 1j * (X(xmi) * inv_h2)   # (ix, iy) -> (ix - 1, iy)
        north = -(Y(ypr) * inv_h2) - 1j * (Y(ypi) * inv_h2)  # (ix, iy) -> (ix, iy + 1)
        south = -(Y(ymr) * inv_h2) - 1j * (Y(ymi) * inv_h2)  # (ix, iy) -> (ix, iy - 1)
    for a in (dr, di, east, west, north, south):
        if not np.all(np.isfinite(a)):
            raise Refused("operator overflow")
    return nx, ny, dr + 1j * di, east, west, north, south, w2


def exact_dd(x):
    """Binary64 pair (hi, lo) for a Fraction x and a bound on |x - hi - lo|."""
    hi = float(x)
    lo = float(x - Fraction(hi))
    return hi, lo, abs(lo) * U + 2.0 ** -1074


def pixel_entries(spec, y, N, t0):
    """Exact F entries per pixel, rounded to double-double with error bounds."""
    chi_r, chi_i = Fraction(f64(spec["chi"]["re"])), Fraction(f64(spec["chi"]["im"]))
    den = chi_r * chi_r + chi_i * chi_i
    if den == 0:
        raise Refused("chi = 0")
    icr, ici = chi_r / den, -chi_i / den
    nm = spec["normalization"]
    wre, wim = Fraction(f64(nm["w_re"])), Fraction(f64(nm["w_im"]))
    kappa = Fraction(f64(nm["kappa"]))
    rho = Fraction(f64(spec["rho_vac"]))
    if rho <= 0:
        raise Refused("rho_vac must be positive")
    Er, Ei = arr(spec["incident_field"], N, "incident_field")
    ym = Fraction(float(y[2 * N]))
    ymr, ymi = ym * wre, ym * wim
    out = np.zeros((N, 5, 3))  # [dP, Fpu.re, Fpu.im, Fsp.re, Fsp.im] x (hi, lo, err)
    for j in range(N):
        a = Fraction(float(y[2 * j])) - ymr
        b = Fraction(float(y[2 * j + 1])) - ymi
        er, ei = Fraction(Er[j]), Fraction(Ei[j])
        vals = (a * icr + b * ici,      # (P_j, P_j)
                -a / 2, b / 2,          # (P_j, u at pixel j) = -gamma_j / 2
                -(a * er + b * ei) / 2,  # (s, P_j) = -conj(gamma_j E_j) / 2
                (a * ei - b * er) / 2)
        for t, x in enumerate(vals):
            out[j, t] = exact_dd(x)
    s_u = exact_dd(1 / (4 * rho))   # (s, u at the source) = 1 / (4 rho_vac)
    s_s = exact_dd(ym * kappa)      # (s, s) = y_m kappa
    return out, s_u, s_s, kappa * ym


# ---------------------------------------------------------------- ordering

def nested_dissection(nx, ny):
    order = []
    stack = [(0, nx, 0, ny, False)]
    while stack:
        x0, x1, y0, y1, emit = stack.pop()
        w, h = x1 - x0, y1 - y0
        if w <= 0 or h <= 0:
            continue
        if emit or w * h <= 16 or w <= 2 or h <= 2:
            for ix in range(x0, x1):
                for iy in range(y0, y1):
                    order.append(ix * ny + iy)
            continue
        if w >= h:
            m = x0 + w // 2
            stack += [(m, m + 1, y0, y1, True), (m + 1, x1, y0, y1, False), (x0, m, y0, y1, False)]
        else:
            m = y0 + h // 2
            stack += [(x0, x1, m, m + 1, True), (x0, x1, m + 1, y1, False), (x0, x1, y0, m, False)]
    return np.array(order, np.int64)


# ---------------------------------------------------------------- the proof

def prove(spec_path, y_path, threads, t0, u_offset=-2, lam_offset=6, return_matrix=False, sigma_fraction=0.5, beta=0.0, delay_tol=1e-5, delay_rounds=4, residual="legacy"):
    import numba
    from sparse_kernels import etree_counts, factor_dd, residual_rowsums
    from dd_bounds import check_fp_environment
    try:
        check_fp_environment()
    except ValueError as e:
        raise Refused(str(e)) from e
    if residual not in ("legacy", "dd"):
        raise Refused(f"unknown residual method {residual!r}")
    numba.set_num_threads(threads)

    spec = load_spec(spec_path)
    y = read_y(y_path)
    if not np.all(np.isfinite(y)):
        raise Refused("y has non-finite entries")
    nx, ny, Md, Me, Mw, Mn, Ms, w2 = operator_m(spec["grid"])
    des = spec["design"]
    x0, y0, lx, ly = (int(des[k]) for k in ("x0", "y0", "lx", "ly"))
    if not (0 <= x0 and x0 + lx <= nx and 0 <= y0 and y0 + ly <= ny and lx > 0 and ly > 0):
        raise Refused("design square outside the grid")
    sx, sy = int(spec["source"]["ix"]), int(spec["source"]["iy"])
    if not (0 <= sx < nx and 0 <= sy < ny) or (x0 <= sx < x0 + lx and y0 <= sy < y0 + ly):
        raise Refused("source outside the grid or inside the design square")
    N = lx * ly
    Ng = nx * ny
    if y.shape != (2 * N + 1,):
        raise Refused(f"y has {y.shape[0]} entries, expected 2N + 1 = {2 * N + 1}")
    if "identity_direction_index" in spec and int(spec["identity_direction_index"]) != 2 * N + 1:
        raise Refused("identity_direction_index must be 2N + 1")
    pix_grid = np.array([(x0 + k // ly) * ny + (y0 + k % ly) for k in range(N)], np.int64)
    src = sx * ny + sy
    log(t0, f"grid {nx} x {ny}, {N} pixels, n = {Ng + N + 1}, constraints {Ng}")

    pe, s_u, s_s, obj_exact = pixel_entries(spec, y, N, t0)
    log(t0, "exact F entries")

    # Variables live in slots; slot 2 k + t is position t of node k, and nodes
    # are eliminated in order: node (u_g, lambda_g) per grid point, node
    # (P_j, pad) just before it, node (s, pad) last. Grid points follow
    # geometric nested dissection. A pad slot holds 1 on the
    # diagonal and nothing else, so it adds one eigenvalue 1.
    gorder = nested_dissection(nx, ny)
    pix_of_grid = -np.ones(Ng, np.int64)
    pix_of_grid[pix_grid] = np.arange(N)
    su = np.empty(Ng, np.int64)
    sl = np.empty(Ng, np.int64)
    sP = np.empty(N, np.int64)
    pads = []
    where_node = []  # (kind, index) per node, for diagnostics
    nn = 0
    for g in gorder:
        j = pix_of_grid[g]
        if j >= 0:
            sP[j] = 2 * nn
            pads.append(2 * nn + 1)
            where_node.append(("pixel", int(j)))
            nn += 1
        su[g], sl[g] = 2 * nn, 2 * nn + 1
        where_node.append(("grid", int(g)))
        nn += 1
    ss = 2 * nn
    pads.append(2 * nn + 1)
    where_node.append(("s", 0))
    nn += 1
    pads = np.array(pads, np.int64)
    nsl = 2 * nn

    # Scalar entries of S = [[F, L^H], [L, 0]] in the lower triangle, as
    # (row node, row position, col node, col position, hi_re, lo_re, hi_im, lo_im, err).
    ent = []

    def add(r, c, vr, vrl, vi, vil, err):
        r, c = np.broadcast_to(r, np.shape(vr)), np.broadcast_to(c, np.shape(vr))
        up = r < c  # store S[c, r] = conj(S[r, c]) instead
        rr, cc = np.where(up, c, r), np.where(up, r, c)
        sg = np.where(up, -1.0, 1.0)
        ent.append(np.column_stack([rr // 2, rr % 2, cc // 2, cc % 2,
                                    np.broadcast_to(vr, rr.shape), np.broadcast_to(vrl, rr.shape),
                                    sg * vi, sg * np.broadcast_to(vil, rr.shape), np.broadcast_to(err, rr.shape)]).astype(float))

    gx, gy = np.divmod(np.arange(Ng), ny)
    for coef, dx, dy in ((Me, 1, 0), (Mw, -1, 0), (Mn, 0, 1), (Ms, 0, -1)):
        ok = (gx + dx >= 0) & (gx + dx < nx) & (gy + dy >= 0) & (gy + dy < ny)
        r = np.nonzero(ok)[0]
        c = (gx[r] + dx) * ny + (gy[r] + dy)
        val = coef.reshape(-1)[r]
        add(sl[r], su[c], val.real, 0.0, val.imag, 0.0, 0.0)       # S(lambda_r, u_c) = L[r, c] = M[r, c]
    md = Md.reshape(-1)
    add(sl, su, md.real, 0.0, md.imag, 0.0, 0.0)
    add(sP, sP, pe[:, 0, 0], pe[:, 0, 1], 0.0, 0.0, pe[:, 0, 2])      # (P_j, P_j)
    add(sP, su[pix_grid], pe[:, 1, 0], pe[:, 1, 1], pe[:, 2, 0], pe[:, 2, 1], pe[:, 1, 2] + pe[:, 2, 2])  # -gamma_j / 2
    add(sl[pix_grid], sP, np.full(N, -w2), 0.0, 0.0, 0.0, 0.0)       # S(lambda_g, P_j) = L[g, P_j] = -omega^2
    add(np.full(N, ss), sP, pe[:, 3, 0], pe[:, 3, 1], pe[:, 4, 0], pe[:, 4, 1], pe[:, 3, 2] + pe[:, 4, 2])  # -conj(gamma_j E_j) / 2
    add(np.array([ss]), np.array([su[src]]), np.array([s_u[0]]), s_u[1], 0.0, 0.0, s_u[2])   # 1 / (4 rho_vac)
    add(np.array([ss]), np.array([ss]), np.array([s_s[0]]), s_s[1], 0.0, 0.0, s_s[2])          # y_m kappa
    add(pads, pads, np.ones(len(pads)), 0.0, 0.0, 0.0, 0.0)
    E = np.vstack(ent)
    del ent
    ri = E[:, 0].astype(np.int64) * 2 + E[:, 1].astype(np.int64)
    ci = E[:, 2].astype(np.int64) * 2 + E[:, 3].astype(np.int64)
    mag = np.abs(E[:, 4]) + np.abs(E[:, 6])
    log(t0, f"{len(E)} scalar entries in the lower triangle, {nn} nodes")

    # Equilibration by powers of two (any choice is exact and keeps the inertia).
    # F and L are balanced separately: Ruiz on F's own entries sets P, s and u
    # at the pixels and source; other u take the median u exponent; then each
    # lambda row of L is scaled to a maximum of about 1. Balancing the whole
    # saddle matrix at once lets L's entries (about 1e4) swamp F's (about 1e-4)
    # and leaves a positive eigenvalue near 1e-13.
    lam = np.zeros(nsl, bool)
    lam[sl] = True
    pad = np.zeros(nsl, bool)
    pad[pads] = True
    Lm = lam[ri] | lam[ci]
    Fm = ~Lm & ~pad[ri] & (mag > 0)
    ex = np.zeros(nsl)
    for _ in range(12):
        sc = mag[Fm] * np.exp2(ex[ri[Fm]] + ex[ci[Fm]])
        rmax = np.zeros(nsl)
        np.maximum.at(rmax, ri[Fm], sc)
        np.maximum.at(rmax, ci[Fm], sc)
        step = np.where(rmax > 0, -np.round(np.log2(np.where(rmax > 0, rmax, 1)) / 2), 0)
        if not np.any(step):
            break
        ex += step
    touched_u = np.zeros(nsl, bool)
    touched_u[ri[Fm]] = True
    touched_u[ci[Fm]] = True
    uslots = su
    tu = uslots[touched_u[uslots]]
    ex[uslots[~touched_u[uslots]]] = np.median(ex[tu]) if len(tu) else 0
    lrow = np.where(lam[ri], ri, ci)[Lm]
    lcol = np.where(lam[ri], ci, ri)[Lm]
    lmax = np.zeros(nsl)
    np.maximum.at(lmax, lrow, mag[Lm] * np.exp2(ex[lcol]))
    ex[lam] = -np.round(np.log2(lmax[lam]))
    # Then u down by 2^2 and lambda up by 2^6: this raises the smallest positive
    # eigenvalue, set by three near-null modes of M, from about 1e-12 to 1e-9
    # (0.5λ) and 1e-7 (2λ, 4λ). README.md, "Scaling", has the measurements.
    ex[su] += u_offset
    ex[sl] += lam_offset
    q = np.exp2(ex)
    def med(sl):
        return f"{np.median(ex[sl]):+.0f} [{ex[sl].min():+.0f}, {ex[sl].max():+.0f}]"
    log(t0, f"scale exponents u {med(su)}, lambda {med(sl)}, P {med(sP)}, s {ex[ss]:+.0f}")
    f = q[ri] * q[ci]
    if return_matrix:
        return dict(ri=ri, ci=ci, val=(E[:, 4] + E[:, 5] + 1j * (E[:, 6] + E[:, 7])) * f, nsl=nsl,
                    slots=dict(u=su, lam=sl, P=sP, s=ss), ex=ex)
    Es = E.copy()
    for col in (4, 5, 6, 7, 8):
        Es[:, col] = E[:, col] * f
    # Scaling by a power of two is exact when undoing it gives the value back.
    for col in (4, 5, 6, 7):
        if not np.array_equal(Es[:, col] / f, E[:, col]) or np.any(np.abs(Es[:, col]) > 2.0 ** 500):
            raise Refused("equilibration is not exact on some entry")
    if beta:
        E, Es = add_congruence(E, Es, beta, su, sl, sP, pix_grid, nsl)
        ri = E[:, 0].astype(np.int64) * 2 + E[:, 1].astype(np.int64)
        ci = E[:, 2].astype(np.int64) * 2 + E[:, 3].astype(np.int64)
        log(t0, f"congruence with beta = {beta}: {len(E)} scalar entries")
    # ||S' - S~'||_2 <= max row sum of the entry errors (each lower entry counts for its row and column).
    rs = np.zeros(nsl)
    np.add.at(rs, ri, Es[:, 8])
    off = ri != ci
    np.add.at(rs, ci[off], Es[off, 8])
    assembly = float(rs.max()) * (1 + 2.0 ** -26)
    log(t0, f"equilibrated; assembly error bound {assembly:.3e}")

    # Blocks: diagonal Hd[node], strictly lower (row node, col node) -> 16 values.
    bn_r = E[:, 0].astype(np.int64)
    bn_c = E[:, 2].astype(np.int64)
    e_off = 4 * (2 * E[:, 1].astype(np.int64) + E[:, 3].astype(np.int64))
    Hd = np.zeros((nn, 16))
    dg = bn_r == bn_c
    # A diagonal block's lower entries also fill its (0, 1) entry by Hermitian symmetry.
    for t, col in enumerate((4, 5, 6, 7)):
        np.add.at(Hd, (bn_r[dg], e_off[dg] + t), Es[dg, col])
    d10 = dg & (E[:, 1] == 1) & (E[:, 3] == 0)
    for t, col, sgn in ((0, 4, 1), (1, 5, 1), (2, 6, -1), (3, 7, -1)):
        np.add.at(Hd, (bn_r[d10], 4 + t), sgn * Es[d10, col])
    lo_ = ~dg
    key = bn_r[lo_] * nn + bn_c[lo_]
    uk, inv = np.unique(key, return_inverse=True)
    Hv = np.zeros((len(uk), 16))
    for t, col in enumerate((4, 5, 6, 7)):
        np.add.at(Hv, (inv, e_off[lo_] + t), Es[lo_, col])
    br, bc = uk // nn, uk % nn
    # every block entry received at most one scalar entry, so the sums above are copies
    cnt = np.zeros((len(uk), 4), np.int64)
    np.add.at(cnt, (inv, e_off[lo_] // 4), 1)
    if cnt.max(initial=0) > 1 or np.bincount(bn_r[dg] * 4 + e_off[dg] // 4, minlength=4 * nn).max() > 1:
        raise Refused("internal: a block entry was assembled twice")
    del E, Es
    for A in (Hd, Hv):
        h, l = A[:, 0::2], A[:, 1::2]
        if np.any(np.abs(l) > U * np.abs(h)):
            raise Refused("internal: an assembled double-double is not normalized")
    m_c = Ng

    def structure(order):
        """Block structure with the nodes renumbered: order[i] is eliminated i-th."""
        perm = np.empty(nn, np.int64)
        perm[order] = np.arange(nn)
        r, c = perm[br], perm[bc]
        flip = r < c
        V = Hv.copy()
        V[flip] = herm_blocks(Hv[flip])
        rr, cc = np.where(flip, c, r), np.where(flip, r, c)
        st = dict(Hd=Hd[order])
        st["Hrp"] = np.concatenate([[0], np.cumsum(np.bincount(rr, minlength=nn))])
        ro = np.lexsort((cc, rr))
        st["Hci"], st["Hv_rows"] = cc[ro], V[ro]
        st["Hcp"] = np.concatenate([[0], np.cumsum(np.bincount(cc, minlength=nn))])
        co = np.lexsort((rr, cc))
        st["Hri"], st["Hv_cols"] = rr[co], V[co]
        st["parent"], st["lnz"] = etree_counts(nn, st["Hrp"], st["Hci"])
        st["Lp"] = np.concatenate([[0], np.cumsum(st["lnz"])])
        st["nnzL"] = int(st["Lp"][-1])
        return st

    order = np.arange(nn)
    st = structure(order)
    log(t0, f"{nn} nodes, {len(uk)} lower blocks, factor {st['nnzL']} blocks")

    # Choose sigma from a shift-invert Lanczos estimate of the smallest positive
    # eigenvalue of S' (SuperLU with pivoting). Only chooses sigma; never evidence.
    est = smallest_positive_eigenvalue(st["Hrp"], st["Hci"], st["Hv_rows"], st["Hd"], nn)
    if not est or not est > 0:
        raise Refused("no positive eigenvalue estimate near zero")
    sigma = est * sigma_fraction
    tried = [(est, None)]
    log(t0, f"smallest positive eigenvalue estimate {est:.4e}; witness shift {sigma:.4e}")

    # Delayed pivots: the double-double factorization at sigma finds pivot
    # blocks with an eigenvalue below delay_tol; those nodes move to the end
    # (before s) and the ordering is rebuilt. The last factorization is the
    # witness. Binary64 misses these pivots: at 5λ it put the smallest above
    # 1e-6 where double-double gives 3.5e-7. Only chooses the ordering.
    delayed = []
    for rnd in range(delay_rounds + 1):
        Li = np.zeros(st["nnzL"], np.int64)
        Lx = np.zeros((st["nnzL"], 16))
        D = np.zeros((nn, 16))
        lnz2 = factor_dd(nn, st["Hrp"], st["Hci"], st["Hv_rows"], st["Hd"], sigma, st["parent"], st["Lp"], Li, Lx, D)
        minabs = pivot_min_eigenvalues(D)
        hist = {f"<1e-{k}": int(np.sum(minabs < 10.0 ** -k)) for k in (4, 5, 6, 7, 8)}
        log(t0, f"pivot scan {rnd}: smallest {minabs[:-1].min():.2e} at {where_node[order[int(np.argmin(minabs[:-1]))]]}, "
                f"{hist}, factor {st['nnzL']} blocks, {len(delayed)} nodes delayed")
        bad = order[np.nonzero(minabs < delay_tol)[0]]
        bad = bad[bad != nn - 1]
        if rnd == delay_rounds or len(bad) == 0:
            break
        delayed = list(dict.fromkeys(delayed + [int(x) for x in bad]))
        dset = set(delayed)
        order = np.array([k for k in order if k not in dset and k != nn - 1] + delayed + [nn - 1], np.int64)
        st = structure(order)
    where_node = [where_node[k] for k in order]
    Hrp, Hci, Hv_rows, Hd = st["Hrp"], st["Hci"], st["Hv_rows"], st["Hd"]
    Hcp, Hri, Hv_cols = st["Hcp"], st["Hri"], st["Hv_cols"]
    parent, lnz, Lp, nnzL = st["parent"], st["lnz"], st["Lp"], st["nnzL"]
    tried.append(("delayed", len(delayed)))
    witness = (sigma, Li, Lx, D, lnz2)

    attempts = []
    for attempt in range(3):
        if witness is not None and witness[0] == sigma:
            _, Li, Lx, D, lnz2 = witness
        else:
            Li = np.zeros(nnzL, np.int64)
            Lx = np.zeros((nnzL, 16))
            D = np.zeros((nn, 16))
            lnz2 = factor_dd(nn, Hrp, Hci, Hv_rows, Hd, sigma, parent, Lp, Li, Lx, D)
        witness = None
        log(t0, f"double-double witness at sigma = {sigma:.4e}")
        for A in (Lx, D):
            if not np.all(np.isfinite(A)):
                raise Refused("witness has non-finite entries")
            h, l = A[:, 0::2], A[:, 1::2]
            if np.any(np.abs(l) > U * np.abs(h)) or np.any(np.abs(h) > 2.0 ** 500):
                raise Refused("witness entries are not normalized double-doubles below 2^500")
        neg = exact_negatives(D)
        rec = {"sigma": sigma, "negative_eigenvalues_of_D": neg, "allowed": m_c}
        lam_small = pivot_min_eigenvalues(D)
        ksm = int(np.argmin(lam_small))
        xmax = np.abs(Lx[:, 0::2]).max(axis=1)
        kx = int(np.argmax(xmax)) if len(xmax) else 0
        kinds = {0: "grid", 1: "pixel", 2: "s"}
        def where(node):
            k, i = where_node[node]
            return f"{k} ({i // ny}, {i % ny})" if k in ("grid", "lambda") else f"{k} {i}"
        dmax = np.abs(D[:, 0::2]).max(axis=1)
        kd = int(np.argmax(dmax))
        rec["growth"] = {"max_abs_X": float(xmax.max()) if len(xmax) else 0.0,
                         "max_abs_D": float(dmax[kd]), "max_abs_D_at": where(kd),
                         "max_abs_X_at": f"row {where(int(Li[kx]))}, column {where(int(np.searchsorted(Lp, kx, side='right') - 1))}",
                         "smallest_pivot_eigenvalue": float(lam_small[ksm]), "at": where(ksm),
                         "pivots_below_1e-6": int(np.sum(lam_small < 1e-6))}
        log(t0, f"growth {rec['growth']}")
        attempts.append(rec)
        if neg > m_c:
            log(t0, f"witness pivots have {neg} > {m_c} negative eigenvalues; sigma / 4")
            sigma /= 4
            continue
        # X must be unit block-lower in node order with ascending rows per column;
        # the residual reads exactly these stored blocks.
        if not np.array_equal(lnz2, lnz):
            raise Refused("witness columns do not match the symbolic counts")
        cols = np.repeat(np.arange(nn), lnz2)
        pos = np.arange(nnzL)
        rows = Li[pos]
        if np.any(rows <= cols) or np.any((np.diff(rows) <= 0) & (np.diff(cols) == 0)):
            raise Refused("witness X is not strictly lower with ascending rows")
        o2 = np.lexsort((cols, rows))
        Xrp = np.zeros(nn + 1, np.int64)
        np.add.at(Xrp, rows + 1, 1)
        Xrp = np.cumsum(Xrp)
        Xrc = cols[o2]
        Xrq = pos[o2]
        nch = max(1, threads)
        args = (nn, Lp, Li, Lx, lnz2, Xrp, Xrc, Xrq, D, Hcp, Hri, Hv_cols, Hd, sigma, nch)
        residual_t0 = time.time()
        if residual == "dd":
            from dd_residual import residual_rowsums as bounded_residual
            try:
                rsum, rr, tmax = bounded_residual(*args)
            except (ValueError, OverflowError) as e:
                raise Refused(str(e)) from e
            resid = float(rsum.max())
        else:
            rowsums, rowsums_r, tmax, wmax = residual_rowsums(*args)
            if int(tmax.max()) >= 2 ** 20:
                raise Refused("too many terms per residual entry for the rounding factors used")
            rsum = rowsums.sum(axis=0)
            resid = float(rsum.max()) * (1 + 2.0 ** -26)
            rr = rowsums_r.sum(axis=0)
            rec.update(max_term_magnitude_W=float(wmax[:, 0].max()), max_partial_sums_P=float(wmax[:, 1].max()))
        worst = int(np.argmax(rsum))
        rec.update(residual_method=residual, residual_wall_s=round(time.time() - residual_t0, 3),
                   worst_row={"node_kind": where_node[worst // 2][0], "slot": worst % 2,
                              "computed_residual_part": float(rr[worst]),
                              "rounding_part": float(rsum[worst] - rr[worst])},
                   max_computed_residual_rowsum=float(rr.max()))
        try:
            check_fp_environment()
        except ValueError as e:
            raise Refused(str(e)) from e
        total = Fraction(assembly) + Fraction(resid)
        rec.update(residual_bound=resid, assembly_bound=assembly, error_bound=frac_up(total),
                   proven=Fraction(sigma) > total, max_terms_per_entry=int(tmax.max()))
        log(t0, f"residual bound {resid:.3e}, assembly {assembly:.3e}, sigma {sigma:.3e}: "
                f"{'proven' if rec['proven'] else 'not proven'}")
        if rec["proven"]:
            return dict(spec=spec, obj=obj_exact, N=N, Ng=Ng, nn=nn, nnzL=nnzL, nlower=len(uk),
                        attempts=attempts, sigma=sigma, tried=tried)
        break
    raise Refused(f"no proof: {attempts[-1]}")


def herm_blocks(B):
    """Conjugate transpose of each 2x2 complex double-double block (rows of 16)."""
    out = np.empty_like(B)
    for r in range(2):
        for c in range(2):
            d, o = 4 * (2 * r + c), 4 * (2 * c + r)
            out[:, d], out[:, d + 1] = B[:, o], B[:, o + 1]
            out[:, d + 2], out[:, d + 3] = -B[:, o + 2], -B[:, o + 3]
    return out


def two_sum_np(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def add_congruence(E, Es, beta, su, sl, sP, pix_grid, nsl):
    """S'_beta = T^H S' T with T = [[I, 0], [beta E, I]], E selecting u: adds
    beta (E^H L' + L'^H E) to the F block, exactly. Same inertia as S'.

    New entries: (u_a, u_b) = beta (L'[a, b] + conj(L'[b, a])) for every M
    coupling, and beta L'[g, P_j] added to (u_g, P_j).
    """
    ri = Es[:, 0].astype(np.int64) * 2 + Es[:, 1].astype(np.int64)
    ci = Es[:, 2].astype(np.int64) * 2 + Es[:, 3].astype(np.int64)
    gl = -np.ones(nsl, np.int64)   # grid index of a lambda slot
    gu = -np.ones(nsl, np.int64)   # grid index of a u slot
    gl[sl] = np.arange(len(sl))
    gu[su] = np.arange(len(su))
    pj = -np.ones(nsl, np.int64)
    pj[sP] = np.arange(len(sP))
    # L'[a, b] = S'[lambda_a, u_b]: stored as (lambda_a, u_b) = v or (u_b, lambda_a) = conj(v)
    f1 = (gl[ri] >= 0) & (gu[ci] >= 0)
    f2 = (gu[ri] >= 0) & (gl[ci] >= 0)
    a = np.concatenate([gl[ri[f1]], gl[ci[f2]]])
    b = np.concatenate([gu[ci[f1]], gu[ri[f2]]])
    lre = np.concatenate([Es[f1, 4], Es[f2, 4]])
    lim = np.concatenate([Es[f1, 6], -Es[f2, 6]])
    if np.any(np.concatenate([Es[f1, 5], Es[f1, 7], Es[f2, 5], Es[f2, 7]]) != 0):
        raise Refused("internal: L' entries must be binary64")
    n = len(su)
    key = a * n + b
    o = np.argsort(key)
    key, a, b, lre, lim = key[o], a[o], b[o], lre[o], lim[o]
    hi = su[a] >= su[b]
    A, B = a[hi], b[hi]
    pos = np.searchsorted(key, B * n + A)
    if np.any(pos >= len(key)) or np.any(key[np.minimum(pos, len(key) - 1)] != B * n + A):
        raise Refused("internal: M pattern is not symmetric")
    rh, rl = two_sum_np(lre[hi], lre[pos])     # S'_beta[u_A, u_B] = beta (L'[A, B] + conj(L'[B, A]))
    ih, il = two_sum_np(lim[hi], -lim[pos])
    ih[A == B], il[A == B] = 0.0, 0.0
    rA, rB = su[A], su[B]
    rows = np.column_stack([rA // 2, rA % 2, rB // 2, rB % 2,
                            beta * rh, beta * rl, beta * ih, beta * il, np.zeros(len(A))])
    # (u_g, P_j) += beta L'[g, P_j]; L'[g, P_j] = S'[lambda_g, P_j]
    lgp = {}
    for k in np.nonzero(((gl[ri] >= 0) & (pj[ci] >= 0)) | ((pj[ri] >= 0) & (gl[ci] >= 0)))[0]:
        if gl[ri[k]] >= 0:
            lgp[int(pj[ci[k]])] = (Es[k, 4], Es[k, 6])
        else:
            lgp[int(pj[ri[k]])] = (Es[k, 4], -Es[k, 6])
    Es = Es.copy()
    hit = 0
    for k in np.nonzero(((gu[ri] >= 0) & (pj[ci] >= 0)) | ((pj[ri] >= 0) & (gu[ci] >= 0)))[0]:
        if gu[ri[k]] >= 0:
            j, g, conj = int(pj[ci[k]]), int(gu[ri[k]]), False
        else:
            j, g, conj = int(pj[ri[k]]), int(gu[ci[k]]), True
        if pix_grid[j] != g:
            raise Refused("internal: (u, P) entry off its pixel")
        lr, li = lgp[j]
        add = (lr, -li if conj else li)   # stored entry is S'[u_g, P_j] or its conjugate
        for (vc, lc_), inc in zip(((4, 5), (6, 7)), add):
            x = Fraction(Es[k, vc]) + Fraction(Es[k, lc_]) + Fraction(beta) * Fraction(inc)
            h = float(x)
            l = float(x - Fraction(h))
            Es[k, vc], Es[k, lc_] = h, l
            Es[k, 8] += abs(l) * U + 2.0 ** -1074
        hit += 1
    if hit != len(sP):
        raise Refused("internal: missing (u_g, P_j) entries")
    return np.vstack([E, rows]), np.vstack([Es, rows])


def smallest_positive_eigenvalue(Hrp, Hci, Hv, Hd, nn):
    import scipy.sparse as sp
    import scipy.sparse.linalg as sla
    val = lambda A, e: A[:, 4 * e] + A[:, 4 * e + 1] + 1j * (A[:, 4 * e + 2] + A[:, 4 * e + 3])
    br = np.repeat(np.arange(nn), np.diff(Hrp))
    rows, cols, vals = [], [], []
    for r in range(2):
        for c in range(2):
            v = val(Hv, 2 * r + c)
            rows += [2 * br + r, 2 * Hci + c]
            cols += [2 * Hci + c, 2 * br + r]
            vals += [v, np.conj(v)]
            rows.append(2 * np.arange(nn) + r)
            cols.append(2 * np.arange(nn) + c)
            vals.append(val(Hd, 2 * r + c))
    A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(2 * nn, 2 * nn)).tocsc()
    for k in (8, 24):
        w = sla.eigsh(A, k=k, sigma=0, which="LM", return_eigenvectors=False)
        if np.any(w > 0):
            return float(w[w > 0].min())
    return None


def pivot_min_eigenvalues(D):
    """Smallest |eigenvalue| of each Hermitian 2x2 pivot block, from hi parts (diagnostic)."""
    a, b, c = D[:, 0], D[:, 12], np.hypot(D[:, 8], D[:, 10])
    return np.abs(np.abs((a + b) / 2) - np.sqrt(((a - b) / 2) ** 2 + c ** 2))


def exact_negatives(D):
    """Negative eigenvalues of the Hermitian 2x2 blocks [[d11, conj d21], [d21, d22]], exactly."""
    a = D[:, 0]
    b = D[:, 12]
    cr, ci = D[:, 8], D[:, 10]
    det = a * b - (cr * cr + ci * ci)
    # A sign is decided in floating point only when the computed det is far from its rounding error.
    scale = np.abs(a * b) + (np.abs(cr) + np.abs(ci)) ** 2
    sure = np.abs(det) > 64 * U * scale
    sure &= (det < 0) | (np.abs(a) > 0)
    neg = int(np.sum(sure & (det < 0)) + 2 * np.sum(sure & (det > 0) & (a < 0)))
    for k in np.nonzero(~sure)[0]:
        F = [Fraction(D[k, t]) + Fraction(D[k, t + 1]) for t in (0, 12, 8, 10)]
        d = F[0] * F[1] - (F[2] * F[2] + F[3] * F[3])
        if d < 0:
            neg += 1
        elif d > 0:
            neg += 2 if F[0] < 0 else 0
        else:
            neg += 1 if F[0] + F[1] < 0 else 0
    return neg


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--spec", required=True)
    ap.add_argument("--y", required=True)
    ap.add_argument("--out")
    ap.add_argument("--threads", type=int, default=min(16, os.cpu_count() or 1))
    ap.add_argument("--residual", choices=("legacy", "dd"), default="legacy",
                    help="dd: double-double residual with outward, a posteriori error radii")
    ap.add_argument("--beta", type=float, default=0.0, help="congruence weight, a power of two (0: none)")
    ap.add_argument("--u-offset", type=int, default=-2)
    ap.add_argument("--delay-tol", type=float, default=1e-5,
                    help="move nodes whose binary64 pivot block has an eigenvalue below this to the end")
    ap.add_argument("--delay-rounds", type=int, default=4)
    ap.add_argument("--lam-offset", type=int, default=6)
    ap.add_argument("--sigma-fraction", type=float, default=0.5,
                    help="witness shift as a fraction of the smallest positive eigenvalue estimate")
    a = ap.parse_args()
    t0 = time.time()
    res = {"mode": "sparse-ldos", "checker": "verify2",
           "inputs": {"spec_sha256": sha256(a.spec), "y_sha256": sha256(a.y)},
           "correction": {"applied": False}}
    try:
        p = prove(a.spec, a.y, a.threads, t0, sigma_fraction=a.sigma_fraction, beta=a.beta, u_offset=a.u_offset, lam_offset=a.lam_offset, delay_tol=a.delay_tol, delay_rounds=a.delay_rounds, residual=a.residual)
        sense = p["spec"]["sense"]
        scale, offset = Fraction(sense["scale"]), Fraction(sense["offset"])
        phys = scale * p["obj"] + offset
        res.update(status="certified",
                   certified_objective=frac_up(p["obj"]),
                   certified_physical_bound=frac_up(phys) if scale > 0 else frac_down(phys),
                   physical_bound_direction="upper" if scale > 0 else "lower",
                   n_px=p["N"], grid_points=p["Ng"], nodes=p["nn"], lower_blocks=p["nlower"],
                   factor_blocks=p["nnzL"], shift=p["sigma"], attempts=p["attempts"],
                   lanczos_estimate=p["tried"][0][0], delayed_nodes=p["tried"][-1][1])
    except Refused as e:
        res.update(status=f"refused: {e}", certified_objective=None, certified_physical_bound=None)
        res["correction"]["applied"] = None
    res["wall_s"] = round(time.time() - t0, 2)
    js = json.dumps(res, indent=2)
    if a.out:
        with open(a.out, "w") as f:
            f.write(js + "\n")
    print(js)
    sys.exit(0 if res["status"] == "certified" else 2)


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
