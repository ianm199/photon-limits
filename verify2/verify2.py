#!/usr/bin/env python3
"""verify2: a second, independent certifier for SDPA y-problem bounds.

Problem: minimize c^T y  s.t.  F(y) = sum_i y_i F_i - F_0  is PSD (every block).
Any y with F(y) PSD proves p* <= c^T y. This program proves F(y') PSD for a
binary64 vector y' (y itself, or y with y_nu raised) and prints c^T y' exactly.

Written from the certificate math only. It shares no code with certifier/ or
builder/, and it uses a different proof of lambda_min than certifier/:

  1. Assembly. A~ = fl(sum_i y_i f~_i - f~_0) with numpy, any summation order.
     |A~ - A| <= gamma_{2K+8} * sum_i |y_i f~_i| + (K+2) 2^-1074 per entry,
     where K is the number of terms in the entry and f~ is the parsed value
     (parse error charged as 2u, so a faithful parser suffices).
  2. Witness. L = LAPACK Cholesky of H~ = fl(A~ - s I). L is not trusted.
  3. Exact residual. Rows of L are split into slices whose pairwise products
     are exact in binary64 for any summation order (Ozaki splitting), so each
     slice product L_a L_b^T from BLAS is exact. The slice products and -H~
     are summed with error-free TwoSum (Ogita-Rump-Oishi Sum2), and the
     unsliced remainder of L is bounded by Cauchy-Schwarz.
  4. Bound. lambda_min(A) >= s - ||A~ - A||_F - ||shift rounding||
                              - ||D^||_F - (Sum2 error) - (remainder term),
     evaluated in exact rationals.

If F(y) is not proven PSD, y_nu (the identity direction) is raised by
t = -l/d with margin, where d is a proven lower bound on lambda_min(F_nu),
and F(y') is proven PSD directly. The certified value is c^T y' (exact,
rounded up for printing; the exact rational is also printed).

Trusted: IEEE binary64 with round to nearest in numpy elementwise ops and in
BLAS dgemm (each output entry is some ordering of the exact products and
roundings; FMA allowed), Python Fractions, and this file.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
import pandas as pd
import scipy.linalg as sla

U = 2.0 ** -53            # unit roundoff, binary64 round to nearest
ETA = 2.0 ** -1074        # smallest subnormal
TINY = 2.0 ** -1022


def gamma(k):
    """gamma_k = k u / (1 - k u), returned as an upward-safe float (doubled)."""
    k = float(k)
    return 2.0 * k * U / (1.0 - k * U)


def up(x: float, k: int = 4) -> float:
    """Inflate a nonnegative float computed with at most ~k roundings."""
    return float(x) * (1.0 + gamma(k + 2)) + 4 * ETA


def fsum_up(a: np.ndarray) -> float:
    """Upper bound on sum of nonnegative entries of a."""
    a = np.asarray(a, dtype=np.float64).ravel()
    s = float(np.sum(a))
    return s * (1.0 + gamma(a.size + 2)) + (a.size + 2) * ETA


def frob_up(a: np.ndarray) -> float:
    """Upper bound on the Frobenius norm of a (entries any sign)."""
    a = np.asarray(a, dtype=np.float64).ravel()
    if a.size == 0:
        return 0.0
    m = float(np.max(np.abs(a)))
    if m == 0.0:
        return 0.0
    # scale by a power of two to avoid under/overflow in the squares
    e = math.frexp(m)[1]
    sc = math.ldexp(1.0, -e)
    b = a * sc  # exact (power of two), barring underflow of tiny entries
    ss = fsum_up(b * b) * (1.0 + 2 * U) + a.size * ETA
    r = math.sqrt(ss) * (1.0 + 2 * U)
    # entries that underflowed in a*sc are < 2^-1074 / sc in magnitude
    r += math.sqrt(a.size) * ETA / sc
    return r / sc * (1.0 + 2 * U)


# ---------------------------------------------------------------- parsing

def read_sdpa(path):
    t0 = time.time()
    header_tokens = []
    nlines = 0
    with open(path, "r") as f:
        while True:
            line = f.readline()
            if not line:
                break
            nlines += 1
            s = line.strip()
            if s.startswith('"') or s.startswith("*"):
                if not header_tokens:
                    continue
            toks = s.replace(",", " ").replace("{", " ").replace("}", " ").replace("(", " ").replace(")", " ").split()
            if not header_tokens and not toks:
                continue
            header_tokens.append(toks)
            # m, nblocks, sizes, c
            flat = header_tokens
            if len(flat) >= 3:
                m = int(flat[0][0])
                nb = int(flat[1][0])
                sizes = []
                k = 2
                while len(sizes) < nb:
                    sizes += [int(x) for x in flat[k]]
                    k += 1
                cvals = []
                for r_i, row in enumerate(flat[k:]):
                    if r_i > 0 and len(row) == 5 and all(t.lstrip("+-").isdigit() for t in row[:4]):
                        raise ValueError("c vector continues onto a line shaped like an entry; refusing as ambiguous")
                    cvals += row
                if len(cvals) >= m:
                    if len(cvals) != m:
                        raise ValueError("c vector has extra tokens")
                    break
    m = int(header_tokens[0][0])
    nb = int(header_tokens[1][0])
    c = [Fraction(v) for v in cvals]  # exact decimal
    df = pd.read_csv(path, sep=r"\s+", header=None, skiprows=nlines, engine="c",
                     names=["mat", "blk", "i", "j", "v"],
                     dtype={"mat": np.int64, "blk": np.int64, "i": np.int64, "j": np.int64, "v": np.float64},
                     float_precision="round_trip", quoting=3)
    ent = {k: df[k].to_numpy() for k in df.columns}
    ent["row"] = np.arange(len(df), dtype=np.int64)
    ent["path"] = path
    ent["skip"] = nlines
    expect = sum(1 for _ in open(path, "rb")) - nlines if os.path.getsize(path) < 5e8 else None
    if expect is not None and expect != len(df):
        raise ValueError(f"entry count {len(df)} != data lines {expect}")
    if not np.all(np.isfinite(ent["v"])):
        raise ValueError("non-finite entry")
    if np.any((ent["mat"] < 0) | (ent["mat"] > m)) or np.any((ent["blk"] < 1) | (ent["blk"] > nb)):
        raise ValueError("matrix or block number out of range")
    return m, nb, sizes, c, ent, time.time() - t0


def load_y(path, m):
    if path.endswith(".npy"):
        y = np.load(path).astype(np.float64).ravel()
    else:
        txt = open(path).read().replace(",", " ").split()
        y = np.array([float(t) for t in txt], dtype=np.float64)
    if y.size != m:
        raise ValueError(f"y has length {y.size}, expected {m}")
    if not np.all(np.isfinite(y)):
        raise ValueError("y not finite")
    return y


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------- per block data

class Block:
    def __init__(self, n, is_lp, mat, i, j, v):
        self.n, self.is_lp = n, is_lp
        self.mat, self.i, self.j, self.v = mat, i - 1, j - 1, v
        if np.any((self.i < 0) | (self.i >= n) | (self.j < 0) | (self.j >= n)):
            raise ValueError("index out of range")
        if is_lp and np.any(self.i != self.j):
            raise ValueError("off-diagonal entry in LP block")
        lo = np.minimum(self.i, self.j)
        hi = np.maximum(self.i, self.j)
        key = (self.mat.astype(np.int64) * n + lo) * n + hi
        if np.unique(key).size != key.size:
            raise ValueError("repeated entry")
        self.lo, self.hi = lo, hi
        self.off = lo != hi


def exact_lines(path, skip, rows):
    """Decimal value text (last token) of the given data rows, read from the file."""
    want = {int(r) + skip: k for k, r in enumerate(rows)}
    out = [None] * len(rows)
    with open(path, "rb") as f:
        for ln, line in enumerate(f):
            k = want.get(ln)
            if k is not None:
                out[k] = Fraction(line.split()[-1].decode())
    return out


def split_blocks(nb, sizes, ent):
    blocks = []
    for b in range(nb):
        sel = ent["blk"] == b + 1
        n = abs(sizes[b])
        bl = Block(n, sizes[b] < 0, ent["mat"][sel], ent["i"][sel], ent["j"][sel], ent["v"][sel])
        if bl.is_lp:
            bl.exact = exact_lines(ent["path"], ent["skip"], ent["row"][sel])
        blocks.append(bl)
    return blocks


def assemble(block: Block, coef: np.ndarray):
    """Returns (A~ dense or diag, E entrywise error bound) for sum coef[mat] * f."""
    n = block.n
    t = coef[block.mat] * block.v
    at = np.abs(t)
    if block.is_lp:
        idx = block.lo
        A = np.bincount(idx, weights=t, minlength=n)
        S = np.bincount(idx, weights=at, minlength=n)
        K = np.bincount(idx, minlength=n).astype(np.float64)
        E = (2.0 * (2 * K + 8) * U / (1 - (2 * K + 8) * U)) * S * (1 + 4 * U) + (K + 2) * ETA
        return A, E
    flat = block.lo * n + block.hi
    A = np.bincount(flat, weights=t, minlength=n * n).reshape(n, n)
    S = np.bincount(flat, weights=at, minlength=n * n).reshape(n, n)
    K = np.bincount(flat, minlength=n * n).reshape(n, n).astype(np.float64)
    # mirror upper triangle to lower (entries were stored once as (lo, hi))
    A = np.triu(A) + np.triu(A, 1).T
    S = np.triu(S) + np.triu(S, 1).T
    K = np.triu(K) + np.triu(K, 1).T
    E = (2.0 * (2 * K + 8) * U / (1 - (2 * K + 8) * U)) * S * (1 + 4 * U) + (K + 2) * ETA
    # a decimal below the normal range parses with absolute error <= 2^-1075,
    # which the product scales by |coef|
    Cabs = np.bincount(flat, weights=np.abs(coef[block.mat]), minlength=n * n).reshape(n, n)
    Cabs = np.triu(Cabs) + np.triu(Cabs, 1).T
    E = E + 2.0 * Cabs * ETA * (1 + 4 * U)
    return A, E


# ----------------------------------------------------------- exact residual

def ozaki_slices(L, nslices):
    """Split rows of L into slices L_a with exact pairwise row products.

    Returns (slices, remainder, w). Each slice row i holds integer multiples
    of q_i with |integer| <= 2^w, where n 2^(2w) <= 2^53."""
    n = L.shape[1]
    w = (53 - math.ceil(math.log2(max(n, 2)))) // 2
    rem = L.copy()
    slices = []
    for _ in range(nslices):
        mx = np.max(np.abs(rem), axis=1)
        tau = np.zeros_like(mx)
        nz = mx > 0
        # tau = 2^ceil(log2 mx) >= mx
        mant, ex = np.frexp(mx[nz])
        tau_nz = np.ldexp(1.0, ex)
        tau_nz = np.where(mant == 0.5, tau_nz / 2, tau_nz)  # exact power of two case
        tau[nz] = tau_nz
        q = np.ldexp(tau, -w)
        safe = q >= 2.0 ** -530  # q_i q_j >= 2^-1060, so every partial sum is an exact binary64
        qs = np.where(safe, q, 1.0)
        a1 = np.rint(rem / qs[:, None]) * qs[:, None]
        a1[~safe, :] = 0.0
        new_rem = rem - a1
        if not np.array_equal(a1 + new_rem, rem):
            raise RuntimeError("slice remainder not exact")
        slices.append(a1)
        rem = new_rem
    return slices, rem, w


def residual_bound(L, H):
    """Rigorous upper bound on ||L L^T - H||_2 (H, L binary64 matrices)."""
    n = L.shape[0]
    slices, rem, w = ozaki_slices(L, 4)
    k = len(slices)
    terms = []
    for a in range(k):
        for b in range(a, k):
            P = slices[a] @ slices[b].T  # exact by construction
            if a == b:
                terms.append(P)
            else:
                terms.append(P)
                terms.append(P.T)
    terms.append(-H)
    # Sum2: error-free accumulation
    s = np.zeros_like(H)
    e = np.zeros_like(H)
    for tm in terms:
        x = s + tm
        z = x - s
        e = e + ((s - (x - z)) + (tm - z))
        s = x
    D = s + e
    N = len(terms)
    # sum |terms| <= (r r^T) + |H|, r_i = sum_a ||slice_a row i||_2 (Cauchy-Schwarz)
    r = np.zeros(n)
    for a in range(k):
        r = r + np.sqrt(np.sum(slices[a] * slices[a], axis=1))
    r = r * (1 + gamma(n + 4)) + ETA
    sumabs_F = up(float(np.sqrt(np.sum(r * r))) ** 2, n + 4) + frob_up(H)
    gN = gamma(N)
    sum2_err = U / (1 - U) * frob_up(D) * (1 + 4 * U) + gN * gN * sumabs_F
    # remainder: L = S + R, |LL^T - SS^T|_ij <= s_i rho_j + rho_i s_j + rho_i rho_j
    rho = np.sqrt(np.sum(rem * rem, axis=1)) * (1 + gamma(n + 4)) + ETA
    srow = np.sqrt(np.sum(L * L, axis=1)) * (1 + gamma(n + 4)) + ETA + rho
    nr = math.sqrt(float(np.sum(rho * rho))) * (1 + gamma(n + 4))
    ns = math.sqrt(float(np.sum(srow * srow))) * (1 + gamma(n + 4))
    rem_term = (2 * ns * nr + nr * nr) * (1 + 8 * U)
    total = frob_up(D) + sum2_err + rem_term
    return total * (1 + 8 * U), dict(residual_F=frob_up(D), sum2_err=sum2_err, remainder=rem_term, slices=k, w=w)


def lmin_lower(block: Block, coef: np.ndarray):
    """Proven lower bound (Fraction) on lambda_min of sum coef[mat] f for one block."""
    if block.is_lp:
        # exact rational evaluation from the decimal text of the file
        acc = [Fraction(0)] * block.n
        for k in range(len(block.v)):
            cf = coef[block.mat[k]]
            if cf != 0.0:
                acc[block.lo[k]] += Fraction(float(cf)) * block.exact[k]
        lb = min(acc)
        return lb, dict(kind="lp", est=float(lb), lower_bound=float(lb), exact=True)
    A, E = assemble(block, coef)
    n = block.n
    nE = frob_up(E)
    est = float(sla.eigvalsh(A, subset_by_index=[0, 0], driver="evr")[0])
    scaleA = float(np.max(np.abs(A))) or 1.0
    info = dict(kind="sdp", n=n, est=est, assembly_err=nE)
    # shift: below the estimate by a gap that leaves room for Cholesky
    g = max(abs(est) * 1e-7, scaleA * 2.0 ** -46)
    shifts = [est - g * 4.0 ** k for k in range(14)]
    best = None
    for s in shifts:
        H = A - s * np.eye(n)
        # rounding of the diagonal shift: |fl(a - s) - (a - s)| <= u |fl(a - s)|
        shift_err = frob_up(np.abs(np.diag(H)) * (U / (1 - U)))
        try:
            L = np.linalg.cholesky(H)
        except np.linalg.LinAlgError:
            continue
        if not np.all(np.isfinite(L)):
            continue
        rb, rinfo = residual_bound(L, H)
        lb = Fraction(float(s)) - Fraction(nE) - Fraction(shift_err) - Fraction(rb)
        cand = (lb, dict(info, shift=s, shift_err=shift_err, **rinfo, lower_bound=float(lb)))
        if best is None or cand[0] > best[0]:
            best = cand
        break
    if best is None:
        raise RuntimeError("no Cholesky witness")
    return best


def frac_up(x: Fraction) -> float:
    f = float(x)
    if Fraction(f) < x:
        f = math.nextafter(f, math.inf)
    return f


def frac_down(x: Fraction) -> float:
    f = float(x)
    if Fraction(f) > x:
        f = math.nextafter(f, -math.inf)
    return f


def certify(sdpa, meta_path, y_path, nu_override=None):
    t0 = time.time()
    meta = json.load(open(meta_path), parse_float=Fraction)  # sense read exactly from its decimal text
    h = sha256(sdpa)
    want = meta.get("sdpa_sha256") or meta.get("sha256")
    if want != h:
        return dict(status="refused: sha256 mismatch", sha256=h)
    m, nb, sizes, c, ent, tparse = read_sdpa(sdpa)
    y = load_y(y_path, m)
    nu = nu_override or meta["identity_direction_index"]
    sense = meta["sense"]
    scale = Fraction(sense["scale"]) if not isinstance(sense["scale"], str) else Fraction(sense["scale"])
    offset = Fraction(sense["offset"]) if not isinstance(sense["offset"], str) else Fraction(sense["offset"])
    blocks = split_blocks(nb, sizes, ent)
    coef = np.concatenate([[-1.0], y])
    res = dict(sdpa=sdpa, y=y_path, sha256=h, m=m, block_sizes=sizes, parse_s=round(tparse, 2))
    lbs, infos = [], []
    for bl in blocks:
        lb, info = lmin_lower(bl, coef)
        lbs.append(lb)
        infos.append(info)
    cy = sum((ci * Fraction(float(yi)) for ci, yi in zip(c, y)), Fraction(0))
    res["raw_objective"] = frac_up(cy)
    res["nu"] = nu
    res["y_nu"] = float(y[nu - 1])
    res["c_nu"] = float(c[nu - 1])
    res["blocks"] = infos
    res["lambda_min_lower"] = float(min(lbs))
    if min(lbs) >= 0:
        yprime, cyp, corr = y, cy, None
    else:
        if c[nu - 1] < 0:
            return dict(res, status="refused: c_nu < 0")
        enu = np.zeros(m + 1)
        enu[nu] = 1.0
        ds = [lmin_lower(bl, enu)[0] for bl in blocks]
        if min(ds) <= 0:
            return dict(res, status="refused: F_nu not proven PD", d=[float(d) for d in ds])
        tneed = max(max(Fraction(0), -lb) / d for lb, d in zip(lbs, ds))
        corr = None
        for attempt in range(5):
            margin = Fraction(1) + Fraction(1, 10 ** 7) * 16 ** attempt
            t = tneed * margin + Fraction(1, 10 ** 15) * 16 ** attempt * max(Fraction(1), abs(Fraction(float(y[nu - 1]))))
            ynu = frac_up(Fraction(float(y[nu - 1])) + t)
            yprime = y.copy()
            yprime[nu - 1] = ynu
            coef2 = np.concatenate([[-1.0], yprime])
            lbs2 = [lmin_lower(bl, coef2)[0] for bl in blocks]
            if min(lbs2) >= 0:
                cyp = sum((ci * Fraction(float(yi)) for ci, yi in zip(c, yprime)), Fraction(0))
                corr = dict(applied=True, t=float(t), y_nu_raw=float(y[nu - 1]), y_nu_corrected=ynu,
                            d=float(min(ds)), attempts=attempt + 1, lambda_min_lower_after=float(min(lbs2)))
                break
        if corr is None:
            return dict(res, status="refused: recheck failed")
    phys = scale * cyp + offset
    res.update(
        status="certified",
        correction=corr or dict(applied=False),
        certified_objective=frac_up(cyp),
        certified_physical_bound=frac_up(phys) if scale > 0 else frac_down(phys),
        wall_s=round(time.time() - t0, 2),
    )
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sdpa", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--y", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    try:
        r = certify(a.sdpa, a.meta, a.y)
    except Exception as e:  # noqa: BLE001
        r = dict(status=f"refused: {type(e).__name__}: {e}")
    s = json.dumps(r, indent=2, sort_keys=True, default=float)
    if a.out:
        open(a.out, "w").write(s + "\n")
    print(s)
    sys.exit(0 if r.get("status") == "certified" else 2)


if __name__ == "__main__":
    main()
