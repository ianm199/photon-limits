"""Verified upper bound for a zone dual point of sphere_zones.py, in bounded floating-point arithmetic.

  zone_certify.py --R 0.3 --lmax 24 --nrad 16 --bands 4 --weights diag --lam LAM.npy [--backoff ...] [--stream]
  zone_certify.py --selftest

The instance is the stored float64 data of the l <= lmax model: per m block U_m, the zone overlaps
O_m, the zone sources c_z (PE_m), the objective vector g_m, and the scalars beta and rho0. At
multipliers lam, the dual is

  D(lam) = 1 + sum_m mult_m r_m^H Q_m^-1 r_m / 4,    valid when every Q_m is positive definite,
  Q_m = beta I - (W1 + W1^H) / 2 - (W2 - W2^H) / 2i,   W_k = L_k U_m,
  r_m = -conj(g_m) / (2 rho0) - (l1 - i l2) PE_m,

with L1, L2 the zone-weighted overlaps of sphere_zones.zones_dual. The stored overlaps need not be
exactly Hermitian. The check proves, for the exact real numbers denoted by the stored floats and
by lam:

  1. lambda_min(Q_m) >= mu_m > 0 on every block. Q_m is assembled in float with an entrywise bound
     on its distance from the exact Q_m. A float Cholesky factor L of Q~ - s I is an untrusted
     witness: L L^H is PSD for any L, so lambda_min(Q~ - s I) >= -||L L^H - (Q~ - s I)||_2, and the
     residual is recomputed with a componentwise rounding bound.
  2. r^H Q^-1 r <= 2 Re(r^H x) - x^H Q x + ||r - Q x||^2 / mu for any vector x (exact identity
     plus s^H Q^-1 s <= ||s||^2 / mu). A float solve gives x; every term carries a rounding bound.

Rounding bounds use gamma_n = n u / (1 - n u), u = 2^-53, valid for any summation order and with
FMA. Complex products are formed from real matrix products so that the real bound applies to each
component. Every computed bound is multiplied by SAFE = 2 to cover rounding in the bound itself;
that covers the bound's own O(n) operations for n u < 2^-20 (asserted). Complex moduli (hypot) are
taken to be within 1 ulp, which the 2u |.| terms cover. The final arithmetic is exact (fractions)
and rounds up; the bound is emitted as a float hex string and as a decimal rounded toward +inf.

Preconditions, checked before any work and recorded with the result: binary64 round-to-nearest
arithmetic with gradual underflow, in NumPy and in multithreaded BLAS products; finite inputs with
every nonzero real component in [2^-1022, 2^500], so no input is subnormal and no product of two
overflows. Underflow in products is covered by the TINY slack. Overflow gives inf or nan, and any
non-finite intermediate refuses the point.

Near the PSD wall mu is tiny and the residual term ||r - Qx||^2 / mu dominates, so the point is
first moved off the wall along the anchor direction (l2 += t / gamma on the diagonal weights adds
at least t I to every Q_m when Asym G >= 0; validity does not rely on that). --backoff lists the
t values, as multiples of the largest ||Q_m||; the smallest verified bound is reported.
"""

from __future__ import annotations

import argparse
import decimal
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sphere_zones as sz  # noqa: E402

U = 2.0**-53
SAFE = 2.0
TINY = 2.0**-1000          # absolute slack per entry for underflow in products
RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def _strict(v):
    """Strict-JSON form: non-finite floats become strings."""
    if isinstance(v, float) and not math.isfinite(v):
        return str(v)
    if isinstance(v, dict):
        return {k: _strict(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_strict(x) for x in v]
    return v


def emit(rec):
    line = json.dumps(_strict({"wall_s": round(time.time() - T0, 3), **rec}), allow_nan=False)
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(line + "\n")
    print(line, flush=True)


def gam(n):
    return n * U / (1 - n * U)


def up(x):
    """A float at or above the nonnegative float x, covering one rounding in its computation."""
    return float(x) * (1 + 4 * U) + TINY


def fnorm_up(M):
    """An upper bound on the Frobenius norm of a nonnegative real array."""
    M = np.asarray(M, dtype=np.float64)
    return up(math.sqrt(up(float(np.sum(M * M)) * (1 + gam(M.size + 2))))) * (1 + 4 * U)


def decimal_up(x):
    """A 17-significant-digit decimal string at or above the float x."""
    with decimal.localcontext() as ctx:
        ctx.prec, ctx.rounding = 17, decimal.ROUND_CEILING
        return str(+decimal.Decimal(x))


def check_environment():
    """Probe the arithmetic the proof assumes. Returns a record; raises on a failed probe."""
    one = np.float64(1.0)
    probes = {
        "round_to_nearest": bool(one + U == one and one + U * (1 + 2 * U) > one and -one - U == -one),
        "gradual_underflow_numpy": bool(np.float64(2.0**-1060) * np.float64(2.0**60) == 2.0**-1000),
    }
    n = 512
    S = np.full((n, n), 2.0**-1070)
    P = S @ np.eye(n)
    probes["gradual_underflow_blas"] = bool(np.all(P == S))
    Cx = (S + 1j * S) @ np.eye(n)
    probes["gradual_underflow_blas_complex"] = bool(np.all(Cx.real == S) and np.all(Cx.imag == S))
    R = np.random.default_rng(0).standard_normal((n, n))
    exact = R @ np.eye(n)
    probes["blas_identity_exact"] = bool(np.all(exact == R))
    try:
        cfg = np.show_config(mode="dicts")
        blas = cfg.get("Build Dependencies", {}).get("blas", {})
        blas = {k: blas.get(k) for k in ("name", "version", "openblas configuration")}
    except Exception as e:  # older NumPy
        blas = {"error": repr(e)}
    rec = {"numpy": np.__version__, "blas": blas, "dtype": "float64/complex128", **probes}
    bad = [k for k, v in probes.items() if not v]
    if bad:
        raise SystemExit(f"unsupported arithmetic environment: {bad}")
    return rec


def _range_ok(a):
    a = np.asarray(a)
    parts = [a.real, a.imag] if np.iscomplexobj(a) else [a]
    for p in parts:
        if not np.all(np.isfinite(p)):
            return False
        nz = np.abs(p[p != 0])
        if nz.size and (nz.min() < 2.0**-1022 or nz.max() > 2.0**500):
            return False
    return True


def validate_instance(inst, lam):
    """Reasons the instance or multipliers fall outside the proof's preconditions (empty if none)."""
    why = []
    Z = inst["na"] * inst["nr"]
    if lam.shape != (2 * Z,) or lam.dtype != np.float64:
        why.append(f"lam must be float64 of length {2 * Z}")
    elif not _range_ok(lam):
        why.append("lam out of range")
    for k in ("beta", "rho0", "gamma"):
        if not _range_ok(np.float64(inst[k])):
            why.append(f"{k} out of range")
    if not inst["rho0"] > 0:
        why.append("rho0 must be positive")
    ms = inst["ms"] if "ms" in inst else [b["m"] for b in inst["blocks"]]
    if ms != list(range(len(ms))):
        why.append("blocks must be m = 0, 1, ..., lmax")
    for b in inst.get("blocks", []):
        why += validate_block(b, Z)
    return why


def validate_block(b, Z):
    why = []
    if b["mult"] not in (0, 2) or (b["mult"] == 2) != (b["m"] == 1):
        why.append(f"m={b['m']}: only m = 1 is excited, with multiplicity 2")
    if b["mult"] and (b["PE"] is None or b["PE"].shape != (Z, len(b["U"]))):
        why.append(f"m={b['m']}: source shape")
    if not b["mult"] and b["PE"] is not None:
        why.append(f"m={b['m']}: unexcited block carries a source")
    for k in ("U", "O", "g", "PE"):
        if b[k] is not None and not _range_ok(b[k]):
            why.append(f"m={b['m']}: {k} out of range")
    if len(b["U"]) * U * 2.0**20 >= 1:
        why.append(f"m={b['m']}: block too large for the SAFE factor")
    return why


def cmatmul(A, B):
    """(A B, |A| |B|) with the product from four real products; the second is a nonnegative bound."""
    Ar, Ai, Br, Bi = A.real, A.imag, B.real, B.imag
    C = (Ar @ Br - Ai @ Bi) + 1j * (Ar @ Bi + Ai @ Br)
    return C, np.abs(A) @ np.abs(B)


# ---------------------------------------------------------------------------------------------
# Instance


def build_instance(R, d, chi, lmax, nrad, be, weights, rzones, lsrc, orient="tangential", objective="radiative",
                   stream=False):
    """The stored data of sphere_zones.main for these settings, as plain arrays. With stream, the
    blocks are left out and inst["block"](m) builds one on demand."""
    edges = np.linspace(0.0, R, nrad + 1)
    bands = list(zip(be[:-1], be[1:]))
    nb = len(bands)
    rz = np.arange(nrad) if rzones == "cell" else (np.arange(nrad) * int(rzones)) // nrad

    def block(m):
        Um, E, g, mult = sz.block(m, lmax, edges, R, d, chi, orient)
        O = np.stack(sz.overlaps_tensor(m, lmax, bands, weights)[1])
        PE = None
        if mult:
            PE = sz.zone_sources(sz.overlaps_rect(m, lmax, lsrc, bands, weights),
                                 sz.source_vec(m, lsrc, edges, R, d, orient), rz)
        fl = sz.sb._flush
        return {"m": m, "U": fl(Um), "O": fl(O), "g": fl(g), "mult": mult, "PE": None if PE is None else fl(PE)}

    nr = int(rz.max()) + 1
    chi = complex(chi)
    gm = chi.imag / abs(chi) ** 2
    beta = sz.K * gm / (2 * sz.RHO0) if objective == "radiative" else 0.0
    nw = len(sz.weight_tensors(weights))
    on = np.array([float(np.allclose(A, np.diag(np.diag(A).real))) for A in sz.weight_tensors(weights)])
    inst = {"beta": beta, "rho0": sz.RHO0, "gamma": gm, "rz": rz, "nr": nr, "na": nb * nw,
            "diag_on": np.tile(on, nb), "ms": list(range(lmax + 1))}
    if stream:
        inst["block"] = block
    else:
        inst["blocks"] = [block(m) for m in inst["ms"]]
    return inst


def hash_block(h, b):
    for k in ("U", "O", "g", "PE"):
        if b[k] is not None:
            h.update(np.ascontiguousarray(b[k]).tobytes())
    h.update(str(b["mult"]).encode())


def hash_tail(h, inst):
    for k in ("beta", "rho0"):
        h.update(np.float64(inst[k]).tobytes())
    h.update(np.asarray(inst["rz"]).tobytes())
    return h.hexdigest()


def instance_sha(inst):
    h = hashlib.sha256()
    for b in inst["blocks"]:
        hash_block(h, b)
    return hash_tail(h, inst)


# ---------------------------------------------------------------------------------------------
# Verified pieces


def assemble(blk, l1, l2, beta, rz, nr):
    """(Q~, eQ): Q~ exactly Hermitian, |Q~ - Q| <= eQ entrywise (modulus)."""
    O, Um = blk["O"], blk["U"]
    na, A = O.shape[0], O.shape[1]
    nrad = len(rz)
    N = A * nrad
    onehot = np.stack([rz == k for k in range(nr)]).astype(float)
    assert np.all(onehot.sum(axis=0) == 1), "radial zones must partition the cells"
    absU = np.abs(Um)
    parts = []
    for coef in (l1.reshape(na, nr), l2.reshape(na, nr)):
        # wcell picks one coefficient per cell (onehot is a partition), so it is exact.
        wcell = coef @ onehot                                                   # (na, nrad)
        Lm = np.zeros((N, N), dtype=np.complex128)
        aL = np.zeros((N, N))
        for b in range(na):
            Lm += np.kron(O[b], np.diag(wcell[b]))
            aL += np.kron(np.abs(O[b]), np.diag(np.abs(wcell[b])))
        eL = SAFE * (2 * gam(na + 2) * aL + TINY)                              # |Lm~ - Lm|
        W, aW = cmatmul(Lm, Um)
        # |W~ - Lm U| <= sqrt2 gamma_{N+1} |Lm~||U| + eL |U|, and |Lm~| <= aL (1 + 2 gamma).
        eW = SAFE * (2 * gam(N + 2) * aW * (1 + gam(N)) + (eL @ absU) * (1 + gam(N)) + TINY)
        parts.append((W, eW))
    (W1, e1), (W2, e2) = parts
    A1, B1, A2, B2 = W1.real, W1.imag, W2.real, W2.imag
    n = len(Um)
    Qr = beta * np.eye(n) - 0.5 * (A1 + A1.T) - 0.5 * (B2 + B2.T)
    Qi = -0.5 * (B1 - B1.T) + 0.5 * (A2 - A2.T)
    rnd = 4 * U * (abs(beta) * np.eye(n) + 0.5 * (np.abs(A1) + np.abs(A1.T) + np.abs(B2) + np.abs(B2.T))
                   + 0.5 * (np.abs(B1) + np.abs(B1.T) + np.abs(A2) + np.abs(A2.T)))
    eQ = SAFE * (0.5 * (e1 + e1.T) + 0.5 * (e2 + e2.T) + rnd + TINY)
    return Qr + 1j * Qi, eQ


def lambda_min_lower(Q, eQ, shift_frac=0.5, witness_noise=0.0):
    """(mu, info): a proven lower bound on lambda_min of the exact Q, given |Q~ - Q| <= eQ.
    witness_noise > 0 corrupts the Cholesky witness (self-test only)."""
    n = len(Q)
    ev = np.linalg.eigvalsh(Q)
    est, scale = float(ev[0]), float(np.abs(ev).max())
    eq_norm = fnorm_up(eQ)
    best = None
    for frac in (shift_frac, 0.9, 0.99, 0.0, -1.0):
        s = frac * est if est > 0 else est - abs(est) - 1e-14 * scale
        H = Q - s * np.eye(n)
        try:
            L = np.linalg.cholesky(H)
        except np.linalg.LinAlgError:
            continue
        if witness_noise:
            L = L * (1 + witness_noise * np.random.default_rng(7).standard_normal(L.shape))
        if not np.all(np.isfinite(L)):
            continue
        LL, aLL = cmatmul(L, L.conj().T)
        D = LL - H
        # |fl(L L^H) - L L^H| <= sqrt2 gamma_{n+1} |L||L|^T; the subtraction adds u |D~| per part.
        eD = 2 * gam(n + 2) * aLL * (1 + gam(n)) + 2 * U * np.abs(D) + TINY
        dnorm = fnorm_up(np.abs(D) + SAFE * eD)
        # H = fl(Q~ - s I) differs from Q~ - s I by at most u |h_ii| on the diagonal.
        shift_err = up(SAFE * U * float(np.abs(np.diag(H)).max()))
        if not all(math.isfinite(v) for v in (s, dnorm, eq_norm, shift_err)):
            continue
        mu = float(Fraction(s) - Fraction(dnorm) - Fraction(eq_norm) - Fraction(shift_err))
        mu = math.nextafter(mu, -math.inf)
        if best is None or mu > best[0]:
            best = (mu, {"estimate": est, "scale": scale, "shift": s, "residual_norm": dnorm,
                         "assembly_norm": eq_norm, "relative_estimate": est / scale})
        if mu > 0:
            break
    if best is None:
        return -math.inf, {"estimate": est, "scale": scale, "status": "no Cholesky witness"}
    return best


def rhs(blk, l1, l2, rho0):
    """(r~, er): |r~ - r| <= er entrywise (modulus)."""
    PE, g = blk["PE"], blk["g"]
    Z = PE.shape[0]
    # Real divisions by 2 rho0 (exact doubling of a validated rho0): one rounding per component.
    a = (-g.real / (2 * rho0)) + 1j * (g.imag / (2 * rho0))
    re = l1 @ PE.real + l2 @ PE.imag
    im = l1 @ PE.imag - l2 @ PE.real
    r = a - (re + 1j * im)
    aPE = (np.abs(l1) + np.abs(l2)) @ np.abs(PE)
    er = SAFE * (2 * gam(Z + 2) * aPE * (1 + gam(Z)) + 2 * U * np.abs(a) + 4 * U * np.abs(r) + TINY)
    return r, er


def quad_upper(Q, eQ, r, er, mu, x=None):
    """A proven upper bound on r^H Q^-1 r for the exact Q, r, with lambda_min(Q) >= mu > 0. Any x
    gives a valid bound; the default is a refined float solve."""
    n = len(Q)
    if x is None:
        L = np.linalg.cholesky(Q)
        x = np.linalg.solve(L.conj().T, np.linalg.solve(L, r))
        for _ in range(2):
            x = x + np.linalg.solve(L.conj().T, np.linalg.solve(L, r - Q @ x))
    ax = np.abs(x)
    aQ = np.abs(Q)
    # y~ = fl(Q~ x); |y~ - Q x| <= ey.
    y = (Q.real @ x.real - Q.imag @ x.imag) + 1j * (Q.real @ x.imag + Q.imag @ x.real)
    ey = SAFE * (2 * gam(2 * n + 2) * (aQ @ ax) * (1 + gam(n)) + (eQ @ ax) * (1 + gam(n)) + TINY)
    # a = Re(r^H x)
    a = float(r.real @ x.real + r.imag @ x.imag)
    ea = SAFE * (gam(2 * n + 2) * float(np.abs(r) @ ax) + float(er @ ax) * (1 + gam(n)) + TINY)
    # b = Re(x^H Q x)
    b = float(x.real @ y.real + x.imag @ y.imag)
    eb = SAFE * (gam(2 * n + 2) * float(ax @ np.abs(y)) + float(ax @ ey) * (1 + gam(n)) + TINY)
    s = r - y
    es = er + ey + 2 * U * np.abs(s) + TINY
    snorm = up(fnorm_up(np.abs(s)) + SAFE * fnorm_up(es))
    F = Fraction
    for v in (a, ea, b, eb, snorm):
        if not math.isfinite(v):
            raise ArithmeticError("non-finite quadratic term")
    ub = 2 * (F(a) + F(ea)) - (F(b) - F(eb)) + F(snorm) ** 2 / F(mu)
    raw = float(np.real(np.vdot(r, x)))
    return ub, {"raw": raw, "a": a, "ea": ea, "b": b, "eb": eb, "residual_norm_ub": snorm,
                "residual_term": float(F(snorm) ** 2 / F(mu))}


def certify_point(inst, lam, log=None):
    """(status, D_ub, D_float, records): a proven upper bound on D(lam) for the stored instance."""
    na, nr = inst["na"], inst["nr"]
    Z = na * nr
    l1, l2 = lam[:Z], lam[Z:]
    total = Fraction(1)
    dflt = 1.0
    recs = []
    ok = True
    why = validate_instance(inst, lam)
    if why:
        return "refused", math.inf, None, [{"status": "precondition", "reasons": why}]
    for blk in inst["blocks"]:
        ok, rec, ub, raw = certify_block(inst, blk, l1, l2, log)
        recs.append(rec)
        if not ok:
            return "refused", math.inf, None, recs
        total += ub
        dflt += raw
    return "certified", round_total(total), dflt, recs


def certify_block(inst, blk, l1, l2, log=None):
    """(ok, record, proven upper bound on mult r^H Q^-1 r / 4 as a Fraction, its float estimate)."""
    t = time.perf_counter()
    with np.errstate(over="ignore", invalid="ignore"):
        Q, eQ = assemble(blk, l1, l2, inst["beta"], inst["rz"], inst["nr"])
    if not (np.all(np.isfinite(Q)) and np.all(np.isfinite(eQ))):
        return False, {"m": blk["m"], "status": "non-finite assembly"}, None, None
    mu, info = lambda_min_lower(Q, eQ)
    rec = {"m": blk["m"], "n": len(Q), "mu": mu, **info}
    if not mu > 0:
        if log:
            log({"case": "cert-block", **rec, "status": "not proven positive definite"})
        return False, rec, None, None
    ub, raw = Fraction(0), 0.0
    if blk["mult"]:
        r, er = rhs(blk, l1, l2, inst["rho0"])
        try:
            if not (np.all(np.isfinite(r)) and np.all(np.isfinite(er))):
                raise ArithmeticError("non-finite source term")
            q, qi = quad_upper(Q, eQ, r, er, mu)
        except (ArithmeticError, ValueError, OverflowError, np.linalg.LinAlgError) as e:
            return False, {**rec, "status": f"quadratic bound failed: {e!r}"}, None, None
        ub, raw = blk["mult"] * q / 4, blk["mult"] * qi["raw"] / 4
        rec.update({"quad_ub": float(q), **qi})
    rec["seconds"] = round(time.perf_counter() - t, 2)
    if log:
        log({"case": "cert-block", **rec})
    return True, rec, ub, raw


def round_total(total):
    """The float at or above the exact Fraction total."""
    D = float(total)
    if Fraction(D) < total:
        D = math.nextafter(D, math.inf)
    assert Fraction(D) >= total and Fraction(decimal_up(D)) >= total
    return D


def certify_stream(inst, lams, log=None):
    """certify_point for every lam in lams, building each m block once. Returns ([(status, D_ub,
    D_float, records)] in lams order, instance sha256). A refused point skips its later blocks."""
    Z = inst["na"] * inst["nr"]
    why = [validate_instance(inst, lam) for lam in lams]
    state = [{"ok": not w, "total": Fraction(1), "dflt": 1.0,
              "recs": [] if not w else [{"status": "precondition", "reasons": w}]} for w in why]
    h = hashlib.sha256()
    for m in inst["ms"]:
        blk = inst["block"](m)
        hash_block(h, blk)
        bad = validate_block(blk, Z)
        for st in state:
            if bad and st["ok"]:
                st["ok"], st["recs"] = False, [{"status": "precondition", "reasons": bad}]
        for i, (lam, st) in enumerate(zip(lams, state)):
            if not st["ok"]:
                continue
            ok, rec, ub, raw = certify_block(inst, blk, lam[:Z], lam[Z:],
                                             (lambda r, i=i: log({**r, "point": i})) if log else None)
            st["recs"].append(rec)
            if ok:
                st["total"] += ub
                st["dflt"] += raw
            else:
                st["ok"] = False
        del blk
    out = [("certified", round_total(st["total"]), st["dflt"], st["recs"]) if st["ok"]
           else ("refused", math.inf, None, st["recs"]) for st in state]
    return out, hash_tail(h, inst)


def anchor_dir(inst):
    Z = inst["na"] * inst["nr"]
    return np.concatenate([np.zeros(Z), np.repeat(inst["diag_on"] / inst["gamma"], inst["nr"])])


# ---------------------------------------------------------------------------------------------
# Self-test against 60-digit arithmetic on the same stored floats


def exact_reference(inst, lam, dps=60):
    """lambda_min of every Q_m and D(lam), from the stored floats in mpmath at dps digits."""
    import mpmath as mp
    mp.mp.dps = dps
    na, nr = inst["na"], inst["nr"]
    Z = na * nr
    l1 = [mp.mpf(float(v)) for v in lam[:Z]]
    l2 = [mp.mpf(float(v)) for v in lam[Z:]]
    rz = inst["rz"]
    nrad = len(rz)
    beta, rho0 = mp.mpf(inst["beta"]), mp.mpf(inst["rho0"])
    D = mp.mpf(1)
    lmins = []
    for blk in inst["blocks"]:
        O, Um = blk["O"], blk["U"]
        A = O.shape[1]
        N = A * nrad
        Uq = mp.matrix([[mp.mpc(complex(Um[i, j])) for j in range(N)] for i in range(N)])

        def lam_mat(c):
            M = mp.matrix(N, N)
            for b in range(na):
                for i in range(A):
                    for j in range(A):
                        o = mp.mpc(complex(O[b, i, j]))
                        if o == 0:
                            continue
                        for cell in range(nrad):
                            M[i * nrad + cell, j * nrad + cell] += o * c[b * nr + int(rz[cell])]
            return M

        L1, L2 = lam_mat(l1), lam_mat(l2)
        W1, W2 = L1 * Uq, L2 * Uq
        Q = mp.matrix(N, N)
        for i in range(N):
            for j in range(N):
                Q[i, j] = (beta if i == j else 0) - (W1[i, j] + mp.conj(W1[j, i])) / 2 \
                    - (W2[i, j] - mp.conj(W2[j, i])) / mp.mpc(0, 2)
        ev = mp.eigh(Q, eigvals_only=True)
        lmins.append(min(ev[i] for i in range(N)))
        if blk["mult"]:
            PE, g = blk["PE"], blk["g"]
            r = mp.matrix(N, 1)
            for i in range(N):
                acc = -mp.conj(mp.mpc(complex(g[i]))) / (2 * rho0)
                for z in range(PE.shape[0]):
                    acc -= (l1[z] - mp.mpc(0, 1) * l2[z]) * mp.mpc(complex(PE[z, i]))
                r[i] = acc
            x = mp.lu_solve(Q, r)
            q = sum(mp.conj(r[i]) * x[i] for i in range(N))
            D += blk["mult"] * mp.re(q) / 4
    return lmins, D


def scalar_instance(beta, g, rho0, PE=0.0):
    """A two-block instance with 1x1 blocks and U = O = 0: Q = beta, r = -conj(g)/(2 rho0) - l PE."""
    z1, z3 = np.zeros((1, 1), dtype=np.complex128), np.zeros((1, 1, 1), dtype=np.complex128)
    blocks = [{"m": 0, "U": z1, "O": z3, "g": np.zeros(1, dtype=np.complex128), "mult": 0, "PE": None},
              {"m": 1, "U": z1, "O": z3, "g": np.array([g], dtype=np.complex128), "mult": 2,
               "PE": np.array([[PE]], dtype=np.complex128)}]
    return {"blocks": blocks, "beta": beta, "rho0": rho0, "gamma": 1e-3, "rz": np.array([0]), "nr": 1,
            "na": 1, "diag_on": np.array([1.0])}


def selftest_exceptional():
    """Analytic cases from the review: out-of-range inputs must be refused; the emitted decimal must
    bound the exact value."""
    lam = np.zeros(2)
    out = []
    for name, inst in (("overflow_rho0", scalar_instance(1.0, -2.0**1023, 2.0**1023)),
                       ("huge_source", scalar_instance(1.0, 0.0, 1.0, PE=2.0**1023))):
        st, *_ = certify_point(inst, lam)
        out.append({"case": "cert-selftest-exceptional", "point": name, "status": st, "pass": st == "refused"})
    g = -11 * 2.0**-28
    st, Dub, _, _ = certify_point(scalar_instance(1.0, g, 1.0), lam)
    exact = 1 + Fraction(121, 2**59)
    dec = decimal_up(Dub) if st == "certified" else None
    out.append({"case": "cert-selftest-exceptional", "point": "decimal_output", "status": st,
                "D_hex": float.hex(Dub) if dec else None, "D_decimal_up": dec,
                "pass": bool(dec and Fraction(dec) >= exact and Fraction(Dub) >= exact)})
    for r in out:
        emit(r)
    return all(r["pass"] for r in out)


def selftest():
    import mpmath as mp
    env = check_environment()
    emit({"case": "cert-environment", **env})
    ok_exc = selftest_exceptional()
    be = np.radians([0, 45, 90, 135, 180])
    inst = build_instance(0.3, 0.1, 10 + 0.01j, 3, 3, be, "diag", "cell", 24)
    Z = inst["na"] * inst["nr"]
    rng = np.random.default_rng(3)
    d = anchor_dir(inst)
    results = []
    # A point well inside, and points walked toward the wall along a random direction.
    base = 0.6 * d
    v = rng.standard_normal(2 * Z) * np.abs(d).max() * 0.3
    pts = [("inside", base)]
    lo, hi = 0.0, 1.0

    def feasible(p):
        try:
            for blk in inst["blocks"]:
                Q, _ = assemble(blk, p[:Z], p[Z:], inst["beta"], inst["rz"], inst["nr"])
                np.linalg.cholesky(Q)
            return True
        except np.linalg.LinAlgError:
            return False

    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if feasible(base + mid * 8 * v):
            lo = mid
        else:
            hi = mid
    pts.append(("near_wall_1e-3", base + lo * (1 - 1e-3) * 8 * v))
    pts.append(("near_wall_1e-8", base + lo * (1 - 1e-8) * 8 * v))
    pts.append(("outside", base + min(1.0, hi * 1.01) * 8 * v))
    def mpf(x):
        x = Fraction(x)
        return mp.mpf(x.numerator) / x.denominator

    must = {"inside": "certified", "near_wall_1e-3": "certified", "outside": "refused"}
    for name, p in pts:
        st, Dub, Df, recs = certify_point(inst, p)
        lmins, Dex = exact_reference(inst, p)
        mus = [r["mu"] for r in recs]
        # A refused point stops at the first unproven block; compare the blocks it reached.
        lmin_ok = all(mpf(mu) <= lm for mu, lm in zip(mus, lmins))
        exact_feasible = all(lm > 0 for lm in lmins)
        res = {"case": "cert-selftest", "point": name, "status": st, "exact_feasible": bool(exact_feasible),
               "blocks_checked": len(mus), "blocks_total": len(lmins),
               "exact_lambda_min_min": float(min(lmins)), "proven_mu_min": float(min(mus)),
               "mu_below_exact_on_checked_blocks": bool(lmin_ok)}
        if st == "certified":
            dec = decimal_up(Dub)
            res.update({"D_certified": Dub, "D_decimal_up": dec, "D_exact": float(Dex), "D_float": Df,
                        "certified_minus_exact_rel": float((mpf(Dub) - Dex) / Dex),
                        "bound_holds": bool(mpf(dec) >= Dex and mpf(Dub) >= Dex and len(mus) == len(lmins))})
        res["pass"] = bool(lmin_ok and res.get("bound_holds", True) and st == must.get(name, st)
                           and (exact_feasible or st == "refused"))
        emit(res)
        results.append(res)
    # Corrupted witnesses still give valid, weaker bounds: a scaled solution vector, and a Cholesky
    # factor with relative noise.
    p = pts[0][1]
    lmins, Dex = exact_reference(inst, p)
    blk = next(b for b in inst["blocks"] if b["mult"])
    quad_exact = (Dex - 1) * 4 / blk["mult"]
    Q, eQ = assemble(blk, p[:Z], p[Z:], inst["beta"], inst["rz"], inst["nr"])
    mu, _ = lambda_min_lower(Q, eQ)
    r, er = rhs(blk, p[:Z], p[Z:], inst["rho0"])
    x0 = np.linalg.solve(Q, r)
    scaled = {str(sc): quad_upper(Q, eQ, r, er, mu, x=sc * x0)[0] for sc in (0.99, 0.999999, 1.000001, 1.01)}
    noisy = {str(nz): lambda_min_lower(Q, eQ, witness_noise=nz)[0] for nz in (1e-12, 1e-8, 1e-4)}
    lm_blk = lmins[blk["m"]]
    ww = {"case": "cert-selftest-wrong-witness", "quad_exact": float(quad_exact),
          "scaled_x_excess_rel": {k: float((mpf(v) - quad_exact) / quad_exact) for k, v in scaled.items()},
          "scaled_x_all_valid": bool(all(mpf(v) >= quad_exact for v in scaled.values())),
          "noisy_L_mu": noisy, "exact_lambda_min": float(lm_blk),
          "noisy_L_all_valid": bool(all(v == -math.inf or mpf(v) <= lm_blk for v in noisy.values()))}
    emit(ww)
    ok = ok_exc and all(r["pass"] for r in results) and ww["scaled_x_all_valid"] and ww["noisy_L_all_valid"]
    emit({"case": "cert-selftest-summary", "ok": bool(ok)})
    if not ok:
        sys.exit(1)


# ---------------------------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--lmax", type=int, default=24)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--bands", type=int, default=4)
    ap.add_argument("--band-edges-deg", type=float, nargs="*", default=None)
    ap.add_argument("--rzones", default="cell")
    # Only diagonal weights: the omitted m < 0 blocks then repeat the m > 0 ones.
    ap.add_argument("--weights", default="diag", choices=["diag"])
    ap.add_argument("--orient", default="tangential", choices=["tangential"])
    ap.add_argument("--objective", default="radiative", choices=["radiative"])
    ap.add_argument("--source-lmax", type=int, default=None, help="default max(lmax + 32, 64), as in sphere_zones")
    ap.add_argument("--lam", default=None)
    ap.add_argument("--save-instance", action="store_true", help="write the instance arrays to instance.npz")
    ap.add_argument("--stream", action="store_true",
                    help="build one m block at a time and check every backoff point on it, for models too large to store")
    ap.add_argument("--backoff", type=float, nargs="*", default=[0, 1e-12, 1e-11, 1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 1e-7, 1e-6])
    a = ap.parse_args()
    if a.selftest:
        selftest()
        return
    env = check_environment()
    emit({"case": "cert-environment", **env})
    lsrc = a.source_lmax or max(a.lmax + 32, 64)
    be = np.radians(a.band_edges_deg) if a.band_edges_deg else np.linspace(0, math.pi, a.bands + 1)
    if a.stream and a.save_instance:
        raise SystemExit("--save-instance needs the stored blocks; drop --stream")
    t = time.perf_counter()
    inst = build_instance(a.R, a.d, a.chi, a.lmax, a.nrad, be, a.weights, a.rzones, lsrc, a.orient, a.objective,
                          stream=a.stream)
    lam0 = np.load(a.lam)
    meta = {"lam": a.lam, "lam_sha256": hashlib.sha256(lam0.tobytes()).hexdigest(), "R": a.R, "d": a.d,
            "chi": str(a.chi), "lmax": a.lmax, "nrad": a.nrad, "rzones": a.rzones,
            "bands_deg": [round(math.degrees(x), 3) for x in be], "weights": a.weights, "orient": a.orient,
            "objective": a.objective, "source_lmax": lsrc, "stream": a.stream}
    if not a.stream:
        sha = instance_sha(inst)
        arrays = {"beta": inst["beta"], "rho0": inst["rho0"], "gamma": inst["gamma"], "rz": inst["rz"]}
        for b in inst["blocks"]:
            for k in ("U", "O", "g", "PE"):
                if b[k] is not None:
                    arrays[f"m{b['m']}_{k}"] = b[k]
            arrays[f"m{b['m']}_mult"] = b["mult"]
        if a.save_instance:
            np.savez_compressed(os.path.join(RUN_DIR, "instance.npz"), **arrays)
        array_sha = {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()[:16] for k, v in arrays.items()}
        emit({"case": "cert-instance", **meta, "instance_sha256": sha, "array_sha256_16": array_sha,
              "instance_file": "instance.npz" if a.save_instance else None,
              "seconds": round(time.perf_counter() - t, 1)})
    d = anchor_dir(inst)
    # Scale t by the largest block norm at lam0 so the backoff list is relative.
    Z = inst["na"] * inst["nr"]
    b1 = inst["block"](1) if a.stream else inst["blocks"][1]
    Q1, _ = assemble(b1, lam0[:Z], lam0[Z:], inst["beta"], inst["rz"], inst["nr"])
    qscale = float(np.abs(np.linalg.eigvalsh(Q1)).max())
    del b1, Q1
    lams = [lam0 + tb * qscale * d for tb in a.backoff]
    if a.stream:
        t = time.perf_counter()
        results, sha = certify_stream(inst, lams, log=emit)
        emit({"case": "cert-instance", **meta, "instance_sha256": sha, "seconds": round(time.perf_counter() - t, 1)})
    best = None
    for i, (tb, lam) in enumerate(zip(a.backoff, lams)):
        t = time.perf_counter()
        st, Dub, Df, recs = results[i] if a.stream else certify_point(inst, lam)
        m1 = next((r for r in recs if r.get("m") == 1), {})
        if recs and recs[0].get("status") == "precondition":
            emit({"case": "cert-precondition", "backoff_rel": tb, "reasons": recs[0]["reasons"][:20]})
        rec = {"case": "cert-point", "backoff_rel": tb, "status": st, "D_certified": Dub, "D_float": Df,
               "mu_min_rel": min((r["mu"] / r["scale"] for r in recs if "scale" in r), default=math.nan),
               "m1_mu_rel": m1.get("mu", math.nan) / m1.get("scale", 1.0),
               "m1_residual_term": m1.get("residual_term"), "seconds": round(time.perf_counter() - t, 1)}
        if st == "refused" and recs and "m" in recs[-1]:
            rec.update({"refused_m": recs[-1]["m"], "refused_estimate_rel": recs[-1].get("relative_estimate"),
                        "refused_mu": recs[-1].get("mu"), "refused_scale": recs[-1].get("scale")})
        emit(rec)
        if st == "certified" and (best is None or Dub < best[1]):
            best = (tb, Dub, Df, lam, recs)
    if best is None:
        emit({"case": "zone-certificate", "status": "refused"})
        return
    tb, Dub, Df, lam, recs = best
    np.save(os.path.join(RUN_DIR, "lam-certified.npy"), lam)
    emit({"case": "zone-certificate", "status": "certified", "D_certified": Dub,
          "D_certified_hex": float.hex(Dub), "D_certified_decimal_up": decimal_up(Dub), "D_float_at_point": Df,
          "backoff_rel": tb, "instance_sha256": sha,
          "lam_certified_sha256": hashlib.sha256(lam.tobytes()).hexdigest(),
          "blocks": [{k: r.get(k) for k in ("m", "n", "mu", "relative_estimate", "residual_norm", "assembly_norm",
                                            "quad_ub", "raw", "residual_term")} for r in recs]})


if __name__ == "__main__":
    main()
