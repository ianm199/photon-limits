"""Global-constraint bound for a homogeneous ball in a vector spherical-wave basis (no voxels).

  sphere_bound.py --R 0.3 --d 0.1 --chi 10+0.01j --lmax 8 16 24 32 --nrad 32 64 128 [--orient tangential]

The continuum version of the voxel `--sets global` problem (arXiv 2008.08168 Fig. 2): maximize the
radiated (or total) LDOS enhancement over polarizations P in the ball subject to the two real
constraints Re/Im P^H (chi^-1 P - G0 P - E_inc) = 0. P is expanded in orthonormal vector spherical
harmonics (T, Psi, Y) with radially piecewise-constant coefficients on nrad equal shells. G0 is
block diagonal in (l, m, M/N): the M block is the scalar kernel i k^3 j_l(k r<) h_l(k r>); the N
block acts on the (Psi, Y) components with kernel i k^3 w^h(r>) w^j(r<)^T, w = (D_l(kr),
sqrt(L) z_l(kr)/(kr)), D_l = [x z_l]'/x, plus the contact term -delta on the radial component.
The l = 0 radial sector has G0 = -1.

Checks before the bound: G blocks are symmetric with Asym G = k^3 u u^H (u = projections of the
regular waves), and the filled ball (P solving U P = E) reproduces the exact Mie LDOS.
The dual: eta <= 1 + min over (l1, l2) of sum_blocks r^H Q^-1 r / 4 with
Q = beta - l1 Herm(U) - l2 Asym(U), r = -conj(g)/(2 rho0) - l1 E + i l2 E, Q > 0 on every block
up to lmax (blocks above lmax are not checked, so this is a converged estimate, not a certificate).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize
from scipy.special import spherical_jn, spherical_yn

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "builder"))
import mie_ldos  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
K = 2 * math.pi
RHO0 = K**2 / (12 * math.pi)
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def radial_w(l, x, sector, kind):
    """w_l^{sector, kind}(x) with shape (..., c): M has one component, N has (Psi, Y)."""
    z = spherical_jn(l, x)
    zp = spherical_jn(l, x, derivative=True)
    if kind == "h":
        z = z + 1j * spherical_yn(l, x)
        zp = zp + 1j * spherical_yn(l, x, derivative=True)
    if sector == "M":
        return z[..., None].astype(np.complex128)
    D = z / x + zp
    return np.stack([D, math.sqrt(l * (l + 1)) * z / x], axis=-1).astype(np.complex128)


def radial_edges(R, nrad, cuts=()):
    """nrad equal radial cells with every cut (a fraction of R) inserted as an edge."""
    e = np.union1d(np.linspace(0.0, 1.0, nrad + 1), np.asarray(cuts, dtype=float))
    e = e[np.concatenate([[True], np.diff(e) > 1e-9])]
    return R * e


# Above this l, blocks() works with scaled Bessel functions: y_l(kr) overflows near r = 0 by l ~ 64.
L_SCALED = 40


def _log_dfact(n):
    """log n!! for odd n >= -1."""
    if n <= 0:
        return 0.0
    k = (n + 1) // 2
    return math.lgamma(2 * k + 1) - k * math.log(2) - math.lgamma(k + 1)


def _jhat(l, x, terms=40):
    """j_l(x) (2l + 1)!! / x^l from its power series; accurate for x^2 << 4l."""
    s = np.ones_like(x)
    t = np.ones_like(x)
    for k in range(1, terms):
        t = t * (-x * x / 2) / (k * (2 * l + 2 * k + 1))
        s = s + t
    return s


def _yhat(l, x):
    """y_l(x) x^(l + 1) / (2l - 1)!! by the upward recurrence yhat_{n+1} = yhat_n - x^2 yhat_{n-1} / ((2n + 1)(2n - 1)),
    which is stable for y. Returns (yhat_{l-1}, yhat_l)."""
    a, b = -np.cos(x), -np.cos(x) - x * np.sin(x)
    if l == 0:
        return None, a
    for n in range(1, l):
        a, b = b, b - x * x * a / ((2 * n + 1) * (2 * n - 1))
    return a, b


def radial_w_scaled(l, x, sector, kind):
    """(What, logS) with radial_w(l, x, sector, kind) = exp(logS)[..., None] * What, for l >= 2."""
    lx = np.log(x)
    if kind == "j":
        logS = l * lx - _log_dfact(2 * l + 1)
        jl, jm = _jhat(l, x), _jhat(l - 1, x)
        z = jl.astype(np.complex128)
        dz = ((2 * l + 1) * jm - l * jl).astype(np.complex128)
    else:
        logS = _log_dfact(2 * l - 1) - (l + 1) * lx
        eps = np.exp((2 * l + 1) * lx - _log_dfact(2 * l + 1) - _log_dfact(2 * l - 1))
        ym, yl = _yhat(l, x)
        jl, jm = _jhat(l, x), _jhat(l - 1, x)
        z = eps * jl + 1j * yl
        dz = eps * ((2 * l + 1) * jm - l * jl) + 1j * (x * x * ym / (2 * l - 1) - l * yl)
    if sector == "M":
        return z[..., None], logS
    return np.stack([dz, math.sqrt(l * (l + 1)) * z], axis=-1), logS - lx


def _flush(a):
    """Subnormal components to zero: they carry no accuracy, and the certifier refuses them."""
    tiny = 2.0**-1022
    a = np.array(a, copy=True)
    for p in ([a.real, a.imag] if np.iscomplexobj(a) else [a]):
        p[(p != 0) & (np.abs(p) < tiny)] = 0.0
    return a


def blocks_scaled(l, sector, R, nrad, q=32, edges=None):
    """blocks() for large l, with every Bessel product formed as exp(log scale) times O(1) factors."""
    if edges is None:
        edges = np.linspace(0.0, R, nrad + 1)
    nrad = len(edges) - 1
    a, b = edges[:-1], edges[1:]
    V = (b**3 - a**3) / 3
    t, wq = np.polynomial.legendre.leggauss(q)
    t, wq = 0.5 * (t + 1), 0.5 * wq
    r = a[:, None] + (b - a)[:, None] * t[None, :]
    wr = (b - a)[:, None] * wq[None, :] * r**2
    Wj, sj = radial_w_scaled(l, K * r, sector, "j")
    Wh, sh = radial_w_scaled(l, K * r, sector, "h")
    # Per-cell references: j scaled at the outer edge, h at the inner edge, so every ratio is <= 1.
    _, sjb = radial_w_scaled(l, K * b, sector, "j")
    _, sha = radial_w_scaled(l, K * np.where(a > 0, a, b), sector, "h")
    Jh = np.einsum("nq,nqc->nc", wr * np.exp(sj - sjb[:, None]), Wj)
    # H on the innermost cell enters only r_i > r_j pairs, which it never has.
    eh = np.where((a > 0)[:, None], sh - sha[:, None], -np.inf)
    Hh = np.einsum("nq,nqc->nc", wr * np.exp(eh), Wh)
    rp = a[:, None, None] + (r - a[:, None])[:, :, None] * t[None, None, :]
    wrp = (r - a[:, None])[:, :, None] * wq[None, None, :] * rp**2
    Wjp, sjp = radial_w_scaled(l, K * rp, sector, "j")
    # h at the outer node times j at the inner node: the scale sh + sjp <= log(1 / (x (2l + 1))).
    inner = np.einsum("nqs,nqsc->nqc", wrp * np.exp(sjp + sh[:, :, None]), Wjp)
    F = np.einsum("nq,nqc,nqd->ncd", wr, Wh, inner)
    c = Jh.shape[1]
    n = nrad
    s = np.sqrt(V)
    G = np.zeros((c, n, c, n), dtype=np.complex128)
    # r_i > r_j: H_i J_j = Hh_i Jh_j exp(sha_i + sjb_j), with b_j <= a_i.
    scale = np.exp(np.clip(sha[:, None] + sjb[None, :], None, 700))
    outer = np.einsum("ic,jd,ij->cidj", Hh / s[:, None], Jh / s[:, None], scale)
    low = np.tril(np.ones((n, n), dtype=bool), -1)
    G += np.where(low[None, :, None, :], outer, 0)
    G += np.where(low.T[None, :, None, :], np.transpose(outer, (2, 3, 0, 1)), 0)
    diag = (F + np.transpose(F, (0, 2, 1))) / V[:, None, None]
    for cc in range(c):
        for dd in range(c):
            G[cc, np.arange(n), dd, np.arange(n)] += diag[:, cc, dd]
    G = 1j * K**3 * G.reshape(c * n, c * n)
    if sector == "N":
        G[np.arange(n, 2 * n), np.arange(n, 2 * n)] -= 1.0
    u = (Jh * np.exp(sjb)[:, None] / s[:, None]).T.reshape(-1)
    return _flush(G), _flush(u)


def blocks(l, sector, R, nrad, q=32, edges=None):
    """(G, u): the sector's Green block on the orthonormal shell basis, index (component, shell),
    and u_i = int_shell r^2 w^j dr / sqrt(V_i)."""
    if l > L_SCALED:
        return blocks_scaled(l, sector, R, nrad, q, edges)
    if edges is None:
        edges = np.linspace(0.0, R, nrad + 1)
    nrad = len(edges) - 1
    a, b = edges[:-1], edges[1:]
    V = (b**3 - a**3) / 3
    t, wq = np.polynomial.legendre.leggauss(q)
    t, wq = 0.5 * (t + 1), 0.5 * wq
    r = a[:, None] + (b - a)[:, None] * t[None, :]                           # (n, q)
    wr = (b - a)[:, None] * wq[None, :] * r**2
    Wj = radial_w(l, K * r, sector, "j")                                      # (n, q, c)
    Wh = radial_w(l, K * r, sector, "h")
    J = np.einsum("nq,nqc->nc", wr, Wj)
    H = np.einsum("nq,nqc->nc", wr, Wh)
    # Inner integral from a_i to each outer node: r' = a + (r - a) s.
    rp = a[:, None, None] + (r - a[:, None])[:, :, None] * t[None, None, :]  # (n, q, q)
    wrp = (r - a[:, None])[:, :, None] * wq[None, None, :] * rp**2
    inner = np.einsum("nqs,nqsc->nqc", wrp, radial_w(l, K * rp, sector, "j"))
    F = np.einsum("nq,nqc,nqd->ncd", wr, Wh, inner)                          # (n, c, c)
    c = J.shape[1]
    n = nrad
    s = np.sqrt(V)
    G = np.zeros((c, n, c, n), dtype=np.complex128)
    outer = np.einsum("ic,jd->cidj", H / s[:, None], J / s[:, None])          # r_i > r_j part
    low = np.tril(np.ones((n, n), dtype=bool), -1)
    G += np.where(low[None, :, None, :], outer, 0)
    G += np.where(low.T[None, :, None, :], np.transpose(outer, (2, 3, 0, 1)), 0)
    diag = (F + np.transpose(F, (0, 2, 1))) / V[:, None, None]
    for cc in range(c):
        for dd in range(c):
            G[cc, np.arange(n), dd, np.arange(n)] += diag[:, cc, dd]
    G = 1j * K**3 * G.reshape(c * n, c * n)
    if sector == "N":
        G[np.arange(n, 2 * n), np.arange(n, 2 * n)] -= 1.0
    u = (J / s[:, None]).T.reshape(-1)
    return G, u


def source(l, sector, orient, xs):
    """(s, t, mult): E = -k^2 s u, g = i k^3 t u^T for one m; mult counts the equal m blocks."""
    A = math.sqrt((2 * l + 1) / (4 * math.pi))
    h = spherical_jn(l, xs) + 1j * spherical_yn(l, xs)
    hp = spherical_jn(l, xs, derivative=True) + 1j * spherical_yn(l, xs, derivative=True)
    Dh = h / xs + hp
    if orient == "tangential":
        C = A / 2
        if sector == "M":
            return 1j * C * h, -1j * C * h, 2
        return -C * Dh, -C * Dh, 2
    if sector == "M":
        return 0.0, 0.0, 0
    return A * math.sqrt(l * (l + 1)) * h / xs, A * math.sqrt(l * (l + 1)) * h / xs, 1


def build(R, d, chi, lmax, nrad, orient, edges=None):
    xs = K * (R + d)
    out = []
    for l in range(1, lmax + 1):
        for sector in ("M", "N"):
            G, u = blocks(l, sector, R, nrad, edges=edges)
            s, t, mult = source(l, sector, orient, xs)
            out.append(dict(l=l, sector=sector, G=G, u=u, E=-K**2 * s * u, g=1j * K**3 * t * u, mult=mult))
    return out


def checks(bl, R, d, chi, orient):
    sym = max(float(np.abs(b["G"] - b["G"].T).max() / np.abs(b["G"]).max()) for b in bl)
    asym = max(float(np.abs((b["G"] - b["G"].conj().T) / 2j - K**3 * np.outer(b["u"], b["u"].conj())).max()
                     / (K**3 * np.abs(b["u"]).max() ** 2)) for b in bl)
    gP, PP = 0.0, 0.0
    for b in bl:
        if b["mult"]:
            P = np.linalg.solve(np.eye(len(b["u"])) / chi - b["G"], b["E"])
            gP += b["mult"] * complex(b["g"] @ P)
            PP += b["mult"] * float(np.real(np.vdot(P, P)))
    eta = 1 - gP.real / (2 * RHO0)
    eta_rad = eta - K * chi.imag / abs(chi) ** 2 / (2 * RHO0) * PP
    radial, tang, _ = mie_ldos.mie_ldos(R, R + d, chi)
    mie = tang if orient == "tangential" else radial
    mie_rad = mie_radiated(R, R + d, chi, orient)
    return dict(g_sym_relerr=sym, asym_rank1_relerr=asym, eta_ball=eta, eta_mie=mie, ball_relerr=eta / mie - 1,
                eta_rad_ball=eta_rad, eta_rad_mie=mie_rad, ball_rad_relerr=eta_rad / mie_rad - 1,
                mie_rad_lossless_vs_total=mie_radiated(R, R + d, chi.real, orient)
                / mie_ldos.mie_ldos(R, R + d, chi.real)[1 if orient == "tangential" else 0] - 1)


def mie_radiated(a, r0, chi, orient, nmax=80):
    """Radiative decay rate over vacuum from the outgoing multipoles (Ruppin 1982), with the sign
    convention of mie_ldos (total = 1 - Re sum ...); for real chi it must equal the total rate."""
    m = np.sqrt(1 + complex(chi))
    n, an, bn = mie_ldos.mie_coefficients(K * a, m, nmax)
    x0 = K * r0
    jn, dj = mie_ldos._riccati(n, x0, "j")
    hn, dh = mie_ldos._riccati(n, x0, "h")
    if orient == "radial":
        return float(1.5 * np.sum((2 * n + 1) * n * (n + 1) * np.abs((jn - an * hn) / x0) ** 2))
    return float(0.75 * np.sum((2 * n + 1) * (np.abs(jn - bn * hn) ** 2 + np.abs((dj - an * dh) / x0) ** 2)))


def dual_dense(bl, chi, beta, l1, l2):
    """The dual value by Cholesky on every block: the cross-check for dual()."""
    U0 = 1 / chi + 1
    if beta - l1 * U0.real - l2 * U0.imag <= 0:
        return np.inf
    tot = 0.0
    for b in bl:
        n = len(b["u"])
        U = np.eye(n) / chi - b["G"]
        Q = beta * np.eye(n) - l1 * 0.5 * (U + U.conj().T) - l2 * (U - U.conj().T) / 2j
        try:
            L = np.linalg.cholesky(Q)
        except np.linalg.LinAlgError:
            return np.inf
        if b["mult"]:
            r = -np.conj(b["g"]) / (2 * RHO0) - l1 * b["E"] + 1j * l2 * b["E"]
            y = np.linalg.solve(L, r)
            tot += b["mult"] * float(np.real(np.vdot(y, y))) / 4
    return tot


def dual(bl, chi, objective):
    D, beta, gam = dual_fn(bl, chi, objective)
    l2 = 2.0 / gam
    best = None
    for start in ([0.0, l2], [0.0, 10 * l2], [0.0, 0.1 * l2], [0.0, 0.01 * l2]):
        res = minimize(D, start, method="Nelder-Mead",
                       options={"xatol": 1e-12, "fatol": 1e-13, "maxiter": 4000, "maxfev": 4000,
                                "initial_simplex": [start, [start[0] + 0.2 * start[1], start[1]],
                                                    [start[0], 1.5 * start[1]]]})
        if best is None or res.fun < best.fun:
            best = res
    check = dual_dense(bl, chi, beta, *best.x)
    return 1 + best.fun, best.x, best.nfev, 1 + check


def dual_fn(bl, chi, objective):
    """The dual function of (l1, l2). With Asym G = k^3 u u^H and u real, Asym U = -gamma - k^3 u u^H
    and both conj(g) and E are multiples of u, so in the eigenbasis of Herm U each block's Q is
    diagonal plus rank one and r^H Q^-1 r = |alpha|^2 s / (1 + l2 k^3 s), s = u^H Dg^-1 u."""
    gam = chi.imag / abs(chi) ** 2
    beta = K * gam / (2 * RHO0) if objective == "radiative" else 0.0
    prep = []
    for b in bl:
        n = len(b["u"])
        U = np.eye(n) / chi - b["G"]
        d, Vh = np.linalg.eigh(0.5 * (U + U.conj().T))
        w2 = np.abs(Vh.conj().T @ b["u"]) ** 2
        un = float(b["u"] @ b["u"])
        # alpha_g, alpha_e: conj(g) = alpha_g u, E = alpha_e u.
        ag = complex(np.conj(b["g"]) @ b["u"]) / un
        ae = complex(b["E"] @ b["u"]) / un
        prep.append((d, w2, ag, ae, b["mult"]))
    U0 = 1 / chi + 1

    def D(lv):
        l1, l2 = lv
        if beta - l1 * U0.real - l2 * U0.imag <= 0:
            return np.inf
        tot = 0.0
        for d, w2, ag, ae, mult in prep:
            Dg = beta + l2 * gam - l1 * d
            neg = int((Dg <= 0).sum())
            if neg > 1 or (Dg == 0).any():
                return np.inf
            s = float(np.sum(w2 / Dg))
            den = 1 + l2 * K**3 * s
            # Q = diag(Dg) + c w w^H with c = l2 k^3: positive definite iff det Q = det(Dg) den > 0,
            # given at most one negative Dg (interlacing). One negative entry needs c > 0 and den < 0:
            # the radiation term carries the resonant mode.
            if (neg == 0 and den <= 0) or (neg == 1 and (l2 <= 0 or den >= 0)):
                return np.inf
            if mult:
                alpha = -ag / (2 * RHO0) + (-l1 + 1j * l2) * ae
                tot += mult * abs(alpha) ** 2 * s / den / 4
        return tot

    return D, beta, gam


def shells_dual(bl, chi, objective, shell_of_cell, S, start, iters=200, tol=1e-12):
    """Dual of the shell-constrained problem: one complex constraint P^H Pi_k (U P - E) = 0 per
    shell k (Pi_k masks the radial cells in shell k), multipliers (l1_k, l2_k). Every block keeps
    Q = beta - sum_k [l1_k Herm(Pi_k U) + l2_k Asym(Pi_k U)] and r = -conj(g)/(2 rho0) -
    sum_k (l1_k - i l2_k) Pi_k E. Damped Newton on the convex dual: the gradient is the constraint
    residual at x = Q^-1 r / 2 and the Hessian is Re(v_j^H Q^-1 v_k) / 2, v_j = dr_j - 2 dQ_j x.
    Every feasible iterate is itself a valid dual value."""
    gam = chi.imag / abs(chi) ** 2
    beta = K * gam / (2 * RHO0) if objective == "radiative" else 0.0
    U0 = 1 / chi + 1
    prep = []
    for b in bl:
        n = len(b["u"])
        U = np.eye(n) / chi - b["G"]
        cell = np.tile(shell_of_cell, n // len(shell_of_cell))
        masks = np.stack([cell == k for k in range(S)]).astype(float)            # (S, n)
        prep.append((U, masks, b))

    def evaluate(lam, want_grad):
        l1, l2 = lam[:S], lam[S:]
        if np.any(beta - l1 * U0.real - l2 * U0.imag <= 0):
            return np.inf, None, None
        val, grad, hess = 0.0, np.zeros(2 * S), np.zeros((2 * S, 2 * S))
        for U, masks, b in prep:
            w1 = masks.T @ l1                                                    # per-index l1
            w2 = masks.T @ l2
            # Herm(diag(w1) U) etc. summed over shells.
            WU1 = w1[:, None] * U
            WU2 = w2[:, None] * U
            Q = beta * np.eye(len(U)) - 0.5 * (WU1 + WU1.conj().T) - (WU2 - WU2.conj().T) / 2j
            try:
                L = np.linalg.cholesky(Q)
            except np.linalg.LinAlgError:
                return np.inf, None, None
            if not b["mult"] and not want_grad:
                continue
            r = -np.conj(b["g"]) / (2 * RHO0) - (w1 - 1j * w2) * b["E"]
            x = 0.5 * np.linalg.solve(L.conj().T, np.linalg.solve(L, r))
            m = b["mult"]
            if m == 0:
                continue
            val += m * float(np.real(np.vdot(r, x))) / 2
            if want_grad:
                Ux, E = U @ x, b["E"]
                Mx = masks * x[None, :]                                          # Pi_k x, (S, n)
                UhMx = (U.conj().T @ Mx.T).T                                     # U^H Pi_k x
                MUx = masks * Ux[None, :]                                        # Pi_k U x
                ME = masks * E[None, :]
                # residual: x^H Pi_k (U x - E)
                res = np.conj(x)[None, :] * (MUx - ME)
                res = res.sum(axis=1)
                grad[:S] += m * res.real
                grad[S:] += m * res.imag
                # v_j = dr_j - 2 dQ_j x
                v1 = -ME + (MUx + UhMx)
                v2 = 1j * ME + (MUx - UhMx) / 1j
                Vm = np.concatenate([v1, v2]).T                                  # (n, 2S)
                Y = np.linalg.solve(L, Vm)
                hess += m * 0.5 * np.real(Y.conj().T @ Y)
        return val, grad, hess

    lam = np.asarray(start, dtype=float)
    f, g, H = evaluate(lam, True)
    assert np.isfinite(f), "start point is not dual feasible"
    hist = []
    for it in range(iters):
        reg = 1e-14 * np.abs(np.diag(H)).max()
        step = -np.linalg.solve(H + reg * np.eye(2 * S), g)
        dec = float(-g @ step)
        t = 1.0
        while t > 1e-12:
            fn, gn, Hn = evaluate(lam + t * step, True)
            if np.isfinite(fn) and fn <= f - 0.25 * t * dec:
                break
            t *= 0.5
        if t <= 1e-12:
            break
        lam, f, g, H = lam + t * step, fn, gn, Hn
        hist.append((it, 1 + f, dec, t))
        if dec < tol * (1 + abs(f)):
            break
    return 1 + f, lam, hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, required=True)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--orient", choices=["tangential", "radial"], default="tangential")
    ap.add_argument("--objective", choices=["radiative", "total"], default="radiative")
    ap.add_argument("--lmax", type=int, nargs="+", default=[8, 16, 24, 32])
    ap.add_argument("--nrad", type=int, nargs="+", default=[32, 64, 128])
    ap.add_argument("--shells", type=float, nargs="*", default=None,
                    help="inner radii over R of the constraint shells (a core below the first is its own shell); "
                         "2008.08168 Fig. 2 uses 0.6 0.85 0.87 0.89 0.91 0.93 0.95 0.97")
    ap.add_argument("--per-cell", action="store_true", help="one constraint shell per radial cell")
    a = ap.parse_args()
    if a.shells is not None or a.per_cell:
        return main_shells(a)
    for nrad in a.nrad:
        full = build(a.R, a.d, a.chi, max(a.lmax), nrad, a.orient)
        emit({"case": "sphere-check", "R": a.R, "nrad": nrad, "lmax": max(a.lmax),
              **checks(full, a.R, a.d, a.chi, a.orient)})
        for lmax in a.lmax:
            t = time.perf_counter()
            eta, lam, nfev, eta_dense = dual([b for b in full if b["l"] <= lmax], a.chi, a.objective)
            emit({"case": "sphere-bound", "R": a.R, "d": a.d, "chi": str(a.chi), "orient": a.orient,
                  "objective": a.objective, "nrad": nrad, "lmax": lmax, "eta_bound": eta, "eta_dense_check": eta_dense,
                  "l1": float(lam[0]), "l2": float(lam[1]), "nfev": nfev, "seconds": round(time.perf_counter() - t, 1)})


def main_shells(a):
    cuts = sorted(a.shells or [])
    lmax = max(a.lmax)
    for nrad in a.nrad:
        edges = radial_edges(a.R, nrad, cuts)
        mid = 0.5 * (edges[1:] + edges[:-1]) / a.R
        if a.per_cell:
            shell_of_cell = np.arange(len(mid))
        else:
            shell_of_cell = np.searchsorted(np.array(cuts), mid, side="right")
        S = int(shell_of_cell.max()) + 1
        bl = build(a.R, a.d, a.chi, lmax, nrad, a.orient, edges=edges)
        t = time.perf_counter()
        eta_g, lam_g, _, _ = dual(bl, a.chi, a.objective)
        emit({"case": "sphere-global", "R": a.R, "cells": len(mid), "lmax": lmax, "eta_bound": eta_g,
              "seconds": round(time.perf_counter() - t, 1)})
        t = time.perf_counter()
        start = np.concatenate([np.full(S, lam_g[0]), np.full(S, lam_g[1])])
        eta, lam, hist = shells_dual(bl, a.chi, a.objective, shell_of_cell, S, start)
        for it, v, dec, step in hist[:: max(1, len(hist) // 20)] + hist[-1:]:
            emit({"case": "shells-progress", "it": it, "eta": v, "newton_decrement": dec, "step": step})
        emit({"case": "sphere-shells", "R": a.R, "d": a.d, "chi": str(a.chi), "orient": a.orient,
              "objective": a.objective, "cells": len(mid), "lmax": lmax, "shells": S,
              "shell_mode": "per-cell" if a.per_cell else "cuts", "cuts": cuts, "eta_bound": eta,
              "eta_global": eta_g, "newton_iters": len(hist),
              "last_decrement": hist[-1][2] if hist else None, "seconds": round(time.perf_counter() - t, 1)})


if __name__ == "__main__":
    main()
