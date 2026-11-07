"""Radiated-power bound for the 2008.08168 ball with constraints local in radius and polar angle.

  sphere_zones.py --R 0.3 --lmax 24 --nrad 32 --bands 8 [--band-edges-deg 0 10 20 ...] [--rzones cell|N]

A zone is a radial group of cells times a polar band theta1 <= theta < theta2, theta measured from
the z axis through the dipole. Multiplying by the band's indicator keeps m, couples every l and
mixes the T and Psi components, so the problem splits into one block per m with shared multipliers:
for zone z, Pi_z = O_band (x) diag(radial mask) on the index (l, component, radial cell), with
O_band[(l,a),(l',b)] = int_band conj(W_lm^a) . W_l'm^b dOmega, W in {T, Psi, Y}. For P in the
l <= lmax model S the constraint is P^H (Pi_z U P - c_z) = 0 with c_z = S^H Pi_z E: a band mixes l,
so c_z takes the incident field from a larger expansion (--source-lmax) through rectangular
overlaps, not the l <= lmax field alone. Every dual-feasible point bounds the model. The model
restricts P, so the optimized value can rise as lmax and nrad grow; it is not a continuum bound.

Gates, in order: the expansion of the incident field matches the free-space dyadic Green's function
pointwise; the band overlaps sum to the identity; one band reproduces the shell bound.

--band-smooth EPS replaces indicators by a nonnegative C-infinity partition of unity with
ramps of half-width EPS radians. EPS=0 uses the original arithmetic. See band_quadrature for
the rule and test_band_smooth.py for accuracy checks. Smoothing interior edges does not remove
the pole singularity of unequal theta/phi frame weights; nor are compact ramps analytic.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
from scipy.special import expit, roots_legendre, spherical_jn, sph_harm_y

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "builder"))
import mie_ldos  # noqa: E402
import sphere_bound as sb  # noqa: E402

K, RHO0 = sb.K, sb.RHO0
RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def ylm(l, m, th):
    """Y_lm(theta, phi = 0), Condon-Shortley, real for phi = 0."""
    return np.real(sph_harm_y(l, m, th, 0.0)) if l >= abs(m) else np.zeros_like(th)


def dylm(l, m, th):
    """d Y_lm / d theta at phi = 0: m cot(theta) Y_lm + sqrt((l-m)(l+m+1)) Y_l,m+1."""
    out = m / np.tan(th) * ylm(l, m, th) if m else np.zeros_like(th)
    if m + 1 <= l:
        out = out + math.sqrt((l - m) * (l + m + 1)) * ylm(l, m + 1, th)
    return out


def angular_index(m, lmax):
    """[(l, comp)] in block order: per l, T, Psi, Y (l = 0 has only Y and appears for m = 0)."""
    idx = []
    for l in range(abs(m), lmax + 1):
        if l == 0:
            idx.append((0, "Y"))
        else:
            idx += [(l, "T"), (l, "P"), (l, "Y")]
    return idx


def validate_band_smooth(bands, band_smooth):
    """Validate the smooth partition; leave historical sharp-band inputs untouched."""
    if not math.isfinite(band_smooth) or band_smooth < 0:
        raise ValueError("band-smooth must be finite and nonnegative")
    if band_smooth == 0:
        return
    b = np.asarray(bands, dtype=float)
    if (b.ndim != 2 or b.shape[1] != 2 or len(b) == 0 or not np.all(np.isfinite(b))
            or b[0, 0] != 0 or b[-1, 1] != math.pi or np.any(b[:, 1] <= b[:, 0])
            or np.any(b[:-1, 1] != b[1:, 0])):
        raise ValueError("smooth bands must partition [0, pi] in increasing order")
    if len(b) > 1 and band_smooth >= min(b[0, 1], math.pi - b[-1, 0]):
        raise ValueError("band-smooth must leave a constant neighborhood of each pole")


def band_partition(th, bands, band_smooth=0.0):
    """phi[b,...], nonnegative and summing to one, including at both poles.

    At edge e use S(t)=exp(-1/t)/(exp(-1/t)+exp(-1/(1-t))), t=(theta-e+eps)/(2eps),
    extended by 0 and 1. Differences of the ordered cumulative steps give the partition.
    This also permits overlapping ramps, without negative weights or renormalization.
    """
    validate_band_smooth(bands, band_smooth)
    th = np.asarray(th, dtype=float)
    if np.any(~np.isfinite(th)) or np.any((th < 0) | (th > math.pi)):
        raise ValueError("theta must lie in [0, pi]")
    edge = np.asarray([b[1] for b in bands[:-1]])
    edge = edge.reshape((-1,) + (1,) * th.ndim)
    if band_smooth == 0:
        step = (th >= edge).astype(float)
    else:
        t = (th - edge + band_smooth) / (2 * band_smooth)
        step = np.zeros_like(t)
        step[t >= 1] = 1
        inside = (t > 0) & (t < 1)
        u = t[inside]
        step[inside] = expit(1 / (1 - u) - 1 / u)
    ends = np.ones((1,) + th.shape), np.zeros((1,) + th.shape)
    cumulative = np.concatenate((ends[0], step, ends[1]), axis=0)
    return cumulative[:-1] - cumulative[1:]


def band_quadrature(bands, band_smooth, degree, q=None, refinement=1):
    """Composite Gauss-Legendre in theta, returning theta, 2*pi*sin(theta)*dtheta, phi.

    Split at every edge and e +/- eps. Each panel of width h uses
    n=max(64, ceil(degree*h/2)+16), or q if supplied; refinement multiplies n.
    Here degree is the sum of the two angular orders (2*J for a projection residual).
    Nodes exclude the poles. The n-node rule is exact through polynomial degree 2*n-1;
    on a panel its error is h**(2*n+1)*(n!)**4/((2*n+1)*((2*n)!)**3) times f^(2*n)(xi).
    We do not enclose that derivative: numerical accuracy is checked by doubling n.
    The tests require <1e-13 overlap/partition errors, including narrow/overlapping ramps.
    """
    validate_band_smooth(bands, band_smooth)
    if degree < 0 or refinement < 1 or int(refinement) != refinement or (q is not None and q < 1):
        raise ValueError("invalid angular quadrature order/refinement")
    edges = np.asarray([bands[0][0], *[b[1] for b in bands]])
    cuts = edges
    if band_smooth:
        cuts = np.unique(np.concatenate((edges, edges[1:-1] - band_smooth,
                                          edges[1:-1] + band_smooth)))
    ts, ws = [], []
    rules = {}
    for a, b in zip(cuts[:-1], cuts[1:]):
        n = int(refinement) * (int(q) if q is not None else max(64, math.ceil(degree * (b-a)/2) + 16))
        if n not in rules:
            rules[n] = roots_legendre(n)
        x, w = rules[n]
        th = a + (b-a) * (x+1)/2
        ts.append(th)
        ws.append(math.pi * (b-a) * w * np.sin(th))
    th, w = np.concatenate(ts), np.concatenate(ws)
    return th, w, band_partition(th, bands, band_smooth)


def smooth_overlaps_rect(m, lmax, lsrc, bands, kind, band_smooth, q=None):
    """Smooth overlaps in the original (r, theta, phi) frame, band-major tensor order."""
    th, w, phi = band_quadrature(bands, band_smooth, lmax + lsrc, q)
    _, C = frame_components(m, lmax, th)
    _, D = frame_components(m, lsrc, th) if lsrc != lmax else (None, C)
    out = []
    for p in phi:
        active = p > 0
        left = C[:, :, active].conj().reshape(len(C), -1)
        right = D[:, :, active]
        wp = w[active] * p[active]
        for tensor in weight_tensors(kind):
            weighted = np.einsum("ij,bjq->biq", tensor, right) * wp
            out.append(left @ weighted.reshape(len(D), -1).T)
    return out


def overlaps(m, lmax, bands, q=None, band_smooth=0.0):
    """O[b] for each band: the angular overlap matrix on angular_index(m, lmax)."""
    validate_band_smooth(bands, band_smooth)
    if band_smooth:
        return angular_index(m, lmax), smooth_overlaps_rect(m, lmax, lmax, bands, "iso", band_smooth, q)
    idx = angular_index(m, lmax)
    q = q or 2 * lmax + 16
    tg, wg = np.polynomial.legendre.leggauss(q)
    out = []
    for th1, th2 in bands:
        th = 0.5 * (th2 - th1) * (tg + 1) + th1
        w = 0.5 * (th2 - th1) * wg * np.sin(th) * 2 * math.pi
        s = np.sin(th)
        ls = sorted({l for l, _ in idx})
        Y = {l: ylm(l, m, th) for l in ls}
        dY = {l: dylm(l, m, th) for l in ls}
        A = len(idx)
        O = np.zeros((A, A), dtype=np.complex128)
        for i, (l, a) in enumerate(idx):
            for j, (lp, b) in enumerate(idx):
                if (a == "Y") != (b == "Y"):
                    continue
                if a == "Y":
                    O[i, j] = np.sum(w * Y[l] * Y[lp])
                    continue
                nrm = 1 / math.sqrt(l * (l + 1) * lp * (lp + 1))
                if a == b:
                    f = dY[l] * dY[lp] + (m * m * Y[l] * Y[lp] / s**2 if m else 0)
                    O[i, j] = nrm * np.sum(w * f)
                else:
                    f = (dY[l] * Y[lp] + Y[l] * dY[lp]) / s
                    O[i, j] = nrm * (1j * m if a == "P" else -1j * m) * np.sum(w * f)
        out.append(O)
    return idx, out


def frame_components(m, lmax, th):
    """Local-frame (r, theta, phi) components of each angular basis function at phi = 0: (A, 3, q)."""
    idx = angular_index(m, lmax)
    s = np.sin(th)
    out = np.zeros((len(idx), 3, len(th)), dtype=np.complex128)
    cache = {}
    for i, (l, a) in enumerate(idx):
        if l not in cache:
            cache[l] = (ylm(l, m, th), dylm(l, m, th))
        y, dy = cache[l]
        if a == "Y":
            out[i, 0] = y
            continue
        rl = 1 / math.sqrt(l * (l + 1))
        if a == "T":
            out[i, 1] = 1j * m * y / s * rl
            out[i, 2] = -dy * rl
        else:
            out[i, 1] = dy * rl
            out[i, 2] = 1j * m * y / s * rl
    return idx, out


def weight_tensors(kind):
    """Hermitian 3x3 weights in the local (r, theta, phi) frame for each constraint set."""
    e = np.eye(3)
    if kind == "iso":
        return [e]
    if kind == "pol":
        return [np.diag([1.0, 0, 0]), np.diag([0, 1.0, 1.0])]
    if kind == "diag":
        return [np.diag(v) for v in e]
    # Only m >= 0 blocks are built and m = 1 counts twice. That holds for weights A with RAR = A,
    # R = diag(1, 1, -1): the m -> -m map sends the overlap of A to that of RAR. Weights mixing phi
    # with r or theta flip sign there; the y -> -y mirror symmetry of a tangential (x) dipole makes
    # their optimal multipliers zero, so "sym" is the complete set for this source.
    ws = [np.diag(v) for v in e]
    pairs = ((0, 1),) if kind == "sym" else ((0, 1), (0, 2), (1, 2))
    if kind == "full":
        raise SystemExit("full: phi-mixing weights need explicit -m blocks; use sym")
    for i, j in pairs:
        S = np.zeros((3, 3), dtype=np.complex128)
        S[i, j] = S[j, i] = 1.0
        A = np.zeros((3, 3), dtype=np.complex128)
        A[i, j], A[j, i] = 1j, -1j
        ws += [S, A]
    return ws


def overlaps_tensor(m, lmax, bands, kind, q=None, band_smooth=0.0):
    """O[b * nw + w] = int_band conj(c_a)^T A_w c_b dOmega on angular_index(m, lmax)."""
    validate_band_smooth(bands, band_smooth)
    if band_smooth:
        return angular_index(m, lmax), smooth_overlaps_rect(m, lmax, lmax, bands, kind, band_smooth, q)
    q = q or 2 * lmax + 16
    tg, wg = np.polynomial.legendre.leggauss(q)
    ws = weight_tensors(kind)
    out = []
    for th1, th2 in bands:
        th = 0.5 * (th2 - th1) * (tg + 1) + th1
        w = 0.5 * (th2 - th1) * wg * np.sin(th) * 2 * math.pi
        idx, C = frame_components(m, lmax, th)
        for A in ws:
            AC = np.einsum("ij,bjq->biq", A, C)
            out.append(np.einsum("aiq,biq,q->ab", np.conj(C), AC, w))
    return idx, out


def overlaps_rect(m, lmax, lsrc, bands, kind, q=None, band_smooth=0.0):
    """O[b * nw + w] = int_band conj(c_a)^T A_w c_s dOmega, a on angular_index(m, lmax), s on
    angular_index(m, lsrc)."""
    validate_band_smooth(bands, band_smooth)
    if band_smooth:
        return smooth_overlaps_rect(m, lmax, lsrc, bands, kind, band_smooth, q)
    q = q or lmax + lsrc + 16
    tg, wg = np.polynomial.legendre.leggauss(q)
    ws = weight_tensors(kind)
    out = []
    for th1, th2 in bands:
        th = 0.5 * (th2 - th1) * (tg + 1) + th1
        w = 0.5 * (th2 - th1) * wg * np.sin(th) * 2 * math.pi
        _, Cs = frame_components(m, lmax, th)
        _, Cb = frame_components(m, lsrc, th)
        for A in ws:
            AC = np.einsum("ij,bjq->biq", A, Cb)
            out.append(np.einsum("aiq,biq,q->ab", np.conj(Cs), AC, w))
    return out


def regular_u(l, sector, edges, q=32):
    """u_i = int_cell r^2 w^j dr / sqrt(V_i), index (component, cell): the regular part of sb.blocks."""
    a, b = edges[:-1], edges[1:]
    V = (b**3 - a**3) / 3
    t, wq = np.polynomial.legendre.leggauss(q)
    t, wq = 0.5 * (t + 1), 0.5 * wq
    r = a[:, None] + (b - a)[:, None] * t[None, :]
    wr = (b - a)[:, None] * wq[None, :] * r**2
    J = np.einsum("nq,nqc->nc", wr, sb.radial_w(l, K * r, sector, "j"))
    return (J / np.sqrt(V)[:, None]).T.reshape(-1)


def source_vec(m, lsrc, edges, R, d, orient):
    """The incident field on angular_index(m, lsrc) x radial cells, as in block's E."""
    nrad = len(edges) - 1
    idx = angular_index(m, lsrc)
    E = np.zeros(len(idx) * nrad, dtype=np.complex128)
    if not ((orient == "tangential" and abs(m) == 1) or (orient == "radial" and m == 0)):
        return E
    xs = K * (R + d)
    pos = 0
    for l in sorted({l for l, _ in idx}):
        if l == 0:
            pos += nrad
            continue
        sM, _ = source_m(l, "M", m, orient, xs)
        sN, _ = source_m(l, "N", m, orient, xs)
        E[pos:pos + nrad] = -K**2 * sM * regular_u(l, "M", edges)
        E[pos + nrad:pos + 3 * nrad] = -K**2 * sN * regular_u(l, "N", edges)
        pos += 3 * nrad
    return E


def zone_sources(Orect, Ebig, rz):
    """c_z = S^H Pi_z E for every zone z = (angular index, radial zone), shape (Z, n)."""
    nrad = len(rz)
    nr = int(rz.max()) + 1
    onehot = np.stack([rz == k for k in range(nr)]).astype(float)
    Y = Ebig.reshape(Orect[0].shape[1], nrad)
    out = [(O @ Y)[None, :, :] * onehot[:, None, :] for O in Orect]               # (nr, A, nrad) each
    return np.stack(out).reshape(len(Orect) * nr, -1)


def block(m, lmax, edges, R, d, chi, orient):
    """(U, E, g, mult) for one m: index (l, comp, radial cell) in angular_index order."""
    nrad = len(edges) - 1
    idx = angular_index(m, lmax)
    n = len(idx) * nrad
    G = np.zeros((n, n), dtype=np.complex128)
    E = np.zeros(n, dtype=np.complex128)
    g = np.zeros(n, dtype=np.complex128)
    xs = K * (R + d)
    excited = (orient == "tangential" and abs(m) == 1) or (orient == "radial" and m == 0)
    pos = 0
    for l in sorted({l for l, _ in idx}):
        if l == 0:
            G[pos:pos + nrad, pos:pos + nrad] = -np.eye(nrad)
            pos += nrad
            continue
        GM, uM = sb.blocks(l, "M", R, nrad, edges=edges)
        GN, uN = sb.blocks(l, "N", R, nrad, edges=edges)
        G[pos:pos + nrad, pos:pos + nrad] = GM
        G[pos + nrad:pos + 3 * nrad, pos + nrad:pos + 3 * nrad] = GN
        if excited:
            sM, tM = source_m(l, "M", m, orient, xs)
            sN, tN = source_m(l, "N", m, orient, xs)
            E[pos:pos + nrad] = -K**2 * sM * uM
            g[pos:pos + nrad] = 1j * K**3 * tM * uM
            E[pos + nrad:pos + 3 * nrad] = -K**2 * sN * uN
            g[pos + nrad:pos + 3 * nrad] = 1j * K**3 * tN * uN
        pos += 3 * nrad
    U = np.eye(n) / chi - G
    mult = 2 if (excited and m != 0) else (1 if excited else 0)
    return U, E, g, mult


def source_m(l, sector, m, orient, xs):
    """(s, t) for one (l, m): sphere_bound.source with the sign of m restored (N, tangential)."""
    s, t, _ = sb.source(l, sector, orient, xs)
    if orient == "tangential" and sector == "N":
        s, t = m * s, m * t            # -m C D^h; sb.source returns the m = +1 value
    return s, t


def field_check(R, d, lmax, pts):
    """Max relative error of the regular-wave expansion of E_inc against i k G(r, r_s) x_hat."""
    xs = K * (R + d)
    rs = np.array([0.0, 0.0, R + d])
    worst = 0.0
    for r, th, ph in pts:
        rhat = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
        thh = np.array([math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th)])
        phh = np.array([-math.sin(ph), math.cos(ph), 0.0])
        Eexp = np.zeros(3, dtype=np.complex128)
        for l in range(1, lmax + 1):
            L = l * (l + 1)
            x = K * r
            jl, jlp = spherical_jn(l, x), spherical_jn(l, x, derivative=True)
            Dj = jl / x + jlp
            for m in (-1, 1):
                Y = sph_harm_y(l, m, th, ph)
                eps = 1e-6
                dY = (sph_harm_y(l, m, th + eps, ph) - sph_harm_y(l, m, th - eps, ph)) / (2 * eps)
                Psi = (dY * thh + 1j * m * Y / math.sin(th) * phh) / math.sqrt(L)
                T = (1j * m * Y / math.sin(th) * thh - dY * phh) / math.sqrt(L)
                sM, _ = source_m(l, "M", m, "tangential", xs)
                sN, _ = source_m(l, "N", m, "tangential", xs)
                Mj = jl * T
                Nj = Dj * Psi + math.sqrt(L) * jl / x * Y * rhat
                Eexp += -K**2 * (sM * Mj + sN * Nj)
        rv = r * rhat
        Eref = 1j * K * (mie_ldos.dyadic_green(rv - rs) @ np.array([1.0, 0.0, 0.0]))
        worst = max(worst, float(np.linalg.norm(Eexp - Eref) / np.linalg.norm(Eref)))
    return worst


def zones_dual(blocks_m, Os, rz, nb, nr, chi, objective, start, iters=200, tol=1e-12, log=None,
               diag_mask=None, margin=1e-9, method="sqp", gap_tol=1e-6, PEs=None):
    """Damped Newton on the zone dual (see sphere_bound.shells_dual); multipliers lam = (l1, l2),
    each of shape (nb bands, nr radial zones). PEs[i] holds block i's zone sources c_z (Z, n);
    None takes Pi_z E with the block's own E."""
    gam = chi.imag / abs(chi) ** 2
    beta = K * gam / (2 * RHO0) if objective == "radiative" else 0.0
    Z = nb * nr
    nrad = len(rz)
    onehot = np.stack([rz == k for k in range(nr)]).astype(float)               # (nr, nrad)

    def lam_matrix(O, coef):
        """sum over bands b and radial zones k of coef[b, k] O_b (x) diag(mask_k)."""
        A = O[0].shape[0]
        Lm = np.zeros((A * nrad, A * nrad), dtype=np.complex128)
        for b in range(nb):
            wcell = coef[b] @ onehot                                              # (nrad,)
            Lm += np.kron(O[b], np.diag(wcell))
        return Lm

    def pi_apply(O, y):
        """Pi_z y for every zone z = (b, k): (Z, n)."""
        A = O[0].shape[0]
        Y = y.reshape(A, nrad)
        out = np.empty((nb, nr, A, nrad), dtype=np.complex128)
        for b in range(nb):
            OY = O[b] @ Y
            out[b] = OY[None, :, :] * onehot[:, None, :]
        return out.reshape(Z, A * nrad)

    def tr_pi(O, M):
        """tr(Pi_z M) for every zone: sum over a, a' of O_b[a, a'] M[(a', c), (a, c)] over cells c in zone."""
        A = O[0].shape[0]
        Md = np.einsum("pcqc->pqc", M.reshape(A, nrad, A, nrad))                # (a', a, cell)
        out = np.empty((nb, nr), dtype=np.complex128)
        for b in range(nb):
            per_cell = np.einsum("ap,pac->c", O[b], Md)
            out[b] = onehot @ per_cell
        return out.reshape(Z)

    def evaluate(lam, want, mu=0.0, keig=8):
        """(F, grad F, approx Hess F, D): F = D + mu * sum_m -log det Q_m. With mu > 0 the barrier
        Hessian is the Gauss-Newton term of each block's keig smallest eigenvalues."""
        l1, l2 = lam[:Z].reshape(nb, nr), lam[Z:].reshape(nb, nr)
        val, grad, hess, bar = 0.0, np.zeros(2 * Z), np.zeros((2 * Z, 2 * Z)), 0.0
        for i_blk, ((U, E, g, mult), O) in enumerate(zip(blocks_m, Os)):
            L1, L2 = lam_matrix(O, l1), lam_matrix(O, l2)
            W1, W2 = L1 @ U, L2 @ U
            Q = beta * np.eye(len(U)) - 0.5 * (W1 + W1.conj().T) - (W2 - W2.conj().T) / 2j
            try:
                Lc = np.linalg.cholesky(Q)
            except np.linalg.LinAlgError:
                return np.inf, None, None, np.inf
            if mu:
                bar -= 2 * float(np.sum(np.log(np.real(np.diag(Lc)))))
                if want:
                    Qi = np.linalg.solve(Lc.conj().T, np.linalg.solve(Lc, np.eye(len(Q))))
                    t = tr_pi(O, U @ Qi)
                    grad[:Z] += mu * t.real
                    grad[Z:] += mu * t.imag
                    ev, qv = np.linalg.eigh(Q)
                    for i in range(min(keig, len(ev))):
                        q = qv[:, i]
                        s = (np.conj(q)[None, :] * pi_apply(O, U @ q)).sum(axis=1)
                        gi = -np.concatenate([s.real, s.imag])
                        hess += mu * np.outer(gi, gi) / ev[i] ** 2
            if not mult:
                continue
            PE = pi_apply(O, E) if PEs is None or PEs[i_blk] is None else PEs[i_blk]
            r = -np.conj(g) / (2 * RHO0) - (l1.ravel() - 1j * l2.ravel()) @ PE
            x = 0.5 * np.linalg.solve(Lc.conj().T, np.linalg.solve(Lc, r))
            val += mult * float(np.real(np.vdot(r, x))) / 2
            if want:
                Ux = U @ x
                PUx, Px = pi_apply(O, Ux), pi_apply(O, x)
                UhPx = (U.conj().T @ Px.T).T
                res = (np.conj(x)[None, :] * (PUx - PE)).sum(axis=1)
                grad[:Z] += mult * res.real
                grad[Z:] += mult * res.imag
                V = np.concatenate([-PE + PUx + UhPx, 1j * PE + (PUx - UhPx) / 1j]).T
                Yv = np.linalg.solve(Lc, V)
                hess += mult * 0.5 * np.real(Yv.conj().T @ Yv)
        return val + mu * bar, grad, hess, val

    def block_qmin(lam):
        """Smallest eigenvalue of each m block's Q over its largest |eigenvalue|."""
        l1, l2 = lam[:Z].reshape(nb, nr), lam[Z:].reshape(nb, nr)
        out = []
        for (U, E, g, mult), O in zip(blocks_m, Os):
            W1, W2 = lam_matrix(O, l1) @ U, lam_matrix(O, l2) @ U
            Q = beta * np.eye(len(U)) - 0.5 * (W1 + W1.conj().T) - (W2 - W2.conj().T) / 2j
            ev = np.linalg.eigvalsh(Q)
            out.append(float(ev[0] / np.abs(ev).max()))
        return out

    def walls(lam, keig):
        """Each block's keig smallest eigenvalues of Q and their gradients in lam (first-order model)."""
        l1, l2 = lam[:Z].reshape(nb, nr), lam[Z:].reshape(nb, nr)
        vals, grads = [], []
        for (U, E, g, mult), O in zip(blocks_m, Os):
            W1, W2 = lam_matrix(O, l1) @ U, lam_matrix(O, l2) @ U
            Q = beta * np.eye(len(U)) - 0.5 * (W1 + W1.conj().T) - (W2 - W2.conj().T) / 2j
            ev, qv = np.linalg.eigh(Q)
            for i in range(min(keig, len(ev))):
                q = qv[:, i]
                s = (np.conj(q)[None, :] * pi_apply(O, U @ q)).sum(axis=1)
                vals.append(ev[i])
                grads.append(-np.concatenate([s.real, s.imag]))
        return np.array(vals), np.array(grads)

    def qp_step(H, gr, wv, wg, rho, keep=0.1):
        """min 1/2 s^T H s + gr^T s  s.t. wv + wg s >= keep * wv, |s|_inf <= rho (Clarabel)."""
        import clarabel
        import scipy.sparse as sp
        nv = len(gr)
        Hs = H + 1e-12 * np.abs(np.diag(H)).max() * np.eye(nv)
        P = sp.csc_matrix(np.triu(0.5 * (Hs + Hs.T)))
        A = sp.csc_matrix(np.vstack([-wg, np.eye(nv), -np.eye(nv)]))
        b = np.concatenate([(1 - keep) * wv, np.full(2 * nv, rho)])
        st = clarabel.DefaultSettings()
        st.verbose = False
        sol = clarabel.DefaultSolver(P, gr, A, b, [clarabel.NonnegativeConeT(len(b))], st).solve()
        return np.array(sol.x), str(sol.status)

    def barrier(lam):
        """-sum_m log det Q_m with its exact gradient and Hessian (codex-zone-solver-2026-11-06.md):
        X = Q^-1, Y = U X, W = U X U^H; d_bk = tr(O_b Y_kk); T_bc^kl = tr(O_b Y_kl O_c Y_lk),
        V_bc^kl = tr(O_b W_kl O_c X_lk); H = 1/2 [[Re(T+V), Im(T-V)], [Im(T+V), Re(V-T)]]."""
        l1, l2 = lam[:Z].reshape(nb, nr), lam[Z:].reshape(nb, nr)
        val, g, H = 0.0, np.zeros(2 * Z), np.zeros((2 * Z, 2 * Z))
        for (U, E, gsrc, mult), O in zip(blocks_m, Os):
            W1, W2 = lam_matrix(O, l1) @ U, lam_matrix(O, l2) @ U
            Q = beta * np.eye(len(U)) - 0.5 * (W1 + W1.conj().T) - (W2 - W2.conj().T) / 2j
            try:
                Lc = np.linalg.cholesky(Q)
            except np.linalg.LinAlgError:
                return np.inf, None, None
            val -= 2 * float(np.sum(np.log(np.real(np.diag(Lc)))))
            Li = sla.solve_triangular(Lc, np.eye(len(Q)), lower=True)
            X = Li.conj().T @ Li
            Y = U @ X
            Wm = Y @ U.conj().T
            A = O[0].shape[0]
            Ob = np.stack(O)                                                     # (nb, A, A)
            Y4, X4, W4 = (M.reshape(A, nrad, A, nrad) for M in (Y, X, Wm))
            # Per radial cell, then summed into radial zones through onehot.
            dcell = np.einsum("bij,jcic->bc", Ob, Y4)                            # (nb, nrad)
            d = dcell @ onehot.T                                                 # (nb, nr)
            g[:Z] += d.real.ravel()
            g[Z:] += d.imag.ravel()
            Hc = np.zeros((2, 2, nb, nrad, nb, nrad))
            for k in range(nrad):
                for l in range(nrad):
                    Tc = Y4[:, k, :, l] @ Ob @ Y4[:, l, :, k]                    # (nb, A, A)
                    Vc = W4[:, k, :, l] @ Ob @ X4[:, l, :, k]
                    T = np.einsum("bij,cji->bc", Ob, Tc)
                    V = np.einsum("bij,cji->bc", Ob, Vc)
                    Hc[0, 0, :, k, :, l] = 0.5 * (T + V).real
                    Hc[0, 1, :, k, :, l] = 0.5 * (T - V).imag
                    Hc[1, 0, :, k, :, l] = 0.5 * (T + V).imag
                    Hc[1, 1, :, k, :, l] = 0.5 * (V - T).real
            Hz = np.einsum("pqbkcl,rk,sl->pqbrcs", Hc, onehot, onehot)           # cells -> radial zones
            H += Hz.reshape(2, 2, Z, Z).transpose(0, 2, 1, 3).reshape(2 * Z, 2 * Z)
        return val, g, H

    lam = np.asarray(start, dtype=float)
    if iters == 0:
        f, _, _, _ = evaluate(lam, False)
        return 1 + f, lam, [("qmin_by_m", block_qmin(lam))]
    if diag_mask is not None:
        # Anchor: l1 = 0, l2 = 1/gamma on the diagonal weights, so sum_z l2_z Pi_z = I / gamma and
        # Q = beta + (1 + Asym G / gamma) >= beta + 1 on every block. Move the start toward it until
        # every block's smallest eigenvalue clears margin (relative to its largest).
        anchor = np.concatenate([np.zeros(Z), np.repeat(diag_mask / gam, nr)])
        qm = min(block_qmin(lam))
        if not qm >= margin:
            lo, hi = 0.0, 1.0
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if min(block_qmin((1 - mid) * lam + mid * anchor)) >= margin:
                    hi = mid
                else:
                    lo = mid
            lam = (1 - hi) * lam + hi * anchor
            if log:
                log({"case": "zones-repair", "qmin_before": qm, "alpha": hi, "qmin_after": min(block_qmin(lam))})
    f, gr, H, _ = evaluate(lam, True)
    assert np.isfinite(f), "start point is not dual feasible"
    hist = []
    if method == "ipm":
        # Feasible path following on F_mu = D - mu sum_m log det Q_m with exact Hessians. At an exact
        # center D - D* <= mu * sum_m n_m; every iterate is strictly feasible, so its D is a bound.
        ntot = sum(len(b[0]) for b in blocks_m)
        mu = 0.05 * abs(f) / ntot
        v = np.random.default_rng(1).standard_normal(2 * Z) * np.abs(lam).max() * 1e-6
        b0, g0, H0 = barrier(lam)
        bp, gp, _ = barrier(lam + v)
        bm, gm, _ = barrier(lam - v)
        if log:
            log({"case": "zones-ipm-fdcheck",
                 "grad_relerr": abs((bp - bm) / 2 - g0 @ v) / abs(g0 @ v),
                 "hess_relerr": float(np.linalg.norm((gp - gm) / 2 - H0 @ v) / np.linalg.norm(H0 @ v))})
        it = 0
        while mu * ntot > gap_tol * abs(f):
            for _ in range(60):
                D, gD, HD, _ = evaluate(lam, True)
                bv, gb, Hb = barrier(lam)
                Fv, gF, HF = D + mu * bv, gD + mu * gb, HD + mu * Hb
                s = np.sqrt(np.abs(np.diag(HF))) + 1e-300
                Hs, gs = HF / np.outer(s, s), gF / s
                Hs = 0.5 * (Hs + Hs.T)
                tau = 0.0
                while True:
                    try:
                        Lh = np.linalg.cholesky(Hs + tau * np.eye(len(Hs)))
                        step = -sla.cho_solve((Lh, True), gs) / s
                        dec = float(-gF @ step)
                        if dec > 0:
                            break
                    except np.linalg.LinAlgError:
                        pass
                    tau = max(1e-12, 10 * tau)
                t = 1.0
                while t > 1e-12:
                    Fn = evaluate(lam + t * step, False, mu)[0]
                    if np.isfinite(Fn) and Fn <= Fv - 0.01 * t * dec:
                        break
                    t *= 0.5
                if t <= 1e-12:
                    break
                lam = lam + t * step
                it += 1
                f = evaluate(lam, False)[0]
                hist.append((it, 1 + f, dec, t))
                if dec < 1e-3 * mu:
                    break
            if log:
                log({"case": "zones-ipm-stage", "it": it, "mu": mu, "eta": 1 + f, "gap_bound": mu * ntot,
                     "newton_decrement": dec, "step": t})
            mu *= 0.3
        return 1 + f, lam, hist
    rho = 0.1 * np.abs(lam).max()
    for it in range(iters):
        wv, wg = walls(lam, 6)
        step, status = qp_step(H, gr, wv, wg, rho)
        pred = float(-(gr @ step + 0.5 * step @ H @ step))
        if status != "Solved" or not pred > 0:
            # No certified descent from this model: shrink the trust region and re-solve.
            rho *= 0.25
            if log:
                log({"case": "zones-reject", "it": it, "eta": 1 + f, "predicted": pred, "rho": rho, "qp": status})
            if rho < 1e-12 * np.abs(lam).max():
                break
            continue
        if pred < tol * (1 + abs(f)):
            break
        t = 1.0
        while t > 1e-10:
            fn, _, _, _ = evaluate(lam + t * step, False)
            if np.isfinite(fn) and fn <= f - 0.25 * t * pred:
                break
            t *= 0.5
        if t <= 1e-10:
            rho *= 0.25
            if log:
                log({"case": "zones-reject", "it": it, "eta": 1 + f, "predicted": pred, "rho": rho, "qp": status})
            if rho < 1e-12 * np.abs(lam).max():
                break
            continue
        lam = lam + t * step
        f, gr, H, _ = evaluate(lam, True)
        rho = min(2 * rho, np.abs(lam).max()) if t == 1.0 else rho
        hist.append((it, 1 + f, pred, t))
        if log:
            log({"case": "zones-progress", "it": it, "eta": 1 + f, "predicted_decrease": pred, "step": t,
                 "rho": rho, "qp": status, "wall_min": float(wv.min() / np.abs(wv).max())})
    return 1 + f, lam, hist


def embed(lam_old, w_old, be_old, w_new, be_new, nr):
    """Map multipliers onto a finer zone set with the same value: each new band takes its parent
    band's values; iso spreads to every diagonal weight; diag maps onto the diagonal of sym."""
    nw_old, nw_new = len(weight_tensors(w_old)), len(weight_tensors(w_new))
    nb_old, nb_new = len(be_old) - 1, len(be_new) - 1
    Zo, Zn = nb_old * nw_old * nr, nb_new * nw_new * nr
    out = []
    for part in (lam_old[:Zo], lam_old[Zo:]):
        old = part.reshape(nb_old, nw_old, nr)
        new = np.zeros((nb_new, nw_new, nr))
        for b in range(nb_new):
            mid = 0.5 * (be_new[b] + be_new[b + 1])
            p = int(np.searchsorted(be_old, mid) - 1)
            assert be_old[p] - 1e-9 <= be_new[b] and be_new[b + 1] <= be_old[p + 1] + 1e-9, "bands not nested"
            if w_old == w_new:
                new[b] = old[p]
            elif w_old == "iso":
                diag = [i for i, A in enumerate(weight_tensors(w_new)) if np.allclose(A, np.diag(np.diag(A).real))]
                for i in diag:
                    new[b, i] = old[p, 0]
            elif w_old == "diag" and w_new == "sym":
                new[b, :3] = old[p]
            else:
                raise SystemExit(f"cannot embed {w_old} into {w_new}")
        out.append(new.ravel())
    return np.concatenate(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, required=True)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--orient", choices=["tangential"], default="tangential")
    ap.add_argument("--objective", choices=["radiative", "total"], default="radiative")
    ap.add_argument("--lmax", type=int, default=16)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--bands", type=int, default=4, help="equal polar bands in theta")
    ap.add_argument("--band-edges-deg", type=float, nargs="*", default=None)
    ap.add_argument("--band-smooth", type=float, default=0.0, metavar="EPS",
                    help="C-infinity ramp half-width in radians (0: original sharp bands)")
    ap.add_argument("--rzones", default="cell", help="'cell' (one radial zone per cell) or an integer count")
    ap.add_argument("--weights", choices=["iso", "pol", "diag", "sym", "full"], default="iso",
                    help="pointwise weight tensors per zone: identity; radial and tangential; the three "
                         "diagonal frame projections; all nine Hermitian 3x3 (the voxel 'full' analog)")
    ap.add_argument("--iters", type=int, default=200)
    ap.add_argument("--method", choices=["sqp", "ipm"], default="sqp")
    ap.add_argument("--eval-lam", default=None,
                    help="evaluate the dual at these saved multipliers (same zones, any lmax) without optimizing")
    ap.add_argument("--warm-from", nargs=3, metavar=("LAM", "WEIGHTS", "EDGES_DEG"), default=None,
                    help="start from a coarser run's multipliers: its file, weight set, and band edges as one "
                         "comma-separated string; every new band must lie inside one old band, and the old "
                         "weights must be iso, diag (into diag or sym) or the same set")
    ap.add_argument("--source-lmax", type=int, default=None,
                    help="expansion order of the incident field in the zone sources c_z (default max(lmax + 32, 64)); "
                         "equal to --lmax reproduces the truncated source")
    ap.add_argument("--checks-only", action="store_true")
    a = ap.parse_args()
    lsrc = a.source_lmax if a.source_lmax is not None else max(a.lmax + 32, 64)
    edges = np.linspace(0.0, a.R, a.nrad + 1)
    if a.band_edges_deg:
        be = np.radians(np.asarray(a.band_edges_deg))
    else:
        be = np.linspace(0.0, math.pi, a.bands + 1)
    bands = list(zip(be[:-1], be[1:]))
    try:
        validate_band_smooth(bands, a.band_smooth)
    except ValueError as exc:
        ap.error(str(exc))
    smooth = {"band_smooth": a.band_smooth} if a.band_smooth else {}
    nb = len(bands)
    rz = np.arange(a.nrad) if a.rzones == "cell" else (np.arange(a.nrad) * int(a.rzones)) // a.nrad
    nr = int(rz.max()) + 1

    pts = [(0.25, 0.3, 0.7), (0.1, 1.2, 2.0), (0.29, 0.05, 0.1), (0.2, 2.5, 4.0)]
    fe = field_check(a.R, a.d, max(a.lmax, 40), [(min(r, a.R), th, ph) for r, th, ph in pts])
    ident = tensor_vs_hand = 0.0
    for m in (0, 1, 2):
        _, Os = overlaps(m, a.lmax, bands, **smooth)
        ident = max(ident, float(np.abs(sum(Os) - np.eye(len(Os[0]))).max()))
        _, Ot = overlaps_tensor(m, a.lmax, bands, "iso", **smooth)
        tensor_vs_hand = max(tensor_vs_hand, max(float(np.abs(x - y).max()) for x, y in zip(Os, Ot)))
    emit({"case": "zones-check", **smooth, "field_relerr_lmax40": fe, "band_sum_identity_err": ident,
          "tensor_iso_vs_hand_err": tensor_vs_hand})
    rz_cell = np.arange(a.nrad)
    _, E_l, _, _ = block(1, a.lmax, edges, a.R, a.d, a.chi, a.orient)
    E_src = source_vec(1, lsrc, edges, a.R, a.d, a.orient)
    E_same = source_vec(1, a.lmax, edges, a.R, a.d, a.orient)
    c_iso = zone_sources(overlaps_rect(1, a.lmax, lsrc, bands, "iso", **smooth), E_src, rz_cell)
    c_same = zone_sources(overlaps_rect(1, a.lmax, a.lmax, bands, "iso", **smooth), E_same, rz_cell)
    _, O_sq = overlaps(1, a.lmax, bands, **smooth)
    A1 = O_sq[0].shape[0]
    c_trunc = np.concatenate([((O @ E_l.reshape(A1, a.nrad))[None] * np.eye(a.nrad)[:, None, :]).reshape(a.nrad, -1)
                              for O in O_sq])
    E_lsrc_half = source_vec(1, (a.lmax + lsrc) // 2, edges, a.R, a.d, a.orient)
    c_half = zone_sources(overlaps_rect(1, a.lmax, (a.lmax + lsrc) // 2, bands, "iso", **smooth), E_lsrc_half, rz_cell)
    nrm = float(np.linalg.norm(c_iso))
    emit({"case": "zones-source-check", "source_lmax": lsrc,
          "source_vec_vs_block_err": float(np.abs(E_same - E_l).max() / np.abs(E_l).max()),
          "sum_of_zone_sources_vs_truncated_E_err": float(np.abs(c_iso.sum(axis=0) - E_l).max() / np.abs(E_l).max()),
          "rect_at_lmax_vs_square_err": float(np.linalg.norm(c_same - c_trunc) / np.linalg.norm(c_trunc)),
          "tail_correction_rel": float(np.linalg.norm(c_iso - c_trunc) / nrm),
          "source_lmax_halfway_change_rel": float(np.linalg.norm(c_iso - c_half) / nrm)})
    if a.checks_only:
        return

    t = time.perf_counter()
    blocks_m, Os = [], []
    for m in range(0, a.lmax + 1):
        blocks_m.append(block(m, a.lmax, edges, a.R, a.d, a.chi, a.orient))
        Os.append(overlaps_tensor(m, a.lmax, bands, a.weights, **smooth)[1])
    nw = len(weight_tensors(a.weights))
    PEs = []
    for m, blk in enumerate(blocks_m):
        if not blk[3]:
            PEs.append(None)
            continue
        PEs.append(zone_sources(overlaps_rect(m, a.lmax, lsrc, bands, a.weights, **smooth),
                                source_vec(m, lsrc, edges, a.R, a.d, a.orient), rz))
    emit({"case": "zones-built", **smooth, "blocks": len(blocks_m), "sizes": [len(b[0]) for b in blocks_m],
          "source_lmax": lsrc, "seconds": round(time.perf_counter() - t, 1)})
    bl = sb.build(a.R, a.d, a.chi, a.lmax, a.nrad, a.orient, edges=edges)
    eta_g, lam_g, _, _ = sb.dual(bl, a.chi, a.objective)
    shell_eta, lam_s, _ = sb.shells_dual(bl, a.chi, a.objective, rz, nr,
                                         np.concatenate([np.full(nr, lam_g[0]), np.full(nr, lam_g[1])]))
    emit({"case": "zones-reference", "eta_global": eta_g, "eta_shells": shell_eta, "radial_zones": nr})
    na = nb * nw
    Z = na * nr
    # Start from the shell optimum: the diagonal weights in every band carry the shell multipliers
    # (they sum to the identity), the off-diagonal ones zero. That point has the shell value.
    on = np.array([float(np.allclose(A, np.diag(np.diag(A).real))) for A in weight_tensors(a.weights)])
    per_ang = np.tile(on, nb)                                                   # (na,)
    start = np.concatenate([np.outer(per_ang, lam_s[:nr]).ravel(), np.outer(per_ang, lam_s[nr:]).ravel()])
    t = time.perf_counter()
    if a.warm_from:
        start = embed(np.load(a.warm_from[0]), a.warm_from[1],
                      np.radians([float(x) for x in a.warm_from[2].split(",")]), a.weights, be, nr)
    if a.eval_lam:
        # The saved point backed off toward this lmax's shell optimum (feasible at any lmax) until
        # feasible: the largest feasible theta on the segment gives a valid value at this lmax.
        lam_in = np.load(a.eval_lam)

        def at(theta):
            return zones_dual(blocks_m, Os, rz, na, nr, a.chi, a.objective,
                              theta * lam_in + (1 - theta) * start, iters=0, PEs=PEs)

        eta1, _, hist = at(1.0)
        lo, hi = 0.0, 1.0
        if not np.isfinite(eta1):
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                if np.isfinite(at(mid)[0]):
                    lo = mid
                else:
                    hi = mid
        theta = 1.0 if np.isfinite(eta1) else lo
        eta_t, _, _ = at(theta)
        emit({"case": "zones-eval", **smooth, "lam": a.eval_lam, "lmax": a.lmax, "nrad": a.nrad, "source_lmax": lsrc, "weights": a.weights,
              "eta_at_lam": eta1, "feasible": bool(np.isfinite(eta1)), "qmin_min": float(min(hist[0][1])),
              "theta_feasible": theta, "eta_at_theta": eta_t, "eta_shells": shell_eta})
        if a.iters:
            start = theta * lam_in + (1 - theta) * start
        else:
            return
    eta, lam, hist = zones_dual(blocks_m, Os, rz, na, nr, a.chi, a.objective, start, iters=a.iters, log=emit,
                                diag_mask=per_ang, method=a.method, PEs=PEs)
    np.save(os.path.join(RUN_DIR, f"lam-{a.weights}-l{a.lmax}-n{a.nrad}-b{nb}.npy"), lam)
    emit({"case": "sphere-zones", **smooth, "R": a.R, "d": a.d, "chi": str(a.chi), "orient": a.orient, "objective": a.objective,
          "lmax": a.lmax, "nrad": a.nrad, "source_lmax": lsrc,
          "bands_deg": [round(math.degrees(x), 3) for x in be], "radial_zones": nr,
          "weights": a.weights, "zones": Z, "eta_bound": eta, "eta_shells": shell_eta, "eta_global": eta_g,
          "iters": len(hist), "last_predicted_decrease": hist[-1][2] if hist else None,
          "seconds": round(time.perf_counter() - t, 1)})


if __name__ == "__main__":
    main()
