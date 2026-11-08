"""Body-of-revolution topology optimization for the 2008.08168 ball, scored by validated Maxwell solves.

  bor_design.py checks   [--res 100]                      operator, flux, gradient and m-split checks
  bor_design.py gate     --res 100 200 300 400 600 [--case vacuum mie layered]
  bor_design.py opt      --p 100 --s 2 --start layered|half|full|rand:SEED [--betas 1 2 4 ...] [--freqs 0.99 1 1.01]
  bor_design.py validate --mask runs/.../mask.npz --s 1 2 3 4 6 [--freqs ...] [--png]

Frequency. chi does not disperse, so relative frequency f is the same structure with every length
(R, d, pixel, grid step) scaled by f at fixed k. With several --freqs, opt maximizes a soft minimum
over them and keeps binary masks by the hard minimum.

Problem. Units lambda = 1, k = 2 pi. A unit current dipole x^ sits at (0, 0, R + d) outside a ball of
radius R centered at the origin. (curl curl - k^2 eps) E = x^ delta, so E_inc = G0 x^ and every rate
is divided by Im x^.G0 x^ = k / 6 pi. The objective is the project's radiated enhancement,
eta_rad = (source work - absorption) / vacuum power, with
  eta_tot = 6 pi / k Im x^.E(r0),   eta_abs = 6 pi / k  k^2 int Im(chi) |E|^2,
  eta_flux = 6 pi / k  Im oint (E* x curl E).n,  and eta_tot = eta_abs + eta_flux.

Symmetry. z is the axis through the ball center and the dipole. x^ = [(x^ + i y^) + (x^ - i y^)] / 2
with x^ +- i y^ = e^{+-i phi} (rho^ +- i phi^), so the dipole drives only m = +-1. For an axisymmetric
structure the two orders decouple. The mirror y -> -y maps m to -m and fixes the dipole and the
structure, so E^(-1) = D E^(+1) with D = diag(1, -1, 1) on (rho, phi, z): each order carries exactly
half of the x-dipole power, in vacuum and with any axisymmetric structure. Equivalently eta for x^
equals eta for either unit circular dipole (x^ +- i y^)/sqrt 2. One m = +1 solve therefore gives
eta, and the volume and flux sums below carry the factor 4 pi (2 pi per order, two orders);
`checks` solves m = -1 independently and confirms the split.

Scattered field. E = E_inc + E_s with (curl curl - k^2 eps) E_s = k^2 chi E_inc, so the singular
dipole never touches the grid and sits exactly at distance d. By reciprocity
x^.E_s(r0) = k^2 int (D E_inc).chi E over (rho, z) times 4 pi, which avoids interpolating to the axis.

Grid. A Yee grid in (rho, z) with fields ~ e^{i m phi}: E_phi at primal cell centers (c, n), E_rho at
(e, n), E_z at (c, s), H_rho at (c, s), H_phi at (e, s), H_z at (e, n), where c = (i + 1/2) h,
e = i h, n = cell-center z, s = cell-edge z. No unknown sits on the axis: H_z(0) = 0 and rho H_phi(0) = 0
hold for |m| = 1, so the e-nodes start at rho = h. The operator is A = C_{-m}^T M_H C_m - k^2 W eps
with diagonal cell-volume weights rho drho dz; D A is complex symmetric, so the adjoint reuses the
forward factorization. The PML is complex coordinate stretching (rho, z) -> x + i S u^3 applied to
the node coordinates, the spacings and the metric factor rho together.

Materials. Each E unknown takes the anisotropic subpixel average over the h x h box around it:
1/eps_aa = n_a^2 <1/eps> + (1 - n_a^2) / <eps> with the fill fraction and interface normal n from
rho-weighted supersampling (E_phi is always tangential to an axisymmetric interface, so it gets <eps>).
A design is a binary mask on square pixels of side p in (rho, z), intersected with the ball; the
simulation grid h = p / s aligns pixel edges with primal cell edges, so pixel edges are resolved
exactly and only the ball surface needs the average. Every such mask is a union of rings inside the
ball, an allowed structure.

Optimization (density method). Pixel densities x -> conic filter (mirrored at the axis) -> tanh
projection with beta continuation -> cell eps = 1 + chi rho^ f_ball, cell f_ball the ball fill;
E_phi takes the cell value and E_rho, E_z the harmonic mean of the two cells they straddle (the exact
average at an aligned interface). Adjoint gradient, L-BFGS-B per beta stage, then threshold to a
binary mask and a gradient-guided flip polish scored by full solves. The reported numbers come only
from `validate`: fixed binary mask, anisotropic averaging, several h, energy balance on two boxes.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(HERE)   # appended: research/3d/select.py would shadow the stdlib module
sys.path.append(os.path.join(HERE, "..", "..", "builder"))
import layered_design as ld  # noqa: E402
import sphere_bound as sb  # noqa: E402
from ldos3d import Factor  # noqa: E402

K = 2 * math.pi
NORM = 24 * math.pi**2 * K      # (6 pi / k) 4 pi k^2: (rho, z) volume sum -> enhancement
FLUXN = 24 * math.pi**2 / K     # (6 pi / k) 4 pi: (rho, z) surface sum -> enhancement
RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()
# Layered optima of layered_design.py as material cells of 512 equal radial cells. R = 0.3
# (runs/20261106T181101Z-x3d-layered-R03-wide): eta_rad = 3.700481519207066. R = 0.2
# (runs/20261106T181103Z-x3d-layered-R02): the filled ball, eta_rad = 1.3630410010799094.
LAYERED = {0.3: [(184, 321), (352, 384), (416, 512)], 0.2: [(0, 512)]}


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


# ---------------------------------------------------------------- incident field

def inc_field(rho, z, z0, m):
    """(E_rho, E_phi, E_z) and (C_rho, C_phi, C_z) = curl E, the e^{i m phi} part of G0 x^ at (0, 0, z0)."""
    rho = np.asarray(rho, float)
    dz = np.asarray(z, float) - z0
    R = np.hypot(rho, dz)
    kR = K * R
    g = np.exp(1j * kR) / (4 * math.pi * R)
    a = 1 + 1j / kR - 1 / kR**2
    b = -1 - 3j / kR + 3 / kR**2
    E = (0.5 * g * (a + b * rho**2 / R**2), m * 0.5j * g * a, 0.5 * g * b * rho * dz / R**2)
    gp = (1j * K - 1 / R) * g
    C = (-0.5j * m * gp * dz / R, 0.5 * gp * dz / R, 0.5j * m * gp * rho / R)
    return E, C


# ---------------------------------------------------------------- grid and operator

def stretch(x, lo, hi, L, S):
    """x + i S (u_hi^3 - u_lo^3), u the depth into the PML over its thickness L."""
    x = np.asarray(x, float)
    u_hi = np.clip((x - hi) / L, 0, None)
    u_lo = np.clip((lo - x) / L, 0, None)
    return x + 1j * S * (u_hi**3 - u_lo**3)


class Grid:
    """BOR Yee grid for one azimuthal order m; unknown order E_rho, E_phi, E_z (H likewise)."""

    def __init__(self, h, m=1, R=0.3, d=0.1, rho_int=0.6, z_lo=-0.6, z_hi=0.75, pml=0.25, S=1.0):
        self.h, self.m, self.R, self.d, self.z0 = h, m, R, d, R + d
        self.rho_int, self.z_lo, self.z_hi, self.pml = rho_int, z_lo, z_hi, pml
        nr = int(round((rho_int + pml) / h))
        zmin = -math.ceil(round((pml - z_lo) / h, 6)) * h      # cell edges at multiples of h from z = 0
        nz = int(math.ceil(round((z_hi + pml - zmin) / h, 6)))
        self.nr, self.nz, self.zmin = nr, nz, zmin
        rc = (np.arange(nr) + 0.5) * h                  # c_i, i = 0..nr-1
        re = np.arange(nr + 1) * h                      # e_i, i = 0..nr
        zn = zmin + (np.arange(nz) + 0.5) * h           # n_j, j = 0..nz-1
        zs = zmin + np.arange(nz + 1) * h               # s_j, j = 0..nz
        self.rc, self.re, self.zn, self.zs = rc, re, zn, zs
        Rc, Re = stretch(rc, -1, rho_int, pml, S), stretch(re, -1, rho_int, pml, S)
        Zn, Zs = stretch(zn, z_lo, z_hi, pml, S), stretch(zs, z_lo, z_hi, pml, S)
        dRc = Re[1:] - Re[:-1]                          # dual width at c_i
        dRe = np.concatenate([[np.nan], Rc[1:] - Rc[:-1]])   # at e_i, i >= 1
        dZn = Zs[1:] - Zs[:-1]                          # at n_j
        dZs = np.concatenate([[np.nan], Zn[1:] - Zn[:-1]])   # at s_j, j = 1..nz-1
        ie = np.arange(1, nr)
        ic = np.arange(nr)
        jn = np.arange(nz)
        js = np.arange(1, nz)
        self.nEr, self.nEp, self.nEz = (nr - 1) * nz, nr * nz, nr * (nz - 1)
        self.n = self.nEr + self.nEp + self.nEz
        self.nHr, self.nHp, self.nHz = nr * (nz - 1), (nr - 1) * (nz - 1), (nr - 1) * nz
        self.nH = self.nHr + self.nHp + self.nHz

        def Er(i, j): return (i - 1) * nz + j
        def Ep(i, j): return self.nEr + i * nz + j
        def Ez(i, j): return self.nEr + self.nEp + i * (nz - 1) + (j - 1)
        def Hr(i, j): return i * (nz - 1) + (j - 1)
        def Hp(i, j): return self.nHr + (i - 1) * (nz - 1) + (j - 1)
        def Hz(i, j): return self.nHr + self.nHp + (i - 1) * nz + j
        self._idx = (Er, Ep, Ez, Hr, Hp, Hz)

        # node coordinates (real) and weights
        I, J = np.meshgrid(ie, jn, indexing="ij")
        pr = [re[I].ravel()]; pz = [zn[J].ravel()]; w = [(Re[I] * dRe[I] * dZn[J]).ravel()]
        I, J = np.meshgrid(ic, jn, indexing="ij")
        pr.append(rc[I].ravel()); pz.append(zn[J].ravel()); w.append((Rc[I] * dRc[I] * dZn[J]).ravel())
        I, J = np.meshgrid(ic, js, indexing="ij")
        pr.append(rc[I].ravel()); pz.append(zs[J].ravel()); w.append((Rc[I] * dRc[I] * dZs[J]).ravel())
        self.er, self.ez, self.W = np.concatenate(pr), np.concatenate(pz), np.concatenate(w)
        self.comp = np.concatenate([np.zeros(self.nEr, int), np.ones(self.nEp, int), 2 * np.ones(self.nEz, int)])
        self.D = np.where(self.comp == 1, -1.0, 1.0)
        I, J = np.meshgrid(ic, js, indexing="ij")
        hr = [rc[I].ravel()]; hz = [zs[J].ravel()]; mh = [(Rc[I] * dRc[I] * dZs[J]).ravel()]
        I, J = np.meshgrid(ie, js, indexing="ij")
        hr.append(re[I].ravel()); hz.append(zs[J].ravel()); mh.append((Re[I] * dRe[I] * dZs[J]).ravel())
        I, J = np.meshgrid(ie, jn, indexing="ij")
        hr.append(re[I].ravel()); hz.append(zn[J].ravel()); mh.append((Re[I] * dRe[I] * dZn[J]).ravel())
        self.hr, self.hz, self.MH = np.concatenate(hr), np.concatenate(hz), np.concatenate(mh)
        self.hcomp = np.concatenate([np.zeros(self.nHr, int), np.ones(self.nHp, int), 2 * np.ones(self.nHz, int)])
        self.geo = (Rc, Re, Zn, Zs, dRc, dRe, dZn, dZs)
        self.C = self.curl(m)
        self.Kc = (self.curl(-m).T @ sp.diags(self.MH) @ self.C).tocsr()
        self.einc, _ = self.inc_at_E()

    def curl(self, m):
        """Sparse C_m: E unknowns -> curl E at the H nodes."""
        Er, Ep, Ez, Hr, Hp, Hz = self._idx
        Rc, Re, Zn, Zs, dRc, dRe, dZn, dZs = self.geo
        nr, nz = self.nr, self.nz
        rows, cols, vals = [], [], []

        def add(r, c, v):
            r, c, v = np.broadcast_arrays(r, c, v)
            rows.append(r.ravel()); cols.append(c.ravel()); vals.append(v.ravel().astype(complex))
        I, J = np.meshgrid(np.arange(nr), np.arange(1, nz), indexing="ij")         # H_rho(c_i, s_j)
        add(Hr(I, J), Ez(I, J), 1j * m / Rc[I])
        add(Hr(I, J), Ep(I, J), -1 / dZs[J])
        add(Hr(I, J), Ep(I, J - 1), 1 / dZs[J])
        I, J = np.meshgrid(np.arange(1, nr), np.arange(1, nz), indexing="ij")      # H_phi(e_i, s_j)
        add(Hp(I, J), Er(I, J), 1 / dZs[J])
        add(Hp(I, J), Er(I, J - 1), -1 / dZs[J])
        add(Hp(I, J), Ez(I, J), -1 / dRe[I])
        add(Hp(I, J), Ez(I - 1, J), 1 / dRe[I])
        I, J = np.meshgrid(np.arange(1, nr), np.arange(nz), indexing="ij")         # H_z(e_i, n_j)
        add(Hz(I, J), Ep(I, J), Rc[I] / (Re[I] * dRe[I]))
        add(Hz(I, J), Ep(I - 1, J), -Rc[I - 1] / (Re[I] * dRe[I]))
        add(Hz(I, J), Er(I, J), -1j * m / Re[I])
        r, c, v = map(np.concatenate, (rows, cols, vals))
        return sp.csr_matrix((v, (r, c)), shape=(self.nH, self.n))

    def inc_at_E(self):
        (a, b, c), _ = inc_field(self.er, self.ez, self.z0, self.m)
        return np.where(self.comp == 0, a, np.where(self.comp == 1, b, c)), None

    def inc_curl_at_H(self):
        _, (a, b, c) = inc_field(self.hr, self.hz, self.z0, self.m)
        return np.where(self.hcomp == 0, a, np.where(self.hcomp == 1, b, c))

    def system(self, eps):
        """D (C^T M C - k^2 W eps): complex symmetric."""
        A = self.Kc - sp.diags(K**2 * self.W * eps)
        return (sp.diags(self.D) @ A).tocsr()

    def interior(self):
        return (self.er <= self.rho_int) & (self.ez >= self.z_lo) & (self.ez <= self.z_hi)


class Solver:
    """Factor once per eps; forward and adjoint solves."""

    def __init__(self, g, eps):
        self.g, self.eps = g, eps
        t = time.perf_counter()
        self.S = g.system(eps)
        self.f = Factor(self.S, "mkl")
        self.factor_s = time.perf_counter() - t
        self.peak_gb = (self.f.peak_kb or 0) / 2**20

    def forward(self):
        g = self.g
        b = K**2 * g.W * (self.eps - 1) * g.einc
        Es = self.f.solve(g.D * b)
        return Es

    def adjoint(self, rhs):
        return self.g.D * self.f.solve(rhs)

    def residual(self, Es):
        g = self.g
        b = K**2 * g.W * (self.eps - 1) * g.einc
        return float(np.linalg.norm(self.S @ Es - g.D * b) / np.linalg.norm(b))

    def free(self):
        self.f.free()


def metrics(g, eps, Es):
    """eta_tot, eta_abs, eta_rad from the volume sums (both orders)."""
    chi = eps - 1
    E = g.einc + Es
    a = g.D * g.einc
    w = g.W.real
    mat = chi != 0
    tot = 1 + NORM * float(np.imag(np.sum(w[mat] * chi[mat] * a[mat] * E[mat])))
    ab = NORM * float(np.sum(w[mat] * chi[mat].imag * np.abs(E[mat]) ** 2))
    return tot, ab, tot - ab


def flux(g, Es, rho_s, z_b, z_t, inc=True):
    """eta through the box rho <= rho_s, z_b <= z <= z_t (snapped to c / n nodes), both orders."""
    E = (g.einc if inc else 0) + Es
    H = (g.inc_curl_at_H() if inc else 0) + g.C @ Es
    nr, nz, h = g.nr, g.nz, g.h
    Er = E[: g.nEr].reshape(nr - 1, nz)
    Ep = E[g.nEr: g.nEr + g.nEp].reshape(nr, nz)
    Ez = E[g.nEr + g.nEp:].reshape(nr, nz - 1)
    Hr = H[: g.nHr].reshape(nr, nz - 1)
    Hp = H[g.nHr: g.nHr + g.nHp].reshape(nr - 1, nz - 1)
    Hz = H[g.nHr + g.nHp:].reshape(nr - 1, nz)
    i_s = int(np.argmin(np.abs(g.rc - rho_s)))
    jb = int(np.argmin(np.abs(g.zn - z_b)))
    jt = int(np.argmin(np.abs(g.zn - z_t)))
    rc, re = g.rc, g.re

    def plane(j):
        ie = np.arange(1, i_s + 1)
        t1 = np.sum(np.conj(Er[ie - 1, j]) * 0.5 * (Hp[ie - 1, j - 1] + Hp[ie - 1, j]) * re[ie]) * h
        ic = np.arange(0, i_s + 1)
        wt = np.where(ic == i_s, 0.5, 1.0)
        t2 = np.sum(wt * np.conj(Ep[ic, j]) * 0.5 * (Hr[ic, j - 1] + Hr[ic, j]) * rc[ic]) * h
        return t1 - t2
    j = np.arange(jb, jt + 1)
    wt = np.where((j == jb) | (j == jt), 0.5, 1.0)
    cA = np.sum(wt * np.conj(Ep[i_s, j]) * 0.5 * (Hz[i_s - 1, j] + Hz[i_s, j])) * h * rc[i_s]
    jj = np.arange(jb + 1, jt + 1)
    cB = np.sum(np.conj(Ez[i_s, jj - 1]) * 0.5 * (Hp[i_s - 1, jj - 1] + Hp[i_s, jj - 1])) * h * rc[i_s]
    tot = plane(jt) - plane(jb) + cA - cB
    return FLUXN * float(np.imag(tot)), (float(rc[i_s]), float(g.zn[jb]), float(g.zn[jt]))


BOXES = [(0.42, -0.42, 0.58), (0.55, -0.55, 0.70)]


# ---------------------------------------------------------------- materials

def eps_aniso(g, indicator, eps_m, nsub=16, chunk=4000):
    """Per-unknown eps from rho-weighted supersampling of `indicator` over the h x h box around each node."""
    eps = np.ones(g.n, dtype=complex)
    R, h = g.R, g.h
    cand = np.flatnonzero((g.er - h / 2 <= R) & (np.abs(g.ez) - h / 2 <= R))
    t = (np.arange(nsub) + 0.5) / nsub - 0.5
    tr, tz = np.meshgrid(t, t, indexing="ij")
    tr, tz = tr.ravel() * h, tz.ravel() * h
    for k0 in range(0, len(cand), chunk):
        idx = cand[k0: k0 + chunk]
        r = g.er[idx, None] + tr[None, :]
        z = g.ez[idx, None] + tz[None, :]
        w = np.clip(r, 0, None)
        ind = indicator(r, z) & (r > 0)
        sw = w.sum(1)
        f = (w * ind).sum(1) / sw
        part = (f > 0) & (f < 1)
        e = np.where(f >= 1, eps_m, 1.0 + 0j)
        if part.any():
            wp, ip, rp, zp, fp = w[part], ind[part], r[part], z[part], f[part]
            rbar = (wp * rp).sum(1) / wp.sum(1)
            zbar = (wp * zp).sum(1) / wp.sum(1)
            nr_ = (wp * ip * (rp - rbar[:, None])).sum(1)
            nz_ = (wp * ip * (zp - zbar[:, None])).sum(1)
            nn = np.hypot(nr_, nz_)
            nn[nn == 0] = 1
            c = g.comp[idx][part]
            na2 = np.where(c == 0, (nr_ / nn) ** 2, np.where(c == 2, (nz_ / nn) ** 2, 0.0))
            mean = fp * eps_m + (1 - fp)
            inv = fp / eps_m + (1 - fp)
            e[part] = 1 / (na2 * inv + (1 - na2) / mean)
        eps[idx] = e
    return eps


def ball_ind(R):
    return lambda r, z: r * r + z * z < R * R


def shells_ind(R, cuts, n=512):
    edges = [(R * a / n, R * b / n) for a, b in cuts]

    def f(r, z):
        rr = np.sqrt(r * r + z * z)
        out = np.zeros(rr.shape, bool)
        for a, b in edges:
            out |= (rr >= a) & (rr < b)
        return out
    return f


def mask_ind(mask, p, R):
    """mask[I, J] on pixels rho in [I p, (I+1) p], z in [(J - NJ) p, (J - NJ + 1) p], clipped to the ball."""
    NI, NJ2 = mask.shape
    NJ = NJ2 // 2

    def f(r, z):
        I = np.floor(r / p).astype(int)
        J = np.floor(z / p).astype(int) + NJ
        ok = (I >= 0) & (I < NI) & (J >= 0) & (J < NJ2)
        out = np.zeros(r.shape, bool)
        out[ok] = mask[I[ok], J[ok]]
        return out & (r * r + z * z < R * R)
    return f


def mask_ind_stair(mask, p, R, n, rule="inner"):
    """mask_ind with the ball clip replaced by a staircase of square sub-cells of side p / n.

    rule "inner" keeps a sub-cell only if it lies entirely inside the ball (a valid structure);
    "center" keeps it if its center is inside. Every interface is then a line of a grid with
    h = p / s for s a multiple of n, so the grid represents the structure exactly.
    """
    base = mask_ind(mask, p, 1e9)
    q = p / n

    def f(r, z):
        a = np.floor(r / q)
        b = np.floor(z / q)
        if rule == "inner":
            zf = np.maximum(np.abs(b * q), np.abs((b + 1) * q))
            keep = ((a + 1) * q) ** 2 + zf**2 <= R * R + 1e-15
        else:
            keep = ((a + 0.5) * q) ** 2 + ((b + 0.5) * q) ** 2 < R * R
        return base(r, z) & keep & (r >= 0)
    return f


# ---------------------------------------------------------------- density model

class Design:
    """Pixel densities -> per-unknown eps on a grid with h = p / s, with the Jacobian for the adjoint."""

    def __init__(self, g, p, s, chi, rfilt):
        self.g, self.p, self.s, self.chi = g, p, s, complex(chi)
        R = g.R
        self.NI = int(math.ceil(R / p - 1e-9))
        self.NJ = int(math.ceil(R / p - 1e-9))
        nr, nz, h = g.nr, g.nz, g.h
        # cells: (i, j), rho in [i h, (i+1) h], z in [zmin + j h, ...]; only cells in the ball's box
        ci = np.arange(min(nr, int(math.ceil(R / h)) + 1))
        j0 = int(np.floor((-R - g.zmin) / h)) - 1
        j1 = int(np.ceil((R - g.zmin) / h)) + 1
        cj = np.arange(max(j0, 0), min(j1, nz))
        CI, CJ = np.meshgrid(ci, cj, indexing="ij")
        CI, CJ = CI.ravel(), CJ.ravel()
        zc = g.zmin + (CJ + 0.5) * h
        rcen = (CI + 0.5) * h
        I = np.floor(rcen / p).astype(int)
        J = np.floor(zc / p).astype(int) + self.NJ
        # ball fill per cell
        t = (np.arange(16) + 0.5) / 16 - 0.5
        tr, tz = np.meshgrid(t, t, indexing="ij")
        rr = rcen[:, None] + tr.ravel()[None, :] * h
        zz = zc[:, None] + tz.ravel()[None, :] * h
        fb = (rr * (rr**2 + zz**2 < R**2)).sum(1) / rr.sum(1)
        keep = (fb > 0) & (I < self.NI) & (J >= 0) & (J < 2 * self.NJ)
        self.ci, self.cj, self.fb = CI[keep], CJ[keep], fb[keep]
        pix_of_cell = I[keep] * (2 * self.NJ) + J[keep]
        used = np.unique(pix_of_cell)
        self.pix = used                                   # design pixel ids (I * 2NJ + J)
        lookup = -np.ones(self.NI * 2 * self.NJ, int)
        lookup[used] = np.arange(len(used))
        self.cpix = lookup[pix_of_cell]                   # design index of each cell
        self.npix = len(used)
        ncell = len(self.ci)
        cell_id = -np.ones((nr, nz), int)
        cell_id[self.ci, self.cj] = np.arange(ncell)
        # unknowns touching a design cell: E_phi (own cell), E_rho (cells i-1, i), E_z (cells j-1, j)
        Er, Ep, Ez = g._idx[:3]
        nodes, ca, cb = [], [], []
        i, j = self.ci, self.cj
        nodes.append(Ep(i, j)); ca.append(np.arange(ncell)); cb.append(np.arange(ncell))
        for (ii, jj, ia, ja, ib, jb, fn) in [
            (i, j, i - 1, j, i, j, Er), (i + 1, j, i, j, i + 1, j, Er),
            (i, j, i, j - 1, i, j, Ez), (i, j + 1, i, j, i, j + 1, Ez)]:
            if fn is Er:
                ok = (ii >= 1) & (ii < nr) & (jj >= 0) & (jj < nz)
            else:
                ok = (ii >= 0) & (ii < nr) & (jj >= 1) & (jj < nz)
            a_ = np.where((ia >= 0) & (ja >= 0) & (ia < nr) & (ja < nz), cell_id[np.clip(ia, 0, nr - 1), np.clip(ja, 0, nz - 1)], -1)
            b_ = np.where((ib >= 0) & (jb >= 0) & (ib < nr) & (jb < nz), cell_id[np.clip(ib, 0, nr - 1), np.clip(jb, 0, nz - 1)], -1)
            nodes.append(fn(ii[ok], jj[ok])); ca.append(a_[ok]); cb.append(b_[ok])
        nodes, ca, cb = map(np.concatenate, (nodes, ca, cb))
        nodes, first = np.unique(nodes, return_index=True)
        self.nodes, self.ca, self.cb = nodes, ca[first], cb[first]
        self.F = self.filter_matrix(rfilt)

    def filter_matrix(self, r):
        """Conic filter over design pixels, mirrored across the axis, rows normalized."""
        NJ2 = 2 * self.NJ
        I, J = self.pix // NJ2, self.pix % NJ2
        lookup = -np.ones(self.NI * NJ2, int)
        lookup[self.pix] = np.arange(self.npix)
        rows, cols, vals = [], [], []
        R = int(math.ceil(r))
        for di in range(-R, R + 1):
            for dj in range(-R, R + 1):
                w = r - math.hypot(di, dj)
                if w <= 0:
                    continue
                I2, J2 = I + di, J + dj
                I2 = np.where(I2 < 0, -I2 - 1, I2)        # the mirror image across the axis
                ok = (I2 < self.NI) & (J2 >= 0) & (J2 < NJ2)
                tgt = np.full(self.npix, -1)
                tgt[ok] = lookup[I2[ok] * NJ2 + J2[ok]]
                ok = tgt >= 0
                rows.append(np.flatnonzero(ok)); cols.append(tgt[ok]); vals.append(np.full(ok.sum(), w))
        r_, c_, v_ = map(np.concatenate, (rows, cols, vals))
        F = sp.csr_matrix((v_, (r_, c_)), shape=(self.npix, self.npix))
        F = sp.diags(1 / np.asarray(F.sum(1)).ravel()) @ F
        return F.tocsr()

    @staticmethod
    def project(x, beta, eta=0.5):
        if beta <= 0:
            return x, np.ones_like(x)
        den = math.tanh(beta * eta) + math.tanh(beta * (1 - eta))
        y = (math.tanh(beta * eta) + np.tanh(beta * (x - eta))) / den
        dy = beta * (1 - np.tanh(beta * (x - eta)) ** 2) / den
        return y, dy

    def cell_eps(self, rho_pix):
        return 1 + self.chi * self.fb * rho_pix[self.cpix]

    def eps(self, rho_pix):
        ec = self.cell_eps(rho_pix)
        ea = np.where(self.ca >= 0, ec[np.clip(self.ca, 0, None)], 1.0)
        eb = np.where(self.cb >= 0, ec[np.clip(self.cb, 0, None)], 1.0)
        e = np.ones(self.g.n, dtype=complex)
        e[self.nodes] = 2 * ea * eb / (ea + eb)
        return e, ea, eb

    def grad_pix(self, Gn, ea, eb):
        """Real gradient on rho_pix from the complex node sensitivity Gn = d f / d chi_n (holomorphic part)."""
        G = Gn[self.nodes]
        da = 2 * eb**2 / (ea + eb) ** 2
        db = 2 * ea**2 / (ea + eb) ** 2
        ncell = len(self.ci)
        gc = np.zeros(ncell, dtype=complex)
        m = self.ca >= 0
        np.add.at(gc, self.ca[m], G[m] * da[m])
        m = self.cb >= 0
        np.add.at(gc, self.cb[m], G[m] * db[m])
        gcell = 2 * np.real(gc * self.chi * self.fb)
        return np.bincount(self.cpix, weights=gcell, minlength=self.npix)

    def to_mask(self, rho_pix):
        mask = np.zeros((self.NI, 2 * self.NJ), bool)
        flat = mask.ravel()
        flat[self.pix] = rho_pix > 0.5
        return flat.reshape(mask.shape)

    def from_ind(self, indicator, nsub=8):
        """Pixel fill of an indicator (for starting points)."""
        NJ2 = 2 * self.NJ
        I, J = self.pix // NJ2, self.pix % NJ2
        t = (np.arange(nsub) + 0.5) / nsub
        tr, tz = np.meshgrid(t, t, indexing="ij")
        r = (I[:, None] + tr.ravel()[None, :]) * self.p
        z = (J[:, None] - self.NJ + tz.ravel()[None, :]) * self.p
        inb = r**2 + z**2 < self.g.R**2
        return (indicator(r, z) & inb).sum(1) / np.maximum(inb.sum(1), 1)


def evaluate(g, eps, want_grad=False):
    """eta_rad (and the per-unknown d eta_rad / d chi holomorphic sensitivity)."""
    sol = Solver(g, eps)
    Es = sol.forward()
    tot, ab, rad = metrics(g, eps, Es)
    out = dict(eta_tot=tot, eta_abs=ab, eta_rad=rad, factor_s=sol.factor_s)
    if want_grad:
        chi = eps - 1
        E = g.einc + Es
        a = g.D * g.einc
        w = g.W.real
        dfdE = w * chi * a / 2j - w * chi.imag * np.conj(E)
        lam = sol.adjoint(dfdE)
        dfdchi = w * a * E / 2j - w * np.abs(E) ** 2 / 2j + K**2 * w * lam * E
        out["G"] = NORM * dfdchi
    out["Es"] = Es
    sol.free()
    return out


# ---------------------------------------------------------------- commands

def cmd_checks(a):
    h = 1 / a.res
    g = Grid(h, 1, a.R, a.d)
    emit({"case": "grid", "h": h, "n": g.n, "nr": g.nr, "nz": g.nz})
    # symmetry of D A
    eps = eps_aniso(g, ball_ind(a.R), 1 + a.chi)
    S = g.system(eps)
    asym = abs(S - S.T).max() / abs(S).max()
    # discrete curl of the sampled incident field against its analytic curl, away from the dipole
    Cd = g.C @ g.einc
    Ca = g.inc_curl_at_H()
    far = (np.hypot(g.hr, g.hz - g.z0) > 0.15) & (g.hr <= g.rho_int) & (g.hz > g.z_lo) & (g.hz < g.z_hi) & (g.hr > 2 * h)
    curl_err = float(np.abs(Cd - Ca)[far].max() / np.abs(Ca[far]).max())
    # discrete vacuum residual of the sampled incident field: (C^T M C - k^2 W) e / (k^2 W e)
    r = (g.Kc @ g.einc - K**2 * g.W * g.einc)
    farE = (np.hypot(g.er, g.ez - g.z0) > 0.15) & g.interior() & (g.er > 2 * h)
    res_rel = float(np.abs(r[farE]).max() / np.abs(K**2 * g.W * g.einc)[farE].max())
    emit({"case": "operator-check", "res": a.res, "DA_asym_rel": float(asym), "curl_inc_rel_err": curl_err,
          "vacuum_residual_rel": res_rel})
    # analytic flux of E_inc on a fine quadrature, per order: each should be 1/2
    for m in (1, -1):
        q = 4000
        rs, zb, zt = BOXES[0]
        xr = (np.arange(q) + 0.5) / q * rs
        xz = zb + (np.arange(q) + 0.5) / q * (zt - zb)
        (Er_, Ep_, Ez_), (Cr, Cp, Cz) = inc_field(xr, np.full(q, zt), g.z0, m)
        top = np.sum(np.imag(np.conj(Er_) * Cp - np.conj(Ep_) * Cr) * xr) * rs / q
        (Er_, Ep_, Ez_), (Cr, Cp, Cz) = inc_field(xr, np.full(q, zb), g.z0, m)
        bot = np.sum(np.imag(np.conj(Er_) * Cp - np.conj(Ep_) * Cr) * xr) * rs / q
        (Er_, Ep_, Ez_), (Cr, Cp, Cz) = inc_field(np.full(q, rs), xz, g.z0, m)
        cyl = np.sum(np.imag(np.conj(Ep_) * Cz - np.conj(Ez_) * Cp) * rs) * (zt - zb) / q
        out = (6 * math.pi / K) * 2 * math.pi * (top - bot + cyl)
        emit({"case": "vacuum-order-power", "m": m, "eta_vacuum_this_order": float(out)})
    # gradient check on a small random design, and the m = -1 solve
    p = 1 / 50
    gs = Grid(p / 1, 1, a.R, a.d)
    des = Design(gs, p, 1, a.chi, 1.5)
    rng = np.random.default_rng(0)
    x = rng.random(des.npix)
    rho = des.F @ x
    eps, ea, eb = des.eps(rho)
    ev = evaluate(gs, eps, True)
    gpx = des.F.T @ des.grad_pix(ev["G"], ea, eb)
    errs = []
    for k in rng.choice(des.npix, 6, replace=False):
        dx = np.zeros(des.npix); dx[k] = 1e-4
        e1 = evaluate(gs, des.eps(des.F @ (x + dx))[0])["eta_rad"]
        e0 = evaluate(gs, des.eps(des.F @ (x - dx))[0])["eta_rad"]
        fd = (e1 - e0) / 2e-4
        errs.append(dict(pix=int(k), adjoint=float(gpx[k]), fd=float(fd)))
    emit({"case": "gradient-check", "eta_rad": ev["eta_rad"], "pairs": errs,
          "max_rel": max(abs(e["adjoint"] - e["fd"]) / max(abs(e["fd"]), 1e-9) for e in errs)})
    # m = -1 independently, same binary mask as a random design
    mask = des.to_mask(rng.random(des.npix))
    res = {}
    for m in (1, -1):
        gm = Grid(h, m, a.R, a.d)
        epsm = eps_aniso(gm, mask_ind(mask, p, a.R), 1 + a.chi)
        ev = evaluate(gm, epsm)
        fl = [flux(gm, ev["Es"], *b)[0] for b in BOXES]
        res[m] = dict(eta_rad=ev["eta_rad"], eta_tot=ev["eta_tot"], flux=fl)
    emit({"case": "m-split", "res": a.res, "m_plus": res[1], "m_minus": res[-1],
          "eta_rad_rel_diff": res[1]["eta_rad"] / res[-1]["eta_rad"] - 1,
          "note": "each order carries half the x-dipole power; both columns are full-dipole enhancements"})


def solve_case(g, eps, label, extra=None):
    t = time.perf_counter()
    sol = Solver(g, eps)
    Es = sol.forward()
    resid = sol.residual(Es)
    sol.free()
    tot, ab, rad = metrics(g, eps, Es)
    fl = [flux(g, Es, *b) for b in BOXES]
    rec = {"case": label, "h": g.h, "res": round(1 / g.h, 3), "n": g.n, "eta_tot": tot, "eta_abs": ab, "eta_rad": rad,
           "flux_box1": fl[0][0], "flux_box2": fl[1][0], "boxes": [f[1] for f in fl],
           "balance_box1_rel": fl[0][0] / rad - 1, "balance_box2_rel": fl[1][0] / rad - 1,
           "resid": resid, "factor_s": round(sol.factor_s, 2), "peak_gb": round(sol.peak_gb, 2), "total_s": round(time.perf_counter() - t, 2)}
    if extra:
        rec.update(extra)
    emit(rec)
    return rec, Es


def richardson(hs, vals):
    """Extrapolations from the three finest: p fitted, p = 1, p = 2."""
    hs, vals = np.asarray(hs, float), np.asarray(vals, float)
    o = np.argsort(hs)[:3]
    h, v = hs[o], vals[o]
    out = {}
    for pp in (1.0, 2.0):
        A = np.stack([np.ones(3), h**pp], 1)
        c, *_ = np.linalg.lstsq(A, v, rcond=None)
        out[f"p{int(pp)}"] = float(c[0])
    out["p1_last2"] = float(v[0] - (v[1] - v[0]) / (h[1] - h[0]) * h[0])
    # fitted order from the three points by bisection on p
    def resid(pp):
        A = np.stack([np.ones(2), h[:2] ** pp], 1)
        c = np.linalg.solve(A, v[:2])
        return c[0] + c[1] * h[2] ** pp - v[2]
    lo, hi = 0.25, 4.0
    if resid(lo) * resid(hi) < 0:
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if resid(lo) * resid(mid) <= 0:
                hi = mid
            else:
                lo = mid
        pf = 0.5 * (lo + hi)
        A = np.stack([np.ones(2), h[:2] ** pf], 1)
        c = np.linalg.solve(A, v[:2])
        out["p_fit"], out["fit"] = float(pf), float(c[0])
    return out


def cmd_gate(a):
    ref_mie = sb.mie_radiated(a.R, a.R + a.d, a.chi, "tangential")
    cutmask = np.zeros(512, bool)
    for lo, hi in LAYERED[a.R]:
        cutmask[lo:hi] = True
    ref_lay = ld.Layered(a.R, a.d, a.chi, 512, 50).eta(cutmask)[0]
    emit({"case": "references", "mie_eta_rad": ref_mie, "layered_eta_rad": ref_lay})
    for case in a.case:
        hs, vals = [], []
        for res in a.res:
            g = Grid(1 / res, 1, a.R, a.d, pml=a.pml, rho_int=a.rho_int, z_lo=-a.rho_int, z_hi=a.rho_int + 0.15)
            if case == "vacuum":
                fl = [flux(g, np.zeros(g.n, complex), *b)[0] for b in BOXES]
                emit({"case": "gate-vacuum", "res": res, "flux_box1": fl[0], "flux_box2": fl[1],
                      "err_box1": fl[0] - 1, "err_box2": fl[1] - 1})
                continue
            ind, ref = (ball_ind(a.R), ref_mie) if case == "mie" else (shells_ind(a.R, LAYERED[a.R]), ref_lay)
            eps = eps_aniso(g, ind, 1 + a.chi, nsub=a.nsub)
            rec, _ = solve_case(g, eps, f"gate-{case}", {"ref": ref})
            emit({"case": f"gate-{case}-err", "res": res, "eta_rad": rec["eta_rad"], "rel_err": rec["eta_rad"] / ref - 1})
            hs.append(1 / res); vals.append(rec["eta_rad"])
        if len(vals) >= 3:
            ex = richardson(hs, vals)
            emit({"case": f"gate-{case}-extrap", **ex, "ref": ref, **{f"{k}_rel_err": v / ref - 1 for k, v in ex.items() if k != "p_fit"}})


def make_start(des, a, rng):
    st = a.start
    if st == "layered":
        x = des.from_ind(shells_ind(a.R, LAYERED[a.R]))
    elif st == "half":
        x = np.full(des.npix, 0.5)
    elif st == "full":
        x = np.ones(des.npix)
    elif st.startswith("rand"):
        x = np.random.default_rng(int(st.split(":")[1])).random(des.npix)
    elif st.startswith("mask:"):
        z = np.load(st[5:])
        if abs(float(z["p"]) - des.p) < 1e-12:
            x = z["mask"].ravel()[des.pix].astype(float)
        else:
            x = des.from_ind(mask_ind(z["mask"], float(z["p"]), des.g.R))
    else:
        raise ValueError(st)
    if a.noise:
        x = x + a.noise * (rng.random(des.npix) - 0.5)
    return np.clip(x, 0, 1)


DOMAIN = {}   # Grid keyword overrides for the computational domain (validate --rho-int)


def scaled(f, h, R, d):
    """The grid at relative frequency f: with chi fixed, raising the frequency by f scales every length by f.

    The computational domain (DOMAIN, or the Grid defaults) stays fixed in wavelengths."""
    return Grid(h * f, 1, R * f, d * f, **DOMAIN)


class Band:
    """One design scored at several relative frequencies; soft-min for the gradient, hard min for decisions."""

    def __init__(self, a, p):
        self.freqs, self.T = a.freqs, a.tsoft
        self.cases = []
        for f in self.freqs:
            g = scaled(f, p / a.s, a.R, a.d)
            self.cases.append((f, g, Design(g, p * f, a.s, a.chi, a.rfilt)))
        des = self.cases[0][2]
        for _, _, d in self.cases[1:]:
            assert np.array_equal(d.pix, des.pix), "frequency scaling changed the design pixels"
        self.des = des

    def __call__(self, rho_pix, want_grad=False):
        vals, grads, fac = [], [], 0.0
        for _, g, d in self.cases:
            eps, ea, eb = d.eps(rho_pix)
            ev = evaluate(g, eps, want_grad)
            vals.append(ev["eta_rad"])
            fac += ev["factor_s"]
            if want_grad:
                grads.append(d.grad_pix(ev["G"], ea, eb))
        v = np.array(vals)
        e = np.exp(-(v - v.min()) / self.T)
        soft = float(v.min() - self.T * math.log(e.sum()))
        gr = sum(wi * gi for wi, gi in zip(e / e.sum(), grads)) if want_grad else None
        return dict(soft=soft, min=float(v.min()), vals=[float(x) for x in v], G=gr, factor_s=fac)


def cmd_opt(a):
    from scipy.optimize import minimize
    p = 1 / a.p
    band = Band(a, p)
    des = band.des
    g = band.cases[0][1]
    emit({"case": "opt-setup", "p": p, "s": a.s, "h": g.h, "n": g.n, "npix": des.npix, "rfilt": a.rfilt, "start": a.start,
          "freqs": a.freqs, "tsoft": a.tsoft})
    rng = np.random.default_rng(a.seed)
    x = make_start(des, a, rng)
    best = {"v": -1}
    it = [0]

    def fun(x, beta):
        rt = des.F @ x
        rp, drp = des.project(rt, beta)
        ev = band(rp, True)
        gr = des.F.T @ (drp * ev["G"])
        it[0] += 1
        if it[0] % 10 == 1:
            emit({"case": "opt-iter", "it": it[0], "beta": beta, "eta_rad_soft": ev["soft"], "eta_rad_by_f": ev["vals"],
                  "gray": float(np.mean(4 * rp * (1 - rp))), "factor_s": round(ev["factor_s"], 2)})
        return -ev["soft"], -gr
    for beta in a.betas:
        r = minimize(fun, x, args=(beta,), jac=True, method="L-BFGS-B", bounds=[(0, 1)] * des.npix,
                     options={"maxiter": a.iters, "maxfun": int(a.iters * 1.5)})
        x = r.x
        np.savez(os.path.join(RUN_DIR, f"stage-{beta:g}.npz"), x=x, pix=des.pix)
        rp, _ = des.project(des.F @ x, beta)
        mask = des.to_mask(rp)
        evb = band(mask.ravel()[des.pix].astype(float))
        emit({"case": "opt-stage", "beta": beta, "eta_rad_density_soft": -float(r.fun), "eta_rad_binary_min": evb["min"],
              "eta_rad_binary_by_f": evb["vals"], "nit": int(r.nit), "gray": float(np.mean(4 * rp * (1 - rp)))})
        if evb["min"] > best["v"]:
            best = {"v": evb["min"], "mask": mask.copy(), "beta": beta}
    mask = best["mask"]
    # flip polish on the binary mask: soft-min gradient ranks the flips, the band minimum accepts them
    xb = mask.ravel()[des.pix].astype(float)
    cur = band(xb)["min"]
    for step in range(a.polish):
        gp = band(xb, True)["G"]
        gain = gp * (1 - 2 * xb)
        order = np.argsort(-gain)
        improved = False
        for k in (8, 4, 2, 1):
            cand = order[:k]
            cand = cand[gain[cand] > 0]
            if len(cand) == 0:
                break
            x2 = xb.copy(); x2[cand] = 1 - x2[cand]
            v = band(x2)["min"]
            if v > cur:
                xb, cur, improved = x2, v, True
                break
        if not improved:
            break
        if step % 5 == 0:
            emit({"case": "polish", "step": step, "eta_rad_min": cur})
    mask = np.zeros((des.NI, 2 * des.NJ), bool)
    mask.ravel()[des.pix] = xb > 0.5
    np.savez(os.path.join(RUN_DIR, "mask.npz"), mask=mask, p=p, R=a.R, d=a.d, chi=a.chi, freqs=a.freqs)
    vv = []
    for f, gf, _ in band.cases:
        vv.append(evaluate(gf, eps_aniso(gf, mask_ind(mask, p * f, a.R * f), 1 + a.chi))["eta_rad"])
    emit({"case": "opt-result", "eta_rad_model_binary_min": cur, "eta_rad_aniso_same_grid_by_f": vv,
          "eta_rad_aniso_same_grid_min": float(min(vv)), "fill": float(mask.mean()),
          "mask_path": os.path.join(RUN_DIR, "mask.npz")})


def cmd_validate(a):
    z = np.load(a.mask)
    mask, p, R = z["mask"], float(z["p"]), float(z["R"])
    if a.inner:
        # keep only pixels entirely inside the ball: every interface is then a grid line
        I, J = np.meshgrid(np.arange(mask.shape[0]), np.arange(mask.shape[1]) - mask.shape[1] // 2, indexing="ij")
        far_r = (I + 1) * p
        far_z = np.maximum(np.abs(J * p), np.abs((J + 1) * p))
        mask = mask & (far_r**2 + far_z**2 <= R**2 + 1e-12)
    if a.rho_int != 0.6:
        DOMAIN.update(rho_int=a.rho_int, z_lo=-a.rho_int, z_hi=a.rho_int + 0.15)
    sh = a.shrink
    if a.stair:
        bad = [s for s in a.s if s % a.stair]
        assert not bad, f"--s values {bad} are not multiples of --stair {a.stair}"

    def ind_at(f):
        if a.stair:
            return mask_ind_stair(mask, p * sh * f, R * sh * f, a.stair, a.stair_rule)
        return mask_ind(mask, p * sh * f, R * sh * f)
    emit({"case": "validate-setup", "mask": a.mask, "shrink": sh, "stair": a.stair, "stair_rule": a.stair_rule,
          "R": R, "d": a.d, "dipole_z": R + a.d, "freqs": a.freqs, "s": a.s, "domain": DOMAIN})
    cons = []
    for f in a.freqs:
        hs, vals, recs = [], [], []
        for s in a.s:
            g = scaled(f, p * sh / s, R, a.d)
            eps = eps_aniso(g, ind_at(f), 1 + a.chi, nsub=a.nsub)
            rec, Es = solve_case(g, eps, "validate", {"s": s, "p": p, "f": f, "shrink": sh, "stair": a.stair})
            hs.append(g.h / f / sh); vals.append(rec["eta_rad"]); recs.append(rec)
            if a.msplit and s == a.s[0] and f == a.freqs[0]:
                gm = Grid(p * f / s, -1, R * f, a.d * f)
                recm, _ = solve_case(gm, eps_aniso(gm, mask_ind(mask, p * f, R * f), 1 + a.chi, nsub=a.nsub),
                                     "validate-m-1", {"s": s, "f": f})
                emit({"case": "m-split", "s": s, "f": f, "eta_rad_m+1": rec["eta_rad"], "eta_rad_m-1": recm["eta_rad"],
                      "rel_diff": rec["eta_rad"] / recm["eta_rad"] - 1,
                      "power_fraction_each_order": 0.5})
        out = {"case": "validate-summary", "mask": a.mask, "inner": a.inner, "f": f, "values": vals, "h": hs}
        if len(vals) >= 3:
            ex = richardson(hs, vals)
            cands = [vals[int(np.argmin(hs))]] + [v for k, v in ex.items() if k != "p_fit"]
            out.update(ex)
            out["conservative"] = float(min(cands))
            out["spread"] = float(max(cands) - min(cands))
            fl = [max(abs(r["balance_box1_rel"]), abs(r["balance_box2_rel"])) for r in recs]
            out["balance_worst_rel_finest"] = fl[int(np.argmin(hs))]
            cons.append(out["conservative"])
        emit(out)
    if len(cons) == len(a.freqs) and len(a.freqs) > 1:
        emit({"case": "validate-band", "mask": a.mask, "freqs": a.freqs, "conservative_by_f": cons,
              "band_min_conservative": float(min(cons))})
    if a.png:
        plot(mask, p, R, a.d, os.path.join(RUN_DIR, "design.png"), min(cons) if cons else None)


def plot(mask, p, R, d, path, val):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    NI, NJ2 = mask.shape
    NJ = NJ2 // 2
    n = 600
    xs = np.linspace(-R, R, n)
    X, Z = np.meshgrid(xs, xs, indexing="xy")
    ind = mask_ind(mask, p, R)(np.abs(X), Z)
    fig, ax = plt.subplots(figsize=(5, 6))
    ax.imshow(ind, origin="lower", extent=[-R, R, -R, R], cmap="Greys", vmin=0, vmax=1.4)
    t = np.linspace(0, 2 * math.pi, 400)
    ax.plot(R * np.cos(t), R * np.sin(t), color="tab:blue", lw=0.8)
    ax.annotate("", (0.025, R + d), (-0.025, R + d), arrowprops=dict(arrowstyle="<->", color="tab:red", lw=1.5))
    ax.annotate("x-dipole", (0, R + d), (0.04, R + d), color="tab:red", va="center")
    ax.axvline(0, color="tab:orange", lw=0.5, ls="--")
    ax.set_xlim(-R - 0.02, R + 0.02); ax.set_ylim(-R - 0.02, R + d + 0.05)
    ax.set_aspect("equal")
    ax.set_xlabel("x (lambda)"); ax.set_ylabel("z (lambda)")
    ax.set_title(f"BOR design, cross-section through the axis\nchi = 10+0.01i, R = {R}, d = {d}"
                 + (f", eta_rad >= {val:.3f}" if val else ""), fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["checks", "gate", "opt", "validate"])
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--res", type=float, nargs="+", default=[100])
    ap.add_argument("--case", nargs="+", default=["vacuum", "mie", "layered"])
    ap.add_argument("--pml", type=float, default=0.25)
    ap.add_argument("--rho-int", type=float, default=0.6)
    ap.add_argument("--nsub", type=int, default=16)
    ap.add_argument("--p", type=float, default=100, help="design pixels per wavelength")
    ap.add_argument("--s", type=int, nargs="+", default=[2])
    ap.add_argument("--rfilt", type=float, default=1.5, help="filter radius in pixels")
    ap.add_argument("--start", default="layered")
    ap.add_argument("--noise", type=float, default=0.0, help="uniform perturbation width added to the start")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--betas", type=float, nargs="+", default=[0, 2, 4, 8, 16, 32, 64])
    ap.add_argument("--iters", type=int, default=40)
    ap.add_argument("--polish", type=int, default=40)
    ap.add_argument("--freqs", type=float, nargs="+", default=[1.0],
                    help="relative frequencies; opt maximizes the worst, validate runs the grid series at each")
    ap.add_argument("--tsoft", type=float, default=0.05, help="soft-min temperature for the band objective")
    ap.add_argument("--mask")
    ap.add_argument("--png", action="store_true")
    ap.add_argument("--inner", action="store_true", help="validate the mask restricted to pixels entirely inside the ball")
    ap.add_argument("--shrink", type=float, default=1.0,
                    help="validate the mask scaled by this factor about the ball center, clipped to the scaled ball; dipole stays at R + d")
    ap.add_argument("--stair", type=int, default=0, help="replace the ball clip by a staircase of side p / N (s must be multiples of N)")
    ap.add_argument("--stair-rule", choices=["inner", "center"], default="inner")
    ap.add_argument("--msplit", action="store_true", help="also solve m = -1 independently at the first s")
    a = ap.parse_args()
    os.makedirs(RUN_DIR, exist_ok=True)
    if a.cmd == "checks":
        a.res = a.res[0]
        cmd_checks(a)
    elif a.cmd == "gate":
        cmd_gate(a)
    elif a.cmd == "opt":
        a.s = a.s[0]
        cmd_opt(a)
    else:
        cmd_validate(a)


if __name__ == "__main__":
    main()
