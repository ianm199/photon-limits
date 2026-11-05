"""Exact LDOS (total decay rate) of a point dipole outside a homogeneous sphere.

Units c = eps0 = mu0 = 1, wavelength 1, k = 2 pi. Sphere radius a, permittivity
eps = 1 + chi, dipole at distance r0 > a from the center. Returns Gamma / Gamma0,
the ratio of the power the dipole emits (radiated plus absorbed) to its vacuum value,
for radial and tangential orientation.

Mie coefficients a_n, b_n follow Bohren and Huffman (scattered field built on h_n^(1)).
Decay rates follow the multipole expansion of the reflected field at the dipole
(Chew 1987; Kim, Leung, Kerker 1988):
  radial:     1 - (3/2) Re sum (2n+1) n(n+1) a_n [h_n(x0)/x0]^2
  tangential: 1 - (3/4) Re sum (2n+1) { b_n h_n(x0)^2 + a_n ([x0 h_n(x0)]'/x0)^2 }
coupled_dipole() is an independent small-sphere check: a radiatively corrected
point polarizability driven by the free-space dyadic Green's function.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.special import spherical_jn, spherical_yn

K = 2 * math.pi


def _riccati(n, z, kind):
    """f_n(z) and [z f_n(z)]', f = j_n or h_n^(1)."""
    if kind == "j":
        f, fp = spherical_jn(n, z), spherical_jn(n, z, derivative=True)
    else:
        f = spherical_jn(n, z) + 1j * spherical_yn(n, z)
        fp = spherical_jn(n, z, derivative=True) + 1j * spherical_yn(n, z, derivative=True)
    return f, f + z * fp


def mie_coefficients(x, m, nmax):
    n = np.arange(1, nmax + 1)
    jx, djx = _riccati(n, x, "j")
    hx, dhx = _riccati(n, x, "h")
    jm, djm = _riccati(n, m * x, "j")
    a = (m**2 * jm * djx - jx * djm) / (m**2 * jm * dhx - hx * djm)
    b = (jm * djx - jx * djm) / (jm * dhx - hx * djm)
    return n, a, b


def mie_ldos(a, r0, chi, tol=1e-14, nmax_cap=400):
    """(radial, tangential, terms) with Gamma / Gamma0 for each orientation."""
    m = np.sqrt(1 + complex(chi))
    x, x0 = K * a, K * r0
    out = None
    for nmax in (20, 40, 80, 160, nmax_cap):
        n, an, bn = mie_coefficients(x, m, nmax)
        hn, dh = _riccati(n, x0, "h")          # h_n(x0), [x0 h_n(x0)]'
        tr = (2 * n + 1) * n * (n + 1) * an * (hn / x0) ** 2
        tt = (2 * n + 1) * (bn * hn**2 + an * (dh / x0) ** 2)
        if not (np.all(np.isfinite(tr)) and np.all(np.isfinite(tt))):
            break
        out = (1 - 1.5 * float(np.real(tr.sum())), 1 - 0.75 * float(np.real(tt.sum())), nmax)
        if max(abs(tr[-5:]).max(), abs(tt[-5:]).max()) < tol:
            break
    return out


def dyadic_green(rvec):
    """Free-space G with (curl curl - k^2) G = I delta: e^{ikR}/(4 pi R) [A I + B u u]."""
    R = np.linalg.norm(rvec)
    u = rvec / R
    kr = K * R
    A = 1 + 1j / kr - 1 / kr**2
    B = -1 - 3j / kr + 3 / kr**2
    return np.exp(1j * kr) / (4 * math.pi * R) * (A * np.eye(3) + B * np.outer(u, u))


def coupled_dipole(a, r0, chi):
    """(radial, tangential) Gamma / Gamma0 with the sphere replaced by its point polarizability."""
    eps = 1 + complex(chi)
    alpha = 4 * math.pi * a**3 * (eps - 1) / (eps + 2)
    alpha = alpha / (1 - 1j * K**3 * alpha / (6 * math.pi))
    Gsd = dyadic_green(np.array([0.0, 0.0, -r0]))   # sphere center below the dipole
    out = []
    for p0 in (np.array([0.0, 0, 1]), np.array([1.0, 0, 0])):
        Es = K**2 * Gsd @ (alpha * K**2 * Gsd @ p0)
        out.append(1 + float(np.imag(p0 @ Es)) / (K**3 / (6 * math.pi)))
    return tuple(out)
