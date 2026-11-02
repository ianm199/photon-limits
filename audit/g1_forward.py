#!/usr/bin/env python3
"""Independent forward model of the Stanford mode converter (audit).

Written for the correctness audit from the physics of arXiv 2204.05243
Sec. 4.2 and the discretization that WaveOperators.jl defines (2D scalar
Lippmann-Schwinger equation, free-space Hankel kernel, disc-averaged self
term). It does not import builder/ or reuse its code.

    u + k^2 G diag(chi) u = u_inc,   chi = contrast * theta on design pixels,
    chi = contrast on the waveguide slab, 0 elsewhere.

Purity (the paper's and the code's figure of merit, with the code's
sqrt(1 + contrast) weighting on the output column):
    f = |c^H w|^2 / ||w||^2,  w = sqrt(1 + chi_line) * u(output column),
    c = mode 2 of the output column, weighted the same way and normalized.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.special import hankel1


def kern2(k, d, h):
    out = np.empty(d.shape, dtype=complex)
    near = d < h / 2
    out[~near] = -(h ** 2) * 0.25j * hankel1(0, k * d[~near])
    out[near] = -(1j * h / k) * hankel1(1, k * h / 2) + 4 / (math.pi * k ** 2)
    return out


def kern1(k, d, h):
    return -h * 1j * np.exp(1j * k * d) / (2 * k)


def dist(a, b):
    dx = a[:, None, 0] - b[None, :, 0]
    dy = a[:, None, 1] - b[None, :, 1]
    return np.sqrt(dx * dx + dy * dy)


class Converter:
    def __init__(self, n=60, width=1.6, height=1.0, contrast=10.0, k=2 * math.pi,
                 wg_width=0.25, d_size=1 / 3, in_mode=1, out_mode=2):
        h = 1 / n
        self.h, self.k, self.contrast = h, k, contrast
        R = math.floor(height / h) + 1
        C = math.floor(width / h) + 1
        self.R, self.C = R, C
        rr, cc = np.meshgrid(np.arange(R), np.arange(C), indexing="ij")
        # column-major point list (rows fastest), positions h * index
        self.rc = np.stack([rr.ravel(order="F"), cc.ravel(order="F")], 1)
        self.xy = h * self.rc.astype(float)
        p0, p1 = self.xy[:, 0], self.xy[:, 1]
        wg = (-wg_width / 2 <= p0 - height / 2) & (p0 - height / 2 <= wg_width / 2)
        x_pos = height / 2 - d_size / 2
        y_pos = width / 2 - d_size / 2
        des = (0 <= p0 - x_pos) & (p0 - x_pos <= d_size) & (0 <= p1 - y_pos) & (p1 - y_pos <= d_size)
        self.base = np.where(wg, contrast, 0.0)
        self.base[des] = 0.0
        self.design = np.flatnonzero(des)
        self.wg_only = np.where(wg & ~des, contrast, 0.0)
        # input: mode in_mode of column 0, radiated by a current line with that profile
        col0 = np.flatnonzero(self.rc[:, 1] == 0)
        modes0 = self.line_modes(col0, np.where(wg, contrast, 0.0)[col0])
        src = modes0[:, in_mode - 1]
        self.u_inc = kern2(k, dist(self.xy, self.xy[col0]), h) @ src
        tcol = math.floor(width / h)
        self.out = np.flatnonzero(self.rc[:, 1] == tcol)
        chi_line = np.where(wg, contrast, 0.0)[self.out]
        self.w = np.sqrt(1 + chi_line)
        modes1 = self.line_modes(self.out, chi_line)
        c = modes1[:, out_mode - 1] * self.w
        self.c = c / np.linalg.norm(c)

    def line_modes(self, idx, chi):
        p = self.xy[idx]
        G = kern1(self.k, dist(p, p), self.h)
        M = -np.linalg.solve(G, np.eye(len(idx)) + self.k ** 2 * G @ np.diag(chi))
        lam, V = np.linalg.eig(M)
        order = np.lexsort((lam.imag, lam.real))
        return V[:, order]

    def solve(self, theta):
        chi = self.wg_only.copy()
        chi[self.design] = self.contrast * np.asarray(theta, float)
        S = np.flatnonzero(chi != 0)
        E = np.setdiff1d(np.arange(len(chi)), S)
        k, h = self.k, self.h
        Gss = kern2(k, dist(self.xy[S], self.xy[S]), h)
        u = self.u_inc.copy()
        u[S] = np.linalg.solve(np.eye(len(S)) + k ** 2 * Gss * chi[S][None, :], self.u_inc[S])
        need = np.intersect1d(E, np.r_[self.out, self.design])
        u[need] = self.u_inc[need] - k ** 2 * kern2(k, dist(self.xy[need], self.xy[S]), h) @ (chi[S] * u[S])
        return u

    def purity(self, theta):
        u = self.solve(theta)
        w = self.w * u[self.out]
        return abs(np.vdot(self.c, w)) ** 2 / np.vdot(w, w).real, u


if __name__ == "__main__":
    import sys
    th = np.loadtxt(sys.argv[1])
    cv = Converter()
    f, _ = cv.purity(th)
    print(f"design pixels {len(cv.design)}  purity {f:.10f}")
