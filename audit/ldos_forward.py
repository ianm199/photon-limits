#!/usr/bin/env python3
"""Independent 2D TM LDOS forward model and file check (audit).

Physics (units c = 1, wavelength 1, omega = 2 pi, time dependence e^{-i w t}):
    curl curl E - w^2 eps E = i w J   ->   -lap Ez - w^2 (1 + chi) Ez = i w Jz.
Power emitted by the dipole: P = -(1/2) Re int conj(J) E. With J = e_s / h^2
on the grid, P = -(1/2) Re E(r_s). The LDOS enhancement of a structure is
eta = P / P_vac.

Discretization written from the spec of the G4 instances (h = 1/40, 5-point
Laplacian, stretched-coordinate PML of polynomial order 3 with R = 1e-8,
20 vacuum + 20 PML cells, a 20 x 20 pixel design square whose nearest pixel
center sits d cells from the source). The code is mine; it does not import
builder/.

File check: the G4 SDPA files use x = (Re P, Im P, s) with P = chi E on the
design pixels under a source of amplitude `scale` (max |E_inc| = 1 on the
design). For a binary design the physical point has s = 1 and must satisfy
  x^T F_k x = 0 for every pixel constraint k,  eta = 1 + scale * x^T F_0 x.
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

W = 2 * math.pi
LN_R = math.log(1e-8)  # PML target reflection; dolphindes uses -30


def pml_profile(n, npml, h, half):
    """s(x) = 1 + i sigma(x) / w, sigma graded as (depth/thickness)^3."""
    pos = np.arange(n) + (0.5 if half else 0.0)
    thick = npml * h
    smax = -(3 + 1) * LN_R / (2 * thick)
    depth = np.maximum(npml - pos, 0) + np.maximum(pos - (n - 1 - npml), 0)
    depth = np.clip(depth / npml, 0, 1)
    return 1 + 1j * smax * depth ** 3 / W


def operator(nx, ny, h, npml):
    def d1(n, half_first):
        e = np.ones(n)
        fwd = sp.diags([-e, e[:-1]], [0, 1], shape=(n, n)) / h   # (f[i+1]-f[i])/h at i+1/2
        return fwd
    Fx, Fy = d1(nx, True), d1(ny, True)
    Bx, By = -Fx.T, -Fy.T                                          # backward difference
    sxh, sxi = pml_profile(nx, npml, h, True), pml_profile(nx, npml, h, False)
    syh, syi = pml_profile(ny, npml, h, True), pml_profile(ny, npml, h, False)
    Lx = sp.diags(1 / sxi) @ Bx @ sp.diags(1 / sxh) @ Fx
    Ly = sp.diags(1 / syi) @ By @ sp.diags(1 / syh) @ Fy
    lap = sp.kron(Lx, sp.identity(ny)) + sp.kron(sp.identity(nx), Ly)
    return (-lap - W ** 2 * sp.identity(nx * ny)).tocsc()


class Ldos:
    def __init__(self, L=20, d=8, res=40, margin=20, npml=20):
        h = 1.0 / res
        self.h = h
        x0 = npml + margin + d
        self.nx = x0 + L + margin + npml
        self.ny = npml + margin + L + margin + npml
        y0 = npml + margin
        self.src = (x0 - d) * self.ny + (y0 + L // 2)
        self.pix = np.array([(x0 + i) * self.ny + (y0 + j) for i in range(L) for j in range(L)])
        self.M = operator(self.nx, self.ny, h, npml)
        b = np.zeros(self.nx * self.ny, complex)
        b[self.src] = 1j * W / h ** 2
        self.b = b
        self.lu = spla.splu(self.M)
        self.Evac = self.lu.solve(b)
        self.Pvac = -0.5 * self.Evac[self.src].real
        # dense Green's function on the design pixels for fast design search
        rhs = np.zeros((self.nx * self.ny, len(self.pix)), complex)
        rhs[self.pix, np.arange(len(self.pix))] = 1.0
        Minv = self.lu.solve(rhs)
        self.G = W ** 2 * Minv[self.pix, :]
        self.gs = W ** 2 * Minv[self.src, :]
        self.Ei = self.Evac[self.pix]
        self.scale = 1.0 / np.max(np.abs(self.Ei))

    def eta_full(self, mask, chi):
        """Full sparse solve with the structure in place (no Green's function)."""
        epsd = np.zeros(self.nx * self.ny, complex)
        epsd[self.pix] = chi * mask
        A = (self.M - W ** 2 * sp.diags(epsd)).tocsc()
        E = spla.spsolve(A, self.b)
        return -0.5 * E[self.src].real / self.Pvac, E

    def eta_dense(self, mask, chi):
        D = chi * mask
        E = np.linalg.solve(np.eye(len(D)) - self.G * D[None, :], self.Ei)
        P = D * E
        return 1 + (-0.5 * (self.gs @ P).real) / self.Pvac, P


def greedy(model, chi, start, passes=6):
    mask = start.copy()
    best, _ = model.eta_dense(mask, chi)
    for _ in range(passes):
        improved = False
        for k in np.random.default_rng(len(mask)).permutation(len(mask)):
            mask[k] = 1 - mask[k]
            v, _ = model.eta_dense(mask, chi)
            if v > best + 1e-12:
                best, improved = v, True
            else:
                mask[k] = 1 - mask[k]
        if not improved:
            break
    return best, mask


if __name__ == "__main__":
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "verify2"))
    import verify2
    from g1_file_check import quad_forms  # noqa: F401
    path, imchi = sys.argv[1], float(sys.argv[2])
    meta = json.load(open(path[:-6] + ".json"))
    chi = 5 + 1j * imchi
    mdl = Ldos()
    m, nb, sizes, c, ent, _ = verify2.read_sdpa(path)
    rng = np.random.default_rng(5)
    res = dict(scale_mine=mdl.scale, scale_file=meta["sense"]["scale"], P_vac=mdl.Pvac)
    designs = {"random": (rng.random(400) < 0.5) * 1.0, "full": np.ones(400)}
    best = (0, None)
    for name, st in [("greedy_from_full", np.ones(400)), ("greedy_from_empty", np.zeros(400)),
                     ("greedy_from_random", (rng.random(400) < 0.5) * 1.0)]:
        v, mk = greedy(mdl, chi, st)
        designs[name] = mk
        if v > best[0]:
            best = (v, mk)
    for extra in sys.argv[3:]:
        designs[os.path.basename(extra)] = np.loadtxt(extra)
    out = {}
    for name, mk in designs.items():
        eta_f, E = mdl.eta_full(mk, chi)
        eta_d, P = mdl.eta_dense(mk, chi)
        Pf = mdl.scale * P
        x = np.r_[Pf.real, Pf.imag, 1.0]
        mat, i, j, v = ent["mat"], ent["i"] - 1, ent["j"] - 1, ent["v"]
        wgt = np.where(i == j, 1.0, 2.0) * v * x[i] * x[j]
        q = np.bincount(mat, weights=wgt, minlength=m + 1)
        sc = float(np.max(np.abs(Pf))) ** 2 / abs(chi)
        out[name] = dict(eta_full_solve=eta_f, eta_dense=eta_d,
                         eta_from_file=1 + float(meta["sense"]["scale"]) * q[0],
                         pixel_constraint_max_rel=float(np.max(np.abs(q[1:801])) / sc),
                         filled=int(mk.sum()))
    res["designs"] = out
    np.savetxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"ldos_best_imchi{imchi:g}.txt"), best[1], fmt="%d")
    print(json.dumps(res, indent=1))
