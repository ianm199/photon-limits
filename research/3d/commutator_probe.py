"""How fast does the electrostatic commutator term of the continuum complement decay with l?

  commutator_probe.py --cells 2000 --l 1 2 4 8 ... [--tau-knots ...]

docs/derivation-2026-11-06-continuum-complement.md bounds the margin c on the omitted modes through
J_a = (H a - a H)/2 + a N H - H N a + H^2, H = [N, a], with a = sqrt(tau(r)) radial and N the
electrostatic (gradient) projection. Both preserve (l, m), so J_a splits into one radial operator
per l. Its crude tail bound decays like 1/l. This probe computes the per-l spectrum in a
piecewise-constant Galerkin basis on uniform radial cells, in L^2(dr) after f -> r f, where the
static kernel r s N_l(r, s) = (s/r)^l / r * u v^T / (2l + 1) (r > s) has closed-form cell integrals.
Exploration only: Galerkin compression is not an enclosure.

Checks: 0 <= eig(N_l) <= 1, and N - N^2 is rank one with eigenvalue l(l+1)/(2l+1)^2.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()
R = 0.3
# Comparison-function seed from the derivation, section 9: tau at r/R = j/16.
TAU = [0.01966, 0.01966, 0.01981, 0.02033, 0.02148, 0.02535, 0.02819, 0.03633, 0.04339, 0.05118,
       0.06021, 0.06236, 0.06308, 0.06709, 0.08776, 0.11379, 0.11960]


def emit(rec):
    line = json.dumps({"wall_s": round(time.time() - T0, 2), **rec})
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(line + "\n")
    print(line, flush=True)


def static_block(l, edges):
    """Galerkin matrix of N_l^N on orthonormal cell indicators in L^2(dr), components (Psi, Y)."""
    a, b = edges[:-1], edges[1:]
    h = b - a
    n = len(h)
    # c_out[i, j] = int_{cell i} int_{cell j} (s/r)^l / r ds dr for cell j entirely below cell i.
    with np.errstate(divide="ignore", invalid="ignore"):
        qa = np.where(b > 0, a / b, 0.0)
    # c = b_j (b_j/a_i)^l (1 - (a_i/b_i)^l) (1 - (a_j/b_j)^{l+1}) / (l (l + 1)), free of overflow.
    fj = b * (1 - qa ** (l + 1))
    C = np.zeros((n, n))
    for i in range(1, n):
        ratio = (b[:i] / a[i]) ** l                 # (b_j / a_i)^l <= 1
        C[i, :i] = fj[:i] * ratio * (1 - (a[i] / b[i]) ** l) / (l * (l + 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        cd = np.where(a > 0, ((b - a) - a * (1 - (a / b) ** l) / l) / (l + 1), b / (l + 1))
    nu = l * (l + 1)
    u = np.array([l, -math.sqrt(nu)])
    v = np.array([l + 1, math.sqrt(nu)])
    UV, VU = np.outer(u, v) / (2 * l + 1), np.outer(v, u) / (2 * l + 1)
    s = 1 / np.sqrt(h)
    Cn = C * np.outer(s, s)
    M = np.kron(Cn, UV) + np.kron(Cn.T, VU) + np.kron(np.diag(cd / h), UV + VU)
    M += np.kron(np.eye(n), np.diag([0.0, 1.0]))
    return 0.5 * (M + M.T)


def a_cells(edges, knots):
    """Cell averages of a = sqrt(tau), tau piecewise linear in the knots on [0, R]."""
    rk = np.linspace(0, R, len(knots))
    x = np.linspace(0, 1, 9)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        r = lo + (hi - lo) * x
        out.append(np.sqrt(np.interp(r, rk, knots)).mean())
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=2000)
    ap.add_argument("--l", type=int, nargs="+", default=[1, 2, 4, 8, 16, 32, 64, 128, 256])
    ap.add_argument("--tau-knots", type=float, nargs="*", default=TAU)
    ap.add_argument("--base-cells", type=int, default=0,
                    help="also report lambda_min of J on the complement of this many base cells (for l <= --lmax)")
    ap.add_argument("--lmax", type=int, default=24)
    a_ = ap.parse_args()
    edges = np.linspace(0, R, a_.cells + 1)
    acell = a_cells(edges, a_.tau_knots)
    A = np.kron(np.diag(acell), np.eye(2))
    emit({"case": "probe-setup", "cells": a_.cells, "A_a": float(acell.max()), "tau_knots": a_.tau_knots})
    for l in a_.l:
        t = time.perf_counter()
        N = static_block(l, edges)
        ev = np.linalg.eigvalsh(N)
        NN = N - N @ N
        evr = np.linalg.eigvalsh(0.5 * (NN + NN.T))
        H = N @ A - A @ N
        J = 0.5 * (H @ A - A @ H) + A @ N @ H - H @ N @ A + H @ H
        J = 0.5 * (J + J.conj().T)
        ej = np.linalg.eigvalsh(J)
        P = A @ NN @ A
        ejp = np.linalg.eigvalsh(J + 0.5 * (P + P.T))
        extra = {}
        if a_.base_cells and l <= a_.lmax:
            k = a_.cells // a_.base_cells
            assert k * a_.base_cells == a_.cells, "cells must be a multiple of base cells"
            Pb = np.kron(np.kron(np.eye(a_.base_cells), np.full((k, k), 1.0 / k)), np.eye(2))
            ec = np.linalg.eigvalsh(J + 10.0 * Pb)
            extra = {"J_min_complement": float(ec[0]), "base_cells": a_.base_cells}
        evn = ev[(ev > 1e-3) & (ev < 1 - 1e-3)]
        extra["N_interior_eigs"] = [round(float(x), 9) for x in evn[:6]]
        emit({**extra,"case": "probe-l", "l": l, "n": len(N), "N_eig_min": float(ev[0]), "N_eig_max": float(ev[-1]),
              "NmN2_top": float(evr[-1]), "NmN2_second": float(evr[-2]), "NmN2_expected": l * (l + 1) / (2 * l + 1) ** 2,
              "H_norm": float(np.linalg.norm(H, 2)), "J_min": float(ej[0]), "J_max": float(ej[-1]),
              "J_plus_aNmN2a_min": float(ejp[0]), "seconds": round(time.perf_counter() - t, 1)})


if __name__ == "__main__":
    main()
