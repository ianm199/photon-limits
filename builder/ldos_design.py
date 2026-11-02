"""Heuristic LDOS designs for the G4 sandwich check: continuous topology
optimization (L-BFGS-B over rho in [0, 1]^N, chi(rho) = rho chi), then a 0.5
threshold to a binary structure, evaluated by a forward solve.

Usage: python3 builder/ldos_design.py [--imchi 1e-4] [--starts 8]
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos  # noqa: E402


def eta_and_grad(prob, chi, rho):
    G, Ei, g = prob.G, prob.E_i, prob.g_src
    N = G.shape[0]
    d = chi * rho
    A = np.eye(N) - G * d[None, :]
    E = np.linalg.solve(A, Ei)
    f = -0.5 * np.real(g @ (d * E))
    lam = np.linalg.solve(A.T, d * g)
    grad = -0.5 * np.real(chi * E * (g + lam @ G))
    return 1 + prob.scale * f / prob.rho_vac, prob.scale * grad / prob.rho_vac


def optimize(prob, chi, rho0):
    fun = lambda r: tuple(-v for v in eta_and_grad(prob, chi, r))  # noqa: E731
    res = minimize(fun, rho0, jac=True, method="L-BFGS-B", bounds=[(0, 1)] * len(rho0),
                   options=dict(maxiter=2000))
    return res.x, -res.fun


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--imchi", type=float, default=1e-4)
    ap.add_argument("--starts", type=int, default=8)
    args = ap.parse_args()
    prob = ldos.build_problem(ldos.LdosGeometry())
    chi = complex(5.0, args.imchi)
    rng = np.random.default_rng(0)
    N = prob.G.shape[0]
    starts = [np.full(N, 0.5), np.ones(N), np.zeros(N) + 1e-3] + [rng.random(N) for _ in range(args.starts)]
    best = None
    for k, r0 in enumerate(starts):
        r, cont = optimize(prob, chi, r0)
        mask = r > 0.5
        binary, _ = ldos.forward_ldos(prob, chi, mask)
        if best is None or binary > best["binary_eta"]:
            best = dict(start=k, continuous_eta=float(cont), binary_eta=float(binary),
                        fill=float(mask.mean()), mask="".join("1" if b else "0" for b in mask))
        print(f"start {k}: continuous {cont:.4f} binary {binary:.4f}")
    print(json.dumps({k: v for k, v in best.items() if k != "mask"}))
    return best


if __name__ == "__main__":
    main()
