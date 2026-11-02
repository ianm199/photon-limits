"""G1 mode converter at a coarse grid: aux trace bound T* and the purity
bound, with and without the per-pixel equality Im(conj(y_i) z_i) = 0.

The G1 constraints relax theta per real coordinate. A real design has one
real theta_i in [0, 1] per pixel, y_i = theta_i z_i, so conj(y_i) z_i =
theta_i |z_i|^2 is real: Im(conj(y_i) z_i) = 0 holds for every design.
Summed over pixels it is the optical theorem (extinction = scattering for a
lossless contrast).

Usage: python3 rmath/g1_small.py --n 30 --workdir DIR [--design-check]
"""
import argparse
import json
import os

import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

import qc
import modeconv as mc


def setup(n, b_scale=1.0):
    p = mc.paper_mode_converter(n=n)
    p.phys.b_design = p.phys.b_design * b_scale
    p.phys.b_target = p.phys.b_target * b_scale
    P, Q, A, nd = mc.construct_matrices(p.phys, p.c, b_factor=1.0)
    N = nd + 1
    As = [sp.csr_matrix((v, (r, c)), shape=(N, N)) for r, c, v in A]
    As = [((M + M.T) * 0.5).tocsr() for M in As]
    return p, sp.csr_matrix(P), sp.csr_matrix(Q), As, nd


def im_constraints(p, nd):
    G, b = p.phys.G_design, p.phys.b_design
    Np = nd // 2
    out = []
    for i in range(Np):
        beta = np.concatenate([-G[i, :], -1j * G[i, :], [b[i]]])
        out.append(qc.quad_sparse_left([i, Np + i], np.array([1.0, 1j]), beta, "herm", "im"))
    return out


def solve(F0, Q, As, Eqs, nd, workdir, name):
    N = nd + 1
    k = len(As)
    blocks = [N, -k]
    mats = [{1: F0}]
    for i, Ai in enumerate(As):
        lp = np.zeros(k)
        lp[i] = 1.0
        mats.append({1: Ai, 2: lp})
    for E in Eqs:
        mats.append({1: E})
    mats.append({1: Q})
    c = np.zeros(len(mats) - 1)
    c[-1] = 1.0
    y, X, log = qc.csdp_solve(workdir, blocks, c, mats, name=name, threads=int(os.environ.get("OMP_NUM_THREADS", "1")))
    return qc.csdp_value(log, "Dual objective value"), X[1], y


def design(p, theta):
    ph = p.phys
    n = len(theta)
    z = np.linalg.solve(np.eye(n) + ph.G_design * theta[None, :], ph.b_design)
    y = theta * z
    zt = ph.b_target + ph.G_target @ y
    alpha = 1 / np.linalg.norm(zt)
    pur = abs(np.vdot(p.c, zt)) ** 2 / np.linalg.norm(zt) ** 2
    x = np.concatenate([(y * alpha).real, (y * alpha).imag, [alpha]])
    return pur, x


def best_designs(p, starts=4, seed=0):
    """L-BFGS-B over theta in [0, 1]: max purity, and max 1/||z_t||^2 (the trace floor)."""
    ph = p.phys
    n = ph.G_design.shape[0]
    rng = np.random.default_rng(seed)
    out = {}
    for obj in ("purity", "trace"):
        best = None
        for s in range(starts):
            t0 = rng.random(n)
            def f(t):
                pur, x = design(p, t)
                return -(pur if obj == "purity" else float(x @ x))
            r = minimize(f, t0, method="L-BFGS-B", bounds=[(0, 1)] * n, options=dict(maxiter=300))
            if best is None or r.fun < best[0]:
                best = (r.fun, r.x)
        out[obj] = best[1]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=30)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--starts", type=int, default=3)
    ap.add_argument("--b-scale", type=float, default=1.0)
    ap.add_argument("--no-designs", action="store_true")
    ap.add_argument("--bound-only", action="store_true")
    ap.add_argument("--sets", nargs="+", default=["base", "base+im"])
    a = ap.parse_args()
    p, P, Q, As, nd = setup(a.n, a.b_scale)
    Eqs = im_constraints(p, nd)
    N = nd + 1
    I = sp.identity(N, format="csr")
    res = dict(n=a.n, pixels=nd // 2)
    ds = {} if a.no_designs else best_designs(p, a.starts)
    for k, t in ds.items():
        pur, x = design(p, t)
        res[f"design_max_{k}"] = dict(purity=pur, trace=float(x @ x),
                                      max_ineq=max(float(x @ (A @ x)) for A in As),
                                      max_abs_im_eq=max(abs(float(x @ (E @ x))) for E in Eqs))
    for tag, eqs in (("base", []), ("base+im", Eqs)):
        if tag not in a.sets:
            continue
        Bv, Xb, _ = solve(P, Q, As, eqs, nd, os.path.join(a.workdir, f"bnd-{tag}"), "bnd")
        res[tag] = dict(purity_bound=Bv, trace_at_bound=float(np.trace(Xb)))
        if not a.bound_only:
            Rv, X, _ = solve(I, Q, As, eqs, nd, os.path.join(a.workdir, f"aux-{tag}"), "aux")
            res[tag].update(T_star=Rv, alpha2_at_aux=float(X[-1, -1]))
        print(json.dumps({tag: res[tag]}), flush=True)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
