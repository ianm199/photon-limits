"""Strictly feasible LDOS certificate by a Schur-complement repair.

The G4 dual F(y) = [[Z, b], [b^T, k]] (x = (Re P, Im P, s)) is PSD iff the
(P, P) block Z is PSD and k >= b^T Z^+ b. At a rank-one-tight optimum the
only null vector of F(y*) is (p*, 1), so Z(y*) keeps a positive margin and a
solver's negative eigenvalue lives almost entirely on the s-coupled direction.
The normalization X_ss = 1 is in the constraint span:
    E_ss = (F_nu + sum_j (cos t Im C_j + sin t Re C_j)) / kappa,
so raising the E_ss coefficient by Delta costs exactly Delta in c^T y. The
needed Delta is about (delta + margin) (1 + ||p*||^2) = (delta + margin) tr X*,
against R delta = (kappa / lambda_min(F_nu)) delta for the identity direction.

The output y' is strictly feasible (lambda_min(F(y')) >= margin), so the
certifier proves F(y') PSD with no correction.

Usage: python3 rmath/schur_repair.py --sdpa X.dat-s --meta X.json --y Y [--margin 1e-10] --out Y2.npy
"""
import argparse
import json

import numpy as np
import scipy.linalg as sla

import qc  # noqa: F401
from sdpa_read import read_sdpa


def load_y(path):
    if path.endswith(".npy"):
        return np.load(path).astype(np.float64)
    return np.array([float(v) for v in open(path).read().replace(",", " ").split()])


def F_of(data, y):
    n = data.block_sizes[0]
    F = -data.blocks[0][0].toarray()
    for i in range(data.m):
        if y[i] != 0.0:
            B = data.blocks[i + 1][0]
            F[B.nonzero()] += y[i] * B.data if False else 0.0
    return F


def assemble(data, y):
    n = data.block_sizes[0]
    import scipy.sparse as sp
    acc = -data.blocks[0][0].tocsr()
    for i in range(data.m):
        if y[i] != 0.0:
            acc = acc + y[i] * data.blocks[i + 1][0]
    return acc.toarray()


def lmin(A):
    return float(sla.eigh(A, eigvals_only=True, subset_by_index=[0, 0])[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sdpa", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--y", required=True)
    ap.add_argument("--margin", type=float, default=1e-10)
    ap.add_argument("--X", help="CSDP .sol with the primal X, for tr X*")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    meta = json.load(open(a.meta))
    data = read_sdpa(a.sdpa)
    y = load_y(a.y)
    n = data.block_sizes[0]
    N = (n - 1) // 2
    th, kappa = meta["formulation"]["theta"], meta["formulation"]["kappa"]
    nu = meta["identity_direction_index"] - 1
    d = np.zeros(data.m)
    d[nu] = 1.0 / kappa
    d[1:2 * N:2] += np.cos(th) / kappa      # Im C_j: 1-based even index -> 0-based odd
    d[0:2 * N:2] += np.sin(th) / kappa      # Re C_j
    Ess = assemble(data, d) + data.blocks[0][0].toarray()
    e = np.zeros((n, n))
    e[-1, -1] = 1.0
    span_err = float(np.abs(Ess - e).max())
    F = assemble(data, y)
    l0 = lmin(F)
    lZ = lmin(F[:2 * N, :2 * N])
    # smallest Delta with lambda_min(F + Delta E_ss) >= margin
    lo, hi = 0.0, 1e-12
    while lmin(F + hi * e) < a.margin:
        lo, hi = hi, hi * 4
        if hi > 1e6:
            raise SystemExit(f"no Delta reaches the margin; lambda_min(Z) = {lZ:.3e}")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if lmin(F + mid * e) >= a.margin:
            hi = mid
        else:
            lo = mid
    Delta = hi * (1 + 1e-6)
    y2 = y + Delta * d
    F2 = assemble(data, y2)
    out = dict(span_err_Ess=span_err, lambda_min_F=l0, lambda_min_Z=lZ, margin=a.margin, Delta=Delta,
               lambda_min_F_repaired=lmin(F2), cTy=float(data.c @ y), cTy_repaired=float(data.c @ y2),
               cost_cTy=float(data.c @ y2 - data.c @ y), scale=meta["sense"]["scale"],
               cost_physical=float(meta["sense"]["scale"]) * float(data.c @ y2 - data.c @ y),
               identity_direction_cost_R_delta=float(meta["formulation"]["certification_cost_R"]) * max(0.0, -l0))
    if a.X:
        _, X = qc.read_csdp_sol(a.X, data.block_sizes)
        out["trace_X_star"] = float(np.trace(X[1]))
        out["predicted_Delta"] = (max(0.0, -l0) + a.margin) * out["trace_X_star"]
    np.save(a.out, y2)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
