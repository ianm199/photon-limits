"""G5b instances: the 2504.10469 LDOS bound at larger L, in field form.

Same physics, grid (lambda/40), source convention (8 cells to the nearest
design pixel center), margin (20 cells) and PML (20 cells) as G4. The dense
G4 form stores a dense Green's-function row in every pixel constraint, so its
file grows as N^2 (15 GB at L = 2). The field form (ldos_sparse.py) keeps
Maxwell's equations sparse; its SDP equals the dense one on the same grid.

SDPA layout, one SDP block of size n = 2 Ng + 1:
  y_1 .. y_B          background equations tr(A_k X) = 0, A_k = |row_k . w|^2
  y_{B+1} .. y_{B+2N} design pixel constraints, Re and Im alternating
  y_m                 normalization tr(F_nu X) = kappa (identity direction)
c = (0, ..., 0, kappa); physical_bound = c^T y = eta (the vacuum term is in E).

F_nu = -sum_j (cos t Im C_j + sin t Re C_j) + beta sum_k A_k + kappa e_s e_s^T.
Each added sum vanishes on the feasible set, so tr(F_nu X) = kappa is
equivalent to X_ss = 1. theta maximizes lambda_min(F_nu) with beta = kappa = 1e6,
then kappa minimizes R = kappa / lambda_min(F_nu). Above L = 0.5 lambda only
theta near 0 keeps F_nu positive definite, because Sym(U) turns indefinite.

Usage: python3 builder/build_g5b.py [--out instances] [--only NAME ...]
"""

from __future__ import annotations

import argparse
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos  # noqa: E402
import ldos_sparse as ls  # noqa: E402
from build import ROOT, finish  # noqa: E402
from sdpa_write import SdpaProblem  # noqa: E402

THETAS = (-0.004, -0.002, -0.001, 0.0, 0.001, 0.002, -0.049)
JOBS = [
    # name, L_cells, Im chi
    ("g5b-ldos-L0p5-imchi4-field", 20, 1e-4),
    ("g5b-ldos-L1-imchi4", 40, 1e-4),
    ("g5b-ldos-L2-imchi4", 80, 1e-4),
    ("g5b-ldos-L3-imchi4", 120, 1e-4),
    ("g5b-ldos-L1-imchi2", 40, 1e-2),
    ("g5b-ldos-L2-imchi2", 80, 1e-2),
]


def choose_direction(Sre, Sim, SA, n):
    """Two stages. Theta: maximize lambda_min with beta and kappa large, so the
    background equations and the s direction are both enforced and only the
    rotated pixel sum decides. Kappa: minimize R = kappa / lambda_min."""
    es = sp.csr_matrix(([1.0], ([n - 1], [n - 1])), shape=(n, n))
    beta = 1e6
    trials = []
    D = lambda th: -(math.cos(th) * Sim + math.sin(th) * Sre)  # noqa: E731
    best_th = None
    for th in THETAS:
        lam = ls.lambda_min(D(th) + beta * SA + 1e6 * es)
        trials.append(dict(theta=th, log10_kappa=6.0, lambda_min=lam))
        if lam > 0 and (best_th is None or lam > best_th[1]):
            best_th = (th, lam)
    if best_th is None:
        raise SystemExit("no theta gives a positive definite normalization direction")
    th = best_th[0]
    best = None
    for lk in (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0):
        lam = ls.lambda_min(D(th) + beta * SA + 10**lk * es)
        R = 10**lk / lam if lam > 0 else None
        trials.append(dict(theta=th, log10_kappa=lk, lambda_min=lam, R=R))
        if R is not None and (best is None or R < best[2]):
            best = (lk, lam, R)
    kappa = 10.0 ** best[0]
    Fnu = (D(th) + beta * SA + kappa * es).tocsr()
    return th, beta, kappa, best[1], Fnu, trials


def build_one(name, L_cells, imchi, out):
    t0 = time.time()
    geom = ldos.LdosGeometry(L_cells=L_cells)
    fp = ls.build_field_problem(geom)
    chi = complex(5.0, imchi)
    F0, A, Cre, Cim, n = ls.field_sdp(fp, chi)
    N = len(Cre)
    SA = ls.sum_sparse(A, n)
    Sre = ls.sum_sparse(Cre, n)
    Sim = ls.sum_sparse(Cim, n)
    theta, beta, kappa, lam, Fnu, trials = choose_direction(Sre, Sim, SA, n)
    mats = [{1: F0}] + [{1: a} for a in A]
    for cr, ci in zip(Cre, Cim):
        mats.append({1: cr})
        mats.append({1: ci})
    # F_nu and its cost are divided by beta so that its entries sit on the scale
    # of the other constraints; the identity direction is unchanged up to scale.
    fscale = 1.0 / beta
    mats.append({1: (Fnu * fscale).tocoo()})
    m = len(mats) - 1
    c = np.zeros(m)
    c[-1] = kappa * fscale
    prob = SdpaProblem([n], c, mats)
    t_build = time.time() - t0
    meta = dict(
        description=(
            f"Upper bound on the LDOS enhancement eta of a 2D TM point dipole 8/40 lambda from the "
            f"nearest pixel center of an L x L design region, L = {L_cells}/40 lambda "
            f"({L_cells * L_cells} pixels), chi = 5 + {imchi:g}i, binary structure. Field form of the "
            "pixel-level QCQP of arXiv 2504.10469 App. A: variables are the total field on every FDFD "
            "cell, Maxwell's equations as squared-residual constraints."),
        source="Chao, Amaolo, Molesky, Rodriguez, arXiv 2504.10469, Fig. 2a and App. A; builder/ldos_sparse.py",
        sense=dict(scale=1.0, offset=0.0, note="physical_bound = c^T y = eta (total LDOS over vacuum)"),
        identity_direction_index=m,
        expected=dict(value=None, source="see docs/g5b-princeton-reference.md for the paper's value at this L"),
        formulation=dict(
            layout=f"y_1..y_{len(A)} background equations; y_{len(A) + 1}..y_{len(A) + 2 * N} pixel "
                   f"constraints (Re, Im alternating); y_{m} normalization",
            sdp_variable="x = (Re E, Im E, s) over all FDFD cells, PML included",
            normalization="-sum_j (cos t Im C_j + sin t Re C_j) + beta sum_k A_k + kappa X_ss = kappa, "
                          "equivalent to X_ss = 1 on the feasible set",
            theta=theta, beta=beta, kappa=kappa, lambda_min_F_nu=lam, certification_cost_R=kappa / lam,
            stored_scale_of_F_nu=1.0 / beta,
            direction_trials=trials,
            chi=[5.0, imchi], fdfd_dims=list(fp.dims), Ng=fp.Ng, design_pixels=N,
            rho_vac=fp.rho_vac, scale=fp.scale, build_seconds=round(t_build, 1),
        ),
        provenance=("Built by builder/build_g5b.py. The field form equals the dense G4 form on the same "
                    "grid; g5b-ldos-L0p5-imchi4-field reproduces g4-ldos-L0p5-imchi4 (CSDP 1.653091) as a "
                    "check. Background rows are scaled by h^2."),
    )
    full = finish(name, prob, meta, out, check_identity=False)
    print(f"  n={n} m={m} R={kappa / lam:.3e} theta={theta:g} kappa={kappa:g} lam={lam:.3e} "
          f"bytes={full['file_bytes']} build_s={t_build:.0f}", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "instances"))
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args(argv)
    for name, Lc, imchi in JOBS:
        if args.only and name not in args.only:
            continue
        build_one(name, Lc, imchi, args.out)


if __name__ == "__main__":
    main()
