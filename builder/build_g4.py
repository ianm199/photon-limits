"""G4 instances: the 2504.10469 LDOS bound at L = 0.5 lambda over a loss sweep.

Each instance is the SDPA y-problem of the Shor relaxation in ldos.py:

  y_1..y_2N   free multipliers of the pixel constraints (Re, Im alternating)
  y_{2N+1}    free multiplier of the normalization constraint
              -sum_j Im C_j(X) + kappa X_ss = kappa
c = (0, ..., 0, kappa); F_0 = objective / rho_vac.

The normalization constraint
    -sum_j (cos theta Im C_j(X) + sin theta Re C_j(X)) + kappa X_ss = kappa
replaces X_ss = 1. The two constraint sets are equivalent because the global
sums of Re C_j and Im C_j vanish on the feasible set, so the bound is
unchanged. The quadratic part of F_nu is Asym(e^(i theta) U), positive
definite for passive chi, which makes y_{2N+1} the identity direction. theta
maximizes its smallest eigenvalue (theta = 0 gives only Im chi / |chi|^2);
kappa minimizes R = kappa / lambda_min(F_nu), the certification cost per
unit of negative eigenvalue.

physical_bound = 1 + c^T y is the LDOS enhancement eta = rho / rho_vac.

Usage: python3 builder/build_g4.py [--out instances] [--only NAME ...]
"""

from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos  # noqa: E402
from build import ROOT, finish  # noqa: E402
from sdpa_write import SdpaProblem  # noqa: E402

CHI_RE = 5.0
SWEEP = {1: 1e-1, 2: 1e-2, 3: 1e-3, 4: 1e-4}


def round_2sig(v):
    e = math.floor(math.log10(v)) - 1
    return round(v / 10**e) * 10**e


def _golden(f, a, b, iters=40):
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    for _ in range(iters):
        if f(c) < f(d):
            b = d
        else:
            a = c
        c, d = b - gr * (b - a), a + gr * (b - a)
    return (a + b) / 2


def best_direction(Cs, n, theta_grid=None):
    """Picks theta and kappa for F_nu = -sum_j (cos theta Im_j + sin theta Re_j) + kappa e_s e_s^T.

    theta maximizes lambda_min of the quadratic (P, P) part, the positive
    definite part that loss and radiation provide; kappa then minimizes
    R = kappa / lambda_min(F_nu). Both are rounded so the file does not
    depend on the last bits of LAPACK.
    """
    Sre = sum(Cs[0::2]).toarray()
    Sim = sum(Cs[1::2]).toarray()
    base = lambda th: -(math.cos(th) * Sim + math.sin(th) * Sre)  # noqa: E731
    qmin = lambda th: -np.linalg.eigvalsh(base(th)[: n - 1, : n - 1])[0]  # noqa: E731
    grid = np.linspace(-math.pi, math.pi, 73)[:-1] if theta_grid is None else np.asarray(theta_grid)
    i = int(np.argmin([qmin(t) for t in grid]))
    step = grid[1] - grid[0]
    th = _golden(qmin, grid[i] - step, grid[i] + step)
    th = round(th, 4)
    A = base(th)

    def R(logk):
        B = A.copy()
        B[n - 1, n - 1] += 10**logk
        lam = np.linalg.eigvalsh(B)[0]
        return 10**logk / lam if lam > 0 else np.inf

    grid = np.linspace(-8.0, 8.0, 33)
    i = int(np.argmin([R(g) for g in grid]))
    k = round_2sig(10 ** _golden(R, grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]))
    B = A.copy()
    B[n - 1, n - 1] += k
    lam = float(np.linalg.eigvalsh(B)[0])
    return th, k, lam, B


def g4_instance(prob, k, theta_grid=None):
    imchi = SWEEP[k]
    chi = complex(CHI_RE, imchi)
    F0, Cs, n = ldos.sdp_data_sparse(prob, chi)
    theta, kappa, lam, Fnu = best_direction(Cs, n, theta_grid)
    m = len(Cs) + 1
    mats = [{1: F0}]
    for C in Cs:
        mats.append({1: C})
    mats.append({1: sp.csr_matrix(Fnu)})
    c = np.zeros(m)
    c[-1] = kappa
    sdpa = SdpaProblem([n], c, mats)
    g = prob.geom
    meta = dict(
        description=(
            "Upper bound on the LDOS (Purcell) enhancement eta = rho/rho_vac of a 2D TM point dipole "
            f"at distance d = {g.d_cells}/{g.res} lambda from an L x L design region, "
            f"L = {g.L_cells}/{g.res} lambda, material chi = {CHI_RE:g} + {imchi:g}i, binary structure. "
            "Shor relaxation of the pixel-level ('local') power-conservation QCQP of arXiv 2504.10469 "
            "App. A (O = 0), on an FDFD grid with h = lambda/40 and a stretched-coordinate PML."),
        source=("Chao, Amaolo, Molesky, Rodriguez, 'Bounds as blueprints' (arXiv 2504.10469), Fig. 2a "
                "(chi = 5 + 1e-4 i, d = 0.2 lambda, lambda/40 FDFD), App. A eqs. A1-A2; "
                "constraint form also in Chao et al. arXiv 2209.08668 eq. 7"),
        sense=dict(scale=prob.scale, offset=1.0,
                   note="physical_bound = 1 + scale c^T y = eta, LDOS enhancement over vacuum including "
                        "the vacuum term. F_0 holds rho_sca / (scale rho_vac); scale is the source "
                        "amplitude that normalizes max|E_i| to 1 on the design"),
        identity_direction_index=m,
        expected=dict(value=(1.67 if k == 4 else None),
                      source=("2504.10469 Fig. 2a dashed 'local dual' bound at L = 0.5 lambda, read from the "
                              "raster figure: 1.66 to 1.69 (marker centroid 1.686, straight-line extrapolation of "
                              "the dashed curve 1.66). Not tabulated in the paper." if k == 4 else
                              "no published value for this loss")),
        formulation=dict(
            variables="y_1..y_2N: free multipliers of Re and Im of conj(P_j)(P_j/chi - (G0 P)_j - E_i,j) = 0 "
                      "per design pixel j (odd index Re, even index Im); y_{2N+1}: free multiplier of the "
                      "normalization constraint",
            sdp_variable="X approximates x x^T, x = (Re P, Im P, s), P the design polarization, s = 1",
            normalization=("-sum_j (cos theta Im C_j(X) + sin theta Re C_j(X)) + kappa X_ss = kappa, "
                           "equivalent to X_ss = 1 because sum_j Re C_j and sum_j Im C_j vanish on the "
                           "feasible set; its quadratic part is the real embedding of Asym(e^(i theta) U), "
                           "U = conj(chi)^-1 - G0^H, which is positive definite (Chao et al. 2209.08668 SI), so "
                           "F_nu is positive definite"),
            theta=theta,
            kappa=kappa,
            lambda_min_F_nu=lam,
            certification_cost_R=kappa / lam,
            chi=[CHI_RE, imchi],
            grid=dict(h=g.h, L_cells=g.L_cells, d_cells=g.d_cells, margin_cells=g.margin_cells,
                      pml_cells=g.pml_cells, fdfd_dims=list(prob.dims),
                      source_cell=[int(v) for v in prob.src_xy],
                      design_first_cell=[int(v) for v in prob.design_xy[0]]),
            rho_vac=prob.rho_vac,
            geometry_choices=("d is measured from the source cell to the nearest design pixel center "
                              f"({g.d_cells} cells); the source sits on design row L_cells/2 (the upper of the two "
                              "middle rows); 20 vacuum cells and 20 PML cells (polynomial order 3, R = 1e-8) "
                              "on every side. rho_vac and G0 change by 1.5e-6 relative with 40 margin and "
                              "30 PML cells."),
        ),
        provenance=("Built by builder/build_g4.py from builder/ldos.py. Checks at build time: G0 "
                    "reciprocal to 8e-15, Asym(G0) PSD to -6e-16, pixel constraints exact to 3e-15 on a "
                    "random binary design whose x^T F0 x equals its forward-solved rho_sca/rho_vac."),
    )
    return sdpa, meta


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "instances"))
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args(argv)
    jobs = [(f"g4-ldos-L0p5-imchi{k}", 8, k) for k in SWEEP]
    # Anchor bracket: source one cell farther (the paper does not say whether d is
    # measured to the region edge or to the nearest pixel center).
    jobs.append(("g4-ldos-L0p5-dc9-imchi4", 9, 4))
    jobs = [(nm, dc, k, 20) for nm, dc, k in jobs]
    # G5b: the same dense form at larger L. The theta search is restricted to a
    # grid near 0 because each trial is a dense eigendecomposition of size 2N + 1.
    for Lc, tag in ((40, "L1"), (80, "L2"), (120, "L3")):
        for k in (4, 2):
            jobs.append((f"g5b-ldos-{tag}-imchi{k}", 8, k, Lc))
    probs = {}
    for name, dc, k, Lc in jobs:
        if args.only and name not in args.only:
            continue
        if not args.only and Lc != 20:
            continue  # the large dense files are built only on request
        if (dc, Lc) not in probs:
            probs[(dc, Lc)] = ldos.build_problem(ldos.LdosGeometry(d_cells=dc, L_cells=Lc))
        prob = probs[(dc, Lc)]
        tg = None if Lc == 20 else np.linspace(-0.08, 0.02, 21)
        sdpa, meta = g4_instance(prob, k, tg)
        if Lc != 20:
            read = {40: "4.4 +- 0.1", 80: "235 +- 10", 120: "782 +- 15"}[Lc]
            meta["expected"] = dict(value=None, source=("2504.10469 Fig. 2a local dual bound at this L reads "
                                                        f"{read} for chi = 5 + 1e-4 i (docs/g5b-princeton-reference.md)"
                                                        if k == 4 else "no published value for this loss"))
        if dc != 8:
            meta["expected"] = dict(value=None, source="anchor bracket variant of g4-ldos-L0p5-imchi4 with the "
                                                       "source 9 cells (0.225 lambda) from the nearest pixel center")
        full = finish(name, sdpa, meta, args.out)
        f = full["formulation"]
        print(f"  theta={f['theta']:g} kappa={f['kappa']:g} lambda_min(F_nu)={f['lambda_min_F_nu']:.3e} R={f['certification_cost_R']:.3e}")


if __name__ == "__main__":
    main()
