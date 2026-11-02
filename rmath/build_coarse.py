"""LDOS instances in the G4 dense form on a coarser grid, so a given L in
wavelengths fits CSDP: L = 1 lambda at lambda/20 is N = 400, n = 801.

Uses the builder's g4_instance (same formulation, theta-rotated
normalization as identity direction) on a geometry with res cells per
wavelength; the source distance, margin and PML scale with res.

Usage: python3 rmath/build_coarse.py --res 20 --L-cells 20 --imchi-k 4 --out DIR --name NAME
"""
import argparse
import numpy as np
import qc  # noqa: F401
import ldos
import build_g4
from build import finish


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=int, default=20)
    ap.add_argument("--L-cells", type=int, required=True)
    ap.add_argument("--imchi-k", type=int, default=4)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name", required=True)
    a = ap.parse_args()
    f = a.res / 40
    geom = ldos.LdosGeometry(L_cells=a.L_cells, d_cells=round(8 * f), res=a.res,
                             margin_cells=round(20 * f), pml_cells=round(20 * f))
    prob = ldos.build_problem(geom)
    tg = None if a.L_cells * 40 // a.res <= 20 else np.linspace(-0.08, 0.02, 21)
    sdpa, meta = build_g4.g4_instance(prob, a.imchi_k, tg)
    meta["description"] += f" COARSE GRID: h = lambda/{a.res} (rmath/build_coarse.py), not lambda/40."
    meta["expected"] = dict(value=None, source="research instance, rmath")
    full = finish(a.name, sdpa, meta, a.out)
    fm = full["formulation"]
    print(f"theta={fm['theta']} kappa={fm['kappa']} R={fm['certification_cost_R']:.3e} N={prob.G.shape[0]}")


if __name__ == "__main__":
    main()
