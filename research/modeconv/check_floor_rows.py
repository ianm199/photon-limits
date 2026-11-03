"""Checks a modeconv_floor.py file against physics and the IPM's row-term operators.

1. A physical design at unit output (x = (y, alpha) with ||z_t|| = 1) satisfies every row:
   physics rows <= 0, phase rows = 0, tr(QX) = 1, X_aa = 1/P(theta) <= K iff P >= tau P_ref.
2. sdpa_ipm.Problem's A, At and Schur matrix match dense references on random X, W.

Usage: research/modeconv/check_floor_rows.py FILE.dat-s FILE.json
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
sys.path.insert(0, os.path.join(ROOT, "ipm"))
import modeconv as mc  # noqa: E402
from modeconv_floor import output_power, straight_waveguide  # noqa: E402
from sdpa_ipm import Problem, read_sdpa  # noqa: E402


def main():
    path, meta_path = sys.argv[1], sys.argv[2]
    meta = json.load(open(meta_path))
    f = meta["formulation"]
    m, sizes, c, ent = read_sdpa(path)
    pr = Problem(m, sizes, c, ent)
    n = pr.n
    p = mc.paper_mode_converter(n=f["grid_points_per_wavelength"], d_size=f["design_side_wavelengths"])
    p.phys.b_design = p.phys.b_design * f["b_scale"]
    p.phys.b_target = p.phys.b_target * f["b_scale"]
    rng = np.random.default_rng(0)
    out = {}
    for tag, th in [("straight", straight_waveguide(p)), ("random", rng.random(p.design_count))]:
        ph = p.phys
        z = np.linalg.solve(np.eye(len(th)) + ph.G_design * th[None, :], ph.b_design)
        y = th * z
        P = output_power(p, th)
        x = np.concatenate([y.real, y.imag, [1.0]]) / np.sqrt(P)
        X = np.outer(x, x)
        a = pr.A(X)
        nd, neq = 2 * p.design_count, f["phase_equalities"]
        out[tag] = dict(physics_max=float(a[:nd].max()), phase_absmax=float(np.abs(a[nd:nd + neq]).max()) if neq else None,
                        Q=float(a[nd + neq]), Xaa=float(a[nd + neq + 1]), K=f["K"], P_rel=P / f["P_ref"],
                        floor_ok=bool(a[nd + neq + 1] <= f["K"]) == bool(P >= f["tau"] * f["P_ref"]))
    # operators against dense
    B = rng.standard_normal((n, n))
    X = B @ B.T / n + np.eye(n)
    B = rng.standard_normal((n, n))
    W = B @ B.T / n + np.eye(n)
    yv = rng.standard_normal(pr.m)
    Fd = [None] * pr.m
    for t, (ci, k, u) in enumerate(zip(pr.R, pr.k, pr.U)):
        E = np.zeros((n, n))
        E[k, :] += u / 2
        E[:, k] += u / 2
        Fd[ci] = E if Fd[ci] is None else Fd[ci] + E
    for d, F in pr.D:
        Fd[d] = F
    sel = np.array([i for i in range(pr.m) if Fd[i] is not None])
    Aref = np.array([np.vdot(Fd[i], X) for i in sel])
    Atref = sum(yv[i] * Fd[i] for i in sel)
    samp = rng.choice(sel, 40, replace=False)
    Mref = np.array([[np.vdot(Fd[i], Fd[j] @ X @ W) for j in samp] for i in samp])  # tr(F_i W F_j X)
    Mref = np.array([[np.trace(Fd[i] @ X @ Fd[j] @ W) for j in samp] for i in samp])
    M = pr.schur(X, W)
    rel = lambda a, b: float(np.abs(a - b).max() / np.abs(b).max())  # noqa: E731
    out["ops"] = dict(terms=len(pr.R), constraints_rowwise=len(np.unique(pr.R)), dense=len(pr.D),
                      A=rel(pr.A(X)[sel], Aref), At=rel(pr.At(yv), Atref), schur=rel(M[np.ix_(samp, samp)], Mref))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
