"""Selective 3x3 voxel constraints: how much of the full set's tightening do a few voxels carry?

  select.py PROBLEM.npz --chi 5+0.1j --fractions 0.05 0.1 0.2 0.4 [--random-control]

Starts from the per-component set (one constraint per field component). After each solve, scores
every voxel by how much the relaxed X breaks its six off-diagonal constraints,
  v_voxel = sum over a != b in the voxel of |(K X)[b, a]|,
which vanishes on any rank-1 X from a real (isotropic) design. The six off-diagonal rows of the
worst voxels join the problem until the given fraction of voxels carries the full 3x3 block, and
the problem is solved again. --random-control repeats the schedule with voxels drawn at random.
Each solve emits the bound, the row count, the time and the rank signal of X, for comparison
against the full set's value on the same problem.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "ipm"))
import ldos_ipm  # noqa: E402
from voxel_ipm import VoxelProblem  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


def off_pairs(V, voxels):
    a, b = [], []
    for v in voxels:
        comps = (v, V + v, 2 * V + v)
        for p in comps:
            for q in comps:
                if p != q:
                    a.append(p)
                    b.append(q)
    return a, b


def violations(K, X, V):
    """Per voxel: sum over its six off-diagonal pairs of |(K X)[b, a]|."""
    a, b = off_pairs(V, range(V))
    a, b = np.array(a), np.array(b)
    d = np.einsum("il,li->i", K[b], X[:, a])
    return np.abs(d).reshape(V, 6).sum(axis=1)


def run(z, chi, fractions, order_fn, label, max_iter, tol):
    G, E, g, rho_vac, scale = z["G"], z["E_i"], z["g_src"], float(z["rho_vac"]), float(z["scale"])
    V, N = int(z["nvox"]), G.shape[0]
    chosen = np.zeros(V, dtype=bool)
    X = None
    for frac in [0.0] + list(fractions):
        want = int(round(frac * V))
        if want > chosen.sum():
            order = order_fn(X, chosen)
            add = [v for v in order if not chosen[v]][: want - int(chosen.sum())]
            chosen[add] = True
        a = list(range(N))
        b = list(range(N))
        oa, ob = off_pairs(V, np.flatnonzero(chosen))
        pr = VoxelProblem(G, E, g, chi, rho_vac, np.array(a + oa), np.array(b + ob))
        t = time.perf_counter()
        X, y, S, hist = ldos_ipm.solve(pr, max_iter=max_iter, tol=tol, x0=1000.0, s0=1000.0)
        ev = np.linalg.eigvalsh(0.5 * (X + X.conj().T))[::-1]
        vio = violations(pr.K, X, V)
        emit({"case": "select", "order": label, "fraction": float(chosen.mean()), "voxels_3x3": int(chosen.sum()),
              "voxels": V, "rows_complex": pr.mc, "eta": 1 + scale * float(y[-1]), "iters": len(hist),
              "stop": hist[-1].get("stop"), "gap": hist[-1].get("gap"), "solve_s": round(time.perf_counter() - t, 2),
              "x_l2_over_l1": float(ev[1] / ev[0]), "max_violation_unchosen": float(vio[~chosen].max()) if (~chosen).any() else 0.0,
              "max_violation_chosen": float(vio[chosen].max()) if chosen.any() else 0.0})
    return X


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("problem")
    ap.add_argument("--chi", type=complex, nargs="+", default=[5 + 0.1j])
    ap.add_argument("--fractions", type=float, nargs="+", default=[0.05, 0.1, 0.2, 0.4])
    ap.add_argument("--random-control", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--tol", type=float, default=1e-9)
    a = ap.parse_args()
    z = np.load(a.problem)
    V = int(z["nvox"])
    for chi in a.chi:
        K = None

        def by_violation(X, chosen, chi=chi):
            nonlocal K
            if K is None:
                K = np.empty((3 * V, 3 * V + 1), dtype=np.complex128)
                K[:, :-1] = -z["G"]
                K[np.arange(3 * V), np.arange(3 * V)] += 1.0 / chi
                K[:, -1] = -z["E_i"]
            return list(np.argsort(-violations(K, X, V)))
        emit({"case": "select-start", "problem": os.path.basename(a.problem), "chi": str(chi), "voxels": V})
        run(z, chi, a.fractions, by_violation, "violation", a.max_iter, a.tol)
        if a.random_control:
            rng = np.random.default_rng(a.seed)
            run(z, chi, a.fractions, lambda X, chosen: list(rng.permutation(V)), "random", a.max_iter, a.tol)


if __name__ == "__main__":
    main()
