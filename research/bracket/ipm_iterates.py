"""Runs the CPU reference IPM (ipm/ldos_ipm.py) on a dense-ldos spec and saves the primal iterate X
of every iteration whose relative gap is below --save-gap, for primal_bracket.py.

Usage: ipm_iterates.py --spec S.json --g G.c128 --out DIR [--eps 2e-11] [--dstall 1e-8] [--save-gap 1e-3]
"""
import argparse, json, os, sys, time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "ipm"))
import ldos_ipm  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--dstall", type=float, default=0.0)
    ap.add_argument("--max-iter", type=int, default=100)
    ap.add_argument("--save-gap", type=float, default=1e-3)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    spec, G, E, g, chi = ldos_ipm.load_instance(a.spec, a.g)
    pr = ldos_ipm.Problem(G, E, g, chi, spec["rho_vac"], eps=a.eps)
    saved = []

    def on_iter(it, y):
        # The solver's X after this iteration's step; read from its frame so the solver stays unchanged.
        f = sys._getframe(1).f_locals
        h = f["hist"][-1]
        if h["gap"] < a.save_gap:
            np.save(os.path.join(a.out, f"X_it{it + 1:03d}.npy"), f["X"])
            saved.append(it + 1)

    t0 = time.time()
    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        X, y, S, hist = ldos_ipm.solve(pr, max_iter=a.max_iter, tol=1e-9, ptol=1e-8, dstall=a.dstall, log=log, on_iter=on_iter)
    np.save(os.path.join(a.out, "X_final.npy"), X)
    sc = spec["sense"]
    res = dict(spec=a.spec, eps=a.eps, iters=len(hist), wall_s=round(time.time() - t0, 1), final=hist[-1], saved=saved,
               eta_dual_raw=sc["offset"] + sc["scale"] * y[2 * pr.N],
               eta_primal=sc["offset"] + sc["scale"] * float(np.real(np.vdot(pr.F0, X))))
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
