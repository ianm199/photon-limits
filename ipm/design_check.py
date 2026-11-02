"""Sandwich check: topology-optimized binary LDOS designs on a dense-ldos spec.
Continuous L-BFGS-B over rho in [0,1]^N (chi(rho) = rho chi), threshold at 0.5,
forward solve. Any binary design's eta must sit below a valid bound.

  design_check.py --spec S.json --g G.c128 --starts 4 --maxiter 300 --out D.json
"""
import argparse, json, time
import numpy as np
from scipy.optimize import minimize
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ldos_ipm import load_instance  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--maxiter", type=int, default=300)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    spec, G, Ei, g, chi = load_instance(a.spec, a.g)
    scale, rho_vac = spec["sense"]["scale"], spec["rho_vac"]
    N = G.shape[0]

    def eta_grad(rho):
        d = chi * rho
        A = np.eye(N) - G * d[None, :]
        E = np.linalg.solve(A, Ei)
        f = -0.5 * np.real(g @ (d * E))
        lam = np.linalg.solve(A.T, d * g)
        grad = -0.5 * np.real(chi * E * (g + lam @ G))
        return 1 + scale * f / rho_vac, scale * grad / rho_vac

    rng = np.random.default_rng(0)
    out = []
    for s in range(a.starts):
        t0 = time.time()
        rho0 = np.full(N, 0.5) if s == 0 else rng.uniform(0, 1, N)
        res = minimize(lambda r: tuple(-v for v in eta_grad(r)), rho0, jac=True, method="L-BFGS-B",
                       bounds=[(0, 1)] * N, options=dict(maxiter=a.maxiter))
        binary = (res.x > 0.5).astype(float)
        eb, _ = eta_grad(binary)
        out.append(dict(start=s, eta_continuous=-res.fun, eta_binary=eb, nit=res.nit, seconds=round(time.time() - t0, 1)))
        print(json.dumps(out[-1]), flush=True)
    json.dump(dict(spec=a.spec, results=out, best_binary=max(r["eta_binary"] for r in out)), open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
