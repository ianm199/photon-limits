"""The global-constraint bound by its two-multiplier dual, independent of the interior point.

  global_dual.py PROBLEM.npz --chi 10+0.01j [--objective radiative]

QCQP: maximize f(P) = c Re(g . P) - beta |P|^2 (eta = 1 + f; beta = 0 for total LDOS) subject to
the global constraint P^H (U P - E) = 0 with U = chi^-1 I - G0 (real and imaginary parts).
For multipliers (l1, l2) the Lagrangian is -P^H Q P + Re(r^H P) with
  Q = beta I - l1 Herm(U) - l2 Asym(U),   r = c conj(g) - l1 E + i l2 E,
so whenever Q is positive definite the dual value D = r^H Q^-1 r / 4 bounds eta - 1 from above.
Nelder-Mead minimizes D over (l1, l2); every evaluated point is itself a valid upper bound.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np
import scipy.linalg as sla
from scipy.optimize import minimize

RUN_DIR = os.environ.get("RUN_DIR", ".")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("problem")
    ap.add_argument("--chi", type=complex, required=True)
    ap.add_argument("--objective", choices=["total", "radiative"], default="radiative")
    a = ap.parse_args()
    z = np.load(a.problem)
    G, E, g = z["G"], z["E_i"], z["g_src"]
    rho_vac, scale, h = float(z["rho_vac"]), float(z["scale"]), float(z["h"])
    N = G.shape[0]
    chi = a.chi
    c = -0.5 * scale / rho_vac
    beta = 0.0
    if a.objective == "radiative":
        beta = 0.5 * 2 * math.pi * h**3 * chi.imag / abs(chi) ** 2 * scale / rho_vac
    U = np.eye(N) / chi - G
    HU = 0.5 * (U + U.conj().T)
    AU = (U - U.conj().T) / 2j
    lam_AU = np.linalg.eigvalsh(AU)
    t0 = time.perf_counter()
    evals = [0]

    def D(lv):
        l1, l2 = lv
        evals[0] += 1
        Q = beta * np.eye(N) - l1 * HU - l2 * AU
        try:
            cf = sla.cho_factor(Q, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return 1e300
        r = c * np.conj(g) - l1 * E + 1j * l2 * E
        v = float(np.real(np.vdot(r, sla.cho_solve(cf, r)))) / 4
        if evals[0] % 25 == 0:
            print(json.dumps({"case": "global-dual-progress", "evals": evals[0], "l1": float(l1), "l2": float(l2),
                              "eta": 1 + v, "seconds": round(time.perf_counter() - t0, 1)}), flush=True)
        return v

    # AU is negative definite for passive chi, so a large positive l2 makes Q positive definite.
    l2 = 2.0 / max(1e-300, -lam_AU[-1])
    best = None
    for s in (1.0,):
        r = minimize(D, [0.0, s * l2], method="Nelder-Mead",
                     options={"xatol": 1e-8, "fatol": 1e-9, "maxiter": 400, "maxfev": 400,
                              "initial_simplex": [[0.0, l2], [0.2 * l2, l2], [0.0, 1.5 * l2]]})
        if best is None or r.fun < best.fun:
            best = r
    rec = {"case": "global-dual", "problem": os.path.basename(a.problem), "chi": str(chi), "objective": a.objective,
           "N": N, "eta_bound": 1 + best.fun, "l1": float(best.x[0]), "l2": float(best.x[1]), "evals": evals[0],
           "seconds": round(time.perf_counter() - t0, 1), "asym_u_eig_range": [float(lam_AU[0]), float(lam_AU[-1])]}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
