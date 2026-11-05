"""X6: 3D inverse design on an X2 instance, the floor of each bracket. (docs/3d-plan.md)

  x6.py PROBLEM.npz --chi 5+0.1j [--starts 8] [--stage-iter 60] [--flips 2000] [--verify-fdfd]

Works on the dense G0 that x2.py saved. Voxel densities rho in [0, 1]^V apply to all three
components of a voxel. With D = chi diag(rho per component):
  P = (I - D G0)^-1 D E_i,  eta = 1 + c Re(g . P),  c = -(1/2) scale / rho_vac.
Adjoint: A^T lam = g with A = I - D G0, d eta / d rho_j = c Re(chi lam_j E_j), E = E_i + G0 P,
summed over a voxel's components. Densities pass a tanh projection with sharpness beta on a
continuation schedule, each stage an L-BFGS-B solve. The best design is thresholded and
polished by single-voxel flips that each must improve the exact eta. --verify-fdfd re-scores
the final mask with an independent FDFD forward solve.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "builder"))

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()
BETAS = (1, 2, 4, 8, 16, 32, 64, 128)


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


class Model:
    def __init__(self, z, chi, objective="total"):
        self.G, self.E_i, self.g = z["G"], z["E_i"], z["g_src"]
        self.V = int(z["nvox"])
        self.N = self.G.shape[0]
        self.chi = chi
        self.c = -0.5 * float(z["scale"]) / float(z["rho_vac"])
        # Radiated power drops beta sum |P|^2 (absorption in the material), beta = scale * alpha.
        self.beta = 0.0
        if objective == "radiative":
            h = float(z["h"])
            self.beta = 0.5 * 2 * np.pi * h**3 * chi.imag / abs(chi) ** 2 / float(z["rho_vac"])

    def eta_grad(self, rho):
        d = self.chi * np.tile(rho, 3)
        A = np.eye(self.N) - d[:, None] * self.G
        P = np.linalg.solve(A, d * self.E_i)
        eta = 1 + self.c * float(np.real(self.g @ P)) - self.beta * float(np.sum(np.abs(P) ** 2))
        E = self.E_i + self.G @ P
        # One adjoint for both terms: A^T nu = c g - 2 beta conj(P), d eta / d rho_j = Re(nu_j chi E_j).
        nu = np.linalg.solve(A.T, self.c * self.g - 2 * self.beta * np.conj(P))
        gc = np.real(self.chi * nu * E)
        return eta, gc.reshape(3, self.V).sum(axis=0)


def project(x, beta):
    t = np.tanh(beta * 0.5)
    y = (t + np.tanh(beta * (x - 0.5))) / (2 * t)
    dy = beta * (1 - np.tanh(beta * (x - 0.5)) ** 2) / (2 * t)
    return y, dy


def run_start(model, theta, stage_iter, progress=None):
    for beta in BETAS:
        def fun(th):
            rho, dr = project(th, beta)
            eta, g = model.eta_grad(rho)
            return -eta, -g * dr
        r = minimize(fun, theta, jac=True, method="L-BFGS-B", bounds=[(0, 1)] * len(theta),
                     options={"maxiter": stage_iter})
        theta = r.x
        if progress:
            progress(beta, -r.fun)
    return theta


def flip_polish(model, mask, budget):
    eta, g = model.eta_grad(mask.astype(float))
    evals = 0
    improved = True
    while improved and evals < budget:
        improved = False
        # Try voxels in order of the gradient's promise for a flip.
        gain = np.where(mask, -g, g)
        for v in np.argsort(-gain):
            if evals >= budget:
                break
            trial = mask.copy()
            trial[v] = not trial[v]
            e2, g2 = model.eta_grad(trial.astype(float))
            evals += 1
            if e2 > eta:
                mask, eta, g = trial, e2, g2
                improved = True
                break
    return mask, eta, evals


def _start(job):
    """One start in a worker process: (k, theta0) -> record and mask."""
    z, chi, k, theta0, stage_iter, flips, objective = job
    model = Model(z, chi, objective)
    t = time.perf_counter()
    theta = run_start(model, theta0, stage_iter,
                      lambda b, e: emit({"case": "x6-progress", "start": k, "beta": b, "eta_projected": e,
                                         "seconds": round(time.perf_counter() - t, 1)}))
    grey, _ = model.eta_grad(project(theta, BETAS[-1])[0])
    mask, eta, evals = flip_polish(model, theta > 0.5, flips)
    return dict(start=k, eta_projected=grey, eta_binary=eta, fill=float(mask.mean()), flip_evals=evals,
                seconds=round(time.perf_counter() - t, 2)), mask


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("problem")
    ap.add_argument("--chi", type=complex, nargs="+", default=[5 + 0.1j])
    ap.add_argument("--starts", type=int, default=8)
    ap.add_argument("--stage-iter", type=int, default=60)
    ap.add_argument("--flips", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--objective", choices=["total", "radiative"], default="total")
    ap.add_argument("--workers", type=int, default=8, help="parallel starts; run with THREADS=1")
    ap.add_argument("--verify-fdfd", action="store_true")
    a = ap.parse_args()
    z = np.load(a.problem)
    rng = np.random.default_rng(a.seed)
    for chi in a.chi:
        V = int(z["nvox"])
        thetas = [np.full(V, 0.5)] + [rng.random(V) for _ in range(a.starts - 1)]
        zd = {k: z[k] for k in ("G", "E_i", "g_src", "nvox", "scale", "rho_vac", "h")}
        jobs = [(zd, chi, k, th, a.stage_iter, a.flips, a.objective) for k, th in enumerate(thetas)]
        best = None
        with mp.get_context("fork").Pool(a.workers) as pool:
            for rec, mask in pool.imap_unordered(_start, jobs):
                emit({"case": "x6-start", "problem": os.path.basename(a.problem), "chi": str(chi), **rec})
                if best is None or rec["eta_binary"] > best[0]:
                    best = (rec["eta_binary"], mask)
        rec = {"case": "x6-best", "problem": os.path.basename(a.problem), "chi": str(chi), "eta": best[0],
               "mask": "".join("1" if b else "0" for b in best[1])}
        if a.verify_fdfd:
            import ldos3d as L
            dims, h, npml = tuple(int(v) for v in z["dims"]), float(z["h"]), int(z["npml"])
            M0 = L.vacuum_operator(dims, h, npml)
            chi_vec = np.zeros(M0.shape[0], dtype=np.complex128)
            chi_vec[z["idx"][np.tile(best[1], 3)]] = chi
            f = L.Factor(L.material_operator(M0, chi_vec), "mkl")
            rho, Ef = L.point_source_ldos(f, dims, h, int(z["s"]))
            if a.objective == "radiative":
                # Radiated = source power - absorption in the material, from the FDFD field.
                rho -= 0.5 * L.OMEGA * h**3 * chi.imag * float(np.sum(np.abs(Ef[z["idx"][np.tile(best[1], 3)]]) ** 2))
            rec["eta_fdfd"] = rho / float(z["rho_vac_unscaled"])
            rec["eta_relerr"] = best[0] / rec["eta_fdfd"] - 1
        emit(rec)


if __name__ == "__main__":
    main()
