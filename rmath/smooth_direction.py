"""Is the optimal identity direction low-dimensional? Fits the aux-SDP
multipliers mu_j (L = 0.5 lambda) with 2D polynomials of degree d in the pixel
coordinates (separately for log|mu| and phase), evaluates R(mu_fit) in the
complex form, then re-optimizes only the polynomial coefficients.
Usage: python3 rmath/smooth_direction.py --sol results/aux-L20/aux.sol"""
import argparse, json
import numpy as np
from scipy.optimize import minimize
import qc
import ldos_qc as L
import direction

ap = argparse.ArgumentParser()
ap.add_argument("--sol", required=True)
ap.add_argument("--L-cells", type=int, default=20)
ap.add_argument("--imchi", type=float, default=1e-4)
a = ap.parse_args()
prob, chi = L.build(a.L_cells, a.imchi)
Lc = a.L_cells
N = Lc * Lc
y, _ = qc.read_csdp_sol(a.sol, [2 * N + 1])
mu = y[1::2][:N] + 1j * y[2::2][:N]
d = direction.Direction(prob.G, prob.E_i, chi)
ii, jj = np.meshgrid(np.arange(Lc), np.arange(Lc), indexing="ij")
u = (ii.ravel() + 0.5) / Lc * 2 - 1
v = (jj.ravel() + 0.5) / Lc * 2 - 1


def basis(deg):
    cols = [u ** p * v ** q for p in range(deg + 1) for q in range(deg + 1 - p)]
    return np.stack(cols, 1)


out = {}
for deg in (0, 1, 2, 4, 6):
    B = basis(deg)
    cm, *_ = np.linalg.lstsq(B, np.log(abs(mu)), rcond=None)
    cp, *_ = np.linalg.lstsq(B, np.unwrap(np.angle(mu)), rcond=None)
    mk = lambda c: np.exp(B @ c[:B.shape[1]] + 1j * (B @ c[B.shape[1]:]))  # noqa: E731
    c0 = np.concatenate([cm, cp])
    best = np.inf
    for s in (1.0, 1.05, 1.2, 1.5, 2.0):
        f, _ = d.value_grad(s * mk(c0))
        best = min(best, f)
    # re-optimize the coefficients (Nelder-Mead on log R, few params)
    def obj(c):
        f, _ = d.value_grad(mk(c))
        return np.log(f) if np.isfinite(f) else 1e3
    start = c0.copy()
    start[0] += np.log(2.0) if not np.isfinite(best) else 0.0
    r = minimize(obj, start, method="Powell", options=dict(maxfev=3000, xtol=1e-4, ftol=1e-6))
    out[deg] = dict(params=2 * B.shape[1], R_fit=best, R_reopt=float(np.exp(r.fun)))
    print(deg, out[deg], flush=True)
print(json.dumps(dict(R_aux=float(y[0]), fits=out)))
