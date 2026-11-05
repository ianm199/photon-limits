"""The dense LDOS interior point (ipm/ldos_ipm.py) with full 3x3 voxel constraints.

  voxel_ipm.py PROBLEM.npz --chi 5+0.1j --out DIR [--sets comp|full] [--eps 0] [--sdpa FILE.dat-s]

ldos_ipm.Problem has one constraint per component j: conj(P_j) (K P)_j = 0, i.e. row j of K
conjugated at index j. Here constraint i is the pair (a_i, b_i): conj(P_a) (K P)_b = 0, row b of
K conjugated at index a. With F_i = Herm(alpha e_a K_b), every HKM Schur term is the per-component
term gathered at index pairs:
  tr(e_ai K_bi X e_aj K_bj W)       = (K X)[bi, aj] (K W)[bj, ai]
  tr(e_ai K_bi X K_bj^H e_aj^T W)   = (K X K^H)[bi, bj] W[aj, ai]
  tr(K_bi^H e_ai^T X e_aj K_bj W)   = X[ai, aj] (K W K^H)[bj, bi]
and the fourth term is the conjugate transpose of the first. The iteration is ldos_ipm.solve.

Constraint order matches x2.py's sets: comp is (a, b) = (j, j); full is comp followed, voxel by
voxel, by the six off-diagonal pairs (a != b) of the voxel's components. y is written in that
SDPA order (Re, Im per constraint, then the normalization multiplier), so `certify --sdpa`
checks it against x2's SDPA file for the same problem.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "ipm"))
sys.path.insert(0, os.path.join(ROOT, "builder"))
import ldos  # noqa: E402
import ldos_ipm  # noqa: E402
from build_g4 import best_direction  # noqa: E402


def pairs(V, sets):
    N = 3 * V
    a = list(range(N))
    b = list(range(N))
    if sets == "full":
        for v in range(V):
            comps = (v, V + v, 2 * V + v)
            for p in comps:
                for q in comps:
                    if p != q:
                        a.append(p)
                        b.append(q)
    return np.array(a), np.array(b)


class VoxelProblem(ldos_ipm.Problem):
    def __init__(self, G, E, g, chi, rho_vac, a, b, eps=0.0):
        super().__init__(G, E, g, chi, rho_vac, eps)
        self.a, self.bi = a, b
        self.mc = len(a)
        self.m = 2 * self.mc + 1
        bb = np.zeros(self.m)
        bb[-1] = 1.0
        self.b = bb

    def A(self, H):
        N, a, b = self.N, self.a, self.bi
        d = np.einsum("il,li->i", self.K[b], H[:, a])
        return np.concatenate([d.real, d.imag, [H[N, N].real]])

    def At(self, y):
        N, mc = self.N, self.mc
        gam = y[:mc] - 1j * y[mc:2 * mc]
        Y = np.zeros((self.n, self.n), dtype=np.complex128)
        np.add.at(Y, self.a, gam[:, None] * self.K[self.bi])
        S = 0.5 * (Y + Y.conj().T)
        S[N, N] += y[2 * mc]
        return S

    def schur(self, X, W):
        N, K, KH, a, b, mc = self.N, self.K, self.KH, self.a, self.bi, self.mc
        P1 = K @ X
        P2 = K @ W
        P3 = P1 @ KH
        P4 = P2 @ KH
        T1 = P1[np.ix_(b, a)] * P2[np.ix_(b, a)].T
        T2 = P3[np.ix_(b, b)] * W[np.ix_(a, a)].T
        T3 = X[np.ix_(a, a)] * P4[np.ix_(b, b)].T
        T4 = T1.conj().T
        M = np.empty((2 * mc + 1, 2 * mc + 1))
        M[:mc, :mc] = (T1 + T2 + T3 + T4).real / 4
        M[:mc, mc:2 * mc] = (-1j * T1 + 1j * T2 - 1j * T3 + 1j * T4).real / 4
        M[mc:2 * mc, :mc] = (-1j * T1 - 1j * T2 + 1j * T3 + 1j * T4).real / 4
        M[mc:2 * mc, mc:2 * mc] = (-T1 + T2 + T3 - T4).real / 4
        s = N
        u = W[s, a] * P1[b, s]
        v = np.conj(P2[b, s]) * X[a, s]
        M[:mc, 2 * mc] = (u + v).real / 2
        M[mc:2 * mc, 2 * mc] = (-1j * u + 1j * v).real / 2
        M[2 * mc, :2 * mc] = M[:2 * mc, 2 * mc]
        M[2 * mc, 2 * mc] = (X[s, s] * W[s, s]).real
        return M


def sdpa_y(y, pr, kappa, w_re, w_im):
    """Internal (Re all, Im all, t) to SDPA (Re_i, Im_i interleaved, then y_m); the normalization
    direction is -sum over the diagonal (a == b) constraints, as in build_g4."""
    mc = pr.mc
    ym = y[2 * mc] / kappa
    diag = (pr.a == pr.bi).astype(float)
    out = np.empty(2 * mc + 1)
    out[0:2 * mc:2] = y[:mc] + ym * w_re * diag
    out[1:2 * mc:2] = y[mc:2 * mc] + ym * w_im * diag
    out[2 * mc] = ym
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("problem")
    ap.add_argument("--chi", type=complex, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sets", choices=["comp", "full"], default="full")
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-10)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    z = np.load(a.problem)
    G, E, g, rho_vac = z["G"], z["E_i"], z["g_src"], float(z["rho_vac"])
    V = int(z["nvox"])
    chi = a.chi

    class P:
        pass
    p = P()
    p.G, p.E_i, p.g_src, p.rho_vac = G, E, g, rho_vac
    _, Cs, n = ldos.sdp_data_sparse(p, chi)
    tg = None if n < 800 else np.linspace(-0.3, 0.3, 13)
    theta, kappa, lam, _ = best_direction(Cs, n, tg)
    ai, bi = pairs(V, a.sets)
    pr = VoxelProblem(G, E, g, chi, rho_vac, ai, bi, a.eps)
    t = time.perf_counter()
    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        X, y, S, hist = ldos_ipm.solve(pr, max_iter=a.max_iter, tol=a.tol, x0=a.x0, s0=a.s0, log=log)
    wall = time.perf_counter() - t
    ys = sdpa_y(y, pr, kappa, math.sin(theta), math.cos(theta))
    # Rank of the primal: a rank-1 X means the relaxation is tight at this instance.
    ev = np.linalg.eigvalsh(0.5 * (X + X.conj().T))[::-1]
    x_spectrum = [float(v / ev[0]) for v in ev[:8]]
    np.savetxt(os.path.join(a.out, "y.txt"), ys, fmt="%.17g")
    res = dict(problem=a.problem, chi=[chi.real, chi.imag], sets=a.sets, voxels=V, mc=pr.mc, m_sdpa=len(ys),
               theta=theta, kappa=kappa, eps=a.eps, iters=len(hist), wall_s=round(wall, 2), final=hist[-1],
               eta_dual_raw=1 + float(z["scale"]) * kappa * ys[-1], x_spectrum=x_spectrum,
               x_rank_1e3=int((ev > 1e-3 * ev[0]).sum()))
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("sets", "voxels", "mc", "iters", "wall_s", "eta_dual_raw", "x_rank_1e3", "x_spectrum")}), flush=True)


if __name__ == "__main__":
    main()
