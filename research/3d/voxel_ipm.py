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


class AggProblem(ldos_ipm.Problem):
    """Constraints that are sums of per-component constraints over groups of components:
    one group for a global constraint, radial bins of voxels for shells. A is the N x g 0/1
    membership matrix; every operator is the per-component one folded through A."""

    def __init__(self, G, E, g, chi, rho_vac, A, eps=0.0):
        super().__init__(G, E, g, chi, rho_vac, eps)
        self.Agg = A
        self.mc = A.shape[1]
        self.m = 2 * self.mc + 1
        bb = np.zeros(self.m)
        bb[-1] = 1.0
        self.b = bb

    def A(self, H):
        N = self.N
        d = self.Agg.T @ np.einsum("jl,lj->j", self.K, H[:, :N])
        return np.concatenate([d.real, d.imag, [H[N, N].real]])

    def At(self, y):
        N, mc = self.N, self.mc
        gam = self.Agg @ (y[:mc] - 1j * y[mc:2 * mc])
        Y = np.zeros((self.n, self.n), dtype=np.complex128)
        Y[:N, :] = gam[:, None] * self.K
        S = 0.5 * (Y + Y.conj().T)
        S[N, N] += y[2 * mc]
        return S

    def schur(self, X, W):
        N, K, KH, A, mc = self.N, self.K, self.KH, self.Agg, self.mc
        P1, P2 = K @ X, K @ W
        P3, P4 = P1 @ KH, P2 @ KH
        f = lambda T: A.T @ T @ A  # noqa: E731
        T1 = P1[:, :N] * P2[:, :N].T
        T1a, T2a, T3a = f(T1), f(P3 * W[:N, :N].T), f(X[:N, :N] * P4.T)
        T4a = T1a.conj().T
        M = np.empty((2 * mc + 1, 2 * mc + 1))
        M[:mc, :mc] = (T1a + T2a + T3a + T4a).real / 4
        M[:mc, mc:2 * mc] = (-1j * T1a + 1j * T2a - 1j * T3a + 1j * T4a).real / 4
        M[mc:2 * mc, :mc] = (-1j * T1a - 1j * T2a + 1j * T3a + 1j * T4a).real / 4
        M[mc:2 * mc, mc:2 * mc] = (-T1a + T2a + T3a - T4a).real / 4
        s = N
        u = A.T @ (W[s, :N] * P1[:, s])
        v = A.T @ (np.conj(P2[:, s]) * X[:N, s])
        M[:mc, 2 * mc] = (u + v).real / 2
        M[mc:2 * mc, 2 * mc] = (-1j * u + 1j * v).real / 2
        M[2 * mc, :2 * mc] = M[:2 * mc, 2 * mc]
        M[2 * mc, 2 * mc] = (X[s, s] * W[s, s]).real
        return M


def subtract_absorption(pr, alpha):
    """Radiated power: the objective loses alpha |P_j|^2 per component (w^H C w form)."""
    N = pr.N
    pr.C[np.arange(N), np.arange(N)] -= alpha
    pr.F0[np.arange(N), np.arange(N)] -= alpha


def fast_direction(G, E, chi):
    """build_g4.best_direction for large n, in complex Hermitian form with Lanczos: theta maximizes
    lambda_min of the P block of -(cos t Herm(-i K) + sin t Herm(K)), then kappa minimizes
    kappa / lambda_min of the full form plus kappa e_s e_s^H."""
    import scipy.linalg as sla
    N = G.shape[0]
    KP = -G + np.eye(N) / chi
    Hre, Him = 0.5 * (KP + KP.conj().T), 0.5 * (-1j * KP + (-1j * KP).conj().T)
    t0, calls = time.perf_counter(), [0]

    def lmin(B):
        # Dense at every size: ARPACK's smallest-algebraic mode does not converge on these spectra.
        v = float(sla.eigh(B, eigvals_only=True, subset_by_index=[0, 0], driver="evr", check_finite=False)[0])
        calls[0] += 1
        print(json.dumps({"case": "direction-progress", "calls": calls[0], "calls_total": 46, "n": B.shape[0],
                          "lmin": v, "seconds": round(time.perf_counter() - t0, 1)}), flush=True)
        return v
    grid = np.linspace(-math.pi, math.pi, 25)[:-1]
    q = [lmin(-(math.cos(t) * Him + math.sin(t) * Hre)) for t in grid]
    th = float(round(grid[int(np.argmax(q))], 4))
    n = N + 1
    Kpad = np.zeros((n, n), dtype=np.complex128)
    Kpad[:N, :N] = KP
    Kpad[:N, N] = -E
    Fre, Fim = 0.5 * (Kpad + Kpad.conj().T), 0.5 * (-1j * Kpad + (-1j * Kpad).conj().T)
    base = -(math.cos(th) * Fim + math.sin(th) * Fre)
    best = None
    for k in 10.0 ** np.linspace(-4, 6, 21):
        B = base.copy()
        B[N, N] += k
        lam = lmin(B)
        if lam > 0 and (best is None or k / lam < best[0]):
            best = (k / lam, k, lam)
    kappa = float(f"{best[1]:.2g}")
    B = base.copy()
    B[N, N] += kappa
    return th, kappa, lmin(B)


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
    ap.add_argument("--sets", choices=["comp", "full", "global", "shells"], default="full")
    ap.add_argument("--shells", type=float, nargs="+", default=[0.6, 0.85, 0.87, 0.89, 0.91, 0.93, 0.95, 0.97],
                    help="inner radii over R of the shells (2008.08168 Fig. 2); a core below the first is its own group")
    ap.add_argument("--objective", choices=["total", "radiative"], default="total")
    ap.add_argument("--certify", action="store_true", help="comp + total only: write a dense-ldos spec and certify")
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-10)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    z = np.load(a.problem)
    G, E, g, rho_vac, scale = z["G"], z["E_i"], z["g_src"], float(z["rho_vac"]), float(z["scale"])
    V, N = int(z["nvox"]), G.shape[0]
    chi = a.chi
    t0 = time.perf_counter()
    theta = kappa = lam = None
    if a.sets in ("comp", "full"):
        if 2 * N + 1 < 800:
            class P:
                pass
            p = P()
            p.G, p.E_i, p.g_src, p.rho_vac = G, E, g, rho_vac
            _, Cs, n = ldos.sdp_data_sparse(p, chi)
            theta, kappa, lam, _ = best_direction(Cs, n, None)
        else:
            theta, kappa, lam = fast_direction(G, E, chi)
        ai, bi = pairs(V, a.sets)
        pr = VoxelProblem(G, E, g, chi, rho_vac, ai, bi, a.eps)
    else:
        if a.sets == "global":
            grp = np.zeros(V, dtype=int)
        else:
            grp = np.searchsorted(np.array(sorted(a.shells)), np.asarray(z["vox_r"]), side="right")
        used = np.unique(grp)
        grp = np.searchsorted(used, grp)
        Agg = np.zeros((N, len(used)))
        Agg[np.arange(N), np.tile(grp, 3)] = 1.0
        pr = AggProblem(G, E, g, chi, rho_vac, Agg, a.eps)
    alpha = 0.0
    if a.objective == "radiative":
        h = float(z["h"])
        alpha = 0.5 * 2 * math.pi * h**3 * chi.imag / abs(chi) ** 2 / (rho_vac * scale)
        subtract_absorption(pr, alpha)
    setup_s = time.perf_counter() - t0
    t = time.perf_counter()
    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        X, y, S, hist = ldos_ipm.solve(pr, max_iter=a.max_iter, tol=a.tol, x0=a.x0, s0=a.s0, log=log)
    wall = time.perf_counter() - t
    # Rank of the primal: a rank-1 X means the relaxation is tight at this instance.
    ev = np.linalg.eigvalsh(0.5 * (X + X.conj().T))[::-1]
    res = dict(problem=a.problem, chi=[chi.real, chi.imag], sets=a.sets, objective=a.objective, alpha=alpha,
               voxels=V, mc=pr.mc, theta=theta, kappa=kappa, lambda_min_F_nu=lam, eps=a.eps, iters=len(hist),
               setup_s=round(setup_s, 2), wall_s=round(wall, 2), final=hist[-1],
               eta_dual_raw=1 + scale * float(y[-1]), x_spectrum=[float(v / ev[0]) for v in ev[:8]],
               x_rank_1e3=int((ev > 1e-3 * ev[0]).sum()), threads=os.environ.get("OMP_NUM_THREADS"))
    if a.sets in ("comp", "full"):
        ys = sdpa_y(y, pr, kappa, math.sin(theta), math.cos(theta))
        np.savetxt(os.path.join(a.out, "y.txt"), ys, fmt="%.17g")
    if a.certify and a.sets == "comp" and a.objective == "total":
        res["certificate"] = certify_dense(a.out, G, E, g, chi, rho_vac, scale, theta, kappa, y, pr)
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps({k: res.get(k) for k in ("sets", "objective", "voxels", "mc", "iters", "wall_s", "eta_dual_raw",
                                              "x_rank_1e3", "certificate")}), flush=True)


def certify_dense(out, G, E, g, chi, rho_vac, scale, theta, kappa, y, pr):
    """Write a dense-ldos-v1 spec and G file and run `certify dense-ldos` on the dense IPM's y."""
    import hashlib
    import subprocess
    N = G.shape[0]
    raw = np.ascontiguousarray(G, dtype="<c16").tobytes()
    open(os.path.join(out, "G.c128"), "wb").write(raw)
    spec = {"format": "dense-ldos-v1", "name": os.path.basename(out), "n_px": N,
            "g_sha256": hashlib.sha256(raw).hexdigest(), "g_file": "G.c128",
            "chi": {"re": chi.real, "im": chi.imag},
            "incident_field": {"re": [float(v) for v in E.real], "im": [float(v) for v in E.imag]},
            "source_coupling": {"re": [float(v) for v in g.real], "im": [float(v) for v in g.imag]},
            "rho_vac": rho_vac,
            "normalization": {"theta": theta, "w_re": math.sin(theta), "w_im": math.cos(theta), "kappa": kappa},
            "sense": {"scale": scale, "offset": 1.0}, "identity_direction_index": 2 * N + 1,
            "provenance": "research/3d/voxel_ipm.py"}
    json.dump(spec, open(os.path.join(out, "spec.json"), "w"))
    yd = ldos_ipm.sdpa_y(y, N, kappa, math.sin(theta), math.cos(theta))
    np.save(os.path.join(out, "y_dense.npy"), yd)
    cert = os.path.join(ROOT, "certifier", "target", "release", "certify")
    subprocess.run([cert, "dense-ldos", "--spec", os.path.join(out, "spec.json"), "--g", os.path.join(out, "G.c128"),
                    "--y", os.path.join(out, "y_dense.npy"), "--out", os.path.join(out, "certificate.json")],
                   capture_output=True, text=True)
    cp = os.path.join(out, "certificate.json")
    if not os.path.exists(cp):
        return None
    cj = json.load(open(cp))
    return {k: cj.get(k) for k in ("certified_physical_bound", "c_nu", "raw_objective", "delta")}


if __name__ == "__main__":
    main()
