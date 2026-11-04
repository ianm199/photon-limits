"""Primal-dual interior-point solver for the dense LDOS Shor SDP (G4/G6a family).

Works in the complex Hermitian form of certifier/README.md "dense-ldos mode":
w = (P, s), n = N + 1, K = [chi^-1 I - G, -E] (N x n, row j = K_j).

  primal  max <F0, X>  s.t.  (K X)_jj = 0 (Re and Im, every pixel j),  X_ss = 1,  X >= 0
  dual    min t        s.t.  S = Herm(diag(gamma) K) + t e_s e_s^T - F0 >= 0,  gamma = a - i b

Each pixel constraint is Herm(alpha e_j q_j^H) with q_j = K_j^H, a rank-2 matrix, so
the HKM Schur complement M_ij = Re tr(F_i X F_j S^-1) is a sum of Hadamard products
of K X, K S^-1, K X K^H and K S^-1 K^H. One iteration costs a handful of n^3
matrix products, independent of the number of constraints m = 2N + 1.

The dual y is written in the SDPA convention of the G4 files and of the dense-ldos
certifier: y_{2j-1} = a_j + y_m w_re, y_{2j} = b_j + y_m w_im, y_m = t / kappa.

With --eps the solver targets F0 + eps I, so the returned y has F(y) >= eps I up to
the final dual residual, and the certifier needs no identity correction.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla
sys.path.insert(0, './ipm')


def load_instance(spec_path, g_path):
    spec = json.load(open(spec_path))
    assert spec["format"] == "dense-ldos-v1"
    N = spec["n_px"]
    raw = open(g_path, "rb").read()
    if hashlib.sha256(raw).hexdigest() != spec["g_sha256"]:
        raise SystemExit("G sha256 does not match the spec")
    G = np.frombuffer(raw, dtype="<c16").reshape(N, N)
    E = np.array(spec["incident_field"]["re"]) + 1j * np.array(spec["incident_field"]["im"])
    g = np.array(spec["source_coupling"]["re"]) + 1j * np.array(spec["source_coupling"]["im"])
    chi = complex(spec["chi"]["re"], spec["chi"]["im"])
    return spec, G, E, g, chi


class Problem:
    def __init__(self, G, E, g, chi, rho_vac, eps=0.0):
        N = G.shape[0]
        self.N, self.n, self.m = N, N + 1, 2 * N + 1
        K = np.empty((N, N + 1), dtype=np.complex128)
        K[:, :N] = -G
        K[np.arange(N), np.arange(N)] += 1.0 / chi
        K[:, N] = -E
        self.K = K
        self.KH = K.conj().T.copy()
        C = np.zeros((N + 1, N + 1), dtype=np.complex128)
        C[N, :N] = -g / (4 * rho_vac)
        C[:N, N] = -np.conj(g) / (4 * rho_vac)
        self.F0 = C.copy()
        if eps:
            C[np.diag_indices(N + 1)] += eps
        self.C = C
        b = np.zeros(2 * N + 1)
        b[2 * N] = 1.0
        self.b = b

    def A(self, H):
        """A(H) for Hermitian H: (Re diag(K H), Im diag(K H), Re H_ss)."""
        N = self.N
        d = np.einsum("jl,lj->j", self.K, H[:, :N])
        return np.concatenate([d.real, d.imag, [H[N, N].real]])

    def At(self, y):
        N = self.N
        gam = y[:N] - 1j * y[N:2 * N]
        Y = np.zeros((self.n, self.n), dtype=np.complex128)
        Y[:N, :] = gam[:, None] * self.K
        S = 0.5 * (Y + Y.conj().T)
        S[N, N] += y[2 * N]
        return S

    def schur(self, X, W):
        """M_ij = Re tr(F_i X F_j W), ordered (Re pixels, Im pixels, t)."""
        N, K, KH = self.N, self.K, self.KH
        P1 = K @ X
        P2 = K @ W
        P3 = P1 @ KH
        P4 = P2 @ KH
        T1 = P1[:, :N] * P2[:, :N].T
        T2 = P3 * W[:N, :N].T
        T3 = X[:N, :N] * P4.T
        T4 = T1.conj().T
        M = np.empty((2 * N + 1, 2 * N + 1))
        M[:N, :N] = (T1 + T2 + T3 + T4).real / 4
        M[:N, N:2 * N] = (-1j * T1 + 1j * T2 - 1j * T3 + 1j * T4).real / 4
        M[N:2 * N, :N] = (-1j * T1 - 1j * T2 + 1j * T3 + 1j * T4).real / 4
        M[N:2 * N, N:2 * N] = (-T1 + T2 + T3 - T4).real / 4
        s = N
        u = W[s, :N] * P1[:, s]
        v = np.conj(P2[:, s]) * X[:N, s]
        M[:N, 2 * N] = (u + v).real / 2
        M[N:2 * N, 2 * N] = (-1j * u + 1j * v).real / 2
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        M[2 * N, 2 * N] = (X[s, s] * W[s, s]).real
        return M


def herm(Y):
    return 0.5 * (Y + Y.conj().T)


LANCZOS_MIN_N = 2500


def max_step(Xc, D):
    """Largest a with X + a D >= 0, given the Cholesky factor Xc of X. Above
    LANCZOS_MIN_N the smallest eigenvalue comes from ARPACK on the explicit
    L^-1 D L^-H; the caller backs off if the step loses definiteness."""
    T = sla.solve_triangular(Xc, D, lower=True)
    T = herm(sla.solve_triangular(Xc, T.conj().T, lower=True))
    if T.shape[0] >= LANCZOS_MIN_N:
        lam = spla.eigsh(T, k=1, which="SA", tol=1e-6, ncv=40, maxiter=5000,
                         return_eigenvectors=False)[0]
        lam = lam - 1e-6 * abs(lam)
    else:
        lam = np.linalg.eigvalsh(T)[0]
    return np.inf if lam >= 0 else -1.0 / lam


def chol_ok(A):
    try:
        np.linalg.cholesky(A)
        return True
    except np.linalg.LinAlgError:
        return False


def centering(mu_aff, mu, ap, ad):
    """Mehrotra sigma = (mu_aff/mu)^e with SDPT3's exponent: e = 1 after a short predictor step
    (min(ap, ad) < 1/sqrt 3), else max(1, 3 min(ap, ad)^2), capped at 3 once mu <= 1e-6. A fixed
    e = 3 lets the iterates drift off the central path."""
    m = min(ap, ad)
    e = 1.0 if m < 1 / np.sqrt(3) else max(1.0, 3 * m * m)
    if mu <= 1e-6:
        e = max(1.0, min(3.0, 3 * m * m))
    return min(1.0, (mu_aff / mu) ** e)


def step_fraction(prev):
    """Fraction of the step to the boundary, 0.9 + 0.09 min(ap, ad) of the previous iteration (SDPT3)."""
    return 0.9 if prev is None else 0.9 + 0.09 * min(prev["ap"], prev["ad"])


def solve(pr: Problem, max_iter=100, tol=1e-10, ptol=1e-8, dstall=0.0, x0=None, s0=None, log=None, time_limit=None, on_iter=None, refine=0):
    n, m = pr.n, pr.m
    xi = x0 if x0 is not None else 1.0
    zeta = s0 if s0 is not None else 1.0
    X = xi * np.eye(n, dtype=np.complex128)
    S = zeta * np.eye(n, dtype=np.complex128)
    y = np.zeros(m)
    t0 = time.time()
    hist = []
    stall = 0
    for it in range(max_iter):
        Rp = pr.b - pr.A(X)
        Rd = pr.At(y) - S - pr.C
        mu = np.real(np.vdot(X, S)) / n
        pobj = np.real(np.vdot(pr.C, X))
        dobj = pr.b @ y
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = np.linalg.norm(Rd) / (1 + np.linalg.norm(pr.C))
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu,
                   wall=round(time.time() - t0, 2))
        if hist and log:
            print(json.dumps(hist[-1]), file=log, flush=True)
        hist.append(rec)
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            break
        if (dstall and len(hist) > 4 and dinf < tol
                and abs(hist[-4]["dobj"] - dobj) < dstall * (1 + abs(dobj))):
            rec["stop"] = "dual_converged"
            break
        if time_limit and time.time() - t0 > time_limit:
            break
        try:
            Sc = np.linalg.cholesky(S)
            Xc = np.linalg.cholesky(X)
        except np.linalg.LinAlgError:
            rec["stop"] = "lost_definiteness"
            break
        Sinv_c = sla.solve_triangular(Sc, np.eye(n), lower=True)
        W = Sinv_c.conj().T @ Sinv_c
        M = pr.schur(X, W)
        msolve = None
        for reg in (0.0, 1e-15, 1e-13, 1e-11):
            try:
                Mc = sla.cho_factor(M + reg * np.abs(np.diag(M)).max() * np.eye(m), lower=True)
                msolve = lambda r, Mc=Mc: sla.cho_solve(Mc, r)  # noqa: E731
                break
            except np.linalg.LinAlgError:
                continue
        if msolve is None:
            hist[-1]["stop"] = "schur_not_pd"
            break
        hist[-1]["schur_reg"] = reg
        XRdW = herm(X @ Rd @ W)
        AW = pr.A(W)
        base = -pr.b - pr.A(XRdW)

        def direction(sigma, corr):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = herm(corr @ W)
                rhs = rhs - pr.A(Hc)
            dy = msolve(rhs)
            dS = pr.At(dy) + Rd
            dX = sigma * mu * W - X - herm(X @ dS @ W)
            if Hc is not None:
                dX = dX - Hc
            return dX, dy, dS

        dXa, dya, dSa = direction(0.0, None)
        ap = min(1.0, max_step(Xc, dXa))
        ad = min(1.0, max_step(Sc, dSa))
        mu_aff = np.real(np.vdot(X + ap * dXa, S + ad * dSa)) / n
        sigma = centering(mu_aff, mu, ap, ad)
        dX, dy, dS = direction(sigma, dXa @ dSa)
        rhs_c = sigma * mu * AW + base - pr.A(herm((dXa @ dSa) @ W))
        bn = 1 + np.linalg.norm(pr.b)
        hist[-1]["schur_res"] = float(np.linalg.norm(M @ dy - rhs_c) / np.linalg.norm(rhs_c))
        dvec = pr.A(X + dX) - pr.b
        hist[-1]["defect"] = float(np.linalg.norm(dvec) / bn)
        N_ = pr.N
        hist[-1]["afloor"] = float(np.finfo(float).eps * np.linalg.norm(np.einsum("jl,lj->j", np.abs(pr.K), np.abs(X[:, :N_]))) / bn)
        hist[-1]["trX"] = float(np.trace(X).real)
        hist[-1]["Xmax"] = float(np.abs(X).max())
        for _r in range(refine):
            ddy = msolve(dvec)
            dy = dy + ddy
            dSr = pr.At(ddy)
            dS = dS + dSr
            dX = dX - herm(X @ dSr @ W)
            dvec = pr.A(X + dX) - pr.b
            hist[-1].setdefault("defect_ref", []).append(float(np.linalg.norm(dvec) / bn))
        frac = step_fraction(hist[-2] if len(hist) > 1 else None)
        ap = min(1.0, frac * max_step(Xc, dX))
        ad = min(1.0, frac * max_step(Sc, dS))
        for _ in range(8):
            Xn = herm(X + ap * dX)
            if chol_ok(Xn):
                break
            ap *= 0.7
        for _ in range(8):
            Sn = herm(S + ad * dS)
            if chol_ok(Sn):
                break
            ad *= 0.7
        X, S = Xn, Sn
        y = y + ad * dy
        hist[-1].update(sigma=sigma, ap=ap, ad=ad)
        if on_iter:
            on_iter(it, y)
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            hist[-1]["stop"] = "stalled"
            break
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, y, S, hist


def sdpa_y(y_int, N, kappa, w_re, w_im):
    """Internal (a, b, t) to the SDPA y of the G4 files / dense-ldos certifier."""
    ym = y_int[2 * N] / kappa
    out = np.empty(2 * N + 1)
    out[0:2 * N:2] = y_int[:N] + ym * w_re
    out[1:2 * N:2] = y_int[N:2 * N] + ym * w_im
    out[2 * N] = ym
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-9, help="relative gap and dual infeasibility")
    ap.add_argument("--ptol", type=float, default=1e-8, help="relative primal infeasibility")
    ap.add_argument("--dstall", type=float, default=0.0,
                    help="stop when the dual objective moved less than this (relative) over 3 iterations")
    ap.add_argument("--max-iter", type=int, default=100)
    ap.add_argument("--x0", type=float, default=1.0)
    ap.add_argument("--s0", type=float, default=1.0)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--refine", type=int, default=0)
    ap.add_argument("--save-every", type=int, default=1)
    ap.add_argument("--lanczos-min-n", type=int, default=LANCZOS_MIN_N)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    globals()["LANCZOS_MIN_N"] = args.lanczos_min_n
    spec, G, E, g, chi = load_instance(args.spec, args.g)
    pr = Problem(G, E, g, chi, spec["rho_vac"], eps=args.eps)
    N = pr.N
    nz = spec["normalization"]
    t0 = time.time()

    def save_y(it, y):
        if it % args.save_every == 0:
            np.save(os.path.join(args.out, "y_last.npy"), sdpa_y(y, N, nz["kappa"], nz["w_re"], nz["w_im"]))

    with open(os.path.join(args.out, "trace.jsonl"), "w") as log:
        X, y, S, hist = solve(pr, max_iter=args.max_iter, tol=args.tol, ptol=args.ptol, dstall=args.dstall, x0=args.x0, s0=args.s0,
                              log=log, time_limit=args.time_limit, on_iter=save_y, refine=args.refine)
    wall = time.time() - t0
    ys = sdpa_y(y, N, nz["kappa"], nz["w_re"], nz["w_im"])
    np.save(os.path.join(args.out, "y.npy"), ys)
    sc = spec["sense"]
    res = dict(spec=os.path.abspath(args.spec), N=N, eps=args.eps, iters=len(hist), wall_s=round(wall, 1),
               final=hist[-1], eta_dual_raw=sc["offset"] + sc["scale"] * y[2 * N],
               eta_primal=sc["offset"] + sc["scale"] * float(np.real(np.vdot(pr.F0, X))),
               trace_X=float(np.trace(X).real),
               y_sha256=hashlib.sha256(open(os.path.join(args.out, "y.npy"), "rb").read()).hexdigest())
    json.dump(res, open(os.path.join(args.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
