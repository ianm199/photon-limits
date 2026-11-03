"""Mirror-symmetry-reduced HKM interior-point solver for the dense LDOS SDP.

When the design square, the grid and the source are invariant under the
mirror j -> Lc - 1 - j (odd Lc, source on the middle row), the SDP is
invariant under X -> Pi X Pi^T. Averaging any optimal X over the group keeps
it optimal, so X can be taken block diagonal in the even/odd basis:
X = Q diag(X_e, X_o) Q^T, n_e = pairs + fixed + 1 (s is even), n_o = pairs.
Constraints j and p(j) coincide on such X, so one constraint per orbit
remains. Each orbit constraint is (r_e X_e c_e + r_o X_o c_o)_j = 0, the same
row-times-column shape as the full problem, so the Schur matrix is the
ldos_ipm.py Hadamard construction summed over the two blocks.

The full-problem dual is recovered as y_j = y_p(j) = yhat_j / 2 for pair
orbits and y_j = yhat_j for fixed pixels, and certifies against the full
instance (S_full = Q diag(S_e, S_o) Q^T).

Modes:
  sym      solve the reduced problem
  full     solve the full problem with the same loop (reference)
  symmetrize  write a mirror-averaged copy of an instance (G, E, g, spec)

Usage: pod/py.sh research/memory/sym_ipm.py sym --spec S --g G --out DIR [--eps --x0 --s0 --max-iter --time-limit]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "ipm"))

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402

import ldos_ipm as L  # noqa: E402

herm = L.herm


def mirror_perm(N):
    Lc = int(round(N ** 0.5))
    assert Lc * Lc == N
    k = np.arange(N)
    i, j = divmod(k, Lc)
    return i * Lc + (Lc - 1 - j)


class Block:
    """One diagonal block: R (N_orb x n_b) rows, C as (index, coefficient) per orbit."""

    def __init__(self, R, cidx, ccoef, n):
        self.R, self.RH = R, R.conj().T.copy()
        self.n = n
        self.cidx, self.ccoef = cidx, ccoef  # orbit o -> c_o = ccoef[o] e_{cidx[o]} (ccoef 0: absent)

    def XC(self, X):
        """X C (n_b x N_orb)."""
        return X[:, self.cidx] * self.ccoef[None, :]


class RedProblem:
    def __init__(self, G, E, g, chi, rho_vac, eps=0.0):
        N = G.shape[0]
        p = mirror_perm(N)
        pairs = np.array([j for j in range(N) if j < p[j]])
        fixed = np.array([j for j in range(N) if j == p[j]])
        orbits = np.concatenate([pairs, fixed])
        No, Np, Nf = len(orbits), len(pairs), len(fixed)
        self.N, self.No, self.Np, self.Nf, self.p, self.orbits = N, No, Np, Nf, p, orbits
        K = np.empty((N, N + 1), dtype=np.complex128)
        K[:, :N] = -G
        K[np.arange(N), np.arange(N)] += 1.0 / chi
        K[:, N] = -E
        r2 = 1 / np.sqrt(2)
        # even basis: pairs (e_j + e_pj)/sqrt2, fixed e_j, s ; odd basis: pairs (e_j - e_pj)/sqrt2
        ne, no = Np + Nf + 1, Np
        Qe = np.zeros((N + 1, ne))
        Qe[pairs, np.arange(Np)] = r2
        Qe[p[pairs], np.arange(Np)] = r2
        Qe[fixed, Np + np.arange(Nf)] = 1.0
        Qe[N, ne - 1] = 1.0
        Qo = np.zeros((N + 1, no))
        Qo[pairs, np.arange(Np)] = r2
        Qo[p[pairs], np.arange(Np)] = -r2
        self.Qe, self.Qo = Qe, Qo
        Ko = K[orbits]
        Re, Ro = Ko @ Qe, Ko @ Qo
        ce_idx = np.concatenate([np.arange(Np), Np + np.arange(Nf)])
        ce_coef = np.concatenate([np.full(Np, r2), np.ones(Nf)])
        co_idx = np.concatenate([np.arange(Np), np.zeros(Nf, dtype=int)])
        co_coef = np.concatenate([np.full(Np, r2), np.zeros(Nf)])
        self.blocks = [Block(Re, ce_idx, ce_coef, ne), Block(Ro, co_idx, co_coef, no)]
        self.s = ne - 1
        self.n = ne + no
        self.m = 2 * No + 1
        Cfull = np.zeros((N + 1, N + 1), dtype=np.complex128)
        Cfull[N, :N] = -g / (4 * rho_vac)
        Cfull[:N, N] = -np.conj(g) / (4 * rho_vac)
        Ce = Qe.T @ Cfull @ Qe
        Co = Qo.T @ Cfull @ Qo
        assert np.abs(Co).max() < 1e-12 * np.abs(Ce).max() + 1e-300, "objective not invariant"
        self.F0 = [Ce.copy(), Co.copy()]
        self.C = [Ce + eps * np.eye(ne), Co + eps * np.eye(no)]
        b = np.zeros(self.m)
        b[-1] = 1.0
        self.b = b

    def A(self, Xs):
        d = np.zeros(self.No, dtype=np.complex128)
        for B, X in zip(self.blocks, Xs):
            d += np.einsum("ol,lo->o", B.R, B.XC(X))
        return np.concatenate([d.real, d.imag, [Xs[0][self.s, self.s].real]])

    def At(self, y):
        No = self.No
        gam = y[:No] - 1j * y[No:2 * No]
        out = []
        for B in self.blocks:
            Y = np.zeros((B.n, B.n), dtype=np.complex128)
            # sum_o gam_o c_o r_o: row cidx[o] gets ccoef[o] gam_o R[o]
            np.add.at(Y, B.cidx, (B.ccoef * gam)[:, None] * B.R)
            out.append(herm(Y))
        out[0][self.s, self.s] += y[2 * No]
        return out

    def schur(self, Xs, Ws):
        No = self.No
        T1 = T2 = T3 = 0
        u = v = 0
        for bi, (B, X, W) in enumerate(zip(self.blocks, Xs, Ws)):
            RX, RW = B.R @ X, B.R @ W
            RXC = RX[:, B.cidx] * B.ccoef[None, :]
            RWC = RW[:, B.cidx] * B.ccoef[None, :]
            RXR, RWR = RX @ B.RH, RW @ B.RH
            CWC = (W[np.ix_(B.cidx, B.cidx)] * np.outer(B.ccoef, B.ccoef))
            CXC = (X[np.ix_(B.cidx, B.cidx)] * np.outer(B.ccoef, B.ccoef))
            T1 = T1 + RXC * RWC.T
            T2 = T2 + RXR * CWC.T
            T3 = T3 + CXC * RWR.T
            if bi == 0:
                s = self.s
                u = (W[s, B.cidx] * B.ccoef) * RX[:, s]
                v = np.conj(RW[:, s]) * (X[B.cidx, s] * B.ccoef)
        T4 = T1.conj().T
        M = np.empty((2 * No + 1, 2 * No + 1))
        M[:No, :No] = (T1 + T2 + T3 + T4).real / 4
        M[:No, No:2 * No] = (-1j * T1 + 1j * T2 - 1j * T3 + 1j * T4).real / 4
        M[No:2 * No, :No] = (-1j * T1 - 1j * T2 + 1j * T3 + 1j * T4).real / 4
        M[No:2 * No, No:2 * No] = (-T1 + T2 + T3 - T4).real / 4
        M[:No, 2 * No] = (u + v).real / 2
        M[No:2 * No, 2 * No] = (-1j * u + 1j * v).real / 2
        M[2 * No, :2 * No] = M[:2 * No, 2 * No]
        M[2 * No, 2 * No] = (Xs[0][self.s, self.s] * Ws[0][self.s, self.s]).real
        return M

    def full_y(self, yhat):
        """Reduced (a, b, t) to the full internal (a, b, t)."""
        N, No, Np = self.N, self.No, self.Np
        a, b = np.zeros(N), np.zeros(N)
        ah, bh = yhat[:No], yhat[No:2 * No]
        o = self.orbits
        scale = np.concatenate([np.full(Np, 0.5), np.ones(No - Np)])
        a[o] = ah * scale
        b[o] = bh * scale
        a[self.p[o]] = ah * scale
        b[self.p[o]] = bh * scale
        return np.concatenate([a, b, [yhat[2 * No]]])


class FullAsBlocks:
    """ldos_ipm.Problem wrapped as a one-block problem for the same loop."""

    def __init__(self, pr):
        self.pr, self.n, self.m, self.b = pr, pr.n, pr.m, pr.b
        self.C, self.F0 = [pr.C], [pr.F0]

    def A(self, Xs):
        return self.pr.A(Xs[0])

    def At(self, y):
        return [self.pr.At(y)]

    def schur(self, Xs, Ws):
        return self.pr.schur(Xs[0], Ws[0])


def vdot(As, Bs):
    return sum(np.real(np.vdot(a, b)) for a, b in zip(As, Bs))


def solve(pr, max_iter=150, tol=1e-9, ptol=1e-8, x0=1.0, s0=1.0, tau=0.95, log=None, time_limit=None, state=None):
    n, m = pr.n, pr.m
    dims = [c.shape[0] for c in pr.C]
    if state is None:
        X = [x0 * np.eye(d, dtype=np.complex128) for d in dims]
        S = [s0 * np.eye(d, dtype=np.complex128) for d in dims]
        y = np.zeros(m)
        it0 = 0
    else:
        X, S, y, it0 = state
    t0 = time.time()
    hist = []
    for it in range(it0, max_iter):
        ti = time.time()
        Rp = pr.b - pr.A(X)
        Rd = [a - s - c for a, s, c in zip(pr.At(y), S, pr.C)]
        mu = vdot(X, S) / n
        pobj = vdot(pr.C, X)
        dobj = pr.b @ y
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = np.sqrt(sum(np.linalg.norm(r) ** 2 for r in Rd)) / (1 + np.sqrt(sum(np.linalg.norm(c) ** 2 for c in pr.C)))
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu)
        hist.append(rec)
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            break
        if time_limit and time.time() - t0 > time_limit:
            rec["stop"] = "time_limit"
            break
        Sc = [np.linalg.cholesky(s) for s in S]
        Xc = [np.linalg.cholesky(x) for x in X]
        W = []
        for c in Sc:
            ci = sla.solve_triangular(c, np.eye(c.shape[0]), lower=True)
            W.append(ci.conj().T @ ci)
        M = pr.schur(X, W)
        Mc = sla.cho_factor(M, lower=True)
        XRdW = [herm(x @ r @ w) for x, r, w in zip(X, Rd, W)]
        AW = pr.A(W)
        base = -pr.b - pr.A(XRdW)

        def direction(sigma, corr):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = [herm(c @ w) for c, w in zip(corr, W)]
                rhs = rhs - pr.A(Hc)
            dy = sla.cho_solve(Mc, rhs)
            dS = [a + r for a, r in zip(pr.At(dy), Rd)]
            dX = [sigma * mu * w - x - herm(x @ ds @ w) for w, x, ds in zip(W, X, dS)]
            if Hc is not None:
                dX = [d - h for d, h in zip(dX, Hc)]
            return dX, dy, dS

        def step(Fc, D):
            return min(L.max_step(c, d) for c, d in zip(Fc, D))

        dXa, dya, dSa = direction(0.0, None)
        ap = min(1.0, step(Xc, dXa))
        ad = min(1.0, step(Sc, dSa))
        mu_aff = vdot([x + ap * d for x, d in zip(X, dXa)], [s + ad * d for s, d in zip(S, dSa)]) / n
        sigma = min(1.0, (mu_aff / mu) ** 3)
        dX, dy, dS = direction(sigma, [a @ b for a, b in zip(dXa, dSa)])
        ap = min(1.0, tau * step(Xc, dX))
        ad = min(1.0, tau * step(Sc, dS))
        for _ in range(8):
            Xn = [herm(x + ap * d) for x, d in zip(X, dX)]
            if all(L.chol_ok(x) for x in Xn):
                break
            ap *= 0.7
        for _ in range(8):
            Sn = [herm(s + ad * d) for s, d in zip(S, dS)]
            if all(L.chol_ok(s) for s in Sn):
                break
            ad *= 0.7
        X, S = Xn, Sn
        y = y + ad * dy
        rec.update(sigma=sigma, ap=ap, ad=ad, it_s=round(time.time() - ti, 3))
        if log:
            print(json.dumps(rec), file=log, flush=True)
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    solve.state = (X, S, y, hist[-1]["it"])
    return X, y, S, hist


def symmetrize(spec_path, g_path, out_dir, name):
    spec, G, E, g, chi = L.load_instance(spec_path, g_path)
    N = G.shape[0]
    p = mirror_perm(N)
    Gs = 0.5 * (G + G[np.ix_(p, p)])
    Gs = 0.5 * (Gs + Gs.T)  # reciprocity
    Es, gs = 0.5 * (E + E[p]), 0.5 * (g + g[p])
    os.makedirs(out_dir, exist_ok=True)
    gp = os.path.join(out_dir, name + ".G.c128")
    Gs.astype("<c16").tofile(gp)
    s = dict(spec)
    s["name"] = name
    s["g_file"] = os.path.abspath(gp)
    s["g_sha256"] = hashlib.sha256(open(gp, "rb").read()).hexdigest()
    s["incident_field"] = dict(re=Es.real.tolist(), im=Es.imag.tolist())
    s["source_coupling"] = dict(re=gs.real.tolist(), im=gs.imag.tolist())
    s["provenance"] = f"research/memory/sym_ipm.py symmetrize of {spec_path}: mirror average, max change G {np.abs(Gs - G).max() / np.abs(G).max():.2e}, E {np.abs(Es - E).max() / np.abs(E).max():.2e}"
    sp = os.path.join(out_dir, name + ".dense.json")
    json.dump(s, open(sp, "w"), indent=1)
    print(json.dumps(dict(spec=sp, g=gp, provenance=s["provenance"])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["sym", "full", "symmetrize"])
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name", default="sym")
    ap.add_argument("--eps", type=float, default=1e-10)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--resume", action="store_true", help="continue from <out>/state.npz")
    a = ap.parse_args()
    if a.mode == "symmetrize":
        symmetrize(a.spec, a.g, a.out, a.name)
        return
    os.makedirs(a.out, exist_ok=True)
    spec, G, E, g, chi = L.load_instance(a.spec, a.g)
    if a.mode == "sym":
        pr = RedProblem(G, E, g, chi, spec["rho_vac"], eps=a.eps)
    else:
        pr = FullAsBlocks(L.Problem(G, E, g, chi, spec["rho_vac"], eps=a.eps))
    t0 = time.time()
    st_path = os.path.join(a.out, "state.npz")
    state = None
    if a.resume:
        z = np.load(st_path)
        nb = int(z["nb"])
        state = ([z[f"X{i}"] for i in range(nb)], [z[f"S{i}"] for i in range(nb)], z["y"], int(z["it"]))
    with open(os.path.join(a.out, "trace.jsonl"), "a" if a.resume else "w") as log:
        X, y, S, hist = solve(pr, max_iter=a.max_iter, x0=a.x0, s0=a.s0, log=log, time_limit=a.time_limit, state=state)
    Xs, Ss, ys_, its_ = solve.state
    np.savez(st_path, nb=len(Xs), y=ys_, it=its_, **{f"X{i}": x for i, x in enumerate(Xs)}, **{f"S{i}": s for i, s in enumerate(Ss)})
    wall = time.time() - t0
    yi = pr.full_y(y) if a.mode == "sym" else y
    N = G.shape[0]
    nz = spec["normalization"]
    ys = L.sdpa_y(yi, N, nz["kappa"], nz["w_re"], nz["w_im"])
    np.save(os.path.join(a.out, "y.npy"), ys)
    sc = spec["sense"]
    its = [h.get("it_s") for h in hist if h.get("it_s")]
    res = dict(mode=a.mode, N=N, n=pr.n, m=pr.m, block_dims=[c.shape[0] for c in pr.C], eps=a.eps,
               iters=len(hist), wall_s=round(wall, 2), median_it_s=float(np.median(its)) if its else None,
               final=hist[-1], eta_dual_raw=sc["offset"] + sc["scale"] * yi[2 * N],
               eta_primal=sc["offset"] + sc["scale"] * vdot(pr.F0, X),
               y_sha256=hashlib.sha256(open(os.path.join(a.out, "y.npy"), "rb").read()).hexdigest())
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
