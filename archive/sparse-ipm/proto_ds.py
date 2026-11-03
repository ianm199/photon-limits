"""Dense-algebra prototype of a dual-scaling (dual barrier) method on the design-field form.

This is the falsified first design of docs/sparse-ldos-ipm.md: it converges, but at
short-step rates (gap 0.86 to 0.015 in 150 iterations at 0.5 lambda from a near-optimal
start). It is kept for its operator checks (congruence with the dense form, the Schur
matrix and the F_r row against brute-force traces) and as the record of that test.

  pod/py.sh archive/sparse-ipm/proto_ds.py --inst sparse-ipm/instances/field-L0p5-imchi2.json \
      --eps 1e-10 [--check-dense ipm/specs/ldos-L0p5-imchi2.json]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp


def load(path):
    meta = json.load(open(path))
    d = os.path.dirname(os.path.abspath(path))

    def arr(key):
        f = meta["files"][key]
        raw = open(os.path.join(d, f["file"]), "rb").read()
        assert hashlib.sha256(raw).hexdigest() == f["sha256"], key
        return np.frombuffer(raw, dtype=f["dtype"])

    N = meta["N"]
    U = sp.csr_matrix((arr("U_val"), arr("U_col"), arr("U_rowptr")), shape=(N, N + 1))
    r = np.zeros(N + 1, dtype=np.complex128)
    r[arr("r_idx")] = arr("r_val")
    return meta, U, r


class FieldProblem:
    def __init__(self, meta, U, r, eps):
        N = meta["N"]
        self.N, self.n, self.m = N, N + 1, 2 * N + 1
        chi = complex(meta["chi"]["re"], meta["chi"]["im"])
        self.U = U.toarray()
        Pi = np.zeros((N, N + 1))
        Pi[np.arange(N), np.arange(N)] = 1.0
        self.V = self.U / chi - Pi
        C = np.zeros((N + 1, N + 1), dtype=np.complex128)
        alpha = -1.0 / (2 * meta["rho_vac"])
        C[N, :] += alpha * r / 2
        C[:, N] += np.conj(alpha * r) / 2
        F0 = C.copy()
        C += eps * (self.U.conj().T @ self.U)
        C[N, N] += eps
        self.C, self.F0 = C, F0
        self.Fr = self.U.conj().T @ self.U
        self.Fr[N, N] += 1.0
        self.c = np.zeros(self.m)
        self.c[2 * N] = 1.0

    def Astar(self, y):
        N = self.N
        gam = y[:N] - 1j * y[N:2 * N]
        Y = self.U.conj().T @ (gam[:, None] * self.V)
        S = 0.5 * (Y + Y.conj().T)
        S[N, N] += y[2 * N]
        return S

    def S(self, y):
        return self.Astar(y) - self.C

    def Aop(self, W):
        d = np.einsum("ik,kl,il->i", self.V, W, self.U.conj())
        return np.concatenate([d.real, d.imag, [W[self.N, self.N].real]])

    def schur(self, W):
        N, U, V = self.N, self.U, self.V
        WUh = W @ U.conj().T
        WVh = W @ V.conj().T
        Qvu, Quu = V @ WUh, U @ WUh
        Quv, Qvv = U @ WVh, V @ WVh
        T1 = Qvu * np.conj(Quv)
        T2 = Qvv * np.conj(Quu)
        M = np.empty((2 * N + 1, 2 * N + 1))
        M[:N, :N] = (T1 + T2).real / 2
        M[N:2 * N, N:2 * N] = (T2 - T1).real / 2
        M[:N, N:2 * N] = (T1 - T2).imag / 2
        M[N:2 * N, :N] = (T1 + T2).imag / 2
        z = W[:, N]
        ut = np.conj(U @ z) * (V @ z)
        M[:N, 2 * N] = ut.real
        M[N:2 * N, 2 * N] = ut.imag
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        M[2 * N, 2 * N] = W[N, N].real ** 2
        self._last = (Qvu, Quu, U @ z, z)
        return M, np.diag(Qvu)

    def schur_full(self, W, r_on):
        """M and the gradient A(W); with r_on, one more row for F_r = UᴴU + e_s e_sᵀ,
        from row sums of the same panel products."""
        N = self.N
        M, dW = self.schur(W)
        g = np.concatenate([dW.real, dW.imag, [W[N, N].real]])
        if not r_on:
            return M, g
        Qvu, Quu, Uz, z = self._last
        H = Qvu * np.conj(Quu)
        mr = np.concatenate([H.real.sum(1), H.imag.sum(1)]) + M[:2 * N, 2 * N]
        mt = float(np.sum(np.abs(Uz) ** 2) + abs(z[N]) ** 2)
        mrr = float(np.sum(np.abs(Quu) ** 2) + 2 * np.sum(np.abs(Uz) ** 2) + W[N, N].real ** 2)
        Mf = np.empty((2 * N + 2, 2 * N + 2))
        Mf[:-1, :-1] = M
        Mf[:2 * N, -1] = Mf[-1, :2 * N] = mr
        Mf[2 * N, -1] = Mf[-1, 2 * N] = mt
        Mf[-1, -1] = mrr
        gr = float(np.trace(Quu).real + W[N, N].real)
        return Mf, np.r_[g, gr]


def chol(S):
    try:
        return np.linalg.cholesky(S)
    except np.linalg.LinAlgError:
        return None


def max_step(Lc, D):
    T = sla.solve_triangular(Lc, D, lower=True)
    T = sla.solve_triangular(Lc, T.conj().T, lower=True)
    lam = np.linalg.eigvalsh(0.5 * (T + T.conj().T))[0]
    return np.inf if lam >= 0 else -1.0 / lam


def chol_M(M):
    for reg in (0.0, 1e-15, 1e-13, 1e-11, 1e-9):
        try:
            return sla.cho_factor(M + reg * np.abs(np.diag(M)).max() * np.eye(M.shape[0]), lower=True), reg
        except np.linalg.LinAlgError:
            continue
    raise SystemExit("Schur matrix not positive definite")


def logdet(Lc):
    return 2.0 * np.sum(np.log(np.real(np.diag(Lc))))


def solve(pr, eps, beta=3.0, theta=0.9, Gamma=1e5, mode="center", q=3.0, y_init=None, tau_step=0.9, tol=1e-9, max_iter=300, log=None, nprobe=6):
    """Dual barrier path-following with a DSDP-style infeasible start.

    Phase 1 carries r with F_r = I_dense (UᴴU + e_s e_sᵀ in field coordinates) and cost
    Gamma, starting from y = 0 and r large. Once r <= 0 the r term is dropped, which only
    adds Fr |r| >= 0 to S, and the primal bound z_lo starts updating.
    mu is lowered only when the iterate is centered (delta(mu) <= theta), to the smallest
    mu with delta <= beta."""
    n, N = pr.n, pr.N
    y = np.zeros(pr.m)
    rr = 1e-8
    while chol(pr.S(y) + rr * pr.Fr) is None:
        rr *= 1.5
    r = 2 * rr
    r_on = True
    if y_init is not None:
        y, r_on = y_init.copy(), False
    zlo = eps
    mu = None
    hist = []
    t0 = time.time()
    for it in range(max_iter):
        S = pr.S(y) + (r * pr.Fr if r_on else 0)
        Lc = chol(S)
        W = sla.cho_solve((Lc, True), np.eye(n, dtype=np.complex128))
        M, g = pr.schur_full(W, r_on)
        if r_on:                      # r >= 0 is an LP block with barrier -log r
            M[-1, -1] += 1.0 / r**2
            g[-1] += 1.0 / r
        Mc, reg = chol_M(M)
        c = np.r_[pr.c, Gamma] if r_on else pr.c
        yy = np.r_[y, r] if r_on else y
        dc = sla.cho_solve(Mc, c)
        ds = sla.cho_solve(Mc, g)
        a, b, e = c @ dc, c @ ds, g @ ds
        xs = b / a
        dmin = float(np.sqrt(max(e - b * b / a, 0)))
        if mu is None:
            mu = 1.0 / xs
        cy = pr.c @ y
        bound = None
        if not r_on:
            disc = b * b - a * (e - 1.0)
            lo = (b + np.sqrt(disc)) / a if disc > 0 else None
            if lo is None and chol(S - pr.Astar(ds - dc * xs)) is not None:
                lo = xs
            if lo is not None:
                hi = None
                for _ in range(nprobe):
                    x = 2 * lo if hi is None else 0.5 * (lo + hi)
                    if chol(S - pr.Astar(ds - dc * x)) is not None:
                        lo = x
                    else:
                        hi = x
                bound = cy - n / lo + e / lo - b
                zlo = max(zlo, bound)
        gap = cy - zlo
        delta = float(np.sqrt(max(a / mu**2 - 2 * b / mu + e, 0.0)))
        rec = dict(it=it, dobj=cy, pobj=zlo, gap=gap / (1 + abs(cy)), r=r if r_on else None, mu=mu,
                   delta=delta, dmin=dmin, reg=reg, wall=round(time.time() - t0, 2))
        hist.append(rec)
        if not r_on and gap / (1 + abs(cy)) < tol:
            rec["stop"] = "converged"
            if log:
                print(json.dumps(rec), file=log, flush=True)
            break
        if mode == "gap":
            # mu from the gap of the problem being solved (phase 1 includes Gamma r).
            mu = min(mu, (c @ yy - zlo) / (q * (n + (1 if r_on else 0))))
            delta = float(np.sqrt(max(a / mu**2 - 2 * b / mu + e, 0.0)))
        elif delta <= theta:
            disc = b * b - a * (e - beta**2)
            mu = 1.0 / ((b + np.sqrt(disc)) / a)
            delta = beta
        d = ds - dc / mu
        D = pr.Astar(d[:pr.m]) + (d[-1] * pr.Fr if r_on else 0)
        amax = max_step(Lc, D)
        if r_on and d[-1] < 0:
            amax = min(amax, -r / d[-1])
        al = min(1.0, tau_step * amax)
        f0 = (c @ yy) / mu - logdet(Lc) - (np.log(r) if r_on else 0.0)
        slope = (c @ d) / mu - g @ d
        while al > 1e-12:
            yn = yy + al * d
            Sn = pr.S(yn[:pr.m]) + (yn[-1] * pr.Fr if r_on else 0)
            Ln = chol(Sn)
            if r_on and yn[-1] <= 0:
                Ln = None
            if Ln is not None and (c @ yn) / mu - logdet(Ln) - (np.log(yn[-1]) if r_on else 0.0) <= f0 + 1e-4 * al * slope:
                break
            al *= 0.6
        yy = yy + al * d
        y = yy[:pr.m].copy()
        if r_on:
            r = yy[-1]
            if chol(pr.S(y)) is not None:     # feasible without r: drop it
                r_on = False
                mu = None
        rec.update(alpha=al, amax=amax, mu_step=mu)
        if log:
            print(json.dumps(rec), file=log, flush=True)
    return y, zlo, hist


def check_dense(pr, meta, spec_path, rng):
    """S_f(y) = T^H S_d(y) T for random y, with T = [[A, a], [0, 1]]."""
    spec = json.load(open(spec_path))
    N = spec["n_px"]
    G = np.fromfile(spec["g_file"], dtype="<c16").reshape(N, N)
    E = np.array(spec["incident_field"]["re"]) + 1j * np.array(spec["incident_field"]["im"])
    g = np.array(spec["source_coupling"]["re"]) + 1j * np.array(spec["source_coupling"]["im"])
    chi = complex(spec["chi"]["re"], spec["chi"]["im"])
    K = np.empty((N, N + 1), dtype=np.complex128)
    K[:, :N] = -G
    K[np.arange(N), np.arange(N)] += 1 / chi
    K[:, N] = -E
    y = rng.standard_normal(2 * N + 1)
    gam = y[:N] - 1j * y[N:2 * N]
    Yd = np.zeros((N + 1, N + 1), dtype=np.complex128)
    Yd[:N] = gam[:, None] * K
    Sd = 0.5 * (Yd + Yd.conj().T)
    Sd[N, N] += y[2 * N]
    Sd[N, :N] += g / (4 * spec["rho_vac"])
    Sd[:N, N] += np.conj(g) / (4 * spec["rho_vac"])
    T = pr.U.copy()
    T = np.vstack([T, np.eye(1, N + 1, N)])
    Sf = pr.Astar(y) - pr.F0
    lhs = T.conj().T @ Sd @ T
    return float(np.abs(Sf - lhs).max() / np.abs(lhs).max())


def check_schur(pr, rng, k=6):
    """M_ij against brute-force Re tr(W F_i W F_j) for a few i, j."""
    n, m = pr.n, pr.m
    B = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    W = B @ B.conj().T / n + np.eye(n)
    M, _ = pr.schur(W)

    def F(i):
        e = np.zeros(m)
        e[i] = 1.0
        return pr.Astar(e)

    idx = list(rng.choice(m - 1, size=k, replace=False)) + [m - 1]
    err = 0.0
    for i in idx:
        Fi = F(i)
        for j in idx:
            ref = np.real(np.trace(W @ Fi @ W @ F(j)))
            err = max(err, abs(M[i, j] - ref) / (abs(ref) + 1e-300))
    Mf, gf = pr.schur_full(W, True)
    Fr = pr.Fr
    rerr = 0.0
    for i in idx:
        ref = np.real(np.trace(W @ F(i) @ W @ Fr))
        rerr = max(rerr, abs(Mf[i, -1] - ref) / (abs(ref) + 1e-300))
    ref = np.real(np.trace(W @ Fr @ W @ Fr))
    rerr = max(rerr, abs(Mf[-1, -1] - ref) / abs(ref), abs(gf[-1] - np.real(np.trace(Fr @ W))) / abs(gf[-1]))
    print(json.dumps(dict(schur_r_rel_err=rerr)))
    gW = pr.Aop(W)
    gerr = max(abs(gW[i] - np.real(np.trace(F(i) @ W))) / abs(gW[i]) for i in idx)
    return err, gerr


def sdpa_y(y, N, nz):
    ym = y[2 * N] / nz["kappa"]
    out = np.empty(2 * N + 1)
    out[0:2 * N:2] = y[:N] + ym * nz["w_re"]
    out[1:2 * N:2] = y[N:2 * N] + ym * nz["w_im"]
    out[2 * N] = ym
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inst", required=True)
    ap.add_argument("--eps", type=float, default=1e-10)
    ap.add_argument("--beta", type=float, default=3.0)
    ap.add_argument("--theta", type=float, default=0.9)
    ap.add_argument("--Gamma", type=float, default=1e5)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--max-iter", type=int, default=300)
    ap.add_argument("--check-dense")
    ap.add_argument("--out")
    a = ap.parse_args()
    meta, U, r = load(a.inst)
    pr = FieldProblem(meta, U, r, a.eps)
    rng = np.random.default_rng(1)
    if a.check_dense:
        print(json.dumps(dict(congruence_rel_err=check_dense(pr, meta, a.check_dense, rng))))
        e1, e2 = check_schur(pr, rng)
        print(json.dumps(dict(schur_rel_err=e1, grad_rel_err=e2)))
    log = None
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        log = open(os.path.join(a.out, "trace.jsonl"), "w")
    y, zlo, hist = solve(pr, a.eps, beta=a.beta, theta=a.theta, Gamma=a.Gamma, tol=a.tol, max_iter=a.max_iter, log=log)
    sc = meta["sense"]
    res = dict(iters=len(hist), eta_dual=sc["offset"] + sc["scale"] * y[-1],
               eta_primal_eps=sc["offset"] + sc["scale"] * zlo, final=hist[-1])
    print(json.dumps(res))
    if a.out:
        ys = sdpa_y(y, pr.N, meta["normalization"])
        np.save(os.path.join(a.out, "y.npy"), ys)
        json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
