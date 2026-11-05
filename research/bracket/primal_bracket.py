"""Verified lower bound on the dense LDOS Shor SDP from an approximate primal iterate.

Primal (ipm/ldos_ipm.py, certifier/README.md "dense-ldos mode"): w = (P, s), n = N + 1,
K = [chi^-1 I - G, -E] (N x n);  max <F0, X>  s.t.  (K X)_jj = 0 for every pixel j,  X_ss = 1,  X >= 0,
with F0 nonzero only in row and column s: F0[s, j] = -g_j / (4 rho_vac).
Any X that satisfies these exactly gives eta = offset + scale <F0, X> <= the relaxation optimum.

From an iterate X_hat:
1. Y: X_hat made exactly Hermitian in binary64, with Y_ss = 1. Y is exact data from here on.
2. Residual r_j = -(K Y)_jj with the exact K (chi^-1 of the binary64 chi, exact G and E), enclosed
   componentwise with gamma_k allowances for the dot products and for forming chi^-1 - G_jj.
3. Repair: Delta with Delta_sj = -r_j / E_j (and its conjugate), zero elsewhere. Only K_js = -E_j touches
   row s, so (K Delta)_jj = r_j and X~ = Y + Delta satisfies every constraint exactly. Delta is never
   formed; |Delta_sj| is bounded from the residual enclosure.
4. PSD: D = diag(2^e) puts diag(D Y D) in [0.5, 2] with exact scaling. For ell = 2^-k, B - ell I with
   B the real symmetric embedding of D Y D is exact data, and a floating-point Cholesky of
   fl(B - ell I - c I) with Rump's constant c (BIT 46, 2006, "Verification of positive definiteness",
   here doubled) proves D Y D >= ell I. The arrow D Delta D has 2-norm at most ||(D_s D_j |Delta_sj|)_j||_2,
   so ell above that proves X~ >= 0.
5. Objective: <F0, X~> = <F0, Y> + <F0, Delta>, each enclosed.

Usage: primal_bracket.py --spec S.json --g G.c128 --x X.npy [X.npy ...] --out OUT.jsonl
"""
import argparse, json, math, os, sys, time

import numpy as np
import scipy.linalg as sla

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "ipm"))
import ldos_ipm  # noqa: E402

U = 2.0**-53
ETA = 2.0**-1074


def gamma(k):
    return k * U / (1 - k * U)


def rump_psd(Bm):
    """True if a floating-point Cholesky proves the exact symmetric matrix Bm positive definite."""
    m = Bm.shape[0]
    tr = float(np.sum(np.diag(Bm))) * (1 + gamma(m))
    g = gamma(m + 1)
    c = 2 * (g / (1 - 2 * g) * tr + 4 * m * (2 * (m + 1) + float(np.max(np.diag(Bm)))) * ETA)
    T = Bm.copy()
    T[np.diag_indices(m)] -= c
    try:
        sla.cholesky(T, lower=True, overwrite_a=True, check_finite=False)
        return True, c
    except np.linalg.LinAlgError:
        return False, c


def bracket(spec, G, E, g, chi, Xh):
    N = G.shape[0]
    n = N + 1
    rho = spec["rho_vac"]
    sc = spec["sense"]
    assert sc["scale"] > 0
    Y = np.triu(Xh)
    Y = Y + np.triu(Y, 1).conj().T
    Y[np.diag_indices(n)] = np.real(np.diag(Xh))
    Y[N, N] = 1.0
    dY = np.real(np.diag(Y))
    if np.any(dY <= 0):
        return dict(ok=False, why="nonpositive diagonal")

    # Objective <F0, Y> = -2 Re(g . Y[:N, s]) / (4 rho).
    dot = complex(g @ Y[:N, N])
    f_hat = -2.0 * dot.real / (4 * rho)
    f_err = (2 * gamma(N + 2) * float(np.abs(g) @ np.abs(Y[:N, N])) * 2 / (4 * rho) + 8 * U * abs(f_hat)) * (1 + gamma(N + 4))

    # Residual r_j = -(K Y)_jj, with K_jj = chi^-1 - G_jj formed in floating point.
    K = np.empty((N, n), dtype=np.complex128)
    K[:, :N] = -G
    cinv = 1.0 / chi
    K[np.arange(N), np.arange(N)] += cinv
    K[:, N] = -E
    r_hat = -np.einsum("jl,lj->j", K, Y[:, :N])
    absKY = np.einsum("jl,lj->j", np.abs(K), np.abs(Y[:, :N]))
    r_bnd = 2 * gamma(n + 2) * absKY + 4 * gamma(6) * (abs(cinv) + np.abs(np.diag(G))) * dY[:N]
    r_bnd = r_bnd * (1 + gamma(n + 6))
    absE = np.abs(E)
    if np.any(absE == 0):
        return dict(ok=False, why="E_j = 0")
    c_abs = (np.abs(r_hat) + r_bnd) / absE * (1 + 4 * U)

    # Correction to the objective.
    df = 2 * float(np.abs(g) @ c_abs) / (4 * rho) * (1 + gamma(N + 4))

    # Exact power-of-two scaling.
    e = np.round(-np.log2(dY) / 2).astype(int)
    Dg = np.ldexp(1.0, e)
    Z = Y * Dg[:, None] * Dg[None, :]
    dZ = np.real(np.diag(Z))
    assert np.all((dZ >= 0.5) & (dZ <= 2.0))
    need = float(np.linalg.norm(Dg[N] * Dg[:N] * c_abs)) * (1 + gamma(N + 4))

    B = np.empty((2 * n, 2 * n))
    B[:n, :n] = Z.real
    B[n:, n:] = Z.real
    B[:n, n:] = -Z.imag
    B[n:, :n] = Z.imag
    tried = []
    best = None
    k0 = max(1, int(math.floor(-math.log2(max(need, 2.0**-60)))) - 1)
    for k in range(min(k0, 52), 0, -1):
        ell = 2.0**-k
        if ell <= need:
            continue
        Bl = B.copy()
        Bl[np.diag_indices(2 * n)] -= ell
        assert np.array_equal(Bl[np.diag_indices(2 * n)] + ell, B[np.diag_indices(2 * n)])
        ok, c = rump_psd(Bl)
        tried.append(dict(k=k, ok=ok, c=c))
        if ok:
            best = dict(k=k, ell=ell, c=c)
        break  # a larger ell only makes B - ell I less definite
    f_low = f_hat - f_err - df
    eta_low = sc["offset"] + sc["scale"] * f_low
    eta_low -= 8 * U * abs(eta_low)
    return dict(ok=best is not None, f_hat=f_hat, eta_hat=sc["offset"] + sc["scale"] * f_hat,
                eta_lower=eta_low if best else None, f_err=f_err, df=df, need=need, psd=best, tried=tried,
                r_max=float(np.max(np.abs(r_hat))), r_bnd_max=float(np.max(r_bnd)), trace_Y=float(np.sum(dY)),
                min_absE=float(absE.min()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--x", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    spec, G, E, g, chi = ldos_ipm.load_instance(a.spec, a.g)
    with open(a.out, "a") as fo:
        for xf in a.x:
            t0 = time.time()
            res = bracket(spec, G, E, g, chi, np.load(xf))
            res.update(x=os.path.basename(xf), seconds=round(time.time() - t0, 1))
            fo.write(json.dumps(res) + "\n")
            print(json.dumps({k: res.get(k) for k in ("x", "ok", "eta_hat", "eta_lower", "need", "psd", "df", "seconds")}), flush=True)


if __name__ == "__main__":
    main()
