"""ldos_ipm.py on a GPU (CuPy), or on the CPU through the same code path (--device cpu).

Same method, problem and output as ldos_ipm.py: HKM direction, Mehrotra corrector,
Schur complement from four GEMMs, target F0 + eps I, y in the SDPA convention.
Differences are for memory at n ~ 15k: F0 and C are never stored dense (only the
s row and the eps diagonal), temporaries are freed as soon as they are used, and
the Schur matrix is factored in place of itself.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ldos_ipm import load_instance, sdpa_y  # noqa: E402


class Backend:
    def __init__(self, device):
        self.device = device
        if device == "gpu":
            import cupy as cp
            import cupyx
            import cupyx.scipy.linalg as csl
            import cupyx.scipy.sparse.linalg as cspla
            cupyx.seterr(linalg="raise")
            self.xp, self.sl, self.spla = cp, csl, cspla
            self.LinAlgError = tuple({np.linalg.LinAlgError, getattr(cp.linalg, "LinAlgError", np.linalg.LinAlgError)})
        else:
            import scipy.linalg as sl
            import scipy.sparse.linalg as spla
            self.xp, self.sl, self.spla = np, sl, spla
            self.LinAlgError = np.linalg.LinAlgError

    def asnumpy(self, a):
        return a.get() if self.device == "gpu" else np.asarray(a)

    def chol(self, A):
        return self.xp.linalg.cholesky(A)

    def mm_h(self, A, B):
        """A @ B^H without materializing B^H."""
        if self.device == "gpu":
            import cupy as cp
            return cp.cublas.gemm("N", "H", A, B)
        return A @ B.conj().T

    def lanczos_min(self, Lc, D):
        """Smallest eigenvalue of L^-1 D L^-H, applied implicitly (two triangular
        solves and one GEMV per Lanczos step), so no n x n temporary is formed."""
        xp, n = self.xp, D.shape[0]
        # solve_triangular copies a C-ordered factor to Fortran order on every call;
        # convert once so the Lanczos matvecs do not copy n x n data.
        Lc = xp.asfortranarray(Lc)

        def mv(v):
            v = v.reshape(n, -1)
            w = self.tri(Lc, v, trans="C")
            w = D @ w
            return self.tri(Lc, w).reshape(v.shape[0], -1).squeeze()

        if self.device == "gpu":
            from cupyx.scipy.sparse.linalg import LinearOperator
        else:
            from scipy.sparse.linalg import LinearOperator
        op = LinearOperator((n, n), matvec=mv, dtype=D.dtype)
        lam = self.spla.eigsh(op, k=1, which="SA", tol=1e-6, maxiter=5000, return_eigenvectors=False)
        lam = float(self.asnumpy(lam).ravel()[0])
        return lam - 1e-6 * abs(lam)

    def tri(self, L, B, trans=0):
        return self.sl.solve_triangular(L, B, lower=True, trans=trans)

    def eig_min(self, T):
        n = T.shape[0]
        if n >= 2500 or self.device == "gpu":
            try:
                lam = self.spla.eigsh(T, k=1, which="SA", tol=1e-6, maxiter=5000,
                                      return_eigenvectors=False)
                lam = float(self.asnumpy(lam).ravel()[0])
                return lam - 1e-6 * abs(lam)
            except Exception:
                pass
        if self.device == "cpu":
            # evx: dsyevd/zheevd take seconds on some of these spectra at n = 400
            return float(self.sl.eigvalsh(T, subset_by_index=[0, 0], driver="evx")[0])
        return float(self.asnumpy(self.xp.linalg.eigvalsh(T)[0]))

    def free(self):
        if self.device == "gpu":
            self.xp.get_default_memory_pool().free_all_blocks()


class Problem:
    def __init__(self, be, G, E, g, chi, rho_vac, eps):
        xp = be.xp
        N = G.shape[0]
        self.be, self.N, self.n, self.m, self.eps = be, N, N + 1, 2 * N + 1, eps
        K = np.empty((N, N + 1), dtype=np.complex128)
        K[:, :N] = -G
        K[np.arange(N), np.arange(N)] += 1.0 / chi
        K[:, N] = -E
        self.K = xp.asarray(K)
        del K
        self.f = xp.asarray(-g / (4 * rho_vac))          # F0[s, :N]; F0[:N, s] = conj(f)
        b = np.zeros(2 * N + 1)
        b[2 * N] = 1.0
        self.b = xp.asarray(b)

    def obj_F0(self, X):
        N = self.N
        xp = self.be.xp
        return float(xp.real(xp.vdot(self.f, X[N, :N]) + xp.vdot(xp.conj(self.f), X[:N, N])))

    def sub_C(self, R):
        """R -= C in place, C = F0 + eps I."""
        N = self.N
        R[N, :N] -= self.f
        R[:N, N] -= self.be.xp.conj(self.f)
        R[self.be.xp.arange(self.n), self.be.xp.arange(self.n)] -= self.eps

    def A(self, H):
        xp, N = self.be.xp, self.N
        d = xp.empty(N, dtype=xp.complex128)
        for i0 in range(0, N, CHUNK):
            i1 = min(N, i0 + CHUNK)
            d[i0:i1] = xp.sum(self.K[i0:i1] * H[:, i0:i1].T, axis=1)
        return xp.concatenate([d.real, d.imag, xp.real(H[N:N + 1, N])])

    def At(self, y):
        xp, N = self.be.xp, self.N
        gam = 0.5 * (y[:N] - 1j * y[N:2 * N])
        S = xp.zeros((self.n, self.n), dtype=xp.complex128)
        S[:N, :] = gam[:, None] * self.K
        for i0 in range(0, N, CHUNK):
            i1 = min(N, i0 + CHUNK)
            S[:, i0:i1] += (gam[i0:i1, None] * self.K[i0:i1]).conj().T
        S[N, N] += y[2 * N]
        return S

    def schur(self, X, W):
        """M_ij = Re tr(F_i X F_j W), built block by block. With T1 = (KX)_p o (KW)_p^T,
        T2 = (K X K^H) o W_pp^T, T3 = X_pp o (K W K^H)^T and T4 = conj(T1)^T
        (see ldos_ipm.Problem.schur), the four real blocks are
          RR = Re(T1 + T1^T + T2 + T3) / 4      RI = Im(T1 + T1^T - T2 + T3) / 4
          IR = Im(T1 + T1^T + T2 - T3) / 4      II = Re(-T1 - T1^T + T2 + T3) / 4"""
        xp, N, K, be = self.be.xp, self.N, self.K, self.be
        M = xp.empty((2 * N + 1, 2 * N + 1))
        RR, RI, IR, II = M[:N, :N], M[:N, N:2 * N], M[N:2 * N, :N], M[N:2 * N, N:2 * N]
        s = N
        P1 = K @ X
        P2 = K @ W
        u = W[s, :N] * P1[:, s]
        v = xp.conj(P2[:, s]) * X[:N, s]
        T = P1[:, :N] * P2[:, :N].T
        T += T.T.copy()
        RR[...] = T.real
        II[...] = -T.real
        RI[...] = T.imag
        IR[...] = T.imag
        del T
        T = be.mm_h(P1, K)          # K X K^H
        del P1
        T *= W[:N, :N].T            # T2
        RR += T.real
        II += T.real
        RI -= T.imag
        IR += T.imag
        del T
        T = be.mm_h(P2, K)          # K W K^H
        del P2
        T = T.T * X[:N, :N]         # T3
        RR += T.real
        II += T.real
        RI += T.imag
        IR -= T.imag
        del T
        M[:2 * N, :2 * N] *= 0.25
        M[:N, 2 * N] = (u + v).real / 2
        M[N:2 * N, 2 * N] = (-1j * u + 1j * v).real / 2
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        M[2 * N, 2 * N] = float(xp.real(X[s, s] * W[s, s]))
        be.free()
        return M


CHUNK = 4096


def herm_(Y):
    """In-place Hermitian part (returns Y), tile by tile so no n x n temporary is made."""
    n = Y.shape[0]
    for i0 in range(0, n, CHUNK):
        i1 = min(n, i0 + CHUNK)
        for j0 in range(i0, n, CHUNK):
            j1 = min(n, j0 + CHUNK)
            avg = 0.5 * (Y[i0:i1, j0:j1] + Y[j0:j1, i0:i1].conj().T)
            Y[i0:i1, j0:j1] = avg
            Y[j0:j1, i0:i1] = avg.conj().T
    return Y


def max_step(be, Lc, D):
    if be.device == "gpu" or D.shape[0] >= 2500:
        lam = be.lanczos_min(Lc, D)
        return np.inf if lam >= 0 else -1.0 / lam
    T = be.tri(Lc, D)
    T = be.tri(Lc, T.conj().T)
    herm_(T)
    lam = be.eig_min(T)
    del T
    return np.inf if lam >= 0 else -1.0 / lam


def chol_or_none(be, A):
    try:
        return be.chol(A)
    except be.LinAlgError:
        return None


def start_point(pr, mode, x0, s0, nz, dualfeas_mult=2.0):
    """X0, S0, y0 for the infeasible-start IPM.
    'scaled': X0 = x0 I, S0 = s0 I, y0 = 0.
    'sdpt3':  X0 = xi I, S0 = eta I with SDPT3's infeaspt rule from |b_k|, ||A_k||_F, ||C||_F.
    'dualfeas': X0 = x0 I; y0 = c * (identity direction F_nu), with c doubled until
                S0 = A*(y0) - C is positive definite, then doubled once more."""
    be, xp, n, N = pr.be, pr.be.xp, pr.n, pr.N
    y = xp.zeros(pr.m)
    if mode == "sdpt3":
        qn = xp.sqrt(xp.sum(xp.abs(pr.K) ** 2, axis=1))       # ||q_k||, A_k = Herm(alpha e_k q_k^H)
        normA = xp.concatenate([qn / np.sqrt(2), qn / np.sqrt(2), xp.ones(1)])
        normC = float(xp.sqrt(2 * xp.sum(xp.abs(pr.f) ** 2) + n * pr.eps ** 2))
        b = pr.b
        xi = max(10.0, np.sqrt(n), n * float(xp.max((1 + xp.abs(b)) / (1 + normA))))
        eta = max(10.0, np.sqrt(n), float(xp.max(normA)), normC)
        return xi * xp.eye(n, dtype=xp.complex128), eta * xp.eye(n, dtype=xp.complex128), y, dict(xi=xi, eta=eta)
    X = x0 * xp.eye(n, dtype=xp.complex128)
    if mode == "scaled":
        return X, s0 * xp.eye(n, dtype=xp.complex128), y, {}
    assert mode == "dualfeas"
    dirn = xp.zeros(pr.m)
    dirn[:N] = -nz["w_re"]
    dirn[N:2 * N] = -nz["w_im"]
    dirn[2 * N] = nz["kappa"]
    c = 1.0
    for _ in range(80):
        S = pr.At(c * dirn)
        pr.sub_C(S)
        if chol_or_none(be, S) is not None:
            break
        c *= 2
    c *= dualfeas_mult
    S = pr.At(c * dirn)
    pr.sub_C(S)
    # centered start: X0 = s S0^-1 with tr X0 = n x0, so X0 S0 = s I
    Lc = be.chol(S)
    Li = be.tri(Lc, xp.eye(n, dtype=xp.complex128))
    X = Li.conj().T @ Li
    del Lc, Li
    sc = n * x0 / float(xp.real(xp.trace(X)))
    X *= sc
    herm_(X)
    return X, S, c * dirn, dict(c=c, centered_mu=sc)


def solve(pr, max_iter=150, tol=1e-9, ptol=1e-8, dstall=0.0, x0=1.0, s0=1.0, tau=0.95,
          log=None, time_limit=None, on_iter=None, lowmem=False, start="scaled", nz=None,
          sigma_floor=0.0, dualfeas_mult=2.0):
    be = pr.be
    xp = be.xp
    n, m = pr.n, pr.m
    X, S, y, sinfo = start_point(pr, start, x0, s0, nz, dualfeas_mult)
    if log:
        print(json.dumps(dict(start=start, **sinfo)), file=log, flush=True)
    t0 = time.time()
    hist, stall = [], 0
    Sc_next = Xc_next = None
    nb = 1 + float(xp.linalg.norm(pr.b))
    nc = 1 + float(xp.sqrt(2 * xp.sum(xp.abs(pr.f) ** 2) + n * pr.eps ** 2))
    for it in range(max_iter):
        ti = time.time()
        Rp = pr.b - pr.A(X)
        Rd = pr.At(y)
        Rd -= S
        pr.sub_C(Rd)
        mu = float(xp.real(xp.vdot(X, S))) / n
        pobj = pr.obj_F0(X) + pr.eps * float(xp.real(xp.trace(X)))
        dobj = float(pr.b @ y)
        pinf = float(xp.linalg.norm(Rp)) / nb
        dinf = float(xp.linalg.norm(Rd)) / nc
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu,
                   wall=round(time.time() - t0, 2))
        if hist and log:
            print(json.dumps(hist[-1]), file=log, flush=True)
        hist.append(rec)
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            break
        if dstall and len(hist) > 4 and dinf < tol and abs(hist[-4]["dobj"] - dobj) < dstall * (1 + abs(dobj)):
            rec["stop"] = "dual_converged"
            break
        if time_limit and time.time() - t0 > time_limit:
            rec["stop"] = "time_limit"
            break
        try:
            Sc = Sc_next if Sc_next is not None else be.chol(S)
            Xc = None if lowmem else (Xc_next if Xc_next is not None else be.chol(X))
        except be.LinAlgError:
            rec["stop"] = "lost_definiteness"
            break
        Sc_next = Xc_next = None
        Si = be.tri(Sc, xp.eye(n, dtype=xp.complex128))
        W = Si.conj().T @ Si
        del Si
        if lowmem:
            del Sc
            Sc = None
        be.free()
        M = pr.schur(X, W)
        Mc, reg_used = None, None
        dmax = float(xp.abs(xp.diag(M)).max())
        for reg in (0.0, 1e-15, 1e-13, 1e-11):
            try:
                Mr = M if reg == 0.0 else M + reg * dmax * xp.eye(m)
                Mc = be.chol(Mr)
                reg_used = reg
                break
            except be.LinAlgError:
                continue
        del M
        be.free()
        if Mc is None:
            rec["stop"] = "schur_not_pd"
            break
        rec["schur_reg"] = reg_used

        if lowmem and be.device == "gpu":
            # Keep the Schur factor in host RAM; two potrs solves per iteration on the CPU.
            import scipy.linalg as hsl
            Mc_host = be.asnumpy(Mc.T)      # upper factor U = L^T, already Fortran-ordered
            del Mc
            Mc = None
            be.free()

            def msolve(r):
                return xp.asarray(hsl.cho_solve((Mc_host, False), be.asnumpy(r), check_finite=False))
        else:
            def msolve(r):
                return be.tri(Mc, be.tri(Mc, r), trans="T")

        AW = pr.A(W)
        base = -pr.b
        if dinf > 1e-15:
            T = X @ Rd
            XRdW = herm_(T @ W)
            del T
            base = base - pr.A(XRdW)
            del XRdW
        else:
            # Dual residual at roundoff: drop it from the whole Newton system so that
            # A(dX) = Rp holds without the X Rd W products.
            Rd = None

        def direction(sigma, corr):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = corr                # Herm(dXa dSa W), formed by the caller
                rhs = rhs - pr.A(Hc)
            dy = msolve(rhs)
            dS = pr.At(dy)
            if Rd is not None:
                dS += Rd
            T = X @ dS
            dX = herm_(T @ W)
            del T
            dX *= -1
            dX += sigma * mu * W
            dX -= X
            if Hc is not None:
                dX -= Hc
                del Hc
            return dX, dy, dS

        dXa, dya, dSa = direction(0.0, None)

        def factors():
            if not lowmem:
                return Xc, Sc
            return be.chol(X), be.chol(S)

        fX, fS = factors()
        ap = min(1.0, max_step(be, fX, dXa))
        ad = min(1.0, max_step(be, fS, dSa))
        if lowmem:
            del fX, fS
            be.free()
        mu_aff = float(xp.real(xp.vdot(X, S) + ad * xp.vdot(X, dSa) + ap * xp.vdot(dXa, S)
                               + ap * ad * xp.vdot(dXa, dSa))) / n
        sigma = min(1.0, (mu_aff / mu) ** 3)
        if sigma_floor and len(hist) > 1 and min(hist[-2].get("ap", 1), hist[-2].get("ad", 1)) < 0.2:
            sigma = max(sigma, sigma_floor)
        corr = dXa @ dSa
        del dXa, dSa, dya
        Hc = herm_(corr @ W)
        del corr
        be.free()
        dX, dy, dS = direction(sigma, Hc)
        del Hc, W, Mc
        be.free()
        fX, fS = factors()
        ap = min(1.0, tau * max_step(be, fX, dX))
        ad = min(1.0, tau * max_step(be, fS, dS))
        del Xc, Sc, fX, fS
        be.free()
        for _ in range(8):
            Xn = dX * ap
            Xn += X
            herm_(Xn)
            Xc_next = chol_or_none(be, Xn)
            if Xc_next is not None:
                break
            ap *= 0.7
        for _ in range(8):
            Sn = dS * ad
            Sn += S
            herm_(Sn)
            Sc_next = chol_or_none(be, Sn)
            if Sc_next is not None:
                break
            ad *= 0.7
        X, S = Xn, Sn
        y = y + ad * dy
        del dX, dS, Rd
        if lowmem:
            Xc_next = None
        be.free()
        rec.update(sigma=sigma, ap=ap, ad=ad, iter_s=round(time.time() - ti, 2))
        if be.device == "gpu":
            rec["pool_gb"] = round(xp.get_default_memory_pool().total_bytes() / 1e9, 1)
        if on_iter:
            on_iter(it, y)
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            rec["stop"] = "stalled"
            break
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, y, hist


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--device", choices=["gpu", "cpu"], default="gpu")
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ptol", type=float, default=1e-8)
    ap.add_argument("--dstall", type=float, default=0.0)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--managed", action="store_true", help="CUDA managed memory (oversubscribe HBM)")
    ap.add_argument("--start", choices=["scaled", "sdpt3", "dualfeas"], default="scaled")
    ap.add_argument("--dualfeas-mult", type=float, default=2.0,
                    help="multiple of the smallest feasible c for the dual-feasible start")
    ap.add_argument("--sigma-floor", type=float, default=0.0,
                    help="centering floor after an iteration whose step was below 0.2")
    ap.add_argument("--lowmem", action="store_true",
                    help="recompute the Cholesky factors of X and S where needed instead of keeping them")
    ap.add_argument("--keep-from", type=int, default=0,
                    help="also save every dual iterate from this iteration on as y_itNNN.npy (NNN = trace record)")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    be = Backend(a.device)
    if a.managed and a.device == "gpu":
        import cupy as cp
        # Unified memory: matrices that do not fit in HBM page out to host RAM.
        cp.cuda.set_allocator(cp.cuda.MemoryPool(cp.cuda.malloc_managed).malloc)
    spec, G, E, g, chi = load_instance(a.spec, a.g)
    t0 = time.time()
    pr = Problem(be, G, E, g, chi, spec["rho_vac"], a.eps)
    del G
    N = pr.N
    nz = spec["normalization"]

    def save_y(it, y):
        ys = sdpa_y(be.asnumpy(y), N, nz["kappa"], nz["w_re"], nz["w_im"])
        np.save(os.path.join(a.out, "y_last.npy"), ys)
        if a.keep_from and it + 1 >= a.keep_from:
            np.save(os.path.join(a.out, f"y_it{it + 1:03d}.npy"), ys)

    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        X, y, hist = solve(pr, max_iter=a.max_iter, tol=a.tol, ptol=a.ptol, dstall=a.dstall, x0=a.x0, s0=a.s0,
                           log=log, time_limit=a.time_limit, on_iter=save_y, lowmem=a.lowmem,
                           start=a.start, nz=spec["normalization"], sigma_floor=a.sigma_floor,
                           dualfeas_mult=a.dualfeas_mult)
    yh = be.asnumpy(y)
    ys = sdpa_y(yh, N, nz["kappa"], nz["w_re"], nz["w_im"])
    np.save(os.path.join(a.out, "y.npy"), ys)
    sc = spec["sense"]
    trX = float(be.xp.real(be.xp.trace(X)))
    res = dict(spec=os.path.abspath(a.spec), device=a.device, N=N, eps=a.eps, iters=len(hist),
               wall_s=round(time.time() - t0, 1), final=hist[-1],
               eta_dual_raw=sc["offset"] + sc["scale"] * float(yh[2 * N]),
               eta_primal=sc["offset"] + sc["scale"] * pr.obj_F0(X), trace_X=trX,
               y_sha256=hashlib.sha256(open(os.path.join(a.out, "y.npy"), "rb").read()).hexdigest())
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
