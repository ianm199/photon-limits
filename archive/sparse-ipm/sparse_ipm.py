"""Primal-dual interior-point solver for the LDOS SDP in design-field form.

The dual slack S lives in field coordinates w' = (E_D, s), where it is sparse
(13-point stencil plus one dense boundary block) and is factored by CHOLMOD.
The primal X is dense, as it is in any coordinates. The method is the HKM
direction with a Mehrotra corrector of ipm/ldos_ipm.py, carried out in field
coordinates. HKM is equivariant under X -> T^-1 X T^-H, S -> T^H S T, so with
the start X0 = xi T^-1 T^-H, S0 = zeta T^H T the iterates are those of the
dense solver started from xi I, zeta I, and y is the same vector.

What changes against the dense solver:
- every product with the Green's matrix becomes a sparse product with U or V,
- S^-1 applied to a dense block becomes a multi-right-side CHOLMOD solve,
- the dual step length comes from Lanczos on the pencil (dS, S).
The cost per iteration is two dense Cholesky factorizations (X, n complex;
the Schur matrix, 2N + 1 real) plus about 5n sparse solves.

  sparse-ipm/run.sh archive/sparse-ipm/sparse_ipm.py --inst sparse-ipm/instances/field-L0p5-imchi2.json \
      --eps 1e-10 --x0 1000 --s0 1000 --out DIR
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import resource
import sys
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from sksparse.cholmod import CholmodNotPositiveDefiniteError, cho_factor


def load(path):
    meta = json.load(open(path))
    d = os.path.dirname(os.path.abspath(path))

    def arr(key):
        f = meta["files"][key]
        raw = open(os.path.join(d, f["file"]), "rb").read()
        if hashlib.sha256(raw).hexdigest() != f["sha256"]:
            raise SystemExit(f"{key}: sha256 does not match the instance JSON")
        return np.frombuffer(raw, dtype=f["dtype"])

    N = meta["N"]
    U = sp.csr_matrix((arr("U_val"), arr("U_col"), arr("U_rowptr")), shape=(N, N + 1))
    r = np.zeros(N + 1, dtype=np.complex128)
    r[arr("r_idx")] = arr("r_val")
    return meta, U, r


def herm(Y):
    return 0.5 * (Y + Y.conj().T)


class Timer:
    def __init__(self):
        self.t = {}

    def add(self, key, t0):
        self.t[key] = self.t.get(key, 0.0) + time.time() - t0


class FieldProblem:
    """Operators of the design-field SDP. Coordinates w' = (E_D, s), n = N + 1.

    Pixel j: F_Re = Herm(conj(u_j) v_j^T), F_Im = Herm(-i conj(u_j) v_j^T), with u_j row j
    of U and v_j = u_j / chi - e_j. y = (a, b, t), S = A*(y) - C,
    A*(y) = Herm(U^H diag(a - ib) V) + t e_s e_s^T."""

    def __init__(self, meta, U, r, eps):
        N = meta["N"]
        self.N, self.n, self.m = N, N + 1, 2 * N + 1
        self.chi = complex(meta["chi"]["re"], meta["chi"]["im"])
        self.U = U.tocsr()
        Pi = sp.csr_matrix((np.ones(N), (np.arange(N), np.arange(N))), shape=(N, N + 1))
        self.V = (self.U / self.chi - Pi).tocsr()
        self.Uh = self.U.conj().T.tocsr()
        self.Vh = self.V.conj().T.tocsr()
        es = sp.csr_matrix(([1.0], ([N], [N])), shape=(N + 1, N + 1))
        self.es = es
        alpha = -1.0 / (2 * meta["rho_vac"])
        R = sp.csr_matrix((alpha * r / 2, (np.full(N + 1, N), np.arange(N + 1))), shape=(N + 1, N + 1))
        self.F0 = (R + R.conj().T).tocsr()
        self.Id = (self.Uh @ self.U + es).tocsr()      # the dense identity in field coordinates
        self.C = (self.F0 + eps * self.Id).tocsr()
        b = np.zeros(self.m)
        b[2 * N] = 1.0
        self.b = b

    def A(self, H):
        """(Re diag(V H U^H), Im diag(V H U^H), Re H_ss) for a dense Hermitian H.
        With V = U/chi - Pi: diag(V H U^H) = diag(U H U^H)/chi - diag((H U^H)[:N])."""
        N = self.N
        Y = H @ self.Uh                        # n x N
        d = np.asarray(self.U.multiply(Y.T).sum(axis=1)).ravel() / self.chi - np.diagonal(Y)
        return np.concatenate([d.real, d.imag, [H[N, N].real]])

    def A_sparse(self, H):
        """Same for a sparse Hermitian H (only entries on the pattern of V^T U-bar matter)."""
        N = self.N
        HUh = (H @ self.Uh).tocsr()
        d = np.asarray(self.V.multiply(HUh.T).sum(axis=1)).ravel()
        return np.concatenate([d.real, d.imag, [H[N, N].real]])

    def At(self, y):
        N = self.N
        gam = y[:N] - 1j * y[N:2 * N]
        Y = self.Uh @ sp.diags(gam) @ self.V
        return (0.5 * (Y + Y.conj().T) + y[2 * N] * self.es).tocsr()

    def projections(self, H):
        """V H U^H, V H V^H, U H U^H (N x N) and V H e_s, U H e_s, from one sparse product
        pair: Y = H U^H, Z = U Y, and V = U/chi - Pi."""
        N, chi = self.N, self.chi
        Y = H @ self.Uh
        Z = np.asarray(self.U @ Y)                      # U H U^H
        Yd = Y[:N]                                      # Pi H U^H
        Hvu = Z / chi - Yd
        Hvv = Z / abs(chi) ** 2 - Yd.conj().T / chi - Yd / np.conj(chi) + H[:N, :N]
        Hus = np.asarray(self.U @ H[:, N])
        Hvs = Hus / chi - H[:N, N]
        return Hvu, Hvv, Z, Hvs, Hus

    def schur(self, X, W):
        """HKM Schur matrix M_ij = Re tr(F_i X F_j W), ordered (Re pixels, Im pixels, t).
        ipm/ldos_ipm.py Problem.schur with K X -> V X U^H etc. With T1 = Xvu o Wvu^T,
        T2 = Xvv o Wuu^T, T3 = Xuu o Wvv^T and T4 = T1^H, written in real parts."""
        N = self.N
        Xvu, Xvv, Xuu, Xvs, Xus = self.projections(X)
        Wvu, Wvv, Wuu, Wvs, Wus = self.projections(W)
        dW = np.diag(Wvu).copy()
        M = np.empty((2 * N + 1, 2 * N + 1))
        T = Xvu * Wvu.T
        R1, I1 = T.real.copy(), T.imag.copy()
        del Xvu, Wvu
        T = Xvv * Wuu.T
        R2, I2 = T.real.copy(), T.imag.copy()
        del Xvv, Wuu
        T = Xuu * Wvv.T
        R3, I3 = T.real.copy(), T.imag.copy()
        del Xuu, Wvv, T
        aa, ab = M[:N, :N], M[:N, N:2 * N]
        ba, bb = M[N:2 * N, :N], M[N:2 * N, N:2 * N]
        np.add(R1, R1.T, out=aa)
        np.subtract(R2, aa, out=bb)
        bb += R3
        aa += R2
        aa += R3
        np.add(I1, I1.T, out=ab)
        ba[:] = ab
        ab -= I2
        ab += I3
        ba += I2
        ba -= I3
        M[:2 * N, :2 * N] *= 0.25
        del R1, I1, R2, I2, R3, I3
        # t row: W[s, i] -> e_s^T W conj(u_i) = conj(U W e_s)_i, (K X)[i, s] -> V X e_s.
        u = np.conj(Wus) * Xvs
        v = np.conj(Wvs) * Xus
        M[:N, 2 * N] = (u + v).real / 2
        M[N:2 * N, 2 * N] = (-1j * u + 1j * v).real / 2
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        s = N
        M[2 * N, 2 * N] = (X[s, s] * W[s, s]).real
        AW = np.concatenate([dW.real, dW.imag, [W[s, s].real]])
        return M, AW


class SparseS:
    """CHOLMOD factor of the sparse Hermitian S. S^-1 B is a multi-right-side solve."""

    def __init__(self, S):
        self.S = S.tocsc()
        self.f = cho_factor(self.S, lower=True, order="metis")
        self.W = None

    def solve(self, B):
        return self.f.solve(B)

    def inverse(self):
        self.W = herm(self.f.solve(np.eye(self.S.shape[0], dtype=np.complex128)))
        return self.W


class DenseS:
    """Dense LAPACK path for S, used below the size where sparse solves win: one dense
    Cholesky and inverse, then S^-1 B = W B by GEMM. Same interface as SparseS."""

    def __init__(self, S):
        self.S = S.tocsc()
        Sd = S.toarray()
        try:
            self.c = sla.cho_factor(Sd, lower=True, overwrite_a=True, check_finite=False)
        except np.linalg.LinAlgError as e:
            raise CholmodNotPositiveDefiniteError(str(e))
        self.W = None

    def inverse(self):
        n = self.S.shape[0]
        self.W = herm(sla.cho_solve(self.c, np.eye(n, dtype=np.complex128), check_finite=False))
        return self.W

    def solve(self, B):
        if self.W is None:
            return sla.cho_solve(self.c, B, check_finite=False)
        return self.W @ B


def chol_sparse_ok(S):
    try:
        cho_factor(S.tocsc(), lower=True)
        return True
    except CholmodNotPositiveDefiniteError:
        return False


LANCZOS_MIN_N = 2500
# Below this n, S is factored dense and S^-1 B is a GEMM with W: on CPU that is faster than
# CHOLMOD's simplicial complex solves (about 9 GFLOP/s) until n is around 3e4.
SINV_DENSE_MAX_N = 30000


def max_step_dense(Xc, D):
    """Largest a with X + a D >= 0, given the Cholesky factor Xc of X (as ipm/ldos_ipm.py):
    explicit L^-1 D L^-H, then a dense eigensolver or Lanczos above LANCZOS_MIN_N."""
    T = sla.solve_triangular(Xc, D, lower=True, check_finite=False)
    T = herm(sla.solve_triangular(Xc, T.conj().T, lower=True, check_finite=False))
    if T.shape[0] >= LANCZOS_MIN_N:
        lam = spla.eigsh(T, k=1, which="SA", tol=1e-6, ncv=40, maxiter=5000, return_eigenvectors=False)[0]
        lam = lam - 1e-6 * abs(lam)
    else:
        lam = np.linalg.eigvalsh(T)[0]
    return np.inf if lam >= 0 else -1.0 / lam


def max_step_sparse(Sf: SparseS, D):
    """Largest a with S + a D >= 0: smallest eigenvalue of the pencil (D, S) by Lanczos
    in the S inner product."""
    n = D.shape[0]
    if n < LANCZOS_MIN_N:
        Lc = Sf.c[0] if isinstance(Sf, DenseS) else np.linalg.cholesky(Sf.S.toarray())
        return max_step_dense(np.tril(Lc), D.toarray())
    Dop = spla.LinearOperator((n, n), matvec=lambda v: D @ v, dtype=np.complex128)
    Sop = spla.LinearOperator((n, n), matvec=lambda v: Sf.S @ v, dtype=np.complex128)
    Sinv = spla.LinearOperator((n, n), matvec=lambda v: Sf.solve(v), dtype=np.complex128)
    lam = spla.eigsh(Dop, k=1, M=Sop, Minv=Sinv, which="SA", tol=1e-6, ncv=40, maxiter=5000,
                     return_eigenvectors=False)[0]
    lam = lam - 1e-6 * abs(lam)
    return np.inf if lam >= 0 else -1.0 / lam


def chol_dense_ok(A):
    try:
        np.linalg.cholesky(A)
        return True
    except np.linalg.LinAlgError:
        return False


def start_point(pr, xi, zeta, mode):
    """X0 = xi T^-1 T^-H and S0 = zeta T^H T (the dense solver's xi I, zeta I), or the
    field-coordinate identities with mode 'identity'."""
    n, N = pr.n, pr.N
    if mode == "identity":
        return xi * np.eye(n, dtype=np.complex128), (zeta * sp.identity(n, format="csr")).astype(np.complex128)
    A = pr.U[:, :N].tocsc()
    a = pr.U[:, N].toarray().ravel()
    lu = spla.splu(A)
    Tinv = np.zeros((n, n), dtype=np.complex128)
    Tinv[:N, :N] = lu.solve(np.eye(N, dtype=np.complex128))
    Tinv[:N, N] = -lu.solve(a)
    Tinv[N, N] = 1.0
    X0 = xi * (Tinv @ Tinv.conj().T)
    return herm(X0), (zeta * pr.Id).astype(np.complex128).tocsr()


def solve(pr: FieldProblem, max_iter=100, tol=1e-9, ptol=1e-8, dstall=0.0, xi=1.0, zeta=1.0,
          start="dense", log=None, tau=0.95, time_limit=None, on_iter=None, pinf_guard=0.0):
    """pinf_guard > 0: once the gap is below 1e-6, stop when the primal infeasibility exceeds
    pinf_guard times its smallest value so far, and return the dual from that iteration. The
    field-coordinate primal loses precision late in a run, and the duals it then steers sit
    closer to the boundary."""
    n, m, N = pr.n, pr.m, pr.N
    best = None
    X, S = start_point(pr, xi, zeta, start)
    y = np.zeros(m)
    t0 = time.time()
    hist = []
    for it in range(max_iter):
        tm = Timer()
        t1 = time.time()
        Rp = pr.b - pr.A(X)
        Rd = (pr.At(y) - S - pr.C).tocsr()
        Sc = S.tocoo()
        mu = float(np.real(np.sum(np.conj(Sc.data) * X[Sc.row, Sc.col]))) / n
        Cc = pr.C.tocoo()
        pobj = float(np.real(np.sum(np.conj(Cc.data) * X[Cc.row, Cc.col])))
        dobj = pr.b @ y
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = sp.linalg.norm(Rd) / (1 + sp.linalg.norm(pr.C))
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        tm.add("residuals", t1)
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu,
                   wall=round(time.time() - t0, 2))
        if hist and log:
            print(json.dumps(hist[-1]), file=log, flush=True)
        hist.append(rec)
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            break
        if pinf_guard and gap < 1e-6:
            if best is None or pinf < best[0]:
                best = (pinf, it, y.copy())
            elif pinf > pinf_guard * best[0]:
                rec["stop"] = f"primal_guard: dual from iteration {best[1]}"
                y = best[2]
                break
        if (dstall and len(hist) > 4 and dinf < tol
                and abs(hist[-4]["dobj"] - dobj) < dstall * (1 + abs(dobj))):
            rec["stop"] = "dual_converged"
            break
        if time_limit and time.time() - t0 > time_limit:
            break
        t1 = time.time()
        try:
            Sf = DenseS(S) if n < SINV_DENSE_MAX_N else SparseS(S)
        except CholmodNotPositiveDefiniteError:
            rec["stop"] = "lost_definiteness_S"
            break
        tm.add("chol_S", t1)
        t1 = time.time()
        try:
            Xc = np.linalg.cholesky(X)
        except np.linalg.LinAlgError:
            rec["stop"] = "lost_definiteness_X"
            break
        tm.add("chol_X", t1)
        t1 = time.time()
        W = Sf.inverse()
        tm.add("solves_W", t1)
        t1 = time.time()
        M, AW = pr.schur(X, W)
        tm.add("schur_build", t1)
        t1 = time.time()
        msolve = None
        for reg in (0.0, 1e-15, 1e-13, 1e-11):
            try:
                Mc = sla.cho_factor(M + reg * np.abs(np.diag(M)).max() * np.eye(m), lower=True,
                                    overwrite_a=False, check_finite=False)
                msolve = lambda r, Mc=Mc: sla.cho_solve(Mc, r, check_finite=False)  # noqa: E731
                break
            except np.linalg.LinAlgError:
                continue
        tm.add("chol_schur", t1)
        del M
        if msolve is None:
            hist[-1]["stop"] = "schur_not_pd"
            break
        hist[-1]["schur_reg"] = reg
        t1 = time.time()
        # X Rd W = (S^-1 Rd X)^H, since X, Rd and W are Hermitian.
        if dinf > 1e-12:
            XRdW = herm(Sf.solve(np.asarray(Rd @ X)).conj().T)
            base = -pr.b - pr.A(XRdW)
            del XRdW
        else:                         # dual feasible to rounding: the term is below 1e-12 of b
            base = -pr.b.copy()
        tm.add("solves_rhs", t1)

        def direction(sigma, corr_pair):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr_pair is not None:
                dXa, dSa = corr_pair
                # (dXa dSa) W = (S^-1 dSa dXa)^H
                Hc = herm(Sf.solve(np.asarray(dSa @ dXa)).conj().T)
                rhs = rhs - pr.A(Hc)
            dy = msolve(rhs)
            dS = (pr.At(dy) + Rd).tocsr()
            XdSW = herm(Sf.solve(np.asarray(dS @ X)).conj().T)
            dX = sigma * mu * W - X - XdSW
            del XdSW
            if Hc is not None:
                dX = dX - Hc
            return dX, dy, dS

        try:
            t1 = time.time()
            dXa, dya, dSa = direction(0.0, None)
            tm.add("direction", t1)
            t1 = time.time()
            ap = min(1.0, max_step_dense(Xc, dXa))
            tm.add("step_X", t1)
            t1 = time.time()
            ad = min(1.0, max_step_sparse(Sf, dSa))
            tm.add("step_S", t1)
            Sa = S + ad * dSa
            Sac = Sa.tocoo()
            mu_aff = float(np.real(np.sum(np.conj(Sac.data) * (X + ap * dXa)[Sac.row, Sac.col]))) / n
            sigma = min(1.0, (mu_aff / mu) ** 3)
            t1 = time.time()
            dX, dy, dS = direction(sigma, (dXa, dSa))
            del dXa
            tm.add("direction", t1)
            t1 = time.time()
            ap = min(1.0, tau * max_step_dense(Xc, dX))
            tm.add("step_X", t1)
            t1 = time.time()
            ad = min(1.0, tau * max_step_sparse(Sf, dS))
            tm.add("step_S", t1)
            t1 = time.time()
            for _ in range(8):
                Xn = herm(X + ap * dX)
                if chol_dense_ok(Xn):
                    break
                ap *= 0.7
            for _ in range(8):
                Sn = (S + ad * dS).tocsr()
                if chol_sparse_ok(Sn):
                    break
                ad *= 0.7
            tm.add("step", t1)
        except np.linalg.LinAlgError:
            # Near the optimum S or X can lose definiteness in a dense factorization the
            # sparse one accepted; y is still the last accepted dual iterate.
            hist[-1]["stop"] = "lost_definiteness_step"
            break
        X, S = Xn, Sn
        del W, dX
        y = y + ad * dy
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
        hist[-1].update(sigma=sigma, ap=ap, ad=ad, phase_s={k: round(v, 3) for k, v in tm.t.items()},
                        iter_s=round(sum(tm.t.values()), 3), peak_rss_gb=round(rss, 3))
        if on_iter:
            on_iter(it, y)
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, y, S, hist


def sdpa_y(y_int, N, nz):
    """Internal (a, b, t) to the SDPA y of the G4 files and the dense-ldos certifier."""
    ym = y_int[2 * N] / nz["kappa"]
    out = np.empty(2 * N + 1)
    out[0:2 * N:2] = y_int[:N] + ym * nz["w_re"]
    out[1:2 * N:2] = y_int[N:2 * N] + ym * nz["w_im"]
    out[2 * N] = ym
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--inst", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ptol", type=float, default=1e-5,
                    help="relative primal infeasibility; field coordinates carry about 1e3 x the dense rounding in A(X)")
    ap.add_argument("--dstall", type=float, default=0.0)
    ap.add_argument("--pinf-guard", type=float, default=0.0,
                    help="after gap < 1e-6, stop when pinf exceeds this multiple of its minimum")
    ap.add_argument("--max-iter", type=int, default=100)
    ap.add_argument("--x0", type=float, default=1.0)
    ap.add_argument("--s0", type=float, default=1.0)
    ap.add_argument("--start", choices=["dense", "identity"], default="dense")
    ap.add_argument("--tau", type=float, default=0.95)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--lanczos-min-n", type=int, default=LANCZOS_MIN_N)
    ap.add_argument("--sinv-dense-max-n", type=int, default=SINV_DENSE_MAX_N,
                    help="factor S dense below this n; 0 forces the sparse CHOLMOD path")
    ap.add_argument("--save-every", type=int, default=10)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    globals()["LANCZOS_MIN_N"] = args.lanczos_min_n
    globals()["SINV_DENSE_MAX_N"] = args.sinv_dense_max_n
    meta, U, r = load(args.inst)
    pr = FieldProblem(meta, U, r, args.eps)
    nz = meta["normalization"]

    def save_y(it, y):
        if it % args.save_every:
            return
        np.save(os.path.join(args.out, "y_last.npy"), sdpa_y(y, pr.N, nz))

    t0 = time.time()
    with open(os.path.join(args.out, "trace.jsonl"), "w") as log:
        X, y, S, hist = solve(pr, max_iter=args.max_iter, tol=args.tol, ptol=args.ptol, dstall=args.dstall,
                              xi=args.x0, zeta=args.s0, start=args.start, log=log, tau=args.tau, pinf_guard=args.pinf_guard,
                              time_limit=args.time_limit, on_iter=save_y)
    wall = time.time() - t0
    ys = sdpa_y(y, pr.N, nz)
    np.save(os.path.join(args.out, "y.npy"), ys)
    sc = meta["sense"]
    F0c = pr.F0.tocoo()
    res = dict(inst=os.path.abspath(args.inst), N=pr.N, eps=args.eps, iters=len(hist), wall_s=round(wall, 1),
               final=hist[-1], eta_dual_raw=sc["offset"] + sc["scale"] * y[2 * pr.N],
               eta_primal=sc["offset"] + sc["scale"] * float(np.real(np.sum(np.conj(F0c.data) * X[F0c.row, F0c.col]))),
               y_sha256=hashlib.sha256(open(os.path.join(args.out, "y.npy"), "rb").read()).hexdigest(),
               argv=sys.argv[1:])
    json.dump(res, open(os.path.join(args.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
