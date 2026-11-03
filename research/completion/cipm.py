"""Completion interior-point method for the LDOS SDP in design-field coordinates.

The HKM method of ipm/ldos_ipm.py and sparse-ipm/sparse_ipm.py, with the primal
X stored only on a chordal extension E' of the design-field pattern E
(Fukuda-Kojima-Murota-Nakata; SDPA-C). Wherever the step needs the full X it
uses the maximum-determinant completion X̂, applied through its sparse inverse
factor X̂⁻¹ = L D Lᴴ. S lives on E and is factored supernodally on the same
structure. Nothing of size n x n is formed; the dense objects are the Schur
matrix (2N + 1)² and column blocks of b right-hand sides.

Per iteration: one supernodal factor of S and one inverse factor of X̂, a Schur
build from 4 solves per pixel column, and about 10 n further solves for the
right side, the predictor and corrector terms and the direction on E'.

Primal-drift guard. The primal residual of the next iterate is (1 - ap) Rp plus
the Newton-solve defect A(dX) - Rp, which the code measures every iteration
(`defect`). While the defect exceeds max(refine_rel * pinf, refine_abs), up to
`--refine k` steps of iterative refinement correct dy against the exact operator
(one more pass of solves each). `--pinf-guard g` stops once
the gap is below 1e-6 and pinf exceeds g times its minimum. The run always
saves `y_best.npy`: the lowest dual objective among dual-feasible iterates.

  research/completion/run.sh research/completion/cipm.py --inst sparse-ipm/instances/field-L0p5-imchi2.json \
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

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "sparse-ipm"))

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402
from sksparse.cholmod import cho_factor  # noqa: E402

import sparse_ipm as F  # noqa: E402
from chordal import Supernodal, max_step_cliques  # noqa: E402
from amap import AMap  # noqa: E402
from devops import DevOps  # noqa: E402

LANCZOS_MIN_N = 2500


def field_pattern(pr):
    """Pattern E of every constraint, C and S in field coordinates."""
    n, N = pr.n, pr.N
    Ub = sp.csr_matrix(pr.U, dtype=float, copy=True)
    Ub.data[:] = 1.0
    Pi = sp.csr_matrix((np.ones(N), (np.arange(N), np.arange(N))), shape=(N, n))
    Vb = ((Ub + Pi) != 0).astype(float)
    P = Ub.T @ Vb + Vb.T @ Ub + Ub.T @ Ub
    F0 = sp.csr_matrix((np.ones(pr.F0.nnz), pr.F0.indices, pr.F0.indptr), shape=pr.F0.shape)
    P = P + F0 + sp.identity(n)
    P = (P != 0).astype(float)
    return P.tocsc()


PROGRESS = dict(it=None, phase=None)


class Timer:
    def __init__(self):
        self.t = {}

    def add(self, key, t0):
        self.t[key] = self.t.get(key, 0.0) + time.time() - t0
        PROGRESS["phase"] = key


def heartbeat(path, every=30.0):
    """Append {"heartbeat": wall, "it", "last_phase"} to the trace every `every` seconds."""
    import threading

    t0 = time.time()

    stop = threading.Event()

    def run():
        fd = os.open(path, os.O_WRONLY | os.O_APPEND)
        while not stop.wait(every):
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
            os.write(fd, (json.dumps(dict(heartbeat=round(time.time() - t0, 1), it=PROGRESS["it"],
                                          last_phase=PROGRESS["phase"], peak_rss_gb=round(rss, 3))) + "\n").encode())

    threading.Thread(target=run, daemon=True).start()
    return stop


class CompletionIPM:
    def __init__(self, pr, sym, block=512, device="cpu"):
        self.pr, self.sym, self.b = pr, sym, block
        self.dev = DevOps(pr, sym, block=block, device=device)
        self.Cd = sym.from_sparse(pr.C)
        self.F0d = sym.from_sparse(pr.F0)
        self.Uh = pr.Uh.tocsc()
        self.amap = AMap(pr, sym)

    def max_step_X(self, d, dd):
        if self.dev.xp is np:
            return max_step_cliques(self.sym, d, dd)
        return self.dev.max_step_cliques(d, dd)

    # ---- operators on E' data ------------------------------------------------
    def A(self, d):
        return self.amap(d)

    def At(self, y):
        return self.pr.At(y)

    def ip(self, d1, d2):
        return float(np.real(np.vdot(d1, d2)))

    # ---- solves ---------------------------------------------------------------
    def _eye_cols(self, j0, j1):
        n = self.pr.n
        Z = np.zeros((n, j1 - j0), dtype=np.complex128)
        Z[np.arange(j0, j1), np.arange(j1 - j0)] = 1.0
        return Z

    def schur(self, LD, LS):
        pr, sym = self.pr, self.sym
        N, n, chi, b = pr.N, pr.n, pr.chi, self.b
        U = pr.U
        M = np.empty((2 * N + 1, 2 * N + 1))
        e = self._eye_cols(N, N + 1)
        xs = sym.xhat_solve(LD, e)[:, 0]
        ws = sym.chol_solve(LS, e)[:, 0]
        Xus, Wus = U @ xs, U @ ws
        Xvs, Wvs = Xus / chi - xs[:N], Wus / chi - ws[:N]
        dW = np.empty(N, dtype=np.complex128)

        def proj(Y, w):
            Yu, Ye = Y[:, :w], Y[:, w:]
            Huu = U @ Yu
            Hvu = Huu / chi - Yu[:N]
            Yv = Yu / np.conj(chi) - Ye
            Huv = U @ Yv
            Hvv = Huv / chi - Yv[:N]
            return Hvu, Hvv, Huu, Huv

        for j0 in range(0, N, b):
            j1 = min(N, j0 + b)
            w = j1 - j0
            R = np.hstack([self.Uh[:, j0:j1].toarray(), self._eye_cols(j0, j1)])
            Xvu, Xvv, Xuu, Xuv = proj(sym.xhat_solve(LD, R), w)
            Wvu, Wvv, Wuu, Wuv = proj(sym.chol_solve(LS, R), w)
            dW[j0:j1] = Wvu[np.arange(j0, j1), np.arange(w)]
            T1 = Xvu * np.conj(Wuv)
            T1t = np.conj(Xuv) * Wvu
            T2 = Xvv * np.conj(Wuu)
            T3 = Xuu * np.conj(Wvv)
            M[:N, j0:j1] = 0.25 * (T1.real + T1t.real + T2.real + T3.real)
            M[N:2 * N, N + j0:N + j1] = 0.25 * (T2.real + T3.real - T1.real - T1t.real)
            M[:N, N + j0:N + j1] = 0.25 * (T1.imag + T1t.imag - T2.imag + T3.imag)
            M[N:2 * N, j0:j1] = 0.25 * (T1.imag + T1t.imag + T2.imag - T3.imag)
        u = np.conj(Wus) * Xvs
        v = np.conj(Wvs) * Xus
        M[:N, 2 * N] = (u + v).real / 2
        M[N:2 * N, 2 * N] = (-1j * u + 1j * v).real / 2
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        M[2 * N, 2 * N] = (xs[N] * ws[N]).real
        AW = np.concatenate([dW.real, dW.imag, [ws[N].real]])
        return M, AW

    def pass_xgw(self, LD, LS, G, want_W=False):
        """herm(X̂ G W) on E' for a sparse Hermitian G; optionally W on E'."""
        sym, n, b = self.sym, self.pr.n, self.b
        K = np.empty(len(sym.E.data), dtype=np.complex128)
        Wd = np.empty_like(K) if want_W else None
        G = sp.csr_matrix(G)
        for j0 in range(0, n, b):
            j1 = min(n, j0 + b)
            w = sym.chol_solve(LS, self._eye_cols(j0, j1))
            if want_W:
                sym.gather_cols(w, j0, j1, Wd)
            sym.gather_cols(sym.xhat_solve(LD, G @ w), j0, j1, K)
        return sym.herm(K), (sym.herm(Wd) if want_W else None)

    def pass_predictor(self, LD, LS, dSa):
        """K1 = X̂ dSa W, K2 = X̂ dSa W dSa W, K3 = W dSa X̂ dSa W on E', and W on E'.
        Returns herm(K1), herm(-K1 - K2/2 - K3/2) = herm(dXa dSa W), W."""
        sym, n, b = self.sym, self.pr.n, self.b
        m = len(sym.E.data)
        K1, K23, Wd = (np.empty(m, dtype=np.complex128) for _ in range(3))
        G = sp.csr_matrix(dSa)
        for j0 in range(0, n, b):
            j1 = min(n, j0 + b)
            w = sym.chol_solve(LS, self._eye_cols(j0, j1))
            sym.gather_cols(w, j0, j1, Wd)
            a = G @ w
            k1 = sym.xhat_solve(LD, a)
            sym.gather_cols(k1, j0, j1, K1)
            ww = sym.chol_solve(LS, np.hstack([G @ k1, a]))
            k3, wa = ww[:, :j1 - j0], ww[:, j1 - j0:]
            k2 = sym.xhat_solve(LD, G @ wa)
            sym.gather_cols(0.5 * (k2 + k3), j0, j1, K23)
        return sym.herm(K1), sym.herm(-K1 - K23), sym.herm(Wd)

    def max_step_S(self, S, LS, D):
        n = self.pr.n
        if n < LANCZOS_MIN_N:
            try:
                return F.max_step_dense(np.linalg.cholesky(S.toarray()), D.toarray())
            except np.linalg.LinAlgError:
                return 0.0
        Dop = spla.LinearOperator((n, n), matvec=lambda v: D @ v, dtype=np.complex128)
        Sop = spla.LinearOperator((n, n), matvec=lambda v: S @ v, dtype=np.complex128)
        fS = cho_factor(S.tocsc(), lower=True, order="metis")      # C solves for single vectors
        Sinv = spla.LinearOperator((n, n), matvec=lambda v: fS.solve(v), dtype=np.complex128)
        lam = spla.eigsh(Dop, k=1, M=Sop, Minv=Sinv, which="SA", tol=1e-6, ncv=40, maxiter=5000,
                         return_eigenvectors=False)[0]
        lam = lam - 1e-6 * abs(lam)
        return np.inf if lam >= 0 else -1.0 / lam

    def start(self, xi, zeta):
        """X̂0 = xi T⁻¹T⁻ᴴ = xi Id⁻¹ (the dense solver's xi I; Id⁻¹ is its own maxdet
        completion because Id has pattern E) and S0 = zeta Id."""
        pr, sym = self.pr, self.sym
        Idd = sym.from_sparse(pr.Id)
        dev = self.dev
        LI = dev.upload_chol(sym.cholesky(Idd))
        x = dev.xp.empty(len(sym.E.data), dtype=np.complex128)
        for j0 in range(0, pr.n, self.b):
            j1 = min(pr.n, j0 + self.b)
            dev.gather_cols(dev.chol_solve(LI, dev.eye_cols(j0, j1)), j0, j1, x)
        return xi * dev.down(dev.herm(x)), (zeta * pr.Id).astype(np.complex128).tocsr()


def solve(ipm, max_iter=150, tol=1e-9, ptol=1e-5, dstall=0.0, xi=1.0, zeta=1.0, log=None, tau=0.95,
          time_limit=None, on_iter=None, pinf_guard=0.0, refine=0, refine_rel=1e-3, refine_abs=3e-11, state=None):
    pr, sym = ipm.pr, ipm.sym
    n, m = pr.n, pr.m
    if state is None:
        x, S = ipm.start(xi, zeta)
        y = np.zeros(m)
        it0, best, pmin = 0, None, None
    else:
        x, S, y, it0, best, pmin = state
    t0 = time.time()
    hist = []
    out = dict(state=None)
    stall = 0
    LS_next = LD_next = None            # factors of the accepted iterate, from the backoff checks
    for it in range(it0, max_iter):
        tm = Timer()
        PROGRESS["it"] = it
        t1 = time.time()
        Rp = pr.b - ipm.A(x)
        Rd = (ipm.At(y) - S - pr.C).tocsr()
        Sd = sym.from_sparse(S)
        mu = ipm.ip(Sd, x) / n
        pobj = ipm.ip(ipm.Cd, x)
        dobj = float(pr.b @ y)
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = sp.linalg.norm(Rd) / (1 + sp.linalg.norm(pr.C))
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        tm.add("residuals", t1)
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu, wall=round(time.time() - t0, 2))
        hist.append(rec)
        if dinf < 1e-12 and (best is None or dobj < best[0]):
            best = (dobj, y.copy(), it)

        def emit():
            if log:
                print(json.dumps(rec), file=log, flush=True)

        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            emit()
            break
        if pinf_guard and gap < 1e-6:
            if pmin is None or pinf < pmin:
                pmin = pinf
            elif pinf > pinf_guard * pmin:
                rec["stop"] = "primal_guard"
                emit()
                break
        if dstall and len(hist) > 4 and dinf < tol and abs(hist[-4]["dobj"] - dobj) < dstall * (1 + abs(dobj)):
            rec["stop"] = "dual_converged"
            emit()
            break
        if time_limit and time.time() - t0 > time_limit:
            out["state"] = (x, S, y, it, best, pmin)
            rec["stop"] = "time_limit"
            emit()
            break
        t1 = time.time()
        LS = LS_next if LS_next is not None else sym.cholesky(Sd)
        tm.add("chol_S", t1)
        if LS is None:
            rec["stop"] = "lost_definiteness_S"
            emit()
            break
        t1 = time.time()
        LD = LD_next if LD_next is not None else sym.inverse_factor(x)
        LS_next = LD_next = None
        tm.add("inv_factor_X", t1)
        if LD is None:
            rec["stop"] = "lost_completability_X"
            emit()
            break
        dev = ipm.dev
        t1 = time.time()
        LSg, LDg = dev.upload_chol(LS), dev.upload_inv(LD)
        AW = dev.schur(LDg, LSg)
        tm.add("schur_build", t1)
        t1 = time.time()
        reg = dev.factor_schur()
        dev.sync()
        tm.add("chol_schur", t1)
        if reg is None:
            rec["stop"] = "schur_not_pd"
            emit()
            break
        rec["schur_reg"] = reg
        msolve = dev.msolve
        t1 = time.time()
        if dinf > 1e-12:
            XRdW, _ = dev.pass_xgw(LDg, LSg, Rd)
            base = -pr.b - ipm.A(XRdW)
            del XRdW
        else:
            base = -pr.b.copy()
        tm.add("pass_rhs", t1)
        t1 = time.time()
        dya = msolve(base)
        dSa = (ipm.At(dya) + Rd).tocsr()
        hK1, Hc, Wd = dev.pass_predictor(LDg, LSg, dSa)
        dXa = -x - hK1
        del hK1
        tm.add("pass_predictor", t1)
        t1 = time.time()
        try:
            ap = min(1.0, ipm.max_step_X(x, dXa))
        except np.linalg.LinAlgError:
            rec["stop"] = "clique_not_pd"
            emit()
            break
        tm.add("step_X", t1)
        t1 = time.time()
        ad = min(1.0, ipm.max_step_S(S, LS, dSa))
        tm.add("step_S", t1)
        mu_aff = ipm.ip(sym.from_sparse(S + ad * dSa), x + ap * dXa) / n
        sigma = min(1.0, (mu_aff / mu) ** 3)
        del dXa
        t1 = time.time()
        rhs = sigma * mu * AW + base - ipm.A(Hc)
        dy = msolve(rhs)
        dS = (ipm.At(dy) + Rd).tocsr()
        K, _ = dev.pass_xgw(LDg, LSg, dS)
        dX = sigma * mu * Wd - x - K - Hc
        del K, Hc
        tm.add("pass_corrector", t1)
        defect = ipm.A(x + dX) - pr.b                 # A(dX) - Rp = rhs - Op(dy)
        rec["defect"] = float(np.linalg.norm(defect) / (1 + np.linalg.norm(pr.b)))
        for _r in range(refine):
            cur = rec["defect_refined"][-1] if _r else rec["defect"]
            if cur <= max(refine_rel * pinf, refine_abs):
                break
            if _r and cur > 0.1 * (rec["defect_refined"][-2] if _r > 1 else rec["defect"]):
                break                                   # at the rounding floor
            t1 = time.time()
            ddy = msolve(defect)
            dy = dy + ddy
            dSr = ipm.At(ddy).tocsr()
            dS = (dS + dSr).tocsr()
            K, _ = dev.pass_xgw(LDg, LSg, dSr)
            dX = dX - K
            defect = ipm.A(x + dX) - pr.b
            rec.setdefault("defect_refined", []).append(float(np.linalg.norm(defect) / (1 + np.linalg.norm(pr.b))))
            tm.add("refine", t1)
        del Wd
        t1 = time.time()
        ap = min(1.0, tau * ipm.max_step_X(x, dX))
        tm.add("step_X", t1)
        t1 = time.time()
        ad = min(1.0, tau * ipm.max_step_S(S, LS, dS))
        tm.add("step_S", t1)
        t1 = time.time()
        for _ in range(8):
            xn = sym.herm(x + ap * dX)
            LD_next = sym.inverse_factor(xn)
            if LD_next is not None:
                break
            ap *= 0.7
        for _ in range(8):
            Sn = (S + ad * dS).tocsr()
            LS_next = sym.cholesky(sym.from_sparse(Sn))
            if LS_next is not None:
                break
            ad *= 0.7
        tm.add("backoff", t1)
        x, S = xn, Sn
        y = y + ad * dy
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            rec["stop"] = "stalled"
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
        rec.update(sigma=sigma, ap=ap, ad=ad, phase_s={k: round(v, 3) for k, v in tm.t.items()},
                   iter_s=round(sum(tm.t.values()), 3), peak_rss_gb=round(rss, 3))
        emit()
        if on_iter:
            on_iter(it, y, best)
        if rec.get("stop") == "stalled":
            break
    out["best"] = best
    if hist[-1].get("stop") not in (None, "converged", "dual_converged", "time_limit") and best is not None:
        y = best[1]                     # the run ended on a guard: return the best dual-feasible iterate
    return x, y, S, hist, out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--inst", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--ptol", type=float, default=1e-5)
    ap.add_argument("--dstall", type=float, default=0.0)
    ap.add_argument("--pinf-guard", type=float, default=100.0,
                    help="after gap < 1e-6, stop when pinf exceeds this multiple of its minimum (0: off)")
    ap.add_argument("--refine", type=int, default=3, help="at most this many refinement steps of dy per iteration")
    ap.add_argument("--refine-rel", type=float, default=1e-3, help="refine while the defect exceeds this times pinf")
    ap.add_argument("--refine-abs", type=float, default=3e-11, help="and exceeds this")
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--x0", type=float, default=1.0)
    ap.add_argument("--s0", type=float, default=1.0)
    ap.add_argument("--tau", type=float, default=0.95)
    ap.add_argument("--block", type=int, default=512)
    ap.add_argument("--device", choices=["cpu", "gpu"], default="cpu", help="where the block solves, Schur build and passes run")
    ap.add_argument("--order", default="metis")
    ap.add_argument("--relax", default="cholmod", help="supernode amalgamation rule: cholmod, wide, or none")
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--lanczos-min-n", type=int, default=LANCZOS_MIN_N)
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    globals()["LANCZOS_MIN_N"] = args.lanczos_min_n
    meta, U, r = F.load(args.inst)
    pr = F.FieldProblem(meta, U, r, args.eps)
    nz = meta["normalization"]
    t0 = time.time()
    sym = Supernodal(field_pattern(pr), order=args.order, relax=None if args.relax == "none" else args.relax)
    info = dict(n=pr.n, N=pr.N, supernodes=sym.ns, nnz_lower_Eprime=sym.nnz_lower, nnz_full_Eprime=len(sym.E.data),
                per_row=round(sym.nnz_lower / pr.n, 1), max_clique=sym.max_clique, symbolic_s=round(time.time() - t0, 2),
                argv=list(argv) if argv is not None else sys.argv[1:])
    print(json.dumps(info), flush=True)
    ipm = CompletionIPM(pr, sym, block=args.block, device=args.device)
    st = os.path.join(args.out, "state.npz")
    state = None
    if args.resume:
        z = np.load(st, allow_pickle=True)
        S = sp.csr_matrix((z["S_data"], z["S_indices"], z["S_indptr"]), shape=(pr.n, pr.n))
        best = (float(z["best_dobj"]), z["best_y"], int(z["best_it"])) if z["best_it"] >= 0 else None
        pmin = float(z["pmin"]) if z["pmin"] >= 0 else None
        state = (z["x"], S, z["y"], int(z["it"]), best, pmin)

    def save_y(it, y, best):
        np.save(os.path.join(args.out, "y_last.npy"), F.sdpa_y(y, pr.N, nz))

    t0 = time.time()
    tpath = os.path.join(args.out, "trace.jsonl")
    if not args.resume:
        open(tpath, "w").close()
    PROGRESS.update(it=None, phase="start")
    hb = heartbeat(tpath)
    with open(tpath, "a") as log:
        if not args.resume:
            print(json.dumps(dict(info=info)), file=log, flush=True)
        x, y, S, hist, out = solve(ipm, max_iter=args.max_iter, tol=args.tol, ptol=args.ptol, dstall=args.dstall,
                                   xi=args.x0, zeta=args.s0, log=log, tau=args.tau, time_limit=args.time_limit,
                                   on_iter=save_y, pinf_guard=args.pinf_guard, refine=args.refine,
                                   refine_rel=args.refine_rel, refine_abs=args.refine_abs, state=state)
    if out["state"] is not None:
        xs, Ss, ys_, its, best, pmin = out["state"]
        Ss = Ss.tocsr()
        np.savez(st, x=xs, S_data=Ss.data, S_indices=Ss.indices, S_indptr=Ss.indptr, y=ys_, it=its,
                 best_dobj=best[0] if best else 0.0, best_y=best[1] if best else np.zeros(1),
                 best_it=best[2] if best else -1, pmin=pmin if pmin is not None else -1.0)
    np.save(os.path.join(args.out, "y.npy"), F.sdpa_y(y, pr.N, nz))
    best = out["best"]
    if best is not None:
        np.save(os.path.join(args.out, "y_best.npy"), F.sdpa_y(best[1], pr.N, nz))
    sc = meta["sense"]
    res = dict(info, iters=hist[-1]["it"] + 1, wall_s=round(time.time() - t0, 1), final=hist[-1],
               eta_dual_raw=sc["offset"] + sc["scale"] * y[2 * pr.N],
               eta_best_raw=(sc["offset"] + sc["scale"] * best[1][2 * pr.N]) if best else None,
               best_it=best[2] if best else None,
               eta_primal=sc["offset"] + sc["scale"] * ipm.ip(ipm.F0d, x),
               y_sha256=hashlib.sha256(open(os.path.join(args.out, "y.npy"), "rb").read()).hexdigest(),
               done=out["state"] is None)
    hb.set()
    json.dump(res, open(os.path.join(args.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
