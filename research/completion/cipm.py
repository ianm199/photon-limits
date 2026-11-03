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
from chordal import Supernodal, max_step_cliques, positions  # noqa: E402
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
    def __init__(self, pr, sym, block=512, device="cpu", Epat=None):
        self.pr, self.sym, self.b = pr, sym, block
        self.dev = DevOps(pr, sym, block=block, device=device)
        Epat = Epat if Epat is not None else field_pattern(pr)
        self.split = self.dev.setup_split(Epat)
        P = sp.csr_matrix(Epat)
        P.sort_indices()
        self._Eind, self._Eptr = P.indices.copy(), P.indptr.copy()
        self._Epos = positions(sym, np.repeat(np.arange(pr.n), np.diff(P.indptr)), P.indices)
        self.Cd = sym.from_sparse(pr.C)
        self.F0d = sym.from_sparse(pr.F0)
        self.amap = AMap(pr, sym)
        self.Cnorm = float(np.linalg.norm(self.Cd))

    def max_step_X(self, d, dd):
        if self.dev.xp is np:
            return max_step_cliques(self.sym, d, dd)
        return self.dev.max_step_cliques(d, dd)

    # ---- operators on E' data ------------------------------------------------
    def A(self, d):
        return self.amap(d)

    def At(self, y):
        return self.amap.adjoint_data(y, self.sym)

    def as_sparse_E(self, d):
        """CSR on the pattern E (where S-like matrices live) from data on E'."""
        n = self.pr.n
        return sp.csr_matrix((d[self._Epos], self._Eind, self._Eptr), shape=(n, n))

    def ip(self, d1, d2):
        return float(np.real(np.vdot(d1, d2)))

    def max_step_S(self, Sd, Dd):
        """Largest alpha with S + alpha D PSD: dense below LANCZOS_MIN_N, else Lanczos on the
        pencil (D, S) with CHOLMOD solves."""
        n = self.pr.n
        S, D = self.as_sparse_E(Sd), self.as_sparse_E(Dd)
        if n < LANCZOS_MIN_N:
            try:
                return F.max_step_dense(np.linalg.cholesky(S.toarray()), D.toarray())
            except np.linalg.LinAlgError:
                return 0.0
        Dop = spla.LinearOperator((n, n), matvec=lambda v: D @ v, dtype=np.complex128)
        Sop = spla.LinearOperator((n, n), matvec=lambda v: S @ v, dtype=np.complex128)
        try:
            fS = cho_factor(S.tocsc(), lower=True, order="metis")
        except Exception:  # noqa: BLE001
            return 0.0
        Sinv = spla.LinearOperator((n, n), matvec=lambda v: fS.solve(v), dtype=np.complex128)
        lam = spla.eigsh(Dop, k=1, M=Sop, Minv=Sinv, which="SA", tol=1e-6, ncv=40, maxiter=5000,
                         return_eigenvectors=False)[0]
        lam = lam - 1e-6 * abs(lam)
        return np.inf if lam >= 0 else -1.0 / lam

    def start(self, xi, zeta):
        """X̂0 = xi T⁻¹T⁻ᴴ = xi Id⁻¹ (the dense solver's xi I; Id⁻¹ is its own maxdet
        completion because Id has pattern E) and S0 = zeta Id, as data on E'."""
        pr, sym, dev = self.pr, self.sym, self.dev
        Idd = sym.from_sparse(pr.Id)
        LI = dev.upload_chol(sym.cholesky(Idd))
        x = dev.xp.empty(len(sym.E.data), dtype=np.complex128)
        for j0 in range(0, pr.n, self.b):
            j1 = min(pr.n, j0 + self.b)
            dev.gather_cols(dev.chol_solve(LI, dev.eye_cols(j0, j1)), j0, j1, x)
        return xi * dev.down(dev.herm(x)), zeta * Idd


def solve(ipm, max_iter=150, tol=1e-9, ptol=1e-5, dstall=0.0, xi=1.0, zeta=1.0, log=None, tau=0.95,
          time_limit=None, on_iter=None, pinf_guard=0.0, refine=0, refine_rel=1e-3, refine_abs=3e-11, state=None):
    """x and S are data on E' (S is zero off E)."""
    pr, sym, dev = ipm.pr, ipm.sym, ipm.dev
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
    LS = LD = None                      # factors of the current iterate, from the last backoff checks
    for it in range(it0, max_iter):
        tm = Timer()
        PROGRESS["it"] = it
        t1 = time.time()
        Rp = pr.b - ipm.A(x)
        Rd = ipm.At(y) - S - ipm.Cd
        mu = ipm.ip(S, x) / n
        pobj = ipm.ip(ipm.Cd, x)
        dobj = float(pr.b @ y)
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = np.linalg.norm(Rd) / (1 + ipm.Cnorm)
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
        if LS is None:
            LS = dev.factor_S(S)
        tm.add("chol_S", t1)
        if LS is None:
            rec["stop"] = "lost_definiteness_S"
            emit()
            break
        t1 = time.time()
        if LD is None:
            LD = dev.factor_X(x)
        tm.add("inv_factor_X", t1)
        if LD is None:
            rec["stop"] = "lost_completability_X"
            emit()
            break
        t1 = time.time()
        AW = dev.schur(LD, LS)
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
            XRdW, _ = dev.pass_xgw(LD, LS, dev.make_G(Rd))
            base = -pr.b - ipm.A(XRdW)
            del XRdW
        else:
            base = -pr.b.copy()
        tm.add("pass_rhs", t1)
        t1 = time.time()
        dya = msolve(base)
        dSa = ipm.At(dya) + Rd
        hK1, Hc, Wd = dev.pass_predictor(LD, LS, dev.make_G(dSa))
        dXa = -x - hK1
        del hK1
        tm.add("pass_predictor", t1)
        t1 = time.time()
        ap = min(1.0, ipm.max_step_X(x, dXa))
        tm.add("step_X", t1)
        t1 = time.time()
        ad = min(1.0, ipm.max_step_S(S, dSa))
        tm.add("step_S", t1)
        mu_aff = ipm.ip(S + ad * dSa, x + ap * dXa) / n
        sigma = min(1.0, (mu_aff / mu) ** 3)
        del dXa
        t1 = time.time()
        rhs = sigma * mu * AW + base - ipm.A(Hc)
        dy = msolve(rhs)
        dS = ipm.At(dy) + Rd
        K, _ = dev.pass_xgw(LD, LS, dev.make_G(dS))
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
            dSr = ipm.At(ddy)
            dS = dS + dSr
            K, _ = dev.pass_xgw(LD, LS, dev.make_G(dSr))
            dX = dX - K
            defect = ipm.A(x + dX) - pr.b
            rec.setdefault("defect_refined", []).append(float(np.linalg.norm(defect) / (1 + np.linalg.norm(pr.b))))
            tm.add("refine", t1)
        del Wd
        t1 = time.time()
        ap = min(1.0, tau * ipm.max_step_X(x, dX))
        tm.add("step_X", t1)
        t1 = time.time()
        ad = min(1.0, tau * ipm.max_step_S(S, dS))
        tm.add("step_S", t1)
        t1 = time.time()
        LS = LD = None
        for _ in range(8):
            xn = sym.herm(x + ap * dX)
            LD = dev.factor_X(xn)
            if LD is not None:
                break
            ap *= 0.7
        for _ in range(8):
            Sn = S + ad * dS
            LS = dev.factor_S(Sn)
            if LS is not None:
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
        S = z["S"]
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
        np.savez(st, x=xs, S=Ss, y=ys_, it=its,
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
