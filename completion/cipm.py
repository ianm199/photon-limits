"""Completion interior-point method for the LDOS SDP in design-field coordinates.

The HKM method of ipm/ldos_ipm.py and archive/sparse-ipm/sparse_ipm.py, with the primal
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

  completion/run.sh completion/cipm.py --inst instances/field/field-L0p5-imchi2.json \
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
sys.path.insert(0, os.path.join(HERE, "..", "ipm"))

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402
from sksparse.cholmod import cho_factor  # noqa: E402

import field as F  # noqa: E402
from chordal import Supernodal, max_step_cliques, positions  # noqa: E402
from amap import AMap  # noqa: E402
from devops import DevOps  # noqa: E402
from ldos_ipm import centering, step_fraction  # noqa: E402

LANCZOS_MIN_N = 2500


def field_pattern(pr):
    """Pattern E of every constraint, C and S in field coordinates."""
    n = pr.n
    Ub = sp.csr_matrix(pr.U, dtype=float, copy=True)
    Ub.data[:] = 1.0
    Pb = sp.csr_matrix(pr.P, dtype=float, copy=True)
    Pb.data[:] = 1.0
    Vb = ((Ub + Pb) != 0).astype(float)
    P = Ub.T @ Vb + Vb.T @ Ub + Ub.T @ Ub
    F0 = sp.csr_matrix((np.ones(pr.F0.nnz), pr.F0.indices, pr.F0.indptr), shape=pr.F0.shape)
    P = P + F0 + sp.identity(n)
    if not getattr(pr, "plain", True):
        P = P + (abs(pr.Id) != 0).astype(float)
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
        if getattr(self.dev, "_cbuckets", None) is not None:
            return self.dev.max_step_cliques_batched(d, dd)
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

    def max_step_S(self, Sd, Dd, LS=None):
        """Largest alpha with S + alpha D PSD: dense below LANCZOS_MIN_N, else Lanczos on the
        pencil (D, S): with the device factor LS of S when batched solves are on, else with
        CHOLMOD solves."""
        n = self.pr.n
        if n >= LANCZOS_MIN_N and LS is not None and self.dev.device_lanczos:
            return self.dev.max_step_S_lanczos(LS, Dd)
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


def solve(ipm, max_iter=150, tol=1e-9, ptol=1e-5, dstall=0.0, xi=1.0, zeta=1.0, log=None,
          time_limit=None, on_iter=None, pinf_guard=0.0, refine=0, refine_rel=1e-3, refine_abs=3e-11, state=None):
    """x and S are data on E' (S is zero off E). `ipm` is one CompletionIPM, or a list of them
    for a block-diagonal problem (completion/mirror.py): the blocks share y and the Schur
    matrix, and x, S and every direction are lists with one entry per block."""
    multi = isinstance(ipm, (list, tuple))
    ips = list(ipm) if multi else [ipm]
    pr0 = ips[0].pr
    n = sum(ip.pr.n for ip in ips)
    m, bvec = pr0.m, pr0.b
    nb = len(ips)
    rng = range(nb)

    def tot(vals):                       # sum over blocks; one block returns its value as is
        return vals[0] if nb == 1 else sum(vals[1:], vals[0])

    def A(xs):
        return tot([ips[i].A(xs[i]) for i in rng])

    def At(yv):
        return [ip.At(yv) for ip in ips]

    def ip_(as_, bs):
        return tot([ips[i].ip(as_[i], bs[i]) for i in rng])

    def nrm(ds):
        if nb == 1:
            return np.linalg.norm(ds[0])
        return float(np.sqrt(sum(np.linalg.norm(d) ** 2 for d in ds)))

    Cd = [ip.Cd for ip in ips]
    Cnorm = ips[0].Cnorm if nb == 1 else nrm(Cd)
    if state is None:
        st = [ip.start(xi, zeta) for ip in ips]
        x, S = [t[0] for t in st], [t[1] for t in st]
        y = np.zeros(m)
        it0, best, pmin = 0, None, None
    else:
        x, S, y, it0, best, pmin = state
        if not multi:
            x, S = [x], [S]
    t0 = time.time()
    hist = []
    out = dict(state=None)
    stall = 0
    LS = LD = None                      # factors of the current iterate, from the last backoff checks

    def pack(v):
        return v if multi else v[0]

    for it in range(it0, max_iter):
        tm = Timer()
        PROGRESS["it"] = it
        t1 = time.time()
        Rp = bvec - A(x)
        Rd = [a - s_ - c for a, s_, c in zip(At(y), S, Cd)]
        mu = ip_(S, x) / n
        pobj = ip_(Cd, x)
        dobj = float(bvec @ y)
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(bvec))
        dinf = nrm(Rd) / (1 + Cnorm)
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
            out["state"] = (pack(x), pack(S), y, it, best, pmin)
            rec["stop"] = "time_limit"
            emit()
            break
        t1 = time.time()
        if LS is None:
            LS = [ips[i].dev.factor_S(S[i]) for i in rng]
        tm.add("chol_S", t1)
        if any(L_ is None for L_ in LS):
            rec["stop"] = "lost_definiteness_S"
            emit()
            break
        t1 = time.time()
        if LD is None:
            LD = [ips[i].dev.factor_X(x[i]) for i in rng]
        tm.add("inv_factor_X", t1)
        if any(L_ is None for L_ in LD):
            rec["stop"] = "lost_completability_X"
            emit()
            break
        t1 = time.time()
        dev0 = ips[0].dev
        if dev0.ooc is not None:
            AW = dev0.schur_ooc(dev0.ooc, LD[0], LS[0], peers=[(ips[i].dev, LD[i], LS[i]) for i in range(1, nb)])
        else:
            AW = dev0.schur(LD[0], LS[0])
            for i in range(1, nb):
                AW = AW + ips[i].dev.schur(LD[i], LS[i], into=dev0)
        tm.add("schur_build", t1)
        t1 = time.time()
        reg = dev0.factor_schur()
        dev0.sync()
        tm.add("chol_schur", t1)
        if reg is None:
            rec["stop"] = "schur_not_pd"
            emit()
            break
        rec["schur_reg"] = reg
        if dev0.ooc is not None:
            rec["ooc"] = dev0.ooc.stats
        msolve = dev0.msolve

        def pass_xgw(G):
            return [ips[i].dev.pass_xgw(LD[i], LS[i], ips[i].dev.make_G(G[i]))[0] for i in rng]

        t1 = time.time()
        if dinf > 1e-12:
            base = -bvec - A(pass_xgw(Rd))
        else:
            base = -bvec.copy()
        tm.add("pass_rhs", t1)
        t1 = time.time()
        dya = msolve(base)
        dSa = [a + r for a, r in zip(At(dya), Rd)]
        pp = [ips[i].dev.pass_predictor(LD[i], LS[i], ips[i].dev.make_G(dSa[i])) for i in rng]
        dXa = [-x[i] - pp[i][0] for i in rng]
        Hc = [t[1] for t in pp]
        Wd = [t[2] for t in pp]
        del pp
        tm.add("pass_predictor", t1)
        t1 = time.time()
        ap = min(1.0, min(ips[i].max_step_X(x[i], dXa[i]) for i in rng))
        tm.add("step_X", t1)
        t1 = time.time()
        ad = min(1.0, min(ips[i].max_step_S(S[i], dSa[i], LS[i]) for i in rng))
        tm.add("step_S", t1)
        mu_aff = ip_([S[i] + ad * dSa[i] for i in rng], [x[i] + ap * dXa[i] for i in rng]) / n
        sigma = centering(mu_aff, mu, ap, ad)
        del dXa
        t1 = time.time()
        rhs = sigma * mu * AW + base - A(Hc)
        dy = msolve(rhs)
        dS = [a + r for a, r in zip(At(dy), Rd)]
        K = pass_xgw(dS)
        dX = [sigma * mu * Wd[i] - x[i] - K[i] - Hc[i] for i in rng]
        del K, Hc
        tm.add("pass_corrector", t1)
        defect = A([x[i] + dX[i] for i in rng]) - bvec      # A(dX) - Rp = rhs - Op(dy)
        rec["defect"] = float(np.linalg.norm(defect) / (1 + np.linalg.norm(bvec)))
        for _r in range(refine):
            cur = rec["defect_refined"][-1] if _r else rec["defect"]
            if cur <= max(refine_rel * pinf, refine_abs):
                break
            if _r and cur > 0.1 * (rec["defect_refined"][-2] if _r > 1 else rec["defect"]):
                break                                   # at the rounding floor
            t1 = time.time()
            ddy = msolve(defect)
            dy = dy + ddy
            dSr = At(ddy)
            dS = [dS[i] + dSr[i] for i in rng]
            K = pass_xgw(dSr)
            dX = [dX[i] - K[i] for i in rng]
            defect = A([x[i] + dX[i] for i in rng]) - bvec
            rec.setdefault("defect_refined", []).append(float(np.linalg.norm(defect) / (1 + np.linalg.norm(bvec))))
            tm.add("refine", t1)
        del Wd
        t1 = time.time()
        frac = step_fraction(hist[-2] if len(hist) > 1 else None)
        ap = min(1.0, frac * min(ips[i].max_step_X(x[i], dX[i]) for i in rng))
        tm.add("step_X", t1)
        t1 = time.time()
        ad = min(1.0, frac * min(ips[i].max_step_S(S[i], dS[i], LS[i]) for i in rng))
        tm.add("step_S", t1)
        t1 = time.time()
        LS = LD = None
        for _ in range(8):
            xn = [ips[i].sym.herm(x[i] + ap * dX[i]) for i in rng]
            LD = [ips[i].dev.factor_X(xn[i]) for i in rng]
            if all(L_ is not None for L_ in LD):
                break
            ap *= 0.7
        for _ in range(8):
            Sn = [S[i] + ad * dS[i] for i in rng]
            LS = [ips[i].dev.factor_S(Sn[i]) for i in rng]
            if all(L_ is not None for L_ in LS):
                break
            ad *= 0.7
        if any(L_ is None for L_ in LD):
            LD = None
        if any(L_ is None for L_ in LS):
            LS = None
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
    return pack(x), y, pack(S), hist, out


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
    ap.add_argument("--block", type=int, default=512)
    ap.add_argument("--device", choices=["cpu", "gpu"], default="cpu", help="where the block solves, Schur build and passes run")
    ap.add_argument("--order", default="metis")
    ap.add_argument("--relax", default="cholmod", help="supernode amalgamation rule: cholmod, wide, or none")
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--lanczos-min-n", type=int, default=LANCZOS_MIN_N)
    ap.add_argument("--batch-solves", action="store_true",
                    help="batch the small supernodes of each elimination-tree level in the block solves (fewer GPU launches)")
    ap.add_argument("--batch-factors", action="store_true",
                    help="with --batch-solves: the inverse factor of X̂ through the batch buckets (pays only where launches cost more than fp64)")
    ap.add_argument("--device-lanczos", action="store_true",
                    help="dual step length by Lanczos with the device factor of S instead of CHOLMOD on the host")
    ap.add_argument("--inplace-schur", action="store_true",
                    help="GPU: factor the Schur matrix in place with cuSOLVER (no copy; needed when it is over a third of the card)")
    ap.add_argument("--schur-ooc", action="store_true",
                    help="hold the Schur matrix in host memory as tiles of --block columns (completion/ooc_cholesky.py): "
                         "the build writes column slabs to the host, the Cholesky and solves stream panels")
    ap.add_argument("--ooc-device-gb", type=float, default=60.0, help="with --schur-ooc: device bytes for the factorization")
    ap.add_argument("--ooc-cache-gb", type=float, default=0.0,
                    help="with --schur-ooc: device bytes of factor panels kept for the solves, beyond the last super-panel")
    ap.add_argument("--ooc-chunk-rows", type=int, default=8192, help="with --schur-ooc: rows per streamed left-panel chunk")
    ap.add_argument("--ooc-solve", choices=["device", "hybrid"], default="device",
                    help="with --schur-ooc: panels not on the device stream to it (device) or are applied by the host BLAS (hybrid)")
    ap.add_argument("--mirror", action=argparse.BooleanOptionalAction, default=None,
                    help="solve the even/odd blocks (completion/mirror.py); default: on exactly when the instance "
                         "is mirror-symmetric (builder --source-row axis, odd L_cells)")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    globals()["LANCZOS_MIN_N"] = args.lanczos_min_n
    meta, U, r = F.load(args.inst)
    nz = meta["normalization"]
    Nfull = meta["N"]
    t0 = time.time()
    relax = None if args.relax == "none" else args.relax
    symmetric = bool(meta.get("mirror_symmetric", meta["L_cells"] % 2 == 1))
    if args.mirror and not symmetric:
        raise SystemExit(f"--mirror needs a mirror-symmetric instance; {meta['name']} has source row "
                         f"{meta.get('source_row', 'offset')!r} (rebuild with builder --source-row axis)")
    args.mirror = symmetric if args.mirror is None else args.mirror
    if args.mirror:
        from mirror import Mirror
        mi = Mirror(meta, U, r, args.eps)
        probs, expand = mi.blocks, mi.expand
    else:
        probs, expand = [F.FieldProblem(meta, U, r, args.eps)], (lambda v: v)
    syms = [Supernodal(field_pattern(p_), order=args.order, relax=relax) for p_ in probs]
    blocks = [dict(n=p_.n, N=p_.N, supernodes=sy.ns, nnz_lower_Eprime=sy.nnz_lower, nnz_full_Eprime=len(sy.E.data),
                   per_row=round(sy.nnz_lower / p_.n, 1), max_clique=sy.max_clique) for p_, sy in zip(probs, syms)]
    info = dict(blocks[0], symbolic_s=round(time.time() - t0, 2), argv=list(argv) if argv is not None else sys.argv[1:],
                source_row=meta.get("source_row", "axis" if symmetric else "offset"), mirror_mode=bool(args.mirror))
    if args.mirror:
        info.update(n=sum(b_["n"] for b_ in blocks), N=Nfull, mirror=dict(blocks=blocks, asym_U=mi.asym_U, asym_r=mi.asym_r))
    print(json.dumps(info), flush=True)
    ipms = [CompletionIPM(p_, sy, block=args.block, device=args.device) for p_, sy in zip(probs, syms)]
    if args.inplace_schur:
        for ip_ in ipms:
            ip_.dev.inplace_schur = True
    if args.schur_ooc:
        import ooc_cholesky as oc
        t1 = time.time()
        ipms[0].dev.ooc = oc.TiledSPD(oc.schur_bounds(probs[0].N, args.block), backend=args.device,
                                      device_gb=args.ooc_device_gb, cache_gb=args.ooc_cache_gb,
                                      chunk_rows=args.ooc_chunk_rows, solve=args.ooc_solve)
        info["ooc"] = dict(tiles=ipms[0].dev.ooc.p, host_gb=round(ipms[0].dev.ooc.host_bytes() / 1e9, 3),
                           alloc_s=round(time.time() - t1, 2))
    if args.batch_solves:
        info["batch"] = [ip_.dev.use_batched_solves() | ip_.dev.use_batched_cliques() for ip_ in ipms]
    for ip_ in ipms:
        ip_.dev.batch_factors = args.batch_factors and args.batch_solves
        ip_.dev.device_lanczos = args.device_lanczos
    ipm = ipms if args.mirror else ipms[0]
    pr = probs[0]
    st = os.path.join(args.out, "state.npz")
    state = None
    if args.resume:
        z = np.load(st, allow_pickle=True)
        best = (float(z["best_dobj"]), z["best_y"], int(z["best_it"])) if z["best_it"] >= 0 else None
        pmin = float(z["pmin"]) if z["pmin"] >= 0 else None
        if args.mirror:
            xs_, Ss_ = [z[f"x{i}"] for i in range(len(ipms))], [z[f"S{i}"] for i in range(len(ipms))]
        else:
            xs_, Ss_ = z["x"], z["S"]
        state = (xs_, Ss_, z["y"], int(z["it"]), best, pmin)

    def full_sdpa(v):
        return F.sdpa_y(expand(v), Nfull, nz)

    def save_y(it, y, best):
        np.save(os.path.join(args.out, "y_last.npy"), full_sdpa(y))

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
                                   xi=args.x0, zeta=args.s0, log=log, time_limit=args.time_limit,
                                   on_iter=save_y, pinf_guard=args.pinf_guard, refine=args.refine,
                                   refine_rel=args.refine_rel, refine_abs=args.refine_abs, state=state)
    if out["state"] is not None:
        xs, Ss, ys_, its, best, pmin = out["state"]
        arrs = ({f"x{i}": v for i, v in enumerate(xs)} | {f"S{i}": v for i, v in enumerate(Ss)}) if args.mirror \
            else dict(x=xs, S=Ss)
        np.savez(st, y=ys_, it=its, best_dobj=best[0] if best else 0.0, best_y=best[1] if best else np.zeros(1),
                 best_it=best[2] if best else -1, pmin=pmin if pmin is not None else -1.0, **arrs)
    np.save(os.path.join(args.out, "y.npy"), full_sdpa(y))
    best = out["best"]
    if best is not None:
        np.save(os.path.join(args.out, "y_best.npy"), full_sdpa(best[1]))
    sc = meta["sense"]
    xl = x if args.mirror else [x]
    pobj0 = sum(ip_.ip(ip_.F0d, xv) for ip_, xv in zip(ipms, xl))
    res = dict(info, iters=hist[-1]["it"] + 1, wall_s=round(time.time() - t0, 1), final=hist[-1],
               eta_dual_raw=sc["offset"] + sc["scale"] * y[-1],
               eta_best_raw=(sc["offset"] + sc["scale"] * best[1][-1]) if best else None,
               best_it=best[2] if best else None,
               eta_primal=sc["offset"] + sc["scale"] * pobj0,
               y_sha256=hashlib.sha256(open(os.path.join(args.out, "y.npy"), "rb").read()).hexdigest(),
               done=out["state"] is None)
    hb.set()
    json.dump(res, open(os.path.join(args.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
