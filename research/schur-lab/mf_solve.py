"""Inexact Newton solves for mf_cipm.py: PCG on the dense Schur matrix with M v products counted.

The lab builds M (dense) every iteration, as the dataset solver does, and replaces only its Cholesky and
back-solves with PCG. A PCG iteration is one M v; in the real matrix-free method that costs 2n sparse
solves (0.14 of building M, one thread; 0.09 per vector in a batch), so the run reports counts, not
seconds. Tolerances (absolute, on ||b - M dy||):

    ipm<eta>[,f<floor>]   tau = min(max(eta * pinf, floor) * (1 + ||b0||), 1e-3 ||b||)  for predictor and corrector
    rel<e>                tau = 10^-e ||b||
    refinement solves     tau = 1e-2 ||b||

where pinf is the relative primal infeasibility at the start of the iteration. A solve's residual
enters the next iterate's primal infeasibility one for one (A(x + dX) - b0 = rhs - M dy), so
eta * pinf keeps the infeasibility contracting; the solver's own refinement (cipm --refine) repairs
what remains against the exact operator.

Preconditioners (--mf-prec): direct (no PCG; the unmodified Cholesky), none, jacobi, nys<k>[q<q>]
(randomized Nystrom of the Jacobi-scaled M, top spectrum flattened), struct<r> (Jacobi remainder plus the
rank-r^2 structure of the late path, mf_struct.py), auto<r> (jacobi while gap > 0.5, then struct<r>).
"""
from __future__ import annotations

import json
import os
import time

import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla

import mf_lib as L
import mf_struct as S


def add_args(ap):
    ap.add_argument("--mf-prec", default="direct", help="direct | none | jacobi | nys<k>[q<q>] | struct<r> | auto<r>")
    ap.add_argument("--mf-rule", default="ipm0.1,f1e-8", help="ipm<eta>[,f<floor>] or rel<e>")
    ap.add_argument("--mf-cap", type=int, default=2000)
    ap.add_argument("--mf-tag", default="", help="free text copied into the report")
    ap.add_argument("--mf-recycle", type=int, default=0,
                    help="keep this many search directions of the predictor solve and deflate the corrector and refinement solves with them")


def parse_rule(s):
    parts = s.split(",")
    rule = dict(kind="ipm", eta=0.1, floor=L.FLOOR, rel=None)
    for p in parts:
        if p.startswith("ipm"):
            rule["eta"] = float(p[3:])
        elif p.startswith("f"):
            rule["floor"] = float(p[1:])
        elif p.startswith("rel"):
            rule.update(kind="rel", rel=10.0 ** -float(p[3:]))
    return rule


class MatrixFree:
    @classmethod
    def from_args(cls, a):
        if a.mf_prec == "direct":
            return None
        return cls(a.mf_prec, parse_rule(a.mf_rule), a.mf_cap, a.mf_tag, a.mf_recycle)

    def __init__(self, prec, rule, cap, tag="", recycle=0):
        self.prec, self.rule, self.cap, self.tag, self.recycle = prec, rule, cap, tag, recycle
        self.log = []
        self.totals = dict(mv=0, mv_batch=0, solves=0, capped=0, eigsh_mv=0, prec_cpu_s=0.0)

    # ---- per Newton step ---------------------------------------------------------------------
    def begin(self, it, M, ip, LD, LS, info, rec):
        self.it, self.M, self.info = it, M, info
        self.nb = 1.0 + float(np.linalg.norm(ip.pr.b))
        d = np.diag(M).copy()
        self.d = d
        self.cur = dict(it=it, gap=info["gap"], pinf=info["pinf"], solves=[], prec=None)
        self.Z = self.MZ = None
        t0 = time.process_time()
        Pinv, desc, mvb, em = self._build(M, d, ip, LD, LS, info)
        self.Pinv = Pinv
        self.cur["prec"] = dict(desc=desc, mv_batch=mvb, eigsh_mv=em, cpu_s=round(time.process_time() - t0, 3))
        self.totals["mv_batch"] += mvb
        self.totals["eigsh_mv"] += em
        self.totals["prec_cpu_s"] += time.process_time() - t0
        return self.msolve

    def _build(self, M, d, ip, LD, LS, info):
        p = self.prec
        if p == "none":
            return None, "none", 0, 0
        if p == "jacobi":
            return (lambda r: r / d), "jacobi", 0, 0
        if p.startswith("auto"):
            r = int(p[4:])
            p = "struct%d" % r if info["gap"] <= 0.5 else "jacobi"
            if p == "jacobi":
                return (lambda r_: r_ / d), "jacobi", 0, 0
        if p.startswith("nys"):
            body, q = (p[3:].split("q") + ["0"])[:2]
            k, q = int(body), int(q)
            sc = 1 / np.sqrt(d)
            U, lam, prods = L.nystrom(lambda Y: sc[:, None] * (M @ (sc[:, None] * Y)), M.shape[0], k, q=q)
            F = L.flatten_top(U, lam, k)
            return (lambda r: sc * F(sc * r)), f"nystrom k={k} q={q}", prods, 0
        if p.startswith("struct"):
            r = int(p[6:])
            dev, n = ip.dev, ip.pr.n
            cnt = [0, 0]

            def xmv(v):
                cnt[0] += 1
                return dev.xhat_solve(LD, np.ascontiguousarray(v.reshape(-1, 1)).astype(np.complex128))[:, 0]

            def wmv(v):
                cnt[1] += 1
                return dev.chol_solve(LS, np.ascontiguousarray(v.reshape(-1, 1)).astype(np.complex128))[:, 0]

            def top(op, k):
                lo = spla.LinearOperator((n, n), matvec=op, dtype=np.complex128)
                vals, vecs = spla.eigsh(lo, k=k, which="LA", tol=1e-8, ncv=min(n - 1, max(3 * k, 24)))
                o = np.argsort(-vals)
                return vals[o], vecs[:, o]

            lx, Qx = top(xmv, r)
            lw, Qw = top(wmv, r)
            G = S.gmatrix(ip.pr, Qx, Qw)
            w = (lx[:, None] * lw[None, :]).reshape(-1)
            st = S.Struct.__new__(S.Struct)
            st.Gr = np.concatenate([G.real, G.imag], axis=1)
            st.wr = np.concatenate([w, w])
            return st.precond(d), f"struct r={r}", 0, cnt[0] + cnt[1]
        raise ValueError(self.prec)

    # ---- one solve -----------------------------------------------------------------------------
    def msolve(self, b, kind="corr"):
        b = np.asarray(b, dtype=float)
        nbb = float(np.linalg.norm(b))
        rl = self.rule
        if kind == "ref":
            tau = 1e-2 * nbb
        elif rl["kind"] == "rel":
            tau = rl["rel"] * nbb
        else:
            tau = min(max(rl["eta"] * self.info["pinf"], rl["floor"]) * self.nb, 1e-3 * nbb)
        if nbb == 0.0:
            return np.zeros_like(b)
        if self.recycle:
            res = L.pcg_defl(self.M, b, self.Pinv, dict(t=tau), cap=self.cap, Z=self.Z, MZ=self.MZ,
                             keep=self.recycle if kind == "pred" else 0)
            if kind == "pred" and "P" in res:
                self.Z, self.MZ = res["P"], res["MP"]
        else:
            res = L.pcg(self.M, b, self.Pinv, dict(t=tau), cap=self.cap)
        k = res["iters"]["t"]
        reached = k is not None
        self.cur["solves"].append(dict(kind=kind, iters=res["k"], reached=reached, tau_rel=tau / nbb,
                                       true_rel=res["true_final"] / nbb))
        self.totals["mv"] += res["k"]
        self.totals["solves"] += 1
        self.totals["capped"] += 0 if reached else 1
        return res["x"]

    def end(self, rec):
        rec["mf"] = self.cur
        self.log.append(self.cur)

    def finish(self, out):
        t = self.totals
        rep = dict(prec=self.prec, rule=self.rule, cap=self.cap, tag=self.tag, totals=t, iters=self.log)
        name = "mf_report.json"
        old = []
        p = os.path.join(out, name)
        if os.path.exists(p):
            old = json.load(open(p)).get("iters", [])
        rep["iters"] = old + self.log
        # totals across chunks
        tot = dict(mv=0, mv_batch=0, solves=0, capped=0, eigsh_mv=0)
        for it in rep["iters"]:
            tot["mv"] += sum(s["iters"] for s in it["solves"])
            tot["solves"] += len(it["solves"])
            tot["capped"] += sum(0 if s["reached"] else 1 for s in it["solves"])
            tot["mv_batch"] += it["prec"]["mv_batch"]
            tot["eigsh_mv"] += it["prec"]["eigsh_mv"]
        rep["totals"] = tot
        json.dump(rep, open(p, "w"), indent=1)
