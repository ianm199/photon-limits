"""Capture hook for research/schur-lab/cipm_trace.py.

At selected iterations the hook writes the whole Newton system to
data/<tag>/it<NNNN>/ (layout in README.md). It never changes a value the solver uses.

Selection: the iterations of --save-its, the first iteration (from 1 on; the starting point
has gap 0) whose relative gap is below each threshold of --save-gaps, and the last iteration
that built a Schur matrix (final).
Selection state lives in saver.json, so --resume chunks continue the same schedule.
"""

from __future__ import annotations

import hashlib
import json
import os
import time

import numpy as np


def pack_blocks(blocks):
    shapes = np.array([b.shape for b in blocks], dtype=np.int64).reshape(len(blocks), 2)
    flat = np.concatenate([np.ascontiguousarray(b).ravel() for b in blocks]) if len(blocks) else np.zeros(0, complex)
    return flat, shapes


def unpack_blocks(flat, shapes):
    out, o = [], 0
    for r, c in shapes:
        out.append(flat[o:o + r * c].reshape(r, c))
        o += r * c
    return out


def _json(v):
    if isinstance(v, dict):
        return {k: _json(w) for k, w in v.items()}
    if isinstance(v, (list, tuple)):
        return [_json(w) for w in v]
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    return v


class Capture:
    def __init__(self, out, ipm, inst, meta, gaps, its=(1,), dense=False, relax="cholmod"):
        self.out, self.ipm, self.dense = out, ipm, dense
        self.gaps, self.its = list(gaps), list(its)
        self.sj = os.path.join(out, "saver.json")
        if os.path.exists(self.sj):
            self.st = json.load(open(self.sj))
        else:
            self.st = dict(crossed=[], saved={}, final_it=None)
        self.cur = self.last = None
        self.write_s = 0.0
        self._geometry(inst, meta, relax)

    def _geometry(self, inst, meta, relax):
        pr, sym = self.ipm.pr, self.ipm.sym
        N = pr.N
        d = os.path.dirname(os.path.abspath(inst))
        xy = np.fromfile(os.path.join(d, meta["files"]["xy"]["file"]), dtype="<i8").reshape(N, 2)
        con_pixel = np.concatenate([np.arange(N), np.arange(N), [-1]])
        con_part = np.concatenate([np.zeros(N, np.int8), np.ones(N, np.int8), [2]]).astype(np.int8)
        np.savez(os.path.join(self.out, "geometry.npz"), xy=xy, con_pixel=con_pixel, con_part=con_part,
                 perm=sym.perm, N=N, n=pr.n, L_cells=meta["L_cells"])
        info = dict(instance=os.path.relpath(os.path.abspath(inst)), instance_sha256=hashlib.sha256(open(inst, "rb").read()).hexdigest(),
                    N=N, n=pr.n, m=pr.m, relax=relax, block=self.ipm.b,
                    supernodes=sym.ns, perm_sha256=hashlib.sha256(np.ascontiguousarray(sym.perm).tobytes()).hexdigest(),
                    constraint_order="rows 0..N-1: Re part of pixel k; N..2N-1: Im part of pixel k; 2N: t (normalization)")
        json.dump(info, open(os.path.join(self.out, "run.json"), "w"), indent=1)

    # ---- solver callbacks ---------------------------------------------------------
    def schur(self, it, rec, M, LD, LS, x, S, y):
        roles = []
        if it in self.its:
            roles.append(f"it={it}")
        for g in self.gaps:
            if it >= 1 and g not in self.st["crossed"] and rec["gap"] < g:
                self.st["crossed"].append(g)
                roles.append(f"gap<{g:g}")
        self.cur = dict(it=it, roles=roles, M=M, LD=LD[0], LS=LS[0], x=x, S=S, y=np.array(y, copy=True),
                        top={k: rec[k] for k in ("pobj", "dobj", "pinf", "dinf", "gap", "mu", "wall")})

    def pred(self, rhs, dy):
        self.cur.update(rhs_pred=np.array(rhs, copy=True), dy_pred=np.array(dy, copy=True))

    def corr(self, rhs, dy, sigma, AW):
        self.cur.update(rhs=np.array(rhs, copy=True), dy=np.array(dy, copy=True), sigma=float(sigma), AW=np.array(AW, copy=True))

    def end(self, rec, dy):
        c = self.cur
        c["dy_final"] = np.array(dy, copy=True)
        c["rec"] = _json({k: v for k, v in rec.items()})
        if c["roles"]:
            self._write(c)
        self.last = c
        self.cur = None

    def finish(self, stop):
        c = self.last
        if c is None or stop == "time_limit":
            return
        key = str(c["it"])
        if key not in self.st["saved"]:
            c["roles"] = []
            self._write(c)
        if "final" not in self.st["saved"][key]:
            self.st["saved"][key].append("final")
        self.st["final_it"] = c["it"]
        self._meta(c, self.st["saved"][key])
        json.dump(self.st, open(self.sj, "w"), indent=1)

    # ---- writing ------------------------------------------------------------------
    def _meta(self, c, roles):
        d = os.path.join(self.out, f"it{c['it']:04d}")
        rec = c["rec"]
        meta = dict(it=c["it"], roles=roles, N=self.ipm.pr.N, n=self.ipm.pr.n, sigma=c["sigma"],
                    top=c["top"], schur_reg=rec.get("schur_reg"), defect=rec.get("defect"),
                    defect_refined=rec.get("defect_refined"), ap=rec.get("ap"), ad=rec.get("ad"),
                    phase_s=rec.get("phase_s"), iter_s=rec.get("iter_s"),
                    files=sorted(os.listdir(d)))
        json.dump(meta, open(os.path.join(d, "meta.json"), "w"), indent=1)

    def _write(self, c):
        t0 = time.time()
        it = c["it"]
        d = os.path.join(self.out, f"it{it:04d}")
        os.makedirs(d, exist_ok=True)
        np.save(os.path.join(d, "M.npy"), c["M"])
        np.savez(os.path.join(d, "vecs.npz"), y=c["y"], rhs_pred=c["rhs_pred"], dy_pred=c["dy_pred"], rhs=c["rhs"], dy=c["dy"],
                 dy_final=c["dy_final"], AW=c["AW"])
        LDb, D = c["LD"]
        fl_d, sh_d = pack_blocks(LDb)
        fl_s, sh_s = pack_blocks(c["LS"])
        np.savez(os.path.join(d, "state.npz"), x=c["x"], S=c["S"], LD_flat=fl_d, LD_shapes=sh_d, D=D, LS_flat=fl_s, LS_shapes=sh_s)
        if self.dense:
            dev, n = self.ipm.dev, self.ipm.pr.n
            I = dev.eye_cols(0, n)
            np.savez(os.path.join(d, "dense.npz"), Xhat=dev.xhat_solve(c["LD"], I), W=dev.chol_solve(c["LS"], dev.eye_cols(0, n)))
        roles = self.st["saved"].get(str(it), []) + [r for r in c["roles"] if r not in self.st["saved"].get(str(it), [])]
        self.st["saved"][str(it)] = roles
        self._meta(c, roles)
        json.dump(self.st, open(self.sj, "w"), indent=1)
        self.write_s += time.time() - t0
