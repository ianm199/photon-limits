#!/usr/bin/env python3
"""GCD calibration runner: dolphindes generalized constraint descent on the 2504.10469 Fig. 2a
LDOS setup with a per-phase time split, a wall-time stop and the variants of docs/gcd-calibration.md.

Uses dolphindes (MIT License, Copyright (c) 2025 DolphinDes contributors;
github.com/physical-design-bounds/dolphindes, git 759ef85ab2a29c628a4481619f7b52aff583a50f).
Setup as in gcd/gcd_run.py. Every GCD iteration writes one trace line with eta, wall seconds,
peak RSS and the exclusive seconds spent so far in each phase:
  factor     CHOLMOD numeric factorization of A(lambda) (including feasibility tests)
  solve      CHOLMOD triangular solves (x*, Hessian columns, penalty vectors, eigsh shift-invert)
  assemble   A(lambda) assembly from the per-constraint matrices
  allA       A_k v products for the Hessian and penalty gradients
  eigsh      ARPACK work in the smallest-eigenvalue search, excluding its solves
  constr     adding and merging constraints (Gram-Schmidt, new A_k, assembly-map rebuild)
  other      everything else (Python glue, dense k x k algebra)

Usage: calib_run.py L IMCHI OUTDIR [--max-c K] [--max-iter N] [--tol T] [--period P]
                    [--time-limit S] [--eps E] [--init-d FILE] [--variant NAME ...] [--cprofile]
Stops when the GCD value improves by less than T (relative) over P iterations, after N
iterations, or at the first iteration boundary past S seconds. Writes trace.jsonl, result.json,
d.npy (d_j = sum_k lags_k P_k[j, j]) and ei_design.npy; checkpoints d_<tag>.npy + ckpt_<tag>.json.
"""
import argparse, json, os, resource, sys, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

ap = argparse.ArgumentParser()
ap.add_argument("L", type=float); ap.add_argument("imchi", type=float); ap.add_argument("out")
ap.add_argument("--max-c", type=int, default=10)
ap.add_argument("--max-iter", type=int, default=1000)
ap.add_argument("--tol", type=float, default=1e-4)
ap.add_argument("--period", type=int, default=5)
ap.add_argument("--time-limit", type=float, default=float("inf"))
ap.add_argument("--eps", type=float, default=0.0)
ap.add_argument("--init-d")
ap.add_argument("--variant", action="append", default=[])
ap.add_argument("--cprofile", action="store_true")
ap.add_argument("--ckpt-s", type=float, default=600)
args = ap.parse_args()
L, imchi, out = args.L, args.imchi, args.out
os.makedirs(out, exist_ok=True)
np.random.seed(int(os.environ.get("SEED", "0")))  # dolphindes draws its starting multipliers at random
T0 = T_GCD = time.time()
tr = open(os.path.join(out, "trace.jsonl"), "a", buffering=1)
rss_gb = lambda: round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 3)

PH = {k: 0.0 for k in ("factor", "solve", "assemble", "allA", "eigsh", "constr")}
NCALL = {k: 0 for k in PH}
_stack = []  # [phase, start, child_seconds]

def timed(phase, fn):
    def w(*a, **kw):
        _stack.append([phase, time.perf_counter(), 0.0])
        try:
            return fn(*a, **kw)
        finally:
            ph, t, child = _stack.pop()
            dt = time.perf_counter() - t
            PH[ph] += dt - child; NCALL[ph] += 1
            if _stack:
                _stack[-1][2] += dt
    return w

def phases():
    wall = time.time() - T_GCD
    d = {k: round(v, 2) for k, v in PH.items()}
    d["other"] = round(wall - sum(PH.values()), 2)
    return d

def trace(**kw):
    kw.update(wall=round(time.time() - T0, 2), rss_gb=rss_gb())
    tr.write(json.dumps(kw) + "\n")

from dolphindes import photonics, geometry
from dolphindes.cvxopt import gcd, qcqp, _base_qcqp
from dolphindes.maxwell import maxwell_fdfd



def _GaaInv_perimeter(self, A_mask, chigrid=None):
    """dolphindes TM_FDFD.get_GaaInv (maxwell_fdfd.py at 759ef85, MIT License,
    Copyright (c) 2025 DolphinDes contributors) with A^-1 B solved only for the nonzero columns
    of B, as in gcd/gcd_run.py."""
    M = self._assemble_M(chigrid)
    flat_A_mask = A_mask.flatten()
    designInd = np.nonzero(flat_A_mask)[0]
    backgroundInd = np.nonzero(~flat_A_mask)[0]
    A = (M[:, backgroundInd])[backgroundInd, :]
    B = sp.csc_array((M[:, designInd])[backgroundInd, :])
    C = (M[:, backgroundInd])[designInd, :]
    D = (M[designInd, :])[:, designInd]
    cols = np.nonzero(np.diff(B.indptr))[0]
    lu = spla.splu(sp.csc_matrix(A))
    X = lu.solve(B[:, cols].toarray())
    CXd = (C @ X)
    nzr = np.nonzero(np.any(CXd != 0, axis=1))[0]
    blk = CXd[nzr, :]
    ii, jj = np.meshgrid(nzr, cols, indexing="ij")
    CA = sp.csc_array((blk.ravel(), (ii.ravel(), jj.ravel())), shape=(len(designInd), len(designInd)))
    Gfac = self.MU_0 / self.k**2
    return (D - CA) * Gfac, M


maxwell_fdfd.TM_FDFD.get_GaaInv = _GaaInv_perimeter
chi = complex(5.0, imchi); omega = 2 * np.pi; dl = 1 / 40
Npmlsep = int(0.5 / dl); Npmlx = Npmly = int(0.5 / dl); Mx = My = int(round(L / dl)); Dx = int(round(0.2 / dl))
Nx, Ny = Npmlx * 2 + Npmlsep * 2 + Dx + Mx, Npmly * 2 + Npmlsep * 2 + My
cx, cy = Npmlx + Npmlsep, Ny // 2
ji = np.zeros((Nx, Ny), complex); ji[cx, cy] = 1 / dl / dl
mask = np.zeros((Nx, Ny), bool); mask[cx + Dx: cx + Dx + Mx, Npmly + Npmlsep: Npmly + Npmlsep + My] = True
geo = geometry.CartesianFDFDGeometry(Nx=Nx, Ny=Ny, Npmlx=Npmlx, Npmly=Npmly, dx=dl, dy=dl)
p = photonics.Photonics_TM_FDFD(omega=omega, geometry=geo, chi=chi, des_mask=mask, ji=ji,
                                chi_background=np.zeros((Nx, Ny), complex), sparseQCQP=True)
ei = p.get_ei(ji, update=True)
VAC = float(-np.sum(0.5 * np.real(ji.conj() * ei) * dl * dl))
n = int(mask.sum())
EPS = args.eps
A0 = sp.csc_array((n, n), dtype=complex) if EPS == 0 else (-EPS) * sp.eye_array(n, dtype=complex, format="csc")
p.set_objective(s0=-(1 / 4) * 1j * omega * ei[p.des_mask].conj(), A0=A0, c0=VAC, denseToSparse=True)
if args.init_d:
    d0 = np.load(args.init_d)
    _orig = p._build_projector_list
    p._build_projector_list = lambda nd, Pd, phase=None: _orig(nd, Pd, phase) + [sp.diags_array(d0 / np.max(np.abs(d0)), format="csc").astype(complex)]
np.save(os.path.join(out, "ei_design.npy"), ei[p.des_mask])
trace(phase="setup_start", n_px=n, grid=[Nx, Ny], vac=VAC, eps=EPS, init_d=args.init_d, max_c=args.max_c, variant=args.variant)
p.setup_QCQP(Pdiags="global", verbose=1)
Q = p.QCQP
# Memory cap for dolphindes' dense (nnz x k) assembly map; past it A(lambda) is summed matrix by matrix.
Q._assembly_map_max_bytes = int(float(os.environ.get("ASSEMBLY_MAP_GB", "0.5")) * 1024**3)
trace(phase="setup_done", nnz_A1=int(Q.A1.nnz), nnz_A2=int(Q.A2.nnz))

import variants  # noqa: E402  (gcd/variants.py, applied after the QCQP exists)
variants.apply(args.variant, Q, gcd, trace, p.des_mask)
S = qcqp.SparseSharedProjQCQP
S._factorize = timed("factor", S._factorize)
S._Acho_solve = timed("solve", S._Acho_solve)
S._get_total_A = timed("assemble", S._get_total_A)
S._allA_at_v = timed("allA", S._allA_at_v)
S._get_PSD_penalty = timed("eigsh", S._get_PSD_penalty)
S.add_constraints = timed("constr", S.add_constraints)
S.merge_lead_constraints = timed("constr", S.merge_lead_constraints)
for k in PH: PH[k] = 0.0
T_GCD = time.time()


def save_d(tag):
    Pdata = np.asarray(Q.Proj.get_Pdata_column_stack()); lags = np.asarray(Q.current_lags, dtype=float)
    d = Pdata @ lags[:Pdata.shape[1]]
    np.save(os.path.join(out, f"d_{tag}.npy" if tag else "d.npy"), d)
    json.dump(dict(tag=tag, current_dual=float(Q.current_dual), eta=float(Q.current_dual) / VAC, vac=VAC,
                   wall=round(time.time() - T0, 1)), open(os.path.join(out, f"ckpt_{tag}.json"), "w"))


class Stop(Exception):
    pass


CK = {"t": time.time()}
BEST = {"val": np.inf, "it": None, "d": None}
HIST = []
_print = print


def gcd_print(*a, **kw):
    """Takes dolphindes' per-iteration print as the iteration boundary: trace, checkpoint, stop."""
    line = " ".join(str(x) for x in a)
    _print(line, **kw)
    if "GCD iteration #" not in line:
        return
    it = int(line.split("#")[1].split(",")[0]); val = float(line.rstrip(".").split()[-1])
    HIST.append(val)
    if val < BEST["val"]:
        BEST["val"] = val; BEST["it"] = it
        BEST["d"] = np.asarray(Q.Proj.get_Pdata_column_stack()) @ np.asarray(Q.current_lags, dtype=float)[:Q.n_proj_constr]
    trace(phase="gcd", it=it, dual=val, eta=val / VAC, n_proj=int(Q.n_proj_constr), ph=phases(), ncall=dict(NCALL))
    if time.time() - CK["t"] >= args.ckpt_s:
        CK["t"] = time.time()
        save_d(f"it{it:04d}"); trace(phase="checkpoint", it=it)
    if time.time() - T0 >= args.time_limit:
        raise Stop("time_limit")


gcd.print = gcd_print
params = gcd.GCDHyperparameters(max_proj_cstrt_num=args.max_c, max_gcd_iter_num=args.max_iter,
                                gcd_iter_period=args.period, gcd_tol=args.tol)
stop = "converged_or_max_iter"
prof = None
if args.cprofile:
    import cProfile
    prof = cProfile.Profile(); prof.enable()
try:
    Q.run_gcd(gcd_params=params)
except Stop as e:
    stop = str(e)
if prof:
    prof.disable(); prof.dump_stats(os.path.join(out, "profile.prof"))
    import pstats, io
    s = io.StringIO(); pstats.Stats(prof, stream=s).sort_stats("tottime").print_stats(40)
    open(os.path.join(out, "profile.txt"), "w").write(s.getvalue())
if stop == "converged_or_max_iter":
    stop = "max_iter" if len(HIST) > args.max_iter else "converged"
save_d("")
if BEST["d"] is not None:
    np.save(os.path.join(out, "d_best.npy"), BEST["d"])
res = dict(L=L, imchi=imchi, n_px=n, grid=[Nx, Ny], Dx=Dx, vac=VAC, dual=float(Q.current_dual), eta=float(Q.current_dual) / VAC,
           iters=len(HIST), stop=stop, best_dual=BEST["val"], best_eta=BEST["val"] / VAC, best_it=BEST["it"],
           setup_s=round(T_GCD - T0, 1), n_proj=int(Q.n_proj_constr), seconds=round(time.time() - T0, 1), peak_rss_gb=rss_gb(),
           phases=phases(), ncall=NCALL, dolphindes_git="759ef85ab2a29c628a4481619f7b52aff583a50f",
           gcd=dict(max_c=args.max_c, max_iter=args.max_iter, tol=args.tol, period=args.period), eps=EPS,
           init_d=args.init_d, variant=args.variant, threads=os.environ.get("OMP_NUM_THREADS"))
json.dump(res, open(os.path.join(out, "result.json"), "w"), indent=1)
trace(phase="done", **{k: res[k] for k in ("dual", "eta", "seconds", "stop", "iters")})
_print(json.dumps(res))
