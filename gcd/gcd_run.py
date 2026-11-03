#!/usr/bin/env python3
"""Runs dolphindes generalized constraint descent (GCD) on the 2504.10469 Fig. 2a LDOS setup
and saves the per-pixel multiplier field for certification.

Uses dolphindes (MIT License, Copyright (c) 2025 DolphinDes contributors;
github.com/physical-design-bounds/dolphindes, git 759ef85ab2a29c628a4481619f7b52aff583a50f).
The problem setup follows its examples/limits/LDOS_gcd.ipynb at that commit, with the
paper's parameters: 2D TM, 40 px per wavelength, 0.5 lambda PML and vacuum gap, a point
source d = 0.2 lambda (8 pixel steps) from an L x L square, chi = 5 + i Im chi.

Usage: gcd_run.py L IMCHI OUTDIR [max_gcd_iter] [gcd_tol] [max_cstrt]
Writes OUTDIR/trace.jsonl (one line per GCD iteration and per phase), result.json,
d.npy (complex per-pixel multiplier diagonal d_j = sum_k lags_k P_k[j, j]).
"""
import json, os, resource, sys, time
import numpy as np, scipy.sparse as sp

L = float(sys.argv[1]); imchi = float(sys.argv[2]); out = sys.argv[3]
max_iter = int(sys.argv[4]) if len(sys.argv) > 4 else 100
tol = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-3
max_c = int(sys.argv[6]) if len(sys.argv) > 6 else 10
os.makedirs(out, exist_ok=True)
T0 = time.time()
tr = open(os.path.join(out, "trace.jsonl"), "a", buffering=1)
def trace(**kw):
    kw.update(wall=round(time.time() - T0, 2), rss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 3))
    tr.write(json.dumps(kw) + "\n")

CKPT = {"t": time.time(), "every": float(os.environ.get("CKPT_S", "600"))}
def save_d(tag, dual):
    Q = p.QCQP
    Pdata = np.asarray(Q.Proj.get_Pdata_column_stack()); lags = np.asarray(Q.current_lags, dtype=float)
    d = Pdata @ lags[:Pdata.shape[1]]
    np.save(os.path.join(out, f"d_{tag}.npy"), d)
    json.dump(dict(tag=tag, dual=dual, current_dual=float(Q.current_dual), eta=float(Q.current_dual) / VAC, vac=VAC,
                   wall=round(time.time() - T0, 1)), open(os.path.join(out, f"ckpt_{tag}.json"), "w"))
def checkpoint(it, val):
    if time.time() - CKPT["t"] >= CKPT["every"]:
        CKPT["t"] = time.time()
        try:
            save_d(f"it{it:04d}", val); trace(phase="checkpoint", it=it)
        except Exception as e:  # never let a checkpoint kill the run
            trace(phase="checkpoint_error", err=str(e))

class Tee:
    """Turns dolphindes' printed GCD progress into trace lines."""
    def __init__(self, s): self.s, self.buf = s, ""
    def write(self, t):
        self.s.write(t); self.buf += t
        while "\n" in self.buf:
            line, self.buf = self.buf.split("\n", 1)
            if "GCD iteration #" in line:
                try:
                    it = int(line.split("#")[1].split(",")[0]); val = float(line.rstrip(".").split()[-1])
                    trace(phase="gcd", it=it, dual=val, eta=val / VAC)
                    checkpoint(it, val)
                except Exception:
                    pass
    def flush(self): self.s.flush()

from dolphindes import photonics, geometry
from dolphindes.cvxopt import gcd
from dolphindes.maxwell import maxwell_fdfd


def _GaaInv_perimeter(self, A_mask, chigrid=None):
    """dolphindes TM_FDFD.get_GaaInv (maxwell_fdfd.py at 759ef85, MIT License,
    Copyright (c) 2025 DolphinDes contributors) with one change: A^-1 B is solved only
    for the columns of B that are nonzero (design pixels next to the background). The
    other columns of A^-1 B are zero, so the result is the same matrix."""
    M = self._assemble_M(chigrid)
    flat_A_mask = A_mask.flatten()
    designInd = np.nonzero(flat_A_mask)[0]
    backgroundInd = np.nonzero(~flat_A_mask)[0]
    A = (M[:, backgroundInd])[backgroundInd, :]
    B = sp.csc_array((M[:, designInd])[backgroundInd, :])
    C = (M[:, backgroundInd])[designInd, :]
    D = (M[designInd, :])[:, designInd]
    cols = np.nonzero(np.diff(B.indptr))[0]
    import scipy.sparse.linalg as spla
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
# EPS > 0 adds eps W ||P||^2 to the objective (A0 = -eps I in the dense P basis), so every dual
# point satisfies Z(lambda) >= eps W I: a strictly feasible dual whose margin the certifier can prove.
EPS = float(os.environ.get("EPS", "0"))
A0 = sp.csc_array((n, n), dtype=complex) if EPS == 0 else (-EPS) * sp.eye_array(n, dtype=complex, format="csc")
p.set_objective(s0=-(1 / 4) * 1j * omega * ei[p.des_mask].conj(), A0=A0, c0=VAC, denseToSparse=True)
# INIT_D: warm start from a saved multiplier diagonal d, added as a third projector after [I, -iI].
INIT_D = os.environ.get("INIT_D")
if INIT_D:
    d0 = np.load(INIT_D)
    _orig = p._build_projector_list
    p._build_projector_list = lambda nd, Pd, phase=None: _orig(nd, Pd, phase) + [sp.diags_array(d0 / np.max(np.abs(d0)), format="csc").astype(complex)]
np.save(os.path.join(out, "ei_design.npy"), ei[p.des_mask])
trace(phase="setup_start", n_px=n, grid=[Nx, Ny], vac=VAC, eps=EPS, init_d=INIT_D)
p.setup_QCQP(Pdiags="global", verbose=1)
trace(phase="setup_done")
sys.stdout = Tee(sys.stdout)
params = gcd.GCDHyperparameters(max_proj_cstrt_num=max_c, max_gcd_iter_num=max_iter, gcd_iter_period=5, gcd_tol=tol)
p.QCQP.run_gcd(gcd_params=params)
sys.stdout = sys.stdout.s
Q = p.QCQP
Pdata = np.asarray(Q.Proj.get_Pdata_column_stack())
lags = np.asarray(Q.current_lags, dtype=float)
nproj = Pdata.shape[1]
d = Pdata @ lags[:nproj]
np.save(os.path.join(out, "d.npy"), d)
np.save(os.path.join(out, "ei_design.npy"), ei[p.des_mask])
res = dict(L=L, imchi=imchi, n_px=n, grid=[Nx, Ny], Dx=Dx, vac=VAC, dual=float(Q.current_dual), eta=float(Q.current_dual) / VAC,
           n_proj=int(nproj), n_lags=int(len(lags)), seconds=round(time.time() - T0, 1),
           peak_rss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 3),
           dolphindes_git="759ef85ab2a29c628a4481619f7b52aff583a50f", gcd=dict(max_iter=max_iter, tol=tol, max_cstrt=max_c), eps=EPS, init_d=INIT_D)
json.dump(res, open(os.path.join(out, "result.json"), "w"), indent=1)
trace(phase="done", **{k: res[k] for k in ("dual", "eta", "seconds")})
print(json.dumps(res))
