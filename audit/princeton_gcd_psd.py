"""dolphindes GCD at the Fig. 2a 1 lambda point with a PSD check at every dual evaluation.
Adapted from dolphindes (MIT License, Copyright (c) 2025 DolphinDes contributors, git 759ef85; full notice in gcd/DOLPHINDES_LICENSE).

Setup follows audit/dolphindes_pixel_dual.py (LDOS_gcd notebook geometry); the
QCQP is the dense one so every A(lags) can be eigen-checked in fp64.
Usage: princeton_gcd_psd.py DOLPHINDES_SRC SHIM_DIR OUT_JSONL [L chi d res metric max_cstrt check|nocheck]
"""
import json, sys, time
sys.path[:0] = [sys.argv[2], sys.argv[1]]
import numpy as np, scipy.linalg as la, scipy.sparse as sp
from dolphindes import photonics, geometry
from dolphindes.cvxopt import gcd

out = open(sys.argv[3], "a")
T0 = time.time()
L = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
chi = complex(sys.argv[5]) if len(sys.argv) > 5 else 5 + 1e-4j
Dl = float(sys.argv[6]) if len(sys.argv) > 6 else 0.2
res = int(sys.argv[7]) if len(sys.argv) > 7 else 40
metric = sys.argv[8] if len(sys.argv) > 8 else "hilbert_schmidt"
max_cstrt = int(sys.argv[9]) if len(sys.argv) > 9 else 10
check = (sys.argv[10] if len(sys.argv) > 10 else "check") == "check"
PIXEL_ETA = 4.5733051  # certified pixel-level SDP optimum, 1 lambda, chi 5+1e-4i

omega = 2 * np.pi; dl = 1 / res
Npmlsep = int(0.5 / dl); Npml = int(0.5 / dl); M = int(round(L / dl)); Dx = int(round(Dl / dl))
Nx, Ny = 2 * Npml + 2 * Npmlsep + Dx + M, 2 * Npml + 2 * Npmlsep + M
cx, cy = Npml + Npmlsep, Ny // 2
ji = np.zeros((Nx, Ny), complex); ji[cx, cy] = 1 / dl / dl
mask = np.zeros((Nx, Ny), bool); mask[cx + Dx: cx + Dx + M, Npml + Npmlsep: Npml + Npmlsep + M] = True
geo = geometry.CartesianFDFDGeometry(Nx=Nx, Ny=Ny, Npmlx=Npml, Npmly=Npml, dx=dl, dy=dl)
p = photonics.Photonics_TM_FDFD(omega=omega, geometry=geo, chi=chi, des_mask=mask, ji=ji,
                                chi_background=None, sparseQCQP=False)
ei = p.get_ei(ji, update=True)
vac = -np.sum(0.5 * np.real(ji.conj() * ei) * dl * dl)
n = int(mask.sum())
p.set_objective(s0=-(1 / 4) * 1j * omega * ei[p.des_mask].conj(), A0=np.zeros((n, n), complex), c0=vac)
p.setup_QCQP(Pdiags="global", verbose=0)
Q = p.QCQP

import scipy.sparse.linalg as spla
def is_pd(A):
    """Independent fp64 Cholesky test of A > 0."""
    try:
        la.cho_factor(A)
        return True
    except la.LinAlgError:
        return False
def lmin(A):
    return float(la.eigvalsh(A, subset_by_index=[0, 0])[0])
def dense(lags):
    A = Q._get_total_A(lags)
    return A.toarray() if sp.issparse(A) else np.asarray(A)
LMAX = float(spla.eigsh(dense(Q.find_feasible_lags()), k=1, which="LA", return_eigenvectors=False)[0])
stats = dict(evals=0, eig_checked=0, chol_fail=0, min_eta=np.inf, min_eta_lmin=None, below_pixel=0, indefinite=0, worst_lmin_rel=np.inf)
orig = Q.get_dual
def checked(lags, *a, **k):
    r = orig(lags, *a, **k)
    A = dense(lags)
    pd = is_pd(A)
    raw = r[3].dualval_real if hasattr(r[3], "dualval_real") else r[0]
    eta = float(raw) / vac
    stats["evals"] += 1
    w = None
    if not pd or eta < stats["min_eta"] or eta < PIXEL_ETA or stats["evals"] % 10 == 0:
        w = lmin(A)
        stats["eig_checked"] += 1
        stats["worst_lmin_rel"] = min(stats["worst_lmin_rel"], w / LMAX)
        if w < 0: stats["indefinite"] += 1
    if not pd: stats["chol_fail"] += 1
    if eta < PIXEL_ETA: stats["below_pixel"] += 1
    if eta < stats["min_eta"]: stats["min_eta"], stats["min_eta_lmin"] = eta, w
    out.write(json.dumps(dict(kind="eval", k=stats["evals"], ncon=len(lags), eta=eta, eta_pen=float(r[0]) / vac,
                              chol_pd=pd, lmin=w, wall=round(time.time() - T0, 2))) + "\n")
    out.flush()
    return r
if check:
    Q.get_dual = checked

t = time.time()
params = gcd.GCDHyperparameters(max_proj_cstrt_num=max_cstrt, orthonormalize=True, opt_params=None,
                                max_gcd_iter_num=50, gcd_iter_period=5, gcd_tol=1e-2, ortho_metric=metric)
Q.run_gcd(gcd_params=params)
A = Q._get_total_A(Q.current_lags); A = A.toarray() if sp.issparse(A) else np.asarray(A)
summary = dict(kind="summary", L=L, chi=str(chi), d=Dl, res=res, metric=metric, max_cstrt=max_cstrt, n=n,
               vac=float(vac), final_eta=float(Q.current_dual) / vac,
               final_lmin=lmin(A), lmax_start=LMAX,
               seconds=round(time.time() - t, 1), **{k: (float(v) if v is not None else None) for k, v in stats.items()})
out.write(json.dumps(summary) + "\n"); out.flush()
print(json.dumps(summary))
