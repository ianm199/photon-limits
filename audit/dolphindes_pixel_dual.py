"""Pixel-level dual with dolphindes for the 2504.10469 Fig. 2a setup (chi = 5+1e-4j, d = 0.2, 40 px/lambda).
Adapted from dolphindes (MIT License, Copyright (c) 2025 DolphinDes contributors, git 759ef85; full notice in gcd/DOLPHINDES_LICENSE).
Mirrors examples/limits/LDOS_gcd.ipynb: global constraints, then Newton iterative splitting to pixel level."""
import json, sys, time
import numpy as np, scipy.sparse as sp
from dolphindes import photonics, geometry
L = float(sys.argv[1]); chi = complex(sys.argv[2]); Dl = float(sys.argv[3]) if len(sys.argv) > 3 else 0.2
omega = 2 * np.pi; dl = 1 / 40
Npmlsep = int(0.5 / dl); Npmlx = Npmly = int(0.5 / dl); Mx = My = int(L / dl); Dx = int(round(Dl / dl))
Nx, Ny = Npmlx * 2 + Npmlsep * 2 + Dx + Mx, Npmly * 2 + Npmlsep * 2 + My
cx, cy = Npmlx + Npmlsep, Ny // 2
ji = np.zeros((Nx, Ny), complex); ji[cx, cy] = 1 / dl / dl
mask = np.zeros((Nx, Ny), bool); mask[cx + Dx: cx + Dx + Mx, Npmly + Npmlsep: Npmly + Npmlsep + My] = True
geo = geometry.CartesianFDFDGeometry(Nx=Nx, Ny=Ny, Npmlx=Npmlx, Npmly=Npmly, dx=dl, dy=dl)
p = photonics.Photonics_TM_FDFD(omega=omega, geometry=geo, chi=chi, des_mask=mask, ji=ji,
                                chi_background=np.zeros((Nx, Ny), complex), sparseQCQP=True)
ei = p.get_ei(ji, update=True)
vac = -np.sum(0.5 * np.real(ji.conj() * ei) * dl * dl)
s0 = -(1 / 4) * 1j * omega * ei[p.des_mask].conj()
n = int(mask.sum())
p.set_objective(s0=s0, A0=sp.csc_array(np.zeros((n, n), complex)), c0=vac, denseToSparse=True)
p.setup_QCQP(Pdiags="global", verbose=0)
t = time.time()
p.QCQP.solve_current_dual_problem(method="newton")
res = None
for r in p.QCQP.iterative_splitting_step(method="newton"):
    res = r
    print(json.dumps(dict(L=L, nconstr=p.QCQP.get_number_constraints(), bound=float(r[0]), eta=float(r[0]) / vac, t=round(time.time() - t, 1))), flush=True)
print(json.dumps(dict(L=L, chi=str(chi), Dx=Dx, vac_ldos=vac, final_bound=float(p.QCQP.current_dual), eta=float(p.QCQP.current_dual) / vac, seconds=round(time.time() - t, 1))), flush=True)
