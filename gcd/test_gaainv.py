"""Checks gcd_run._GaaInv_perimeter against dolphindes' get_GaaInv at L = 1 lambda."""
import sys, types, numpy as np, scipy.sparse as sp
src = open("gcd_run.py").read()
ns = {}
exec(src.split("maxwell_fdfd.TM_FDFD.get_GaaInv = _GaaInv_perimeter")[0].split("from dolphindes import photonics, geometry")[1].replace("from dolphindes.cvxopt import gcd", "").replace("from dolphindes.maxwell import maxwell_fdfd", ""), {"np": np, "sp": sp, **ns}, ns)
from dolphindes import geometry
from dolphindes.maxwell import maxwell_fdfd
dl = 1 / 40; L = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
Mx = int(round(L / dl)); Nx, Ny = 80 + 8 + Mx, 80 + Mx
mask = np.zeros((Nx, Ny), bool); mask[48:48 + Mx, 40:40 + Mx] = True
geo = geometry.CartesianFDFDGeometry(Nx=Nx, Ny=Ny, Npmlx=20, Npmly=20, dx=dl, dy=dl)
solver = maxwell_fdfd.TM_FDFD(2 * np.pi, geo)
G1, _ = solver.get_GaaInv(mask)
G2, _ = ns["_GaaInv_perimeter"](solver, mask)
d = abs(sp.csc_array(G1) - sp.csc_array(G2)).max()
print("max abs diff", d, "max abs", abs(sp.csc_array(G1)).max(), "nnz", sp.csc_array(G1).nnz, sp.csc_array(G2).nnz)
