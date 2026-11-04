# Checks the mirror asymmetry of the LDOS vacuum operator at 21 cells: the boundary rows of
# the first-difference operators in builder/ldos.py are one-sided, which makes the operator
# asymmetric about the design midline at about 8e-10 in G. Run with pod/py.sh.
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "builder"))
import numpy as np, scipy.sparse as sp
import ldos
# 1D check of the boundary rows of D_b (1/s) D_f
n, npml, h = 30, 5, 1/40
for fwd in (True,):
    Df = ldos._deriv(n, h, True).toarray()
    Db = ldos._deriv(n, h, False).toarray()
    L = Db @ Df * h*h
    print("1D lap first row:", L[0,:3], " last row:", L[-1,-3:])
# full operator mirror asymmetry in y
Lc = 21
g = ldos.LdosGeometry(L_cells=Lc)
p, mg, dc = g.pml_cells, g.margin_cells, g.d_cells
x0 = p+mg+dc; nx = x0+Lc+mg+p; ny = p+mg+Lc+mg+p
M = ldos.vacuum_operator(nx, ny, g.h, p).tocsr()
idx = np.arange(nx*ny); ix, iy = divmod(idx, ny); perm = ix*ny + (ny-1-iy)
Mp = M[perm][:, perm]
D = (M - Mp)
print("max |M - PMP| =", abs(D).max(), " max|M| =", abs(M).max())
r, c = D.nonzero()
print("asymmetric rows at iy in", sorted(set((r % ny).tolist())))
# Variant with Dirichlet on both sides: does G become symmetric?
import scipy.sparse.linalg as spla
prob = ldos.build_problem(g)
G = prob.G; N = G.shape[0]
k = np.arange(N); i, j = divmod(k, Lc); pm = i*Lc + (Lc-1-j)
print("G mirror rel asym:", abs(G - G[np.ix_(pm, pm)]).max()/abs(G).max())
print("E_i mirror rel asym:", abs(prob.E_i - prob.E_i[pm]).max())
