import sys, json, numpy as np, scipy.linalg as sla
import qc
from sdpa_read import read_sdpa
from schur_repair import assemble, load_y
data = read_sdpa(sys.argv[1]); y = load_y(sys.argv[2])
n = data.block_sizes[0]; N = (n - 1) // 2
_, X = qc.read_csdp_sol(sys.argv[3], data.block_sizes); X = X[1]
w, V = np.linalg.eigh(X); w = w[::-1]; V = V[:, ::-1]
print("trX", np.trace(X), "X eig top", w[:6])
print("X_ss", X[-1, -1], "top vec s-weight", [float(V[-1, k] ** 2) for k in range(4)])
F = assemble(data, y)
fz, U = np.linalg.eigh(F[:2*N, :2*N]); print("Z eig low", fz[:6])
f, W = np.linalg.eigh(F); print("F eig low", f[:6])
print("F null vec s-weight", [float(W[-1, k] ** 2) for k in range(4)])
