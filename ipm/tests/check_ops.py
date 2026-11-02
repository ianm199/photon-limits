"""Brute-force checks of the IPM operators on a random tiny instance."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from ldos_ipm import Problem

rng = np.random.default_rng(0)
N = 5
G = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); G = G + G.T
E = rng.normal(size=N) + 1j * rng.normal(size=N)
g = rng.normal(size=N) + 1j * rng.normal(size=N)
pr = Problem(G, E, g, 5 + 0.01j, 0.66)
n, m = pr.n, pr.m
# explicit F_i
Fs = []
for kind in ("re", "im"):
    for j in range(N):
        Kj = np.zeros((n, n), complex); Kj[j, :] = pr.K[j]
        Z = Kj if kind == "re" else -1j * Kj
        Fs.append(0.5 * (Z + Z.conj().T))
Ft = np.zeros((n, n), complex); Ft[N, N] = 1; Fs.append(Ft)
def rh(k):
    A = rng.normal(size=(k, k)) + 1j * rng.normal(size=(k, k)); return A @ A.conj().T + np.eye(k)
X, W = rh(n), rh(n)
Aex = np.array([np.real(np.trace(F @ X)) for F in Fs])
print("A err", np.abs(pr.A(X) - Aex).max())
y = rng.normal(size=m)
print("At err", np.abs(pr.At(y) - sum(yi * F for yi, F in zip(y, Fs))).max())
Mex = np.array([[np.real(np.trace(Fi @ X @ Fj @ W)) for Fj in Fs] for Fi in Fs])
M = pr.schur(X, W)
print("M err", np.abs(M - Mex).max(), "scale", np.abs(Mex).max(), "sym", np.abs(M - M.T).max())
