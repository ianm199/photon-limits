"""Brute-force checks of the sdpa_ipm operators on a random tiny SDPA instance."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from sdpa_ipm import Problem

rng = np.random.default_rng(1)
n, nl = 6, 4
rows = []
F = {}
for i in range(1, 5):                       # rank-2 rows k = i-1
    k = i - 1
    Fi = np.zeros((n, n)); r = rng.normal(size=n)
    Fi[k, :] += r / 2; Fi[:, k] += r / 2
    F[i] = Fi
    rows.append((i, 2, i, i, 1.0))          # LP e_i
Fd = rng.normal(size=(n, n)); Fd = Fd + Fd.T; F[5] = Fd
F[0] = rng.normal(size=(n, n)); F[0] = F[0] + F[0].T
for i, Fi in F.items():
    for a in range(n):
        for b in range(a, n):
            if Fi[a, b] != 0:
                rows.append((i, 1, a + 1, b + 1, Fi[a, b]))
pr = Problem(5, [n, -nl], np.arange(5.0), np.array(rows, float))
print("rank2", len(pr.R), "dense", len(pr.D))
def rh(k):
    A = rng.normal(size=(k, k)); return A @ A.T + np.eye(k)
X, W = rh(n), rh(n)
ex = lambda i: F[i]
order = [i for i in range(1, 6)]
Aex = np.array([np.vdot(F[i], X) for i in order])
print("A err", np.abs(pr.A(X) - Aex).max())
y = rng.normal(size=5)
print("At err", np.abs(pr.At(y) - sum(y[i - 1] * F[i] for i in order)).max())
Mex = np.array([[np.trace(F[i] @ X @ F[j] @ W) for j in order] for i in order])
print("M err", np.abs(pr.schur(X, W) - Mex).max(), "scale", np.abs(Mex).max())
