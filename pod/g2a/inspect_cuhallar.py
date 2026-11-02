"""Check a cuHALLaR run folder against the known max-eigenvalue answer and the dual convention.
Usage: inspect_cuhallar.py <run-dir> <truth.json> <instance-name> <trace_bound>
dual.csv is one line [theta, p_1..p_m]; primal.csv is Y (n x r) with X = Y Y^T.
Convention tested: S = -F_0 + sum_i (-p_i) F_i + theta I >= 0, so SDPA y = -p, and the bound is c.y + tau*theta.
"""
import json, sys
import numpy as np

run, truth_path, name, tau = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
T = json.load(open(truth_path))[name.replace("_merged", "")]
Ms = [np.array(b) for b in T["M"]]
M = np.zeros((sum(len(b) for b in Ms),) * 2)
o = 0
for b in Ms:
    M[o:o + len(b), o:o + len(b)] = b
    o += len(b)
lam = T["lambda_max"]
d = np.loadtxt(f"{run}/dual.csv", delimiter=",", ndmin=1)
theta, p = d[0], d[1:]
Y = np.loadtxt(f"{run}/primal.csv", delimiter=",", ndmin=2)
X = Y @ Y.T
n = len(M)
y = -p[0]
S = y * np.eye(n) - M + theta * np.eye(n)
print(f"{name} tau={tau}: lambda_max={lam:.12g}")
print(f"  dual.csv: theta={theta:.12g} p={p.tolist()}  => y=-p={y:.12g}")
print(f"  lambda_min(S)={np.linalg.eigvalsh(S)[0]:.3e}  bound c.y + tau*theta = {y + tau * theta:.12g}  (error vs truth {y + tau * theta - lam:+.2e})")
print(f"  alt sign y=+p: lambda_min={np.linalg.eigvalsh(p[0] * np.eye(n) - M + theta * np.eye(n))[0]:.3e}")
print(f"  primal.csv shape {Y.shape}; tr(YY^T)={np.trace(X):.9g}; M.(YY^T)={np.sum(M * X):.9g}")
