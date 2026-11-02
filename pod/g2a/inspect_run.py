"""Print what a cuLoRADS run folder contains, and compare it with the known max-eigenvalue answer.
Usage: inspect_run.py <run-dir> <truth.json> <instance-name>
The .out.mat is MATLAB v7.3 (HDF5): h5py shows each matrix transposed, so U is stored as (rank, n).
"""
import json, os, re, sys
import h5py
import numpy as np

run, truth_path, name = sys.argv[1:4]
T = json.load(open(truth_path))[name]
M = [np.array(b) for b in T["M"]]
lam = T["lambda_max"]
lmin = min(float(np.linalg.eigvalsh(b)[0]) for b in M)
print(f"truth {name}: lambda_max = {lam:.12g}, lambda_min over blocks = {lmin:.12g}; blocks {T['block_sizes']}; argmax block {T['argmax_block']}")

mat = [f for f in os.listdir(run) if f.endswith(".out.mat")]
if mat:
    f = h5py.File(os.path.join(run, mat[0]), "r")
    print("out.mat keys:", list(f.keys()))
    dual = np.array(f["dual"]).ravel()
    print(f"dual = {dual.tolist()}   dual/lambda_max = {(dual / lam).tolist()}")
    lp = np.array(f["primal_lp"])
    print(f"primal_lp shape {lp.shape} = {lp.tolist()}")
    refs = f["primal_sdp"][()]
    total = 0.0
    for bi, ref in enumerate(np.array(refs).ravel()):
        U = np.array(f[ref]).T if not isinstance(ref, h5py.Reference) else np.array(f[ref]).T
        X = U @ U.T
        w, V = np.linalg.eigh(X)
        top = V[:, -1]
        _, Vm = np.linalg.eigh(M[bi])
        print(f"  primal_sdp[{bi}]: U shape {U.shape}; tr(UU^T) = {np.trace(X):.9g}; M.X = {np.sum(M[bi] * X):.9g}; "
              f"top eig of X = {w[-1]:.6g}; |<top(X), top(M_b)>| = {abs(top @ Vm[:, -1]):.6f}")
        total += np.sum(M[bi] * X)
    print(f"  sum_b M_b.X_b = {total:.12g}")
else:
    print("no .out.mat in", run)
    for fn in ("primal.csv", "dual.csv"):
        p = os.path.join(run, fn)
        if os.path.exists(p):
            print(fn, open(p).read()[:600])
out = open(os.path.join(run, "stdout.txt"), errors="replace").read()
print("--- stdout")
for line in out.splitlines():
    if re.search(r"(?i)objective value|infeas|gap|Problem Solved|Primal Obj|Dual Obj|Run time|rank", line):
        print("  ", line.strip())
