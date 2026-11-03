#!/usr/bin/env python3
"""Times CHOLMOD on the GCD dual matrix A(lambda) at size L (feasible lambda from dolphindes'
find_feasible_lags): one numeric factorization (median of 3 after a warm-up), solves with 1, 10 and
100 right-hand sides, and the factorization of the same matrix with the perimeter coupling (the dense
C A^-1 B block of the Schur-complement operator) removed from Ginv, to show where the fill comes from.
Usage: factor_bench.py L   (thread count from OMP_NUM_THREADS / OPENBLAS_NUM_THREADS)."""
import json, os, sys, time
import numpy as np, scipy.sparse as sp
sys.argv = [sys.argv[0], sys.argv[1], "1e-2", "/tmp/fbench", "--max-iter", "0"]
np.random.seed(0)
import sksparse.cholmod as ch
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "calib_run.py")).read()
src = src[: src.index("import variants")]  # build the QCQP only
exec(compile(src, "calib_run.py", "exec"))
lags = Q.find_feasible_lags()
A = sp.csc_array(Q._get_total_A(lags))
out = dict(L=L, n=A.shape[0], nnz_A=int(A.nnz), threads=os.environ.get("OMP_NUM_THREADS"))
sym = ch.analyze(A)
ts = []
for rep in range(4):
    t = time.perf_counter(); f = sym.cholesky(A); ts.append(time.perf_counter() - t)
out["factor_s"] = round(float(np.median(ts[1:])), 4)
for k in (1, 10, 100):
    b = np.ones((A.shape[0], k), complex) if k > 1 else np.ones(A.shape[0], complex)
    t = time.perf_counter(); f.solve_A(b); out[f"solve_{k}rhs_s"] = round(time.perf_counter() - t, 4)
out["nnz_L"] = int(f.L().nnz)
G = sp.coo_array(Q.A2); c = np.argwhere(mask)
near = np.abs(c[G.row] - c[G.col]).sum(1) <= 1
Gs = sp.csc_array((G.data[near], (G.row[near], G.col[near])), shape=G.shape)
out.update(nnz_Ginv=int(G.nnz), nnz_Ginv_stencil=int(Gs.nnz))
S = sp.csc_array(Gs.conj().T @ Gs) + sp.eye_array(A.shape[0], format="csc")
s2 = ch.analyze(S); t = time.perf_counter(); f2 = s2.cholesky(S); out["stencil_factor_s"] = round(time.perf_counter() - t, 4)
out["stencil_nnz_A"] = int(S.nnz); out["stencil_nnz_L"] = int(f2.L().nnz)
print(json.dumps(out))
