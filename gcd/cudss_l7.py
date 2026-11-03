"""Times cuDSS HPD factorization of A(d) at a given L on positive definite and indefinite fields d,
with a wall-clock guard per call (prints before and after each factorization)."""
import sys, time
import numpy as np, cupy as cp
sys.path.insert(0, ".")
import fast, fast_gpu
from fast_setup import setup

L = float(sys.argv[1])
Q, VAC, n, mask, ei, info = setup(L, 1e-2, 1e-5)
pb = fast_gpu.GpuProblem(fast.Problem(Q, info))
s = fast_gpu.Slot(pb)
P = cp.asarray(Q.Proj.get_Pdata_column_stack().astype(complex))
for lam in ([0.0, 50.0], [0.0, 5.0], [0.0, 0.5], [0.0, 0.05], [3.0, 0.5], [-3.0, 0.5], [0.0, 1e3], [0.0, 50.0]):
    d = P @ cp.asarray(lam)
    t = time.time(); print("factor", lam, flush=True)
    ok = s.factor(pb.assemble_conj(d))
    print("   ok", ok, "s", round(time.time() - t, 3), "npiv", s._get_int(fast_gpu.cu.DataParam.NPIVOTS), flush=True)
d = P @ cp.asarray([0.0, 5.0]); s.factor(pb.assemble_conj(d))
for m in (1, 16, 200, 1200):
    B = cp.ones((n, m), complex)
    s.solve(B); cp.cuda.Device().synchronize()
    t = time.time()
    for _ in range(3):
        s.solve(B)
    cp.cuda.Device().synchronize()
    print("solve width", m, "s", round((time.time() - t) / 3, 4), flush=True)
