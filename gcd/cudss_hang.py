"""Reproduces a cuDSS factorization of saved A(d) values (fast_gpu.Slot.dump) at size L, as HPD
(Cholesky, INFO) or HERMITIAN (LDL^H, inertia). Run each mode in its own process under `timeout`."""
import sys, time
import numpy as np, cupy as cp
import nvmath.bindings.cudss as cu
import fast, fast_gpu
from fast_setup import setup

L, mode, path = float(sys.argv[1]), sys.argv[2], sys.argv[3]
Q, VAC, n, mask, ei, info = setup(L, 1e-2, 1e-5)
pb = fast_gpu.GpuProblem(fast.Problem(Q, info))
s = fast_gpu.Slot(pb, mtype=mode)
data = cp.load(path)
print("loaded", data.shape, "finite", bool(cp.isfinite(data).all()), flush=True)
t = time.time()
ok = s.factor(data)
print(mode, "ok", ok, "info", s._get_int(cu.DataParam.INFO), "s", round(time.time() - t, 3), flush=True)
if mode == "HERMITIAN":
    out = np.zeros(2, np.int32); sz = np.zeros(1, np.uint64)
    cu.data_get(s.h, s.data, int(cu.DataParam.INERTIA), out.ctypes.data, 8, sz.ctypes.data)
    print("inertia (positive, negative)", out, flush=True)
