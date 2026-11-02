#!/usr/bin/env python3
"""Grid sensitivity of the LDOS model: one physical binary design at h, h/2, h/4.

The design (20 x 20 pixels at lambda/40) is upsampled f x f; source distance,
margin and PML scale with f, so the physical geometry is fixed. eta comes from
a full FDFD solve with the structure in place (audit/ldos_forward.py).
Usage: ldos_refine.py MASK.txt IMCHI
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ldos_forward import Ldos
mask = np.loadtxt(sys.argv[1]); chi = 5 + 1j * float(sys.argv[2])
out = {}
for f in [int(v) for v in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["1", "2", "4"])]:
    t = time.time()
    m = Ldos.__new__(Ldos)
    # build without the dense Green's function (not needed for the full solve)
    import scipy.sparse.linalg as spla, scipy.sparse as sp, math
    from ldos_forward import operator, W
    L, d, res, mg, npml = 20 * f, 8 * f, 40 * f, 20 * f, 20 * f
    h = 1 / res; x0 = npml + mg + d; nx = x0 + L + mg + npml; ny = npml + mg + L + mg + npml; y0 = npml + mg
    src = (x0 - d) * ny + (y0 + L // 2)
    pix = np.array([(x0 + i) * ny + (y0 + j) for i in range(L) for j in range(L)])
    M = operator(nx, ny, h, npml)
    b = np.zeros(nx * ny, complex); b[src] = 1j * W / h ** 2
    Ev = spla.spsolve(M, b); Pv = -0.5 * Ev[src].real
    up = np.kron(mask.reshape(20, 20), np.ones((f, f))).ravel()
    eps = np.zeros(nx * ny, complex); eps[pix] = chi * up
    E = spla.spsolve((M - W ** 2 * sp.diags(eps)).tocsc(), b)
    out[f"lambda/{res}"] = dict(eta=-0.5 * E[src].real / Pv, P_vac=Pv, seconds=round(time.time() - t, 1))
print(json.dumps(out, indent=1))
