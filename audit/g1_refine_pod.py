#!/usr/bin/env python3
"""Mode-converter grid sweep for fixed physical designs (pod job, numpy + scipy only).

Evaluates the Julia 400 px design (20 x 20) upsampled f x f at h = 1/(60 f),
f = 1..4, and the G5a 1600 px binary design (40 x 40) upsampled at f = 2, 4,
with the model of audit/g1_forward.py. The kernel matrix is assembled in row
blocks so h/4 (about 25k scatterer points) fits in 64 GB.
Usage: g1_refine_pod.py julia_theta.txt a-binary.txt [fmax]
"""
import json, math, sys, time
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, ".")
import g1_forward as gf

def solve_blocked(cv, theta):
    chi = cv.wg_only.copy(); chi[cv.design] = cv.contrast * np.asarray(theta, float)
    S = np.flatnonzero(chi != 0); E = np.setdiff1d(np.arange(len(chi)), S)
    k, h = cv.k, cv.h; n = len(S); xs = cv.xy[S]
    A = np.empty((n, n), complex)
    for r0 in range(0, n, 2000):
        r1 = min(n, r0 + 2000)
        A[r0:r1] = gf.kern2(k, gf.dist(xs[r0:r1], xs), h) * (k ** 2 * chi[S])[None, :]
    A[np.arange(n), np.arange(n)] += 1.0
    u = cv.u_inc.copy()
    u[S] = sla.solve(A, cv.u_inc[S], overwrite_a=True, check_finite=False)
    del A
    need = np.intersect1d(E, np.r_[cv.out, cv.design])
    u[need] = cv.u_inc[need] - k ** 2 * gf.kern2(k, gf.dist(cv.xy[need], xs), h) @ (chi[S] * u[S])
    w = cv.w * u[cv.out]
    return abs(np.vdot(cv.c, w)) ** 2 / np.vdot(w, w).real, n

th20 = np.loadtxt(sys.argv[1]).reshape(20, 20, order="F")
th40 = np.loadtxt(sys.argv[2]).reshape(40, 40, order="F")
fmax = int(sys.argv[3]) if len(sys.argv) > 3 else 4
out = []
for f in range(1, fmax + 1):
    t = time.time(); cv = gf.Converter(n=60 * f); side = int(round(math.sqrt(len(cv.design))))
    rec = dict(f=f, h=f"1/{60*f}", design_pixels=len(cv.design), setup_s=round(time.time() - t, 1))
    if side == 20 * f and side * side == len(cv.design):
        t = time.time(); p, n = solve_blocked(cv, np.kron(th20, np.ones((f, f))).ravel(order="F"))
        rec.update(julia400_purity=p, scatterers=n, solve_s=round(time.time() - t, 1))
        if f % 2 == 0:
            p2, _ = solve_blocked(cv, np.kron(th40, np.ones((f // 2, f // 2))).ravel(order="F"))
            rec.update(g5a1600_binary_purity=p2)
    else:
        rec.update(note="design square not (20f)^2 pixels at this h; skipped")
    out.append(rec); print(json.dumps(rec), flush=True)
