"""Topology optimization of the LDOS at the tracked resonance peak.

The objective is eta at the frequency f* where eta(f) peaks near the current estimate, so a
design keeps its value when rounding or projection shifts the resonance. The gradient at f*
is the partial derivative at fixed frequency (d eta / d f = 0 at the peak). During the
search the operator is A(f) = K - (2 pi f)^2 (I + chi rho) with the PML frozen at f = 1 and
the vacuum normalization taken at f = 1; both are exact at f = 1 and off by parts in 10^3
of a slowly varying factor elsewhere. Reported values at f = 1 use exact.Geometry.

Stages are (beta, Im chi) pairs: the projection sharpens while the loss anneals to its
target. The result is thresholded; tune.py then walks the peak onto f = 1 with exact flips.

Usage: python3 peakopt.py --L-cells 80 --out DIR [--start seed.npy|uniform|noise] [--seed 0]
           [--radius 3] [--stage-iter 80] [--schedule 8:1e-2,16:3e-3,32:1e-3,64:3e-4,128:1e-4,256:1e-4]
           [--imchi 1e-4] [--fixed-f 0]
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "builder"))
import ldos  # noqa: E402
from ldos_topopt import conic_filter, project  # noqa: E402

import exact  # noqa: E402


class Tracker:
    def __init__(self, geom):
        self.geom = geom
        M, self.im_x0 = geom.vacuum(1.0)
        self.K = (M + ldos.OMEGA**2 * sp.identity(geom.n)).tocsc()
        self.es = np.zeros(geom.n, complex)
        self.es[geom.s] = 1.0
        self.f, self.gam, self.solves = 1.0, 2e-4, 0

    def lu(self, chi, rho, f):
        w2 = (ldos.OMEGA * f) ** 2
        d = np.full(self.geom.n, -w2, complex)
        d[self.geom.idx] -= w2 * chi * rho
        self.solves += 1
        return spla.splu((self.K + sp.diags(d)).tocsc()), w2

    def eta(self, chi, rho, f):
        lu, _ = self.lu(chi, rho, f)
        return lu.solve(self.es)[self.geom.s].imag / self.im_x0

    def find_peak(self, chi, rho, window=4e-3, rounds=1):
        """Move self.f toward the local maximum of eta(f), staying within 1 +- window.

        Each round costs three solves: 1/eta at f - g, f, f + g is a parabola near a single
        resonance, whose vertex is the peak and whose curvature gives the half width g.
        Where the three points are not convex, step toward the larger end and widen g.
        """
        f, g = self.f, self.gam
        for _ in range(rounds):
            fs = np.array([f - g, f, f + g])
            ev = np.array([self.eta(chi, rho, v) for v in fs])
            c2, c1, c0 = np.polyfit(fs - f, 1.0 / np.maximum(ev, 1e-12), 2)
            if c2 > 0:
                step = float(np.clip(-c1 / (2 * c2), -3 * g, 3 * g))
                g2 = c0 / c2 - (c1 / (2 * c2)) ** 2
                g = float(np.clip(np.sqrt(g2) if g2 > 0 else g, g / 3, g * 3))
            else:
                step = g if ev[2] > ev[0] else -g
                g = g * 2
            f = float(np.clip(f + step, 1 - window, 1 + window))
            g = float(np.clip(g, 3e-6, 1e-3))
        self.f, self.gam = f, g
        return f

    def eta_grad(self, chi, rho, f):
        lu, w2 = self.lu(chi, rho, f)
        x = lu.solve(self.es)
        lam = lu.solve(self.es, trans="T")
        idx = self.geom.idx
        return x[self.geom.s].imag / self.im_x0, (w2 * chi * lam[idx] * x[idx]).imag / self.im_x0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-cells", type=int, required=True)
    ap.add_argument("--imchi", type=float, default=1e-4)
    ap.add_argument("--start", default="uniform")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--radius", type=float, default=3.0)
    ap.add_argument("--stage-iter", type=int, default=80)
    ap.add_argument("--schedule", default="8:1e-2,16:3e-3,32:1e-3,64:3e-4,128:1e-4,256:1e-4")
    ap.add_argument("--fixed-f", type=int, default=0, help="1: evaluate at f = 1 instead of the tracked peak (control)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    json.dump(dict(vars(a), predicted_s=3000), open(os.path.join(a.out, "config.json"), "w"))
    trf = open(os.path.join(a.out, "trace.jsonl"), "a", buffering=1)
    t0 = time.time()
    last = [0.0]

    def log(force=False, **kw):
        now = time.time() - t0
        if force or now - last[0] > 20:
            last[0] = now
            trf.write(json.dumps(dict(wall_s=round(now, 1), **kw)) + "\n")

    geom = exact.Geometry(a.L_cells)
    tk = Tracker(geom)
    N = a.L_cells**2
    W = conic_filter(a.L_cells, a.radius)
    rng = np.random.default_rng(a.seed)
    if a.start == "uniform":
        theta = np.full(N, 0.5)
    elif a.start == "noise":
        theta = np.clip(0.5 + 0.1 * rng.standard_normal(N), 0, 1)
    elif a.start == "random":
        theta = rng.uniform(0, 1, N)
    else:
        theta = np.clip(np.load(a.start).ravel().astype(float), 0, 1)
    stages = [(float(b), float(i)) for b, i in (p.split(":") for p in a.schedule.split(","))]
    hist = []
    for beta, imchi in stages:
        chi = complex(5.0, max(imchi, a.imchi))

        def fun(th):
            rp, dp = project(W @ th, beta)
            f = 1.0 if a.fixed_f else tk.find_peak(chi, rp)
            e, g = tk.eta_grad(chi, rp, f)
            log(phase="opt", beta=beta, imchi=chi.imag, eta=float(e), f=f, solves=tk.solves)
            return -np.log(max(e, 1e-12)), -(W.T @ (dp * g)) / max(e, 1e-12)

        res = minimize(fun, theta, jac=True, method="L-BFGS-B", bounds=[(0, 1)] * N,
                       options=dict(maxiter=a.stage_iter, maxcor=20))
        theta = res.x
        rp, _ = project(W @ theta, beta)
        f = 1.0 if a.fixed_f else tk.find_peak(chi, rp)
        e = tk.eta(chi, rp, f)
        hist.append(dict(beta=beta, imchi=chi.imag, eta_peak=float(e), f_peak=f, gam=tk.gam, nit=int(res.nit),
                         grey=round(float(np.mean(4 * rp * (1 - rp))), 4), solves=tk.solves))
        log(force=True, phase="stage", **hist[-1])
    chi = complex(5.0, a.imchi)
    rp, _ = project(W @ theta, stages[-1][0])
    np.save(os.path.join(a.out, "rho.npy"), rp)
    mask = rp > 0.5
    pk = exact.peak(geom, chi, mask, f0=tk.f)
    rec = dict(L_cells=a.L_cells, imchi=a.imchi, method="peak-tracking topopt, thresholded", params=vars(a), stages=hist,
               eta_polished=float(geom.eta(chi, mask, 1.0)), peak=pk, fill=float(mask.mean()),
               seconds=round(time.time() - t0, 1), mask=exact.mask_str(mask))
    with open(os.path.join(a.out, "designs.jsonl"), "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    log(force=True, phase="done", eta_f1=rec["eta_polished"], peak=pk)
    print(json.dumps({k: v for k, v in rec.items() if k not in ("mask", "stages", "params")}))


if __name__ == "__main__":
    main()
