#!/usr/bin/env python3
"""Runs gcd/fast.py's GCD loop on the CPU and saves its final constraint basis.

fast.py keeps only the multiplier field d = P lags. The restricted interior point (rip.py)
needs P itself, so this driver repeats fast.py's main loop and writes P.npy and lags.npy
beside trace.jsonl and result.json.

Usage: gcd/py.sh research/cgen/gcd_basis.py L IMCHI OUT --time-limit S [--max-c K] [--batch B]
"""
import argparse, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "gcd"))
import fast
from fast_setup import setup


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("L", type=float); ap.add_argument("imchi", type=float); ap.add_argument("out")
    ap.add_argument("--max-c", type=int, default=1500)
    ap.add_argument("--batch", type=int, default=15)
    ap.add_argument("--time-limit", type=float, default=90)
    ap.add_argument("--eps", type=float, default=0.0)
    a = ap.parse_args()
    args = argparse.Namespace(max_c=a.max_c, max_iter=10**5, tol=-1.0, period=5, ls="fast", inner="newton",
                              inner_max=10**9, passes=2, pure_tol=1e-6, newton_init="memory", batch=a.batch,
                              batch_mode="modes")
    os.makedirs(a.out, exist_ok=True)
    np.random.seed(0)
    T0 = time.time()
    tr = open(os.path.join(a.out, "trace.jsonl"), "a", buffering=1)
    trace = lambda **kw: tr.write(json.dumps({**kw, "wall": round(time.time() - T0, 2)}) + "\n")
    Q, VAC, n, mask, ei, info = setup(a.L, a.imchi, a.eps)
    pb = fast.Problem(Q, info); dual = fast.Dual(pb)
    gcd = fast.GCD(Q, pb, dual, args, trace); gcd.coords = np.argwhere(mask)
    T1 = time.time()
    trace(phase="setup_done", n_px=n, vac=VAC, setup_s=round(T1 - T0, 2))
    np.random.rand(2)
    lags0 = np.random.random(2) * 1e-6

    def on_iter(it, P, lags, fpen, dtrue):
        trace(phase="gcd", it=it, dual=dtrue, eta=dtrue / VAC, k=int(P.shape[1]), steps=gcd.opt.nsteps,
              factor=fast.NC["factor"], gcd_s=round(time.time() - T1, 2))
        return "time_limit" if time.time() - T0 >= a.time_limit else None

    P0 = Q.Proj.get_Pdata_column_stack().astype(complex)
    P, lags, stop = gcd.run(P0, lags0, on_iter)
    x, dtrue = dual.xstar(lags)
    np.save(os.path.join(a.out, "P.npy"), P); np.save(os.path.join(a.out, "lags.npy"), lags)
    np.save(os.path.join(a.out, "d.npy"), P @ lags)
    res = dict(L=a.L, imchi=a.imchi, eps=a.eps, n_px=n, vac=VAC, dual=dtrue, eta=dtrue / VAC, k=int(P.shape[1]),
               stop=stop, gcd_s=round(time.time() - T1, 1), factorizations=fast.NC["factor"],
               threads=os.environ.get("OMP_NUM_THREADS"))
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
