"""Warm timing loop for ldos_ipm_gpu.py: load one instance once, then rerun a few
solver iterations every time the solver file changes.

  bench_worker.py --spec S.json --g G.c128 --watch ipm/ldos_ipm_gpu.py --iters 3 --out runs/X [-- solver flags]

Each run reloads the solver module, rebuilds the problem from the host G (seconds),
runs --iters iterations and appends one JSON line to <out>/bench.jsonl with the
per-iteration seconds, the phase times of the last iteration and the K-product setup.
Write <out>/stop to end the loop.
"""
import argparse
import importlib
import io
import json
import os
import sys
import time

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--watch", required=True)
    ap.add_argument("--iters", type=int, default=3)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=1e-8)
    ap.add_argument("--gop", default="fft")
    ap.add_argument("--lowmem", action="store_true")
    ap.add_argument("--lr-rank-cap", type=int, default=0,
                    help="truncate the low-rank remainder to this rank (timing on a G whose remainder is not low rank)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    sys.path.insert(0, os.path.dirname(os.path.abspath(a.watch)))
    import ldos_ipm_gpu as mod
    spec, G, E, g, chi = mod.load_instance(a.spec, a.g)
    G = np.ascontiguousarray(G)
    seen = None
    while not os.path.exists(os.path.join(a.out, "stop")):
        mt = os.path.getmtime(a.watch)
        if mt == seen:
            time.sleep(1)
            continue
        seen = mt
        t0 = time.time()
        rec = dict(stamp=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), solver_mtime=mt)
        try:
            mod = importlib.reload(mod)
            be = mod.Backend("gpu")
            pr = mod.Problem(be, G, E, g, chi, spec["rho_vac"], a.eps)
            kop = mod.ToeplitzK(pr, G) if a.gop == "fft" else mod.DenseK(pr)
            if a.lr_rank_cap and a.gop == "fft" and kop.U.shape[1] > a.lr_rank_cap:
                r = a.lr_rank_cap
                kop.U, kop.Vh, kop.Uc, kop.Vhc = kop.U[:, :r].copy(), kop.Vh[:r].copy(), kop.Uc[:, :r].copy(), kop.Vhc[:r].copy()
                kop.info["lr_rank_capped"] = r
            rec["kop"] = kop.info
            log = io.StringIO()
            mod.solve(pr, kop, max_iter=a.iters + 1, log=log, lowmem=a.lowmem, x0=1000.0, s0=1000.0)
            recs = [json.loads(l) for l in log.getvalue().splitlines()[1:]]
            recs = [r for r in recs if "iter_s" in r]
            rec.update(iter_s=[r["iter_s"] for r in recs], phase_s=recs[-1]["phase_s"],
                       lanczos=recs[-1].get("lanczos"), pool_gb=recs[-1].get("pool_gb"))
            del pr, kop
            be.free()
        except Exception as e:  # report and keep the loop alive for the next edit
            rec["error"] = repr(e)
        rec["run_s"] = round(time.time() - t0, 1)
        with open(os.path.join(a.out, "bench.jsonl"), "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
