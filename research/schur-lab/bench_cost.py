"""Cost of one M v against building M, on a saved system, in one process with fixed threads.

  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 completion/run.sh research/schur-lab/bench_cost.py SIZE [IT] [--reps 3]

Times, in this order: building M from the saved factors (DevOps.schur, the solver's own code), the
dense Cholesky of M and one solve with it, apply_M(v) (min and median of --reps), and apply_M_multi
for k = 4 and 8 vectors (per vector). Also checks the rebuilt M, apply_M and the saved dy against the
saved M and rhs. Writes data/cost_<size>_it<NNNN>.json.
"""

from __future__ import annotations

import argparse
import json
import os
import statistics
import time

import numpy as np
import scipy.linalg as sla

import load


class Clock:
    """Wall and process CPU seconds (all threads). CPU time is the figure to compare on a loaded desktop."""

    def __init__(self):
        self.w, self.c = time.perf_counter(), time.process_time()

    def lap(self):
        w, c = time.perf_counter(), time.process_time()
        r = (w - self.w, c - self.c)
        self.w, self.c = w, c
        return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size")
    ap.add_argument("it", nargs="?", default="mid")
    ap.add_argument("--reps", type=int, default=3)
    a = ap.parse_args()
    s = load.System(a.size, a.it, mmap=False)
    ip, st = s.ip, s.state
    dev = ip.dev
    N, n = s.N, ip.pr.n
    m = 2 * N + 1
    rng = np.random.default_rng(0)
    v = rng.standard_normal(m)
    Ms = s.M
    Mv = Ms @ v
    out = dict(loadavg_start=os.getloadavg(), size=s.tag, it=s.it, N=N, n=n, m=m, threads=os.environ.get("OPENBLAS_NUM_THREADS"), M_gb=round(Ms.nbytes / 1e9, 3),
               solver_phase_s=s.meta["phase_s"], block=dev.b)

    def timed(fn):
        w, c = time.perf_counter(), time.process_time()
        r = fn()
        return r, time.perf_counter() - w, time.process_time() - c

    _, out["build_M_s"], out["build_M_cpu_s"] = timed(lambda: dev.schur(st["LD"], st["LS"]))
    Mb = dev.M
    out["build_M_rel_err"] = float(np.abs(Mb - Ms).max() / np.abs(Ms).max())
    dev.M = None
    c, out["chol_M_s"], out["chol_M_cpu_s"] = timed(lambda: sla.cho_factor(Ms, lower=True, check_finite=False))
    _, out["cho_solve_s"], out["cho_solve_cpu_s"] = timed(lambda: sla.cho_solve(c, s.rhs, check_finite=False))
    del c, Mb
    _, out["dense_Mv_s"], out["dense_Mv_cpu_s"] = timed(lambda: [Ms @ v for _ in range(3)])
    out["dense_Mv_s"] /= 3
    out["dense_Mv_cpu_s"] /= 3

    runs = [timed(lambda: s.apply_M(v)) for _ in range(a.reps)]
    r = runs[0][0]
    out["apply_M_min_s"] = min(x[1] for x in runs)
    out["apply_M_median_s"] = statistics.median(x[1] for x in runs)
    out["apply_M_cpu_s"] = min(x[2] for x in runs)
    out["apply_M_rel_err"] = float(np.linalg.norm(r - Mv) / np.linalg.norm(Mv))
    out["M_dy_minus_rhs_rel"] = float(np.linalg.norm(Ms @ s.dy - s.rhs) / np.linalg.norm(s.rhs))
    for k in (4, 8):
        V = rng.standard_normal((m, k))
        R, w, c_ = timed(lambda: s.apply_M_multi(V))
        out[f"apply_M_multi{k}_per_vec_s"], out[f"apply_M_multi{k}_per_vec_cpu_s"] = w / k, c_ / k
        out[f"apply_M_multi{k}_rel_err"] = float(np.linalg.norm(R - Ms @ V) / np.linalg.norm(Ms @ V))
    out["ratio_apply_over_build"] = out["apply_M_min_s"] / out["build_M_s"]
    out["ratio_apply_over_build_cpu"] = out["apply_M_cpu_s"] / out["build_M_cpu_s"]
    out["ratio_multi8_per_vec_over_build_cpu"] = out["apply_M_multi8_per_vec_cpu_s"] / out["build_M_cpu_s"]
    # CG iterations per solve at which matrix-free equals build + Cholesky, two solves per Newton step (predictor, corrector)
    out["breakeven_cg_iters_per_solve_cpu"] = (out["build_M_cpu_s"] + out["chol_M_cpu_s"]) / (2 * out["apply_M_cpu_s"])
    out["loadavg_end"] = os.getloadavg()
    f = os.path.join(load.DATA, f"cost_{s.tag}_it{s.it:04d}.json")
    json.dump(out, open(f, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
