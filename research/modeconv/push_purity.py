"""Push a mode-converter design's purity with tight L-BFGS-B tolerances and report its transmission.

Purity is a ratio, so a design whose output is small but nearly pure scores near 1. This
script answers whether such designs exist in a case: it maximizes purity from a start design
with ftol and gtol at their floors and prints purity and output power relative to the empty
design region at each checkpoint.

Usage: research/modeconv/push_purity.py --case 60x96-d2 --theta START.txt --maxfun 150 --out OUT.txt
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
from modeconv_scale_design import objective, problem, purity, read_theta, solve, write_theta  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--theta", required=True)
    ap.add_argument("--maxfun", type=int, default=150)
    ap.add_argument("--out")
    a = ap.parse_args()
    p = problem(a.case)
    th0 = read_theta(a.theta)
    zt_open = solve(p, np.zeros_like(th0))[2]
    p_open = np.vdot(zt_open, zt_open).real

    def report(th, tag):
        zt = solve(p, th)[2]
        return dict(tag=tag, purity=purity(p, th), one_minus=1 - purity(p, th),
                    transmission_rel_open=float(np.vdot(zt, zt).real / p_open))

    print(json.dumps(report(th0, "start")), flush=True)
    t0 = time.time()
    res = minimize(lambda th: objective(p, th), th0, jac=True, method="L-BFGS-B", bounds=[(0.0, 1.0)] * len(th0),
                   options=dict(maxcor=30, ftol=1e-16, gtol=1e-14, maxiter=100000, maxfun=a.maxfun))
    r = report(res.x, "end") | dict(nfev=int(res.nfev), seconds=round(time.time() - t0, 1), message=str(res.message))
    print(json.dumps(r), flush=True)
    if a.out:
        write_theta(a.out, res.x)


if __name__ == "__main__":
    main()
