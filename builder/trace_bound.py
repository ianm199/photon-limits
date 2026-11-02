"""Derives the trace bound R for a G1 mode-converter variant.

The G1 instances add the redundant primal constraint

    tr(X) + sum_i s_i <= R,   s_i = -tr(A_i X) >= 0,

so that its multiplier mu has F_mu = I on both blocks (the identity
direction). The constraint is valid for every physical design if

    R >= x^T M x  for every x = (y, alpha) with x^T Q x = 1 and
                  x^T A_i x <= 0 for all i,   where M = I - sum_i A_i.

This is itself a ratio-of-quadratics bound of the paper's form, with P
replaced by M. Its dual,

    minimize lambda_Q  s.t.  S = lambda_Q Q + sum_i lambda_i A_i - M  PSD,
                             lambda_i >= 0,

gives R = lambda_Q for any feasible point. For an approximate dual point we
clip lambda_i to >= 0 and compute eps = max(0, -lambda_min(S)) in float64.
Then for every physical x: lambda_Q >= x^T M x - eps ||x||^2
>= (1 - eps) x^T M x, because x^T M x >= ||x||^2. So R = lambda_Q / (1 - eps)
is valid. The value written to g1_trace_bounds.json is rounded up to two
significant digits after adding a 1e-9 relative margin for eigenvalue error.

Usage: python3 builder/trace_bound.py --b-factor 1 --b-scale 256 --workdir DIR
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build  # noqa: E402
from sdpa_write import SdpaProblem, write_sdpa  # noqa: E402

CSDP_PARAM = ("axtol=1e-9\natytol=1e-9\nobjtol=1e-9\npinftol=1e8\ndinftol=1e8\nmaxiter=300\n"
              "minstepfrac=0.90\nmaxstepfrac=0.97\nminstepp=1e-8\nminstepd=1e-8\nusexzgap=1\n"
              "tweakgap=0\naffine=0\nprintlevel=1\nperturbobj=1\nfastmode=0\n")


def aux_problem(b_factor, b_scale):
    prob, p, nd = build.g1_modeconv(b_factor, b_scale, 1.0, "aux")
    N = nd + 1
    A = [prob.mats[i][1] for i in range(1, nd + 1)]
    M = sp.identity(N, format="csr") - sum(A)
    mats = [{1: sp.csr_matrix(M)}]
    for i in range(1, nd + 1):
        mats.append({1: prob.mats[i][1], 2: prob.mats[i][2][:nd]})
    mats.append({1: prob.mats[nd + 1][1]})
    c = np.zeros(nd + 1)
    c[nd] = 1.0
    return SdpaProblem([N, -nd], c, mats), A, prob.mats[nd + 1][1], M, nd


def certify(A, Q, M, y, nd):
    lam = np.maximum(y[:nd], 0.0)
    lamQ = float(y[nd])
    S = lamQ * Q.toarray() - M.toarray()
    for i in range(nd):
        if lam[i] != 0.0:
            coo = A[i].tocoo()
            np.add.at(S, (coo.row, coo.col), lam[i] * coo.data)
    ev = np.linalg.eigvalsh(S)
    eps = max(0.0, -float(ev[0])) + 1e-12 * float(np.max(np.abs(ev)))
    if eps >= 0.5:
        raise SystemExit(f"dual point too infeasible: eps = {eps}")
    return lamQ, float(ev[0]), eps, lamQ / (1.0 - eps)


def round_up_2sig(v):
    e = math.floor(math.log10(v)) - 1
    return math.ceil(v * (1 + 1e-9) / 10**e) * 10**e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--b-factor", type=float, required=True)
    ap.add_argument("--b-scale", type=float, required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.workdir, exist_ok=True)
    prob, A, Q, M, nd = aux_problem(args.b_factor, args.b_scale)
    path = os.path.join(args.workdir, "aux.dat-s")
    write_sdpa(prob, path, ["aux trace-bound problem"])
    with open(os.path.join(args.workdir, "param.csdp"), "w") as f:
        f.write(CSDP_PARAM)
    proc = subprocess.run(["csdp", "aux.dat-s", "aux.sol"], cwd=args.workdir,
                          capture_output=True, text=True)
    with open(os.path.join(args.workdir, "csdp.log"), "w") as f:
        f.write(proc.stdout + proc.stderr)
    with open(os.path.join(args.workdir, "aux.sol")) as f:
        y = np.array([float(v) for v in f.readline().split()])
    lamQ, lmin, eps, R_cert = certify(A, Q, M, y, nd)
    out = dict(b_factor=args.b_factor, b_scale=args.b_scale, csdp_exit=proc.returncode,
               lambda_Q=lamQ, lambda_min_S=lmin, eps=eps, R_certified=R_cert,
               R_rounded=round_up_2sig(R_cert))
    print(json.dumps(out))
    with open(os.path.join(args.workdir, "trace_bound.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
