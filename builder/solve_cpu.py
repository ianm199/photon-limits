"""CPU reference solves of an SDPA y-problem read back from its .dat-s file.

Solvers:
  scs       SCS (Python), from the problem as parsed by sdpa_read.py
  clarabel  Clarabel (Python), from the problem as parsed by sdpa_read.py.
            Interior point with dense PSD scaling blocks; only for small n.
  csdp      CSDP 6.1.1 binary, which parses the .dat-s file itself.

Every solve writes runs/<timestamp>-cpu-<instance>-<solver>/ with result.json
and y.txt (one multiplier per line, "%.17g"), and appends a line to
ledger.jsonl.

Usage: python3 builder/solve_cpu.py instances/<name>.dat-s --solver scs [--eps 1e-9]
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import subprocess
import sys
import time

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sdpa_read import SdpaData, eval_F, read_sdpa  # noqa: E402
from sdpa_write import sha256_file  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SQRT2 = np.sqrt(2.0)


def conic_form(data: SdpaData, upper: bool):
    """Builds (A, b, nonneg_rows, psd_sizes) with s = b - A y = vec(F(y)).

    LP blocks come first (concatenated), then each SDP block as a scaled
    triangle: lower triangle column-major for SCS (upper=False), upper
    triangle column-major for Clarabel (upper=True). Off-diagonal entries are
    scaled by sqrt(2) so the vector inner product equals the trace one.
    """
    lp_off = {}
    sdp_off = {}
    nl = 0
    for b, size in enumerate(data.block_sizes):
        if size < 0:
            lp_off[b] = nl
            nl += -size
    row = nl
    psd_sizes = []
    for b, size in enumerate(data.block_sizes):
        if size > 0:
            sdp_off[b] = row
            row += size * (size + 1) // 2
            psd_sizes.append(size)
    nrows = row

    def entries(k):
        rr, vv = [], []
        for b, size in enumerate(data.block_sizes):
            blk = data.blocks[k][b]
            if size < 0:
                nz = np.flatnonzero(blk)
                rr.append(lp_off[b] + nz)
                vv.append(blk[nz])
            else:
                coo = sp.triu(blk).tocoo()
                i, j = coo.row.astype(np.int64), coo.col.astype(np.int64)  # i <= j
                n = size
                if upper:
                    idx = j * (j + 1) // 2 + i
                else:
                    # lower triangle entry (j, i), column i, column-major
                    idx = i * n - i * (i - 1) // 2 + (j - i)
                scale = np.where(i == j, 1.0, SQRT2)
                rr.append(sdp_off[b] + idx)
                vv.append(coo.data * scale)
        if not rr:
            return np.zeros(0, dtype=np.int64), np.zeros(0)
        return np.concatenate(rr), np.concatenate(vv)

    r0, v0 = entries(0)
    bvec = np.zeros(nrows)
    np.add.at(bvec, r0, -v0)
    rows, cols, vals = [], [], []
    for k in range(1, data.m + 1):
        r, v = entries(k)
        rows.append(r)
        cols.append(np.full(r.shape, k - 1))
        vals.append(-v)
    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(nrows, data.m))
    return A, bvec, nl, psd_sizes


def solve_scs(data: SdpaData, eps: float, max_iters: int, time_limit: float):
    import scs

    A, b, nl, psd = conic_form(data, upper=False)
    cone = {"l": nl, "s": psd}
    solver = scs.SCS({"A": A, "b": b, "c": data.c}, cone, eps_abs=eps, eps_rel=eps,
                     max_iters=max_iters, time_limit_secs=time_limit, verbose=True,
                     acceleration_lookback=10)
    sol = solver.solve()
    info = sol["info"]
    return np.asarray(sol["x"]), {
        "status": info["status"],
        "iterations": int(info["iter"]),
        "solver_primal_obj": float(info["pobj"]),
        "solver_dual_obj": float(info["dobj"]),
        "solve_time_s": float(info["solve_time"]) / 1e3 + float(info["setup_time"]) / 1e3,
        "solver_version": scs.__version__,
        "settings": {"eps_abs": eps, "eps_rel": eps, "max_iters": max_iters},
    }


def solve_clarabel(data: SdpaData, eps: float, max_iters: int, time_limit: float):
    import clarabel

    A, b, nl, psd = conic_form(data, upper=True)
    cones = []
    if nl:
        cones.append(clarabel.NonnegativeConeT(nl))
    cones += [clarabel.PSDTriangleConeT(n) for n in psd]
    s = clarabel.DefaultSettings()
    s.tol_gap_abs = eps
    s.tol_gap_rel = eps
    s.tol_feas = eps
    s.max_iter = max_iters
    s.time_limit = time_limit
    s.verbose = True
    P = sp.csc_matrix((data.m, data.m))
    t = time.time()
    sol = clarabel.DefaultSolver(P, data.c, A.tocsc(), b, cones, s).solve()
    return np.asarray(sol.x), {
        "status": str(sol.status),
        "iterations": int(sol.iterations),
        "solver_primal_obj": float(sol.obj_val),
        "solver_dual_obj": float(sol.obj_val_dual),
        "solve_time_s": time.time() - t,
        "solver_version": clarabel.__version__,
        "settings": {"tol_gap_abs": eps, "tol_gap_rel": eps, "tol_feas": eps, "max_iter": max_iters},
    }


def solve_csdp(path: str, run_dir: str, m: int, eps: float, max_iters: int):
    # CSDP reads its parameters from ./param.csdp in the working directory.
    param = (f"axtol={eps:g}\natytol={eps:g}\nobjtol={eps:g}\npinftol=1.0e8\ndinftol=1.0e8\n"
             f"maxiter={max_iters}\nminstepfrac=0.90\nmaxstepfrac=0.97\nminstepp=1.0e-8\n"
             "minstepd=1.0e-8\nusexzgap=1\ntweakgap=0\naffine=0\nprintlevel=1\nperturbobj=1\n"
             "fastmode=0\n")
    with open(os.path.join(run_dir, "param.csdp"), "w") as f:
        f.write(param)
    t = time.time()
    proc = subprocess.run(["csdp", os.path.abspath(path), "csdp.sol"], cwd=run_dir,
                          capture_output=True, text=True)
    elapsed = time.time() - t
    with open(os.path.join(run_dir, "csdp.log"), "w") as f:
        f.write(proc.stdout + proc.stderr)
    status_map = {0: "solved", 1: "primal_infeasible", 2: "dual_infeasible",
                  3: "partial_success", 4: "max_iter", 5: "stuck_at_edge_primal",
                  6: "stuck_at_edge_dual", 7: "lack_of_progress", 8: "singular_or_error",
                  9: "numerical_error"}
    with open(os.path.join(run_dir, "csdp.sol")) as f:
        y = np.array([float(v) for v in f.readline().split()])
    if y.shape[0] != m:
        raise RuntimeError(f"csdp returned {y.shape[0]} multipliers, expected {m}")

    def grab(label):
        mm = re.search(label + r"\s*[:=]\s*([-+0-9.eE]+)", proc.stdout)
        return float(mm.group(1)) if mm else None

    it = re.findall(r"^Iter:\s*(\d+)", proc.stdout, flags=re.M)
    return y, {
        "status": status_map.get(proc.returncode, f"exit_{proc.returncode}"),
        "iterations": int(it[-1]) if it else None,
        "solver_primal_obj": grab("Primal objective value"),
        "solver_dual_obj": grab("Dual objective value"),
        "solve_time_s": elapsed,
        "solver_version": "6.1.1",
        "settings": {"axtol": eps, "atytol": eps, "objtol": eps, "maxiter": max_iters},
    }


def block_min_eigs(data: SdpaData, y: np.ndarray):
    out = []
    for blk, size in zip(eval_F(data, y), data.block_sizes):
        if size < 0:
            out.append(float(np.min(blk)))
        else:
            out.append(float(np.linalg.eigvalsh(blk)[0]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("datfile")
    ap.add_argument("--solver", required=True, choices=["scs", "clarabel", "csdp"])
    ap.add_argument("--eps", type=float, default=1e-9)
    ap.add_argument("--max-iters", type=int, default=None)
    ap.add_argument("--time-limit", type=float, default=3600.0)
    ap.add_argument("--tag", default="", help="suffix for the run folder name")
    args = ap.parse_args(argv)

    datfile = args.datfile
    name = os.path.basename(datfile)[: -len(".dat-s")]
    meta_path = datfile[: -len(".dat-s")] + ".json"
    with open(meta_path) as f:
        meta = json.load(f)
    sha = sha256_file(datfile)
    if sha != meta["sha256"]:
        raise SystemExit(f"sha256 mismatch: file {sha} vs metadata {meta['sha256']}")

    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_name = f"{stamp}-cpu-{name}-{args.solver}" + (f"-{args.tag}" if args.tag else "")
    run_dir = os.path.join(ROOT, "runs", run_name)
    os.makedirs(run_dir, exist_ok=False)

    data = read_sdpa(datfile)
    if args.solver == "scs":
        y, info = solve_scs(data, args.eps, args.max_iters or 2_000_000, args.time_limit)
    elif args.solver == "clarabel":
        y, info = solve_clarabel(data, args.eps, args.max_iters or 500, args.time_limit)
    else:
        y, info = solve_csdp(datfile, run_dir, data.m, args.eps, args.max_iters or 500)

    obj = float(data.c @ y)
    sense = meta["sense"]
    phys = sense["scale"] * obj + sense["offset"]
    mins = block_min_eigs(data, y)
    expected = meta.get("expected", {}).get("value")
    result = {
        "instance": name,
        "sha256": sha,
        "solver": args.solver,
        "hardware": "cpu",
        "objective": obj,
        "physical_bound": phys,
        "certified": False,
        "block_min_eig_of_F": mins,
        "expected": expected,
        "rel_err_vs_expected": (abs(phys - expected) / max(1.0, abs(expected))) if expected is not None else None,
        **info,
    }
    with open(os.path.join(run_dir, "result.json"), "w") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    with open(os.path.join(run_dir, "y.txt"), "w") as f:
        f.write("".join("%.17g\n" % v for v in y))
    ledger = {
        "time": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "instance": name,
        "sha256": sha,
        "solver": f"{args.solver}-{info['solver_version']}",
        "hardware": "cpu",
        "status": info["status"],
        "objective": obj,
        "physical_bound": phys,
        "certified_bound": None,
        "usd": 0,
        "run_dir": os.path.relpath(run_dir, ROOT),
    }
    with open(os.path.join(ROOT, "ledger.jsonl"), "a") as f:
        f.write(json.dumps(ledger) + "\n")
    print(json.dumps({k: result[k] for k in ("instance", "solver", "status", "objective",
                                             "physical_bound", "block_min_eig_of_F",
                                             "rel_err_vs_expected", "solve_time_s")}))
    return result


if __name__ == "__main__":
    main()
