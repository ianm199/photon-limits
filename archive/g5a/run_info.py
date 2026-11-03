"""Reads a cuLoRADS run folder: SDPA y = -dual / s (s detected as in archive/culorads/g2a/certify_run.py), plus the
numbers the G5a tables need (solver time, outer and inner iterations, final rank, peak GPU memory).

Usage: run_info.py <run-dir> <instance.dat-s> [--write-y y.txt]
Prints one JSON object. Uncertified: c.y here is the solver's raw objective, not a bound.
"""
import json
import math
import os
import re
import sys

import h5py
import numpy as np

run, sdpa = sys.argv[1], sys.argv[2]
write_y = sys.argv[sys.argv.index("--write-y") + 1] if "--write-y" in sys.argv else None

meta = json.load(open(os.path.join(run, "meta.json")))
out = open(os.path.join(run, "stdout.txt"), errors="replace").read()


def last(pat):
    ms = re.findall(pat, out)
    return ms[-1] if ms else None


info = dict(run=os.path.basename(run), label=meta["label"], instance=meta["instance"],
            instance_sha256=meta["instance_sha256"], command=meta["command"], wall_seconds=meta["wall_seconds"],
            exit_code=meta["exit_code"])
info["solver_seconds"] = float(last(r"Problem Solved ✅ \(([0-9.]+) seconds") or last(r"Elapsed ✅ \(([0-9.]+) seconds") or "nan")
info["status"] = "solved" if "Problem Solved" in out else "not solved"
ranks = re.findall(r"(?:Updated|Maximum|Initial) Ranks: \[([0-9, ]+)\]", out)
info["final_rank"] = ranks[-1] if ranks else None
info["max_rank_reached"] = "Maximum Ranks Reached" in out
outer = inner = 0
lastrow = None
for ln in out.splitlines():
    m = re.match(r"\s*│\s*(\d+)\s*│\s*(\d+)\s*│", ln)
    if m:
        lastrow = (int(m.group(1)), int(m.group(2)))
        outer += 1
    elif lastrow is not None:
        inner += lastrow[1]
        lastrow = None
if lastrow is not None:
    inner += lastrow[1]
info["outer_iteration_rows"] = outer
info["inner_iterations_sum"] = inner
for key, pat in [("primal_obj", r"primal objective value\s*│\s*([-0-9.e+]+)"),
                 ("dual_obj", r"dual objective value\s*│\s*([-0-9.e+]+)"),
                 ("pinf_dimacs", r"primal infeasibility \(DIMACS\)\s*│\s*([-0-9.e+]+)"),
                 ("dinf_dimacs", r"dual infeasibility \(DIMACS\)\s*│\s*([-0-9.e+]+)"),
                 ("gap_dimacs", r"primal dual gap \(DIMACS\)\s*│\s*([-0-9.e+]+)")]:
    v = last(pat)
    info[key] = float(v) if v is not None else None
sp = os.path.join(run, "gpu-samples.csv")
if os.path.exists(sp):
    mems = [int(re.search(r"(\d+) MiB", ln.split(",")[2]).group(1)) for ln in open(sp) if ln.count(",") >= 4 and "MiB" in ln]
    info["peak_gpu_mem_mib"] = max(mems) if mems else None

mat = [f for f in os.listdir(run) if f.endswith(".out.mat")]
if mat:
    dual = np.array(h5py.File(os.path.join(run, mat[0]), "r")["dual"]).ravel().astype("<f8")
    with open(sdpa) as g:
        lines = []
        while len(lines) < 4:
            ln = g.readline()
            if not ln.startswith(('"', '*')):
                lines.append(ln)
    c = np.array([float(t) for t in lines[3].split()])
    raw_naive = float(c @ -dual)
    s = 1.0
    if info["dual_obj"] and raw_naive > 0:
        ratio = raw_naive / abs(info["dual_obj"])
        p10 = 10.0 ** round(math.log10(ratio))
        if abs(ratio / p10 - 1) < 0.01:
            s = p10
    y = -dual / s
    info["dual_scale_s"] = s
    info["raw_c_dot_y"] = float(c @ y)
    if write_y:
        np.savetxt(write_y, y, fmt="%.17g")
        info["y_file"] = write_y
print(json.dumps(info, indent=1))
