"""Convert a cuLoRADS run folder to y.npy (y = -dual / s), run the certifier, and print a summary.
Usage: certify_run.py <run-dir> <instance.dat-s> <instance.json> [certify-binary]

cuLoRADS reports objectives in the original units but returns `dual` multiplied by a power of ten on instances whose c is
large (G1: factor 1000). s is read off the run itself: s = 10^round(log10(c^T(-dual) / |solver dual objective|)), applied
only when the ratio is within 1% of that power of ten. The certifier does not depend on s: any y it is handed is checked
from scratch, so a wrong s shows up as a worse certified bound, never as a false one.

Writes <run-dir>/y.npy (scaled), y_naive.npy (y = -dual), certificate.json, certificate_naive.json, summary.json.
"""
import json, math, os, re, subprocess, sys
import h5py
import numpy as np

run, sdpa, meta = sys.argv[1:4]
certify = sys.argv[4] if len(sys.argv) > 4 else os.path.join(os.path.dirname(os.path.abspath(sdpa)), "..", "certifier", "bin", "certify")
mat = [f for f in os.listdir(run) if f.endswith(".out.mat")]
if not mat:
    print(json.dumps({"run": run, "status": "no out.mat"})); sys.exit(1)
f = h5py.File(os.path.join(run, mat[0]), "r")
dual = np.array(f["dual"]).ravel().astype("<f8")
y_naive = -dual

# c from the SDPA header (after comment lines: m, block count, block sizes, c)
with open(sdpa) as g:
    lines = []
    while len(lines) < 4:
        ln = g.readline()
        if not ln.startswith(('"', '*')):
            lines.append(ln)
m = int(lines[0].split()[0])
c = np.array([float(t) for t in lines[3].replace(",", " ").split()])
assert len(c) == m == len(y_naive), (len(c), m, len(y_naive))

out = open(os.path.join(run, "stdout.txt"), errors="replace").read()
def last(pat):
    ms = re.findall(pat, out)
    return ms[-1] if ms else None

raw_naive = float(c @ y_naive)
dual_obj = last(r"dual objective value\s*│\s*([-0-9.e+]+)")
s = 1.0
if dual_obj is not None and float(dual_obj) != 0 and raw_naive > 0:
    ratio = raw_naive / abs(float(dual_obj))
    p10 = 10.0 ** round(math.log10(ratio))
    if abs(ratio / p10 - 1) < 0.01:
        s = p10
y = y_naive / s
np.save(os.path.join(run, "y.npy"), y)
np.save(os.path.join(run, "y_naive.npy"), y_naive)
raw = float(c @ y)

def run_certify(yfile, outfile):
    p = subprocess.run([certify, "--sdpa", sdpa, "--meta", meta, "--y", yfile, "--out", outfile], capture_output=True, text=True)
    return p, (json.load(open(outfile)) if os.path.exists(outfile) else {})

p, cert = run_certify(os.path.join(run, "y.npy"), os.path.join(run, "certificate.json"))
pn, cert_naive = run_certify(os.path.join(run, "y_naive.npy"), os.path.join(run, "certificate_naive.json")) if s != 1.0 else (None, {})

runmeta = json.load(open(os.path.join(run, "meta.json")))
# Iteration counts: each log table restarts "Iter"; sum the last row of every table. Column 2 is inner iterations.
outer = inner = tables = 0
lastrow = None
for ln in out.splitlines():
    mrow = re.match(r"\s*│\s*(\d+)\s*│\s*(\d+)\s*│", ln)
    if mrow:
        lastrow = (int(mrow.group(1)), int(mrow.group(2)))
        outer += 1
    elif lastrow is not None:
        inner += lastrow[1]; tables += 1; lastrow = None
if lastrow is not None:
    inner += lastrow[1]; tables += 1
solved_s = last(r"Problem Solved ✅ \(([0-9.]+) seconds")
peak = None
sp = os.path.join(run, "gpu-samples.csv")
if os.path.exists(sp):
    mems = [int(re.search(r"(\d+) MiB", ln.split(",")[2]).group(1)) for ln in open(sp) if ln.count(",") >= 4 and "MiB" in ln]
    peak = max(mems) if mems else None
def short(c_):
    return {k: c_.get(k) for k in ("raw_objective", "delta", "certified_physical_bound", "status")} | {"objective_increase": (c_.get("correction") or {}).get("objective_increase")}
summary = dict(run=os.path.basename(run), label=runmeta["label"], command=runmeta["command"], wall_seconds=runmeta["wall_seconds"],
               solver_reported_seconds=float(solved_s) if solved_s else None, outer_iteration_rows=outer, inner_iterations_sum=inner, log_tables=tables,
               solver_primal_obj=last(r"primal objective value\s*│\s*([-0-9.e+]+)"), solver_dual_obj=dual_obj,
               solver_gap_dimacs=last(r"primal dual gap \(DIMACS\)\s*│\s*([-0-9.e+]+)"),
               status="solved" if "Problem Solved" in out else ("time_limit" if runmeta["exit_code"] == 0 else "failed"),
               exit_code=runmeta["exit_code"], peak_gpu_mem_mib=peak, dual_scale_s=s, raw_c_dot_y=raw, raw_c_dot_y_naive=raw_naive,
               certify_exit=p.returncode, certify_stderr=(p.stderr.strip()[-500:] if p.returncode else ""),
               certificate=short(cert), certificate_naive=short(cert_naive) if cert_naive else None)
json.dump(summary, open(os.path.join(run, "summary.json"), "w"), indent=1)
print(json.dumps(summary, indent=1))
