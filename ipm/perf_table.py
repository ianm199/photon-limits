"""One table of solver performance across runs: per-iteration seconds, phase times, memory
peaks and the share of spec peak each compute- or bandwidth-bound phase reaches.

  perf_table.py                         # one summary row per run, newest last
  perf_table.py --glob '*L3*' --csv t.csv   # also every iteration as CSV rows
  perf_table.py --phases                # add the median seconds of every phase

Reads runs/*/trace.jsonl (solver runs) and runs/*/results.jsonl (bench_worker time jobs).
The GPU comes from the trace's env stamp, or from the run directory name for older runs.
Share of peak uses spec dense rates: flops for the GEMMs (fp64, or TF32 in mixed-precision
iterations), W = S^-1 by potri, the Schur Cholesky and the X and S Cholesky in `update`;
bytes for the Lanczos matvecs (two triangle reads and one full read of an n x n matrix).
Under --lowmem the `steps` phase also refactors X and S, so lanczos_pct reads low there.
Mirror runs (solve_mirror) get no share-of-peak columns: their block products differ from
the model above.
"""
import argparse
import csv
import glob
import json
import os
import re
import statistics

# spec dense peaks: fp64 tensor TFLOPS, TF32 tensor TFLOPS, HBM TB/s
PEAKS = {
    "H100 SXM": (67.0, 495.0, 3.35),
    "H100 NVL": (60.0, 418.0, 3.9),
    "H100 PCIe": (51.0, 378.0, 2.0),
    "H200": (67.0, 495.0, 4.8),
}
GPU_FROM_DIR = [("H100SXM", "H100 SXM"), ("H100-80GB-HBM3", "H100 SXM"), ("H100NVL", "H100 NVL"),
                ("H100PCIe", "H100 PCIe"), ("H200", "H200")]
GPU_FROM_NAME = [("H100 80GB HBM3", "H100 SXM"), ("H100 NVL", "H100 NVL"), ("H100 PCIe", "H100 PCIe"),
                 ("H200", "H200")]
GEMM_PHASES = ("pred.gemm", "hc.gemm", "corr.gemm")


def gpu_class(env, run):
    name = (env or {}).get("gpu") or ""
    for key, cls in GPU_FROM_NAME:
        if key in name:
            return cls
    for key, cls in GPU_FROM_DIR:
        if key in run:
            return cls
    return name or ("cpu" if re.search(r"desktop|c8a|c7a", run) else "?")


def size_of(start, result, run):
    """N (pixels) from the K-product info, the result file or the run name."""
    if start.get("L"):
        return int(start["L"]) ** 2
    if result and result.get("N"):
        return int(result["N"])
    m = re.search(r"-L(\d+)(p5)?-", run)
    if m:
        lam = int(m.group(1)) + (0.5 if m.group(2) else 0.0)
        return int(40 * lam) ** 2
    return None


def model(rec, N, start, peaks):
    """Share of spec peak for the modelled phases of one iteration record."""
    ph = rec.get("phase_s") or {}
    if not ph or not N or not peaks:
        return {}
    if start.get("mirror"):
        return {}
    fp64, tf32, bw = (p * 1e12 for p in peaks)
    cube = (N + 1) ** 3
    out = {}
    gemm_s = sum(ph.get(k, 0.0) for k in GEMM_PHASES)
    if gemm_s:
        rate = tf32 if rec.get("mp") else fp64
        out["gemm_pct"] = 100 * 3 * 8 * cube / gemm_s / rate
    if ph.get("w"):
        out["w_pct"] = 100 * (8 / 3) * cube / ph["w"] / fp64
    if ph.get("update"):
        out["update_pct"] = 100 * (8 / 3) * cube / ph["update"] / fp64
    m = 2 * N + 1
    if ph.get("schur_chol"):
        out["schur_chol_pct"] = 100 * (m ** 3 / 3) / ph["schur_chol"] / fp64
    lz = rec.get("lanczos") or []
    if lz and ph.get("steps"):
        nmv = sum(c[0] for c in lz)
        out["lanczos_pct"] = 100 * nmv * 32 * (N + 1) ** 2 / ph["steps"] / bw
    return out


def from_trace(path):
    run = os.path.basename(os.path.dirname(path))
    lines = [json.loads(l) for l in open(path) if l.strip()]
    if not lines:
        return None
    start = lines[0] if "start" in lines[0] else {}
    recs = [r for r in lines if "iter_s" in r]
    rp = os.path.join(os.path.dirname(path), "result.json")
    result = json.load(open(rp)) if os.path.exists(rp) else None
    env = start.get("env") or (result or {}).get("env")
    return dict(run=run, src="trace", env=env, start=start, N=size_of(start, result, run), recs=recs)


def from_bench(path):
    run = os.path.basename(os.path.dirname(path))
    out = []
    for l in open(path):
        r = json.loads(l)
        if "job" not in r or not r.get("iter_s") or not r.get("phase_s"):
            continue
        kop = dict(r.get("kop") or {})
        kop["mirror"] = kop.get("mirror") or "mirror" in r["job"] or '"mirror": true' in json.dumps(r.get("spec"))
        # one record per iteration time; phases and Lanczos are from the last iteration only
        recs = [dict(it=i, iter_s=t) for i, t in enumerate(r["iter_s"])]
        recs[-1].update(phase_s=r["phase_s"], lanczos=r.get("lanczos"), mp=bool(r.get("n_mp")),
                        pool_peak_gb=r.get("pool_peak_gb"))
        out.append(dict(run=f"{run}/{r['job'].removesuffix('.json')}", src="bench", env=kop.get("env"),
                        start=kop, N=size_of(kop, None, r["job"]), recs=recs))
    return out


def med(xs):
    xs = [x for x in xs if x is not None]
    return round(statistics.median(xs), 3) if xs else None


def summarize(r):
    peaks = PEAKS.get(gpu_class(r["env"], r["run"]))
    steady = [x for x in r["recs"] if x.get("it", 0) >= 2] or r["recs"]   # skip warm-up iterations
    models = [model(x, r["N"], r["start"], peaks) for x in steady]
    row = dict(run=r["run"], src=r["src"], gpu=gpu_class(r["env"], r["run"]), N=r["N"],
               mirror=bool(r["start"].get("mirror")), sha=(r["env"] or {}).get("solver_sha256"),
               iters=len(r["recs"]), iter_s=med(x["iter_s"] for x in steady),
               mp_iters=sum(1 for x in r["recs"] if x.get("mp")),
               pool_peak_gb=max([x.get("pool_peak_gb") or x.get("pool_gb") or 0 for x in r["recs"]] or [0]) or None,
               dev_peak_gb=max([x.get("dev_peak_gb") or 0 for x in r["recs"]] or [0]) or None)
    for k in ("gemm_pct", "w_pct", "schur_chol_pct", "update_pct", "lanczos_pct"):
        row[k] = med(m.get(k) for m in models)
    phases = {}
    for x in steady:
        for k, v in (x.get("phase_s") or {}).items():
            phases.setdefault(k, []).append(v)
    row["phases"] = {k: med(v) for k, v in phases.items()}
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs"))
    ap.add_argument("--glob", default="*", help="run directory pattern")
    ap.add_argument("--csv", help="write every iteration record as a CSV row here")
    ap.add_argument("--phases", action="store_true", help="print the median seconds of every phase")
    ap.add_argument("--all", action="store_true", help="include runs with only iteration times")
    a = ap.parse_args()
    runs = []
    for p in sorted(glob.glob(os.path.join(a.runs, a.glob, "trace.jsonl"))):
        r = from_trace(p)
        if r and r["recs"]:
            runs.append(r)
    for p in sorted(glob.glob(os.path.join(a.runs, a.glob, "results.jsonl"))):
        runs.extend(from_bench(p))
    rows = [summarize(r) for r in runs]
    if not a.all:
        rows = [w for w in rows if w["phases"]]
    cols = ["run", "gpu", "N", "mirror", "iters", "mp_iters", "iter_s", "gemm_pct", "w_pct", "schur_chol_pct",
            "update_pct", "lanczos_pct", "pool_peak_gb", "dev_peak_gb", "sha"]
    print("\t".join(cols))
    for w in rows:
        print("\t".join("-" if w[c] is None else (f"{w[c]:.0f}" if c.endswith("_pct") else str(w[c])) for c in cols))
        if a.phases and w["phases"]:
            top = sorted(w["phases"].items(), key=lambda kv: -(kv[1] or 0))
            print("\t  " + "  ".join(f"{k} {v}" for k, v in top))
    if a.csv:
        keys = set()
        flat = []
        for r in runs:
            peaks = PEAKS.get(gpu_class(r["env"], r["run"]))
            for x in r["recs"]:
                d = dict(run=r["run"], src=r["src"], gpu=gpu_class(r["env"], r["run"]), N=r["N"],
                         sha=(r["env"] or {}).get("solver_sha256"), it=x.get("it"), iter_s=x.get("iter_s"),
                         mp=x.get("mp"), pool_peak_gb=x.get("pool_peak_gb"), dev_peak_gb=x.get("dev_peak_gb"))
                d.update({f"ph.{k}": v for k, v in (x.get("phase_s") or {}).items()})
                d.update(model(x, r["N"], r["start"], peaks))
                keys.update(d)
                flat.append(d)
        order = ["run", "src", "gpu", "N", "sha", "it", "iter_s", "mp", "pool_peak_gb", "dev_peak_gb"]
        order += sorted(k for k in keys if k not in order)
        with open(a.csv, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=order)
            wr.writeheader()
            wr.writerows(flat)
        print(f"# {len(flat)} iteration rows -> {a.csv}")


if __name__ == "__main__":
    main()
