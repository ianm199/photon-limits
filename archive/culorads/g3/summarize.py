"""Per-run table for G3: time, inner iterations, time per inner iteration, mean GPU / memory utilization, power, cost.
Usage: summarize.py <run-dir>...   (run dirs need summary.json and meta.json; utilization from gpu-util-mem.csv if present,
else from the older gpu-samples.csv, which has no memory utilization.)
Prints one JSON object per run, then a markdown table."""
import csv, json, os, sys
from datetime import datetime, timezone


def ts(s):
    return datetime.strptime(s.strip(), "%Y/%m/%d %H:%M:%S.%f").replace(tzinfo=timezone.utc)


def num(s):
    return float(s.strip().split()[0])


def samples(run, start, end):
    rows = []
    p = os.path.join(run, "gpu-util-mem.csv")
    if os.path.exists(p):
        r = csv.reader(open(p))
        next(r)
        for t, ug, um, mu, pw, sm, mm in r:
            rows.append((ts(t), num(ug), num(um), num(mu), num(pw), num(sm)))
    else:
        for t, ug, mu, pw, sm in csv.reader(open(os.path.join(run, "gpu-samples.csv"))):
            rows.append((ts(t), num(ug), None, num(mu), num(pw), num(sm)))
    return [x for x in rows if start <= x[0] <= end]


def mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


out = []
for run in sys.argv[1:]:
    s = json.load(open(os.path.join(run, "summary.json")))
    m = json.load(open(os.path.join(run, "meta.json")))
    start = datetime.fromisoformat(m["start"].replace("Z", "+00:00"))
    end = datetime.fromisoformat(m["end"].replace("Z", "+00:00"))
    rows = samples(run, start, end)
    t = s["solver_reported_seconds"]
    it = s["inner_iterations_sum"]
    out.append(dict(run=os.path.basename(run), gpu=m["gpu"], solver_s=t, wall_s=m["wall_seconds"], inner_iters=it,
                    us_per_inner_iter=t / it * 1e6, n_samples=len(rows),
                    gpu_util_mean=mean([x[1] for x in rows]), mem_util_mean=mean([x[2] for x in rows]),
                    mem_used_max_mib=max(x[3] for x in rows), power_w_mean=mean([x[4] for x in rows]),
                    sm_mhz_mean=mean([x[5] for x in rows]), certified=s["certificate"]["certified_physical_bound"],
                    delta=s["certificate"]["delta"], dual_scale=s["dual_scale_s"]))
for o in out:
    print(json.dumps(o))
print()
print("| run | GPU | solver s | inner iters | us/iter | GPU util % | mem util % | power W | SM MHz | certified |")
print("|---|---|---|---|---|---|---|---|---|---|")
f = lambda x, d=1: "n/a" if x is None else f"{x:.{d}f}"
for o in out:
    print(f"| {o['run'][:16]} | {o['gpu']} | {o['solver_s']:.1f} | {o['inner_iters']:,} | {o['us_per_inner_iter']:.1f} | "
          f"{f(o['gpu_util_mean'])} | {f(o['mem_util_mean'])} | {f(o['power_w_mean'], 0)} | {f(o['sm_mhz_mean'], 0)} | {o['certified']:.7f} |")
