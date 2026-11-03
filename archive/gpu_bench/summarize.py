"""Per-inner-iteration cost from solver-solve run folders (trace.jsonl + timing.jsonl).

Usage: python3 archive/gpu_bench/summarize.py <run-dir>...
Device time is the sum of the operator kernels (outer_product, spmv_a, spmv_at, spmm_s, transfer) as timed
on the host with a sync after every kernel. Wall is iter_ns. Outers with fewer than MIN_INNER inner
iterations are dominated by the host eigenvalue step and are left out of the medians.
"""
import json
import statistics
import sys

DEV = ("outer_product", "spmv_a", "spmv_at", "spmm_s", "transfer")
MIN_INNER = 100


def load(d):
    tr = [json.loads(l) for l in open(f"{d}/trace.jsonl")]
    tm = [json.loads(l) for l in open(f"{d}/timing.jsonl")]
    rows = []
    for t, m in zip(tr, tm):
        ns = {k["kernel"]: k["ns"] for k in m["kernels"]}
        calls = {k["kernel"]: k["calls"] for k in t["kernels"]}
        rows.append(dict(iter=t["iter"], inner=t["inner_iters"], rank=t["rank"][0], wall_ns=m["iter_ns"],
                         elapsed_s=m["elapsed_ns"] / 1e9, dev_ns=sum(ns[k] for k in DEV), ns=ns, calls=calls))
    return rows


def summary(d):
    rows = load(d)
    big = [r for r in rows if r["inner"] >= MIN_INNER]
    inner = sum(r["inner"] for r in rows)
    out = dict(run=d.rstrip("/").split("/")[-1], outer=len(rows), inner=inner, elapsed_s=round(rows[-1]["elapsed_s"], 1),
               steady_outers=[r["iter"] for r in big],
               median_dev_ms=round(statistics.median(r["dev_ns"] / r["inner"] / 1e6 for r in big), 2),
               median_wall_ms=round(statistics.median(r["wall_ns"] / r["inner"] / 1e6 for r in big), 2),
               pooled_dev_ms=round(sum(r["dev_ns"] for r in big) / sum(r["inner"] for r in big) / 1e6, 2),
               pooled_wall_ms=round(sum(r["wall_ns"] for r in big) / sum(r["inner"] for r in big) / 1e6, 2))
    k = {}
    for name in DEV + ("lbfgs", "vector", "eig"):
        tot = sum(r["ns"][name] for r in big)
        c = sum(r["calls"].get(name, 0) for r in big)
        k[name] = dict(ms_per_inner=round(tot / sum(r["inner"] for r in big) / 1e6, 3), ms_per_call=round(tot / max(c, 1) / 1e6, 3))
    out["kernels"] = k
    out["per_outer"] = [dict(iter=r["iter"], inner=r["inner"], rank=r["rank"], dev_ms=round(r["dev_ns"] / max(r["inner"], 1) / 1e6, 2),
                             wall_ms=round(r["wall_ns"] / max(r["inner"], 1) / 1e6, 2)) for r in rows]
    return out


if __name__ == "__main__":
    for d in sys.argv[1:]:
        print(json.dumps(summary(d)))
