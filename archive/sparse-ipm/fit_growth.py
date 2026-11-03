"""Growth fits of per-iteration time and memory from sparse_ipm.py timing runs.

Reads runs/*-sparse-ipm-timing-<L>-<mode>/trace.jsonl, takes the median over
iterations of each phase, fits t = a N^k by least squares in log-log over the
given sizes, and projects to 7 lambda (N = 78,400) and 100 lambda^2 (N = 160,000).

  pod/py.sh archive/sparse-ipm/fit_growth.py runs/<stamp>-c8a.16xlarge-sparse-ipm-timing [--min-N 3000]
"""

import glob
import json
import sys

import numpy as np

SIZES = {"L1": 1600, "L1p5": 3600, "L2": 6400, "L2p5": 10000, "L3": 14400}
TARGETS = {"7λ": 78400, "100λ²": 160000}


def load(prefix, mode):
    out = {}
    for L, N in SIZES.items():
        f = glob.glob(f"{prefix}-{L}-{mode}/trace.jsonl")
        if not f:
            continue
        recs = [json.loads(line) for line in open(f[0])]
        recs = [r for r in recs if "phase_s" in r]
        if not recs:
            continue
        phases = sorted({k for r in recs for k in r["phase_s"]})
        med = {p: float(np.median([r["phase_s"].get(p, 0.0) for r in recs])) for p in phases}
        med["total"] = float(np.median([r["iter_s"] for r in recs]))
        med["peak_rss_gb"] = max(r["peak_rss_gb"] for r in recs)
        out[N] = med
    return out


def fit(Ns, ts):
    Ns, ts = np.asarray(Ns, float), np.asarray(ts, float)
    ok = ts > 0
    if ok.sum() < 2:
        return None
    k, loga = np.polyfit(np.log(Ns[ok]), np.log(ts[ok]), 1)
    return k, np.exp(loga)


def main():
    prefix = sys.argv[1]
    min_N = int(sys.argv[sys.argv.index("--min-N") + 1]) if "--min-N" in sys.argv else 3000
    res = {}
    for mode in ("dense", "sparse"):
        data = load(prefix, mode)
        if not data:
            continue
        Ns = [N for N in sorted(data) if N >= min_N]
        keys = sorted({k for N in data for k in data[N]})
        rows = {}
        for key in keys:
            f = fit(Ns, [data[N].get(key, 0.0) for N in Ns])
            if f is None:
                continue
            k, a = f
            rows[key] = dict(k=round(k, 2), measured={N: round(data[N].get(key, 0.0), 3) for N in sorted(data)},
                             projected={t: float("%.3g" % (a * N ** k)) for t, N in TARGETS.items()})
        res[mode] = dict(fit_sizes=Ns, phases=rows)
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
