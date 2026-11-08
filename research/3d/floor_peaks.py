"""Resonance position and height of a BOR or Meep spectrum, per grid, extrapolated to h -> 0.

  floor_peaks.py RUN_DIR [RUN_DIR ...] [--meep] [--out peaks.json]

BOR: reads every "validate" record (f, s, eta_rad) from RUN_DIR/trace.jsonl and groups by s.
Meep: reads "mask" and "stair" records (res, freqs, eta_rad_spec). For each grid it fits
  eta(f) = A / (1 + ((f - f0) / g)^2) + B + C (f - 1)
by least squares, and reports f0, the fitted peak, the half width g and eta(1). Then it
extrapolates f0, the peak height and eta(1) in h = 1 / res with h^1, h^2 and a fitted order from
the three finest grids (bor_design.richardson). A grid spacing is in lambda at f = 1.
"""

from __future__ import annotations

import argparse
import json
import os

import numpy as np
from scipy.optimize import curve_fit


def richardson(hs, vals):
    hs, vals = np.asarray(hs, float), np.asarray(vals, float)
    o = np.argsort(hs)
    h, v = hs[o], vals[o]
    out = {}
    if len(h) >= 2:
        out["p1_last2"] = float(v[0] - (v[1] - v[0]) / (h[1] - h[0]) * h[0])
        out["p2_last2"] = float(v[0] - (v[1] - v[0]) / (h[1] ** 2 - h[0] ** 2) * h[0] ** 2)
    if len(h) >= 3:
        for pp in (1.0, 2.0):
            A = np.stack([np.ones(3), h[:3] ** pp], 1)
            c, *_ = np.linalg.lstsq(A, v[:3], rcond=None)
            out[f"p{int(pp)}_3"] = float(c[0])
        A = np.stack([np.ones(3), h[:3], h[:3] ** 2], 1)
        out["p12_3"] = float(np.linalg.solve(A, v[:3])[0])
        # fitted order through the three finest by bisection
        def resid(pp):
            A = np.stack([np.ones(2), h[:2] ** pp], 1)
            c = np.linalg.solve(A, v[:2])
            return c[0] + c[1] * h[2] ** pp - v[2]
        lo, hi = 0.25, 4.0
        if resid(lo) * resid(hi) < 0:
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                lo, hi = (lo, mid) if resid(lo) * resid(mid) <= 0 else (mid, hi)
            pf = 0.5 * (lo + hi)
            A = np.stack([np.ones(2), h[:2] ** pf], 1)
            out["p_fit"], out["fit"] = float(pf), float(np.linalg.solve(A, v[:2])[0])
    return out


def model(f, A, f0, g, B, C):
    return A / (1 + ((f - f0) / g) ** 2) + B + C * (f - 1)


def fit(fs, es):
    fs, es = np.asarray(fs, float), np.asarray(es, float)
    o = np.argsort(fs)
    fs, es = fs[o], es[o]
    k = int(np.argmax(es))
    p0 = [es[k], fs[k], 0.004, 0.3, 0.0]
    p, cov = curve_fit(model, fs, es, p0=p0, maxfev=20000)
    res = es - model(fs, *p)
    # vertex of a parabola through log eta at the top three points, an independent peak estimate
    k = min(max(k, 1), len(fs) - 2)
    c = np.polyfit(fs[k - 1:k + 2], np.log(es[k - 1:k + 2]), 2)
    return dict(A=float(p[0]), f0=float(p[1]), g=float(abs(p[2])), B=float(p[3]), C=float(p[4]),
                peak=float(model(p[1], *p)), eta1=float(model(1.0, *p)), fit_rms=float(np.sqrt(np.mean(res**2))),
                f0_sd=float(np.sqrt(cov[1, 1])) if np.all(np.isfinite(cov)) else None,
                f0_parabola=float(-c[1] / (2 * c[0])), f_range=[float(fs[0]), float(fs[-1])], n=len(fs),
                eta1_data=float(es[np.argmin(np.abs(fs - 1))]) if np.min(np.abs(fs - 1)) < 1e-9 else None)


def load(dirs, meep):
    by = {}
    for d in dirs:
        for line in open(os.path.join(d, "trace.jsonl")):
            r = json.loads(line)
            if meep and r.get("case") in ("mask", "stair") and "eta_rad_spec" in r:
                key = float(r["res"])
                for f, e in zip(r["freqs"], r["eta_rad_spec"]):
                    by.setdefault(key, {})[round(f, 6)] = e
            elif not meep and r.get("case") == "validate":
                key = round(1 / ((r["h"] / r["f"]) / r.get("shrink", 1.0)), 3)
                by.setdefault(key, {})[round(r["f"], 6)] = r["eta_rad"]
    return by


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--meep", action="store_true")
    ap.add_argument("--fmin", type=float, default=0.0)
    ap.add_argument("--fmax", type=float, default=9.0)
    ap.add_argument("--out")
    a = ap.parse_args()
    by = load(a.dirs, a.meep)
    rows = []
    for res in sorted(by):
        d = {f: e for f, e in by[res].items() if a.fmin <= f <= a.fmax}
        if len(d) < 5:
            continue
        r = fit(list(d), list(d.values()))
        r["res"] = res
        rows.append(r)
        print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}))
    hs = [1 / r["res"] for r in rows]
    ex = {q: richardson(hs, [r[q] for r in rows]) for q in ("f0", "peak", "eta1", "g")}
    for q, v in ex.items():
        print(q, json.dumps({k: round(x, 6) for k, x in v.items()}))
    if a.out:
        json.dump({"grids": rows, "extrapolations": ex, "dirs": a.dirs}, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
