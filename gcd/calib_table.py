#!/usr/bin/env python3
"""Prints the calibration tables of docs/gcd-calibration.md from site/data/gcd-calibration.json.

est_s rescales a run's GCD wall time to an unloaded pod: wall x (unloaded seconds per factorization
from gcd/factor_bench.py at 8 threads) / (seconds per factorization measured inside the run). The
runs shared oversubscribed pods, so their own wall times overstate the cost 3-8x.
Usage: calib_table.py [JSON] [BENCH_JSONL]
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
J = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "site", "data", "gcd-calibration.json")
B = sys.argv[2] if len(sys.argv) > 2 else None
d = json.load(open(J))
bench = {}
if B:
    for line in open(B):
        r = json.loads(line)
        if r.get("threads") == "8":
            bench[int(r["L"])] = r["factor_s"]


def est(p):
    f = p["ncall"]["factor"]
    if not f or p["L"] not in bench:
        return None
    return p["gcd_s"] * bench[p["L"]] / (p["phases"]["factor"] / f)


rows = sorted(d["points"], key=lambda p: (p["imchi"], p["L"], "+".join(p["variant"]), p["tol"], p["k"], p["run"]))
print("| L | Im chi | k | variant | stop rule | iters | factorizations | certified eta | gap | wall s (loaded) | est. unloaded s | peak GB | run |")
print("|---|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|")
for p in rows:
    g = p.get("gap_rel"); e = est(p)
    cert = f'{p["certified"]:.6g}' if p["certified"] else "not certified (GCD " + f'{p["eta_best_gcd"]:.5g})'
    print(f'| {p["L"]}λ | {p["imchi"]:g} | {p["k"]} | {"+".join(p["variant"]) or "stock"}{" ε" + format(p["eps"], "g") if p["eps"] else ""} | '
          f'{"to cap" if p["tol"] < 0 else "dolphindes"} ({p["stop"]}) | {p["iters"]} | {p["ncall"]["factor"]} | {cert} | '
          f'{"-" if g is None else f"{100 * g:+.2f}%"} | {p["gcd_s"]:.0f} | {"-" if e is None else f"{e:.0f}"} | {p["peak_rss_gb"]:.2f} | {p["run"][:16]} |')


def matrix(imchi):
    """Gap matrix: best certified stock value per (L, k), with that run's iterations and est. unloaded s."""
    ks = [10, 30, 100, 300, 1000]
    print(f"\nIm chi {imchi:g}: certified gap to tight (iterations, est. unloaded GCD seconds)\n")
    print("| L | tight | " + " | ".join(f"k = {k}" for k in ks) + " |")
    print("|---|---:|" + "---:|" * len(ks))
    for L in (1, 2, 3, 4):
        cells = []; tight = None
        for k in ks:
            c = [p for p in d["points"] if p["L"] == L and p["imchi"] == imchi and p["k"] == k
                 and not p["variant"] and "prof" not in p["run"] and "-th" not in p["run"]]
            tight = tight or next((p["tight"] for p in c if p["tight"]), None)
            ok = [p for p in c if p.get("gap_rel") is not None]
            if ok:
                p = min(ok, key=lambda p: p["gap_rel"]); e = est(p)
                cells.append(f'{100 * p["gap_rel"]:+.2f}% ({p["iters"]}, {"-" if e is None else f"{e:.0f}"}{" ε" + format(p["eps"], "g") if p["eps"] else ""})')
            elif c:
                p = min(c, key=lambda p: p["eta_best_gcd"])
                cells.append(f'not certified (GCD {p["eta_best_gcd"]:.4g}, {p["iters"]})')
            else:
                cells.append("-")
        print(f"| {L}λ | {tight or '-'} | " + " | ".join(cells) + " |")


if "--matrix" in sys.argv:
    matrix(1e-2); matrix(1e-4)
