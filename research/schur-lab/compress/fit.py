"""Rank growth with block size from the ranks_*_M.json files, and HODLR storage projections.

    completion/run.sh research/schur-lab/compress/fit.py
Prints (1) rank/size at the top three levels for each size, iteration and tolerance, (2) the exponent alpha of
rank ~ size^alpha fitted over the unsaturated levels, (3) the HODLR storage fraction projected to 4, 7 and 10 lambda
(with and without --mirror) from rank(size) = min(size, c * size^alpha) fitted on the measured blocks.
"""
import glob, json, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
TOLS = ["1e-06", "1e-08", "1e-10", "1e-12"]


def load_all(kind="block"):
    rows = []   # (tag, it, N, tol, size, rank_med, role)
    for f in sorted(glob.glob(os.path.join(HERE, "data", "ranks_*_M.json"))):
        d = json.load(open(f))
        w = d["M"]["weak"]
        for dep, r in w.items():
            for t in TOLS:
                tk = [k for k in r[kind] if abs(float(k) - float(t)) < 1e-20][0]
                rows.append((d["tag"], d["it"], d["M"]["N"], float(t), r["size_median"], r[kind][tk]["med"], d.get("gap")))
    return rows


def main():
    kind = sys.argv[1] if len(sys.argv) > 1 else "block"
    rows = load_all(kind)
    keys = sorted({(r[0], r[1]) for r in rows}, key=lambda k: (k[0] != "L0p5", k[0] != "L1", k[0] != "L1p5", k[1]))
    print("rank/size of the top-level block, and exponent alpha (rank ~ size^alpha over blocks with rank < 0.8 size)")
    for tag, it in keys:
        line = f"{tag:5s} it{it:<3d} "
        for t in (1e-6, 1e-8, 1e-10, 1e-12):
            pts = sorted([(r[4], r[5]) for r in rows if r[0] == tag and r[1] == it and r[3] == t], reverse=True)
            top = pts[0]
            sel = [(s, k) for s, k in pts if k < 0.8 * s and k > 3]
            a = np.polyfit(np.log([s for s, _ in sel]), np.log([k for _, k in sel]), 1)[0] if len(sel) >= 3 else float("nan")
            line += f" tol{t:g}: {top[1]:6.0f}/{top[0]:<6.0f}={top[1]/top[0]:.2f} a={a:.2f} |"
        print(line)


if __name__ == "__main__":
    main()
