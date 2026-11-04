"""Rows of M a sampling-based HODLR construction must evaluate, against the 2N+1 rows of a full build.

Each level d has 2^d sibling blocks; a block of rank r needs about r + p rows (and, by symmetry, no extra columns).
Entries of M cost about 2 block solves per row, the same as a build, so rows / (2N+1) is the fraction of the build.
Leaves are evaluated densely (their rows are among the sampled ones). A nested-basis (HSS/H2) construction shares samples
across levels but needs about max-rank + p random matrix products M v instead; each M v costs 0.09 to 0.14 of a build
(README.md, bench_cost.py).
"""
import glob, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
P = 10
print("tag  it  N     tol   rows(HODLR, per-block samples)/(2N+1)   max rank + p   (M v needed by HSS) x 0.1 build")
for f in sorted(glob.glob(os.path.join(HERE, "data", "ranks_*_M.json"))):
    d = json.load(open(f))
    w = d["M"]["weak"]
    Mdim = 2 * d["M"]["N"] + 1
    for t in ("1e-06", "1e-08", "1e-10"):
        rows = 0
        for dep, r in w.items():
            rows += (2 ** int(dep)) * (r["block"][t]["med"] + P)
        top = w["0"]["block"][t]["med"] + P
        print("%-5s %-3d %-6d %-6s %7.2f   top %5d -> %6.1f builds" % (d["tag"], d["it"], d["M"]["N"], t, rows / Mdim, top, top * 0.1))
