"""Cost of building the same HODLR from sampled ROWS of M instead of products M Omega.

A row of M costs 1/(2N+1) of a build. A block of numerical rank r needs about r + p rows of M (symmetry gives its columns), so a
construction that samples rows spends sum over blocks of (r + p) rows, and never more than all 2N+1 (a full build). Ranks come
from the peeled HODLR of hlib.peel at the same tolerance.
    completion/run.sh research/schur-lab/combo/rows_cost.py SIZE IT [tols]
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LAB = os.path.join(HERE, "..")
sys.path.insert(0, LAB); sys.path.insert(0, os.path.join(LAB, "compress")); sys.path.insert(0, HERE)
import hodlr, hlib, step_test as T, mf_lib as L

P = 10
size = sys.argv[1]
its = [int(x) for x in sys.argv[2].split(",")]
tols = [float(t) for t in (sys.argv[3] if len(sys.argv) > 3 else "1e-3,1e-4,1e-6,1e-8,1e-10").split(",")]
for it in its:
    S = L.Sys(size, it)
    nodes, N, cp, Mp = T.permute(S)
    d = 1.0 / np.sqrt(np.abs(np.diag(Mp)))
    Ms = (Mp * d[:, None]) * d[None, :]
    out = []
    for tol in tols:
        root = hodlr.tree_from_pixels(nodes, N, 50)
        info = hlib.peel(lambda X: Ms @ X, root, tol)
        rows = 0
        for dep, v in info["by_level"].items():
            rows += sum(r + P for r in v["ranks"])
        out.append((tol, rows / S.m, min(1.0, rows / S.m)))
    print(f"{S.s.tag} it{S.it} gap={S.gap:.0e}: " + "  ".join(f"tol {t:g}: {r:.2f} rows/m -> {c:.2f} builds" for t, r, c in out), flush=True)
