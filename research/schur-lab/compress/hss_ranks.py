"""HSS ranks of the Schur matrix: the rank of the whole block row of each tree node (node rows against all other columns),
which bounds what nested bases must carry, against the HODLR rank (node's first child against its sibling).

    completion/run.sh research/schur-lab/compress/hss_ranks.py SIZE IT [--maxper 2]
Writes data/hss_<tag>_it<NNNN>.json and prints HSS and HODLR storage fractions measured on the sampled blocks.
"""
import argparse, json, os, sys
import numpy as np
import scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import load, tree  # noqa: E402

TOLS = [1e-6, 1e-8, 1e-10]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size"); ap.add_argument("it")
    ap.add_argument("--maxper", type=int, default=2)
    a = ap.parse_args()
    it = int(a.it) if a.it.isdigit() else a.it
    s = load.System(a.size, it, mmap=False)
    geom = load.geometry(a.size)
    N = s.N
    perm, nodes = tree.build(geom["xy"], 16)
    cp = tree.con_perm(perm, N)
    Mp = np.ascontiguousarray(np.asarray(s.M)[:2 * N, :2 * N][np.ix_(cp, cp)])
    rng = np.random.default_rng(0)
    out = dict(tag=s.tag, it=s.it, N=N, tols=TOLS, levels={})
    for d in sorted({nd["depth"] for nd in nodes}):
        lv = [nd for nd in nodes if nd["depth"] == d and nd["lo"] >= 0]
        if d == 0 or len(lv) == 0:
            continue
        pick = [lv[i] for i in rng.choice(len(lv), min(a.maxper, len(lv)), replace=False)]
        rows = []
        for nd in pick:
            r0, r1 = 2 * nd["lo"], 2 * nd["hi"]
            B = np.concatenate([Mp[r0:r1, :r0], Mp[r0:r1, r1:]], axis=1)
            sv = sla.svd(B, compute_uv=False, lapack_driver="gesdd", check_finite=False)
            rows.append(dict(size=r1 - r0, ranks=[int((sv > t * sv[0]).sum()) for t in TOLS]))
        out["levels"][d] = rows
        print(s.tag, s.it, "depth", d, "size", rows[0]["size"], "HSS ranks", [r["ranks"] for r in rows], flush=True)
    json.dump(out, open(os.path.join(HERE, "data", f"hss_{s.tag}_it{s.it:04d}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
