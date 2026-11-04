"""Numerical ranks of off-diagonal blocks of the Schur matrix M (and of its pieces) in a spatial bisection order.

    completion/run.sh research/schur-lab/compress/ranks.py SIZE IT [--pieces] [--strong]

Weak admissibility (HODLR): the block between the two children of each tree node. Strong admissibility
(H-matrix): blocks between two same-depth nodes whose boxes are separated by at least one box side.
Ranks are the number of singular values above tol * sigma_1 of the block ("block") and above tol * ||M||_2
("global"). Results go to data/ranks_<tag>_it<NNNN>_<what>.json.
"""
import argparse, json, os, sys, time
import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import load  # noqa: E402
import tree  # noqa: E402

TOLS = [1e-6, 1e-8, 1e-10, 1e-12]


def svals(B):
    return sla.svd(B, compute_uv=False, lapack_driver="gesdd", check_finite=False)


def count(s, ref):
    return [int((s > t * ref).sum()) for t in TOLS]


def level_summary(rows):
    """rows: list of dicts(size, ranks_block, ranks_global) -> per-tolerance min/median/max."""
    out = {}
    out["blocks"] = len(rows)
    out["size_median"] = float(np.median([r["size"] for r in rows]))
    for kind in ("block", "global"):
        arr = np.array([r[kind] for r in rows])
        out[kind] = {f"{t:g}": dict(min=int(arr[:, i].min()), med=float(np.median(arr[:, i])), max=int(arr[:, i].max()))
                     for i, t in enumerate(TOLS)}
    return out


def weak(Mp, nodes, mult, norm, maxper):
    """Mp is the permuted matrix; mult is the number of rows per pixel (2 for M, 1 for a piece)."""
    by = {}
    rng = np.random.default_rng(0)
    cand = [nd for nd in nodes if nd["kids"] is not None]
    for d in sorted({nd["depth"] for nd in cand}):
        lv = [nd for nd in cand if nd["depth"] == d]
        if len(lv) > maxper:
            lv = [lv[i] for i in rng.choice(len(lv), maxper, replace=False)]
        rows = []
        for nd in lv:
            a, b = nodes[nd["kids"][0]], nodes[nd["kids"][1]]
            B = Mp[mult * a["lo"]:mult * a["hi"], mult * b["lo"]:mult * b["hi"]]
            s = svals(B)
            rows.append(dict(size=min(B.shape), block=count(s, s[0]), **{"global": count(s, norm)}))
        by[d] = level_summary(rows)
    return by


def strong(Mp, nodes, mult, norm, maxper, eta=1.0):
    by = {}
    rng = np.random.default_rng(1)
    for d in sorted({nd["depth"] for nd in nodes}):
        lv = [i for i, nd in enumerate(nodes) if nd["depth"] == d]
        if len(lv) < 3:
            continue
        pairs = []
        for ii, i in enumerate(lv):
            for j in lv[ii + 1:]:
                g, side = tree.box_gap(nodes[i]["box"], nodes[j]["box"])
                if g >= eta * side:
                    pairs.append((i, j))
        if not pairs:
            continue
        if len(pairs) > maxper:
            pairs = [pairs[k] for k in rng.choice(len(pairs), maxper, replace=False)]
        rows = []
        for i, j in pairs:
            a, b = nodes[i], nodes[j]
            B = Mp[mult * a["lo"]:mult * a["hi"], mult * b["lo"]:mult * b["hi"]]
            s = svals(B)
            rows.append(dict(size=min(B.shape), block=count(s, s[0]), **{"global": count(s, norm)}))
        by[d] = level_summary(rows)
    return by


def analyse(Mfull, geom, mult, leaf, maxper, do_strong):
    xy = geom["xy"]
    N = len(xy)
    perm, nodes = tree.build(xy, leaf)
    if mult == 2:
        cp = tree.con_perm(perm, N)
        Mp = np.ascontiguousarray(np.asarray(Mfull)[:2 * N, :2 * N][np.ix_(cp, cp)])
    else:
        Mp = np.ascontiguousarray(np.asarray(Mfull)[np.ix_(perm, perm)])
    norm = float(np.linalg.norm(Mp, 2)) if Mp.shape[0] <= 4000 else float(np.sqrt(np.linalg.norm(Mp, 1) * np.linalg.norm(Mp, np.inf)))
    res = dict(N=N, leaf=leaf, tols=TOLS, norm=norm, weak=weak(Mp, nodes, mult, norm, maxper))
    if do_strong:
        res["strong"] = strong(Mp, nodes, mult, norm, maxper)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size")
    ap.add_argument("it")
    ap.add_argument("--pieces", action="store_true")
    ap.add_argument("--strong", action="store_true")
    ap.add_argument("--leaf", type=int, default=16)
    ap.add_argument("--maxper", type=int, default=8)
    a = ap.parse_args()
    it = int(a.it) if a.it.isdigit() else a.it
    s = load.System(a.size, it, mmap=False)
    geom = load.geometry(a.size)
    out = dict(tag=s.tag, it=s.it, meta=s.meta.get("roles"), gap=s.meta.get("gap"))
    t0 = time.process_time()
    if a.pieces:
        Xp, Wp = s.pieces()
        out["pieces"] = {}
        for nm, P in (("X", Xp), ("W", Wp)):
            for k, v in P.items():
                out["pieces"][f"{nm}_{k}"] = analyse(v, geom, 1, a.leaf, a.maxper, a.strong)
                print(s.tag, s.it, nm, k, "done", round(time.process_time() - t0, 1), flush=True)
        what = "pieces"
    else:
        out["M"] = analyse(s.M, geom, 2, a.leaf, a.maxper, a.strong)
        what = "M"
    fn = os.path.join(HERE, "data", f"ranks_{s.tag}_it{s.it:04d}_{what}.json")
    json.dump(out, open(fn, "w"), indent=1)
    print("wrote", fn, round(time.process_time() - t0, 1), "cpu s")


if __name__ == "__main__":
    main()
