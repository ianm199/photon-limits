"""Per-step test of the combination: a HODLR built from M Omega products only (hlib.peel) as the preconditioner of CG on the
exact M, on the saved Newton systems. Reports products spent building it, storage, PCG iterations for the predictor and
corrector right sides (rules of mf_solve: 'op' = the end-to-end rule, 'rel8' = relative 1e-8) and the cost in builds.

    OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 nice -n 10 completion/run.sh research/schur-lab/combo/step_test.py SIZE IT \
        [--tols 1e-2,1e-3,...] [--scale none|jacobi|jpeel]
Scales: none = unscaled M; jacobi = symmetric scaling by the exact diag(M) (not available matrix-free); jpeel = scaling by the
diagonal read off a tol 1e-2 peel (its products are charged).
Writes combo/data/step_<tag>_it<NNNN>_<scale>.json
"""
import argparse, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, LAB); sys.path.insert(0, os.path.join(LAB, "compress")); sys.path.insert(0, HERE)
import load, tree, hodlr, hlib  # noqa: E402
import mf_lib as L  # noqa: E402

MVB = L.MVB_OVER_BUILD   # one vector of a batched M V, in builds (one CPU thread)
MV1 = L.MV_OVER_BUILD    # one single M v


def build_cpu_s(tag):
    import glob
    fs = sorted(glob.glob(os.path.join(LAB, "data", f"cost_{tag}_it*.json")))
    return json.load(open(fs[0]))["build_M_cpu_s"] if fs else None


def permute(S):
    geom = load.geometry(S.size)
    N = (S.m - 1) // 2
    perm, nodes = tree.build(geom["xy"], 16)
    cp = np.concatenate([tree.con_perm(perm, N), [2 * N]])
    Mp = np.ascontiguousarray(S.M[np.ix_(cp, cp)])
    return nodes, N, cp, Mp


def scale_from(Mp, scale, nodes, N, leaf=50):
    """Returns (d, products charged)."""
    m = len(Mp)
    if scale == "none":
        return np.ones(m), 0
    if scale == "jacobi":
        return 1.0 / np.sqrt(np.abs(np.diag(Mp))), 0
    root = hodlr.tree_from_pixels(nodes, N, leaf)
    info = hlib.peel(lambda X: Mp @ X, root, 1e-2)
    dg = np.abs(hlib.leaf_diag(root))
    dg = np.where(dg > 0, dg, np.median(dg[dg > 0]))
    return 1.0 / np.sqrt(dg), info["products"]


def make_pinv(root, cp, d):
    def pinv(r):
        x = hodlr.solve(root, (r[cp] * d).reshape(-1, 1)).ravel() * d
        out = np.empty_like(x)
        out[cp] = x
        return out
    return pinv


def run(size, it, tols, scale, leaf=50, cap=400, suffix=""):
    S = L.Sys(size, it)
    tag = S.s.tag
    nodes, N, cp, Mp = permute(S)
    d, scale_prod = scale_from(Mp, scale, nodes, N, leaf)
    Ms = (Mp * d[:, None]) * d[None, :]
    bcpu = build_cpu_s(tag)
    out = dict(tag=tag, it=S.it, N=N, m=S.m, gap=S.gap, pinf=S.pinf, roles=S.roles, scale=scale, scale_products=scale_prod,
               build_cpu_s=bcpu, rows=[])
    tg_p, tg_c = S.targets(S.rhs_pred), S.targets(S.rhs)
    for tol in tols:
        root = hodlr.tree_from_pixels(nodes, N, leaf)
        t0 = time.process_time()
        info = hlib.peel(lambda X: Ms @ X, root, tol)
        t_peel = time.process_time() - t0
        t0 = time.process_time()
        shift, tries = hlib.factor_spd(root)
        t_fac = time.process_time() - t0
        row = dict(tol=tol, products=info["products"], frac=info["floats"] / S.m ** 2, t_peel=t_peel, t_factor=t_fac, shift=shift, tries=tries,
                   top_rank=info["ranks"][0][0], by_level={k: dict(K=v["K"], R=v["R"], rmax=max(v["ranks"])) for k, v in info["by_level"].items()})
        if shift is not None:
            pinv = make_pinv(root, cp, d)
            t0 = time.process_time()
            for _ in range(5):
                pinv(S.rhs)
            row["t_apply"] = (time.process_time() - t0) / 5
            for nm, b, tg in (("pred", S.rhs_pred, tg_p), ("corr", S.rhs, tg_c)):
                t0 = time.process_time()
                res = L.pcg(S.M, b, pinv, {"op": tg["op"], "rel8": tg["rel8"]}, cap=cap)
                row[nm] = dict(op=res["iters"]["op"], rel8=res["iters"]["rel8"], k=res["k"], t=time.process_time() - t0)
        out["rows"].append(row)
        r = row
        g = lambda nm, k: r.get(nm, {}).get(k)
        print(f"{tag} it{S.it} gap={S.gap:.0e} {scale} tol={tol:g} prod={r['products'] + scale_prod} ({(r['products'] + scale_prod) / S.m:.2f}m) frac={r['frac']:.2f} top={r['top_rank']} "
              f"shift={shift} pred={g('pred', 'op')}/{g('pred', 'rel8')} corr={g('corr', 'op')}/{g('corr', 'rel8')} peel={t_peel:.1f}s fac={t_fac:.1f}s", flush=True)
    fn = os.path.join(HERE, "data", f"step_{tag}_it{S.it:04d}_{scale}{suffix}.json")
    json.dump(out, open(fn, "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("size"); ap.add_argument("it")
    ap.add_argument("--tols", default="1e-2,1e-3,1e-4,1e-6,1e-8,1e-10")
    ap.add_argument("--scale", default="jacobi")
    ap.add_argument("--cap", type=int, default=400)
    ap.add_argument("--suffix", default="")
    a = ap.parse_args()
    it = int(a.it) if a.it.isdigit() else a.it
    run(a.size, it, [float(t) for t in a.tols.split(",")], a.scale, cap=a.cap, suffix=a.suffix)
