"""Compressed (HODLR) solve of the saved Newton systems: storage, accuracy against the saved dy, and quality as a
preconditioner for CG or as a refinement operator against the exact M.

    completion/run.sh research/schur-lab/compress/solve_test.py SIZE IT [--scale jacobi|none] [--leaf 50]
Writes data/solve_<tag>_it<NNNN>_<scale>.json.
"""
import argparse, json, os, sys, time
import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import load, tree, hodlr  # noqa: E402

TOLS = [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12]


def prepare(s, leaf):
    geom = load.geometry(s.size)
    N = s.N
    perm, nodes = tree.build(geom["xy"], 16)
    cp = np.concatenate([tree.con_perm(perm, N), [2 * N]])
    M = np.asarray(s.M)
    Mp = np.ascontiguousarray(M[np.ix_(cp, cp)])
    rhs, dy = np.asarray(s.vecs["rhs"])[cp], np.asarray(s.vecs["dy"])[cp]
    return nodes, N, cp, Mp, rhs, dy


def run(size, it, scale, leaf, tols, modes, maxit_pcg=300):
    s = load.System(size, it, mmap=False)
    nodes, N, cp, Mp, rhs, dy = prepare(s, leaf)
    d = 1.0 / np.sqrt(np.abs(np.diag(Mp))) if scale == "jacobi" else np.ones(len(Mp))
    Ms = (Mp * d[:, None]) * d[None, :]
    bs = rhs * d
    xs = dy / d
    nM = float(np.linalg.norm(Ms, 1))
    cond = None
    out = dict(tag=s.tag, it=s.it, scale=scale, roles=s.meta.get("roles"), gap=s.meta.get("gap"), size=len(Mp), leaf=leaf,
               norm1=nM, dense_floats=len(Mp) ** 2, rows=[])
    xex = sla.cho_solve(sla.cho_factor(Ms, lower=True), bs)
    out["exact_vs_saved_dy"] = float(np.linalg.norm(xex - xs) / np.linalg.norm(xs))
    Mv = lambda v: Ms @ v
    for mode in modes:
        for tol in tols:
            root = hodlr.tree_from_pixels(nodes, N, leaf)
            t0 = time.process_time()
            st = hodlr.build(Ms, root, tol, mode, norm=nM)
            tb = time.process_time() - t0
            t0 = time.process_time()
            hodlr.factor(root)
            tf = time.process_time() - t0
            Hm = hodlr.to_dense(root)
            err = float(np.linalg.norm(Ms - Hm, 2) / np.linalg.norm(Ms, 2)) if len(Ms) <= 4000 else float(np.linalg.norm(Ms - Hm) / np.linalg.norm(Ms))
            prec = lambda v: hodlr.solve(root, v.reshape(-1, 1)).ravel()
            x1 = prec(bs)
            res1 = float(np.linalg.norm(Ms @ x1 - bs) / np.linalg.norm(bs))
            e1 = float(np.linalg.norm(x1 - xex) / np.linalg.norm(xex))
            _, itp = hodlr.pcg(Mv, prec, bs, 1e-8, maxit_pcg)
            _, itr, rr = hodlr.refine(Mv, prec, bs, 1e-8, 30)
            ranks = {int(k): float(np.max(v)) for k, v in st["ranks"].items()}
            row = dict(mode=mode, tol=tol, floats=st["floats"], frac_dense=st["floats"] / out["dense_floats"],
                       max_rank_by_depth=ranks, rel_err_M=err, direct_err_dy=e1, direct_resid=res1,
                       pcg_iters=itp, refine_iters=itr, t_build=tb, t_factor=tf)
            out["rows"].append(row)
            print(f"{s.tag} it{s.it} {scale} {mode} tol={tol:g} frac={row['frac_dense']:.3f} |M-H|={err:.1e} dy_err={e1:.1e} "
                  f"resid={res1:.1e} pcg={itp} refine={itr}", flush=True)
    fn = os.path.join(HERE, "data", f"solve_{s.tag}_it{s.it:04d}_{scale}.json")
    json.dump(out, open(fn, "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("size"); ap.add_argument("it")
    ap.add_argument("--scale", default="jacobi")
    ap.add_argument("--leaf", type=int, default=50)
    ap.add_argument("--modes", default="rel,abs")
    ap.add_argument("--tols", default=",".join(str(t) for t in TOLS))
    a = ap.parse_args()
    it = int(a.it) if a.it.isdigit() else a.it
    run(a.size, it, a.scale, a.leaf, [float(t) for t in a.tols.split(",")], a.modes.split(","))
