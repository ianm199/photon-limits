import json, sys, glob
for f in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else "research/schur-lab/compress/data/solve_*.json")):
    d = json.load(open(f))
    print(f.split("/")[-1], "roles", d["roles"], "gap", d["gap"], "norm1 %.3g" % d["norm1"], "exact-vs-saved %.1e" % d["exact_vs_saved_dy"])
    print("  mode  tol    frac   |M-H|   dy_err  resid  pcg  refine  top-rank")
    for r in d["rows"]:
        print("  %-4s %-6g %.3f  %.1e  %.1e  %.1e  %4d  %4d  %s" % (r["mode"], r["tol"], r["frac_dense"], r["rel_err_M"], r["direct_err_dy"], r["direct_resid"], r["pcg_iters"], r["refine_iters"], r["max_rank_by_depth"].get("0")))
