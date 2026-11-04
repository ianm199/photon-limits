"""Does the rank of an off-diagonal block depend on the block size alone, or also on the domain it sits in?
Prints rank (median over blocks of the level) against block size for each domain, at tolerance 1e-6 and 1e-8, early and mid."""
import glob, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
for t in ("1e-06", "1e-08"):
    for it in (1, 20):
        print(f"\ntol {t}, iteration {it}: rank by block size (rows of M in the child cluster)")
        rows = {}
        for f in sorted(glob.glob(os.path.join(HERE, "data", f"ranks_*_it{it:04d}_M.json"))):
            d = json.load(open(f))
            for dep, r in d["M"]["weak"].items():
                rows.setdefault(d["tag"], []).append((int(r["size_median"]), r["block"][t]["med"]))
        sizes = sorted({s for v in rows.values() for s, _ in v}, reverse=True)
        print("size   " + "  ".join(f"{k:>8s}" for k in rows))
        for s in sizes:
            print(f"{s:5d}  " + "  ".join(f"{dict(v).get(s, float('nan')):8.0f}" for v in rows.values()))
