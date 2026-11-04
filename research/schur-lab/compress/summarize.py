"""Reprints the tables of compress/README.md from compress/data/.

    completion/run.sh research/schur-lab/compress/summarize.py
"""
import glob, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
TK = ("1e-06", "1e-08", "1e-10", "1e-12")


def ranks_tables():
    print("## Top-level off-diagonal block of M (weak admissibility): rank / size, block-relative tolerance\n")
    print("| size | N | it | role | " + " | ".join("tol " + t for t in TK) + " |")
    print("|---|---|---|---|" + "---|" * len(TK))
    for f in sorted(glob.glob(os.path.join(D, "ranks_*_M.json")), key=lambda p: (json.load(open(p))["M"]["N"], json.load(open(p))["it"])):
        d = json.load(open(f))
        w = d["M"]["weak"]["0"]
        sz = int(w["size_median"])
        print(f"| {d['tag']} | {d['M']['N']} | {d['it']} | {d.get('meta')} | " + " | ".join(f"{int(w['block'][t]['med'])}/{sz} ({w['block'][t]['med']/sz:.2f})" for t in TK) + " |")


def solve_tables():
    print("\n## Compressed solve of the saved systems (Jacobi-scaled M, leaf 50)\n")
    print("| size | it | gap | mode | tol | storage / dense | dy error | residual | PCG its | refine its |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for f in sorted(glob.glob(os.path.join(D, "solve_*.json"))):
        d = json.load(open(f))
        for r in d["rows"]:
            if r["mode"] != "rel":
                continue
            print(f"| {d['tag']} | {d['it']} | {d['gap']} | {r['mode']} | {r['tol']:g} | {r['frac_dense']:.2f} | {r['direct_err_dy']:.1e} | {r['direct_resid']:.1e} | {r['pcg_iters']} | {r['refine_iters']} |")


def ipm_table():
    print("\n## Full IPM runs with the compressed solve\n")
    print("| run | iterations | stop | dual (raw) | gap at stop | mean storage / dense |")
    print("|---|---|---|---|---|---|")
    for dd in sorted(glob.glob(os.path.join(D, "hodlr", "*/"))):
        tag = os.path.basename(dd.rstrip("/"))
        try:
            r = json.load(open(os.path.join(dd, "result.json")))
        except Exception:
            tr = [json.loads(l) for l in open(os.path.join(dd, "trace.jsonl")) if '"it"' in l]
            print(f"| {tag} | {tr[-1]['it']} (running) | | | {tr[-1].get('gap')} | |")
            continue
        fr = [json.loads(l)["frac"] for l in open(os.path.join(dd, "hodlr.jsonl")) if '"factor"' in l]
        print(f"| {tag} | {r['iters']} | {r['final'].get('stop')} | {r['eta_dual_raw']:.12f} | {r['final']['gap']:.2e} | {sum(fr)/max(1,len(fr)):.2f} |")


if __name__ == "__main__":
    ranks_tables()
    solve_tables()
    ipm_table()
