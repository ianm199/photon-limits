"""Table of every fixing-pipeline run: grey value, value after fixing, value after the exact ascent.

Reads runs/<STAMP>-*-lowdesign-claude-fix-L<k>/<tag>/{designs.jsonl, flip*/designs.jsonl} and the
independent scores written next to them by builder/ldos_score.py (designs.scores.jsonl).

Usage: python3 summarize.py RUNS_PREFIX [--json OUT.json]
"""
import argparse
import glob
import json
import os

CEIL = {2: 205.11629420071129, 3: 687.16316, 4: 1167.92, 5: 1610.41, 6: 2019.84, 7: 2395.20, 10: 3376.6701341388608}


def last(path):
    rows = [json.loads(s) for s in open(path) if s.strip()]
    return rows[-1] if rows else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("prefix")
    ap.add_argument("--json")
    a = ap.parse_args()
    out = []
    for d in sorted(glob.glob(a.prefix + "-fix-L*/*/")):
        L = int(d.split("-fix-L")[1].split("/")[0])
        tag = d.rstrip("/").split("/")[-1]
        fx = last(d + "designs.jsonl") if os.path.exists(d + "designs.jsonl") else None
        if fx is None:
            continue
        best = None
        for f in sorted(glob.glob(d + "flip*/designs.jsonl")):
            r = last(f)
            sc = f.replace(".jsonl", ".scores.jsonl")
            s = last(sc) if os.path.exists(sc) else None
            if r and (best is None or r["eta_polished"] > best["eta"]):
                best = dict(eta=r["eta_polished"], scored=s["score"] if s else None, stop=r["stop"], moves=r["moves"],
                            pairs=r["pairs"], Q=r["peak"].get("Q"), fill=r["fill"], path=f, mask=r["mask"])
        p = fx["params"]
        start = "bound seed" if p["start"].endswith(".npy") else p["start"]
        out.append(dict(L=L, tag=tag, start=start, grey_iter=p["grey_iter"], shrink=p["shrink"], fix_iter=p["fix_iter"],
                        eta_grey=fx["eta_grey"], eta_fixed=fx["eta_polished"], ceiling=CEIL[L], **(best or {})))
    print("| Size | Start | Grey iterations | Kept free per stage | Grey | After fixing | After exact ascent | Share of ceiling | Ascent stopped at | Q | Fill |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|")
    for r in out:
        if "eta" in r:
            ok = r["scored"] is not None and abs(r["scored"] - r["eta"]) < 1e-6 * r["eta"]
            tail = f"{r['eta']:.3f}{'' if ok else ' (unscored)'} | {100 * r['eta'] / r['ceiling']:.1f}% | {r['stop']}, {r['moves']} moves | {r['Q']:,.0f} | {100 * r['fill']:.1f}% |"
        else:
            tail = "· | · | · | · | · |"
        print(f"| {r['L']}λ | {r['start']} ({r['tag']}) | {r['grey_iter']:,} | {r['shrink']} | {r['eta_grey']:.2f} | {r['eta_fixed']:.2f} | " + tail)
    if a.json:
        best = {}
        for r in out:
            if "eta" in r and (r["L"] not in best or r["eta"] > best[r["L"]]["eta"]):
                best[r["L"]] = r
        json.dump({str(k): {kk: vv for kk, vv in v.items() if kk != "mask"} for k, v in sorted(best.items())}, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
