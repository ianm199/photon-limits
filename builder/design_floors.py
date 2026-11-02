"""Best binary design per LDOS case from ldos_score.py outputs, against the proven
ceilings. Writes site/data/design-floors.json and prints a markdown table.

Usage: python3 builder/design_floors.py RUN_DIR... [--ceilings CEILINGS.json]
CEILINGS.json maps "L:imchi" (e.g. "2:1e-4") to the certified bound.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--ceilings", required=True)
    ap.add_argument("--out", default=os.path.join(HERE, "..", "site", "data", "design-floors.json"))
    a = ap.parse_args()
    ceil = {tuple(float(v) for v in k.split(":")): c for k, c in json.load(open(a.ceilings)).items()}
    best, count = {}, {}
    for run in a.runs:
        for path in glob.glob(os.path.join(run, "**", "*.scores.jsonl"), recursive=True):
            for line in open(path):
                r = json.loads(line)
                key = (r["L_cells"] / 40, r["imchi"])
                count[key] = count.get(key, 0) + 1
                if key not in best or r["score"] > best[key]["score"]:
                    best[key] = dict(r, file=os.path.relpath(path, os.path.join(HERE, "..")))
    rows, bad = [], False
    for key in sorted(best):
        b, c = best[key], ceil.get(key)
        ratio = b["score"] / c if c else None
        bad |= bool(c and b["score"] > c)
        rows.append(dict(L=key[0], imchi=key[1], best_eta=round(b["score"], 6), ceiling=c,
                         ratio=round(ratio, 4) if ratio else None, designs_scored=count[key],
                         score_source=b["score_source"], radius=b["radius"], start=b["start"],
                         source=b["file"]))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(rows, open(a.out, "w"), indent=1)
    print("| L | Im χ | Best binary η | Ceiling | Floor / ceiling | Designs scored | Scored by |")
    print("|---|---|---:|---:|---:|---:|---|")
    for r in rows:
        print(f"| {r['L']:g}λ | {r['imchi']:g} | {r['best_eta']:.4f} | {r['ceiling']} | {r['ratio']} "
              f"| {r['designs_scored']} | {r['score_source']} |")
    if bad:
        print("BUG: a binary design scores above its proven ceiling", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
