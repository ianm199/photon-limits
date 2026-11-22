"""Collect the best binary low-loss designs into one re-checkable file.

Reads site/data/low-loss-designs.json for where each design lives and paper/data/bounds.json for
the certified ceiling it sits under. Writes designs.jsonl beside this script: one row per size
with the mask, the recorded score and the ceiling's bundle. verify.sh re-scores every row.

Usage (from bounds/): pod/py.sh bundles/designs-lowloss/make.py
"""
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
CEILING_BUNDLE = {2: "ldos-L2-imchi4-completion", 3: "ldos-L3-imchi4-lowloss", 4: "ldos-L4-imchi4-gcd-lnR30",
                  5: "ldos-L5-imchi4-gcd-lnR30", 6: "ldos-L6-imchi4-gcd-lnR30", 7: "ldos-L7-imchi4-gcd-lnR30",
                  10: "ldos-L10-imchi4-gcd-lnR30"}

bounds = {r["bundle"]: r for r in json.load(open(os.path.join(ROOT, "paper", "data", "bounds.json")))}
rows = []
for d in json.load(open(os.path.join(ROOT, "site", "data", "low-loss-designs.json"))):
    L = int(d["L"])
    recs = [json.loads(s) for s in open(os.path.join(ROOT, d["source"])) if s.strip()]
    recs = [r for r in recs if r["L_cells"] == 40 * L]
    r = max(recs, key=lambda r: r["eta_polished"])
    b = bounds[CEILING_BUNDLE[L]]
    assert abs(r["eta_polished"] - d["best_eta"]) < 1e-6 * d["best_eta"], (L, r["eta_polished"], d["best_eta"])
    assert r["eta_polished"] < b["bound"], (L, "design above its ceiling")
    rows.append(dict(side_wavelengths=L, L_cells=40 * L, imchi=r["imchi"], eta_polished=r["eta_polished"], start="bound seed",
                     ceiling=b["bound"], ceiling_bundle=b["bundle"], ceiling_checkers=b["checkers"],
                     share_of_ceiling=r["eta_polished"] / b["bound"], fill=sum(c == "1" for c in r["mask"]) / len(r["mask"]),
                     mask_sha256=hashlib.sha256(r["mask"].encode()).hexdigest(), source=d["source"], mask=r["mask"]))
with open(os.path.join(HERE, "designs.jsonl"), "w") as fh:
    for r in rows:
        fh.write(json.dumps(r) + "\n")
for r in rows:
    print(f'{r["side_wavelengths"]:>3}λ  eta {r["eta_polished"]:<20}  ceiling {r["ceiling"]:<20} ({r["ceiling_bundle"]}, {r["ceiling_checkers"]})  share {100 * r["share_of_ceiling"]:.1f}%')
