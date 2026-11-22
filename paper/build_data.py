"""Build the paper's data files from the project's own records. No number is typed here.

  bounds.json    one row per proof bundle, parsed from docs/bundle-table.md (generated from the manifests)
  designs.json   best binary designs, from site/data/low-loss-designs.json and site/data/design-floors.json

Usage (from bounds/): pod/py.sh paper/build_data.py
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")


def bundle_rows():
    rows = []
    for line in open(os.path.join(ROOT, "docs", "bundle-table.md")):
        if not line.startswith("| ") or line.startswith("| Bundle") or line.startswith("|---"):
            continue
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        name, bound, checkers, second, corrected, build, spec_check, claim = c[:8]
        m = re.match(r"([0-9.eE+-]+)", bound)
        r = dict(bundle=name, bound=float(m.group(1)) if m else None, bound_text=bound, checkers=checkers,
                 second_checker=second, corrected_dual=corrected, certifier_build=build, spec_check=spec_check, claim=claim)
        g = re.match(r"ldos-L([0-9p]+)(-axis)?-imchi([0-9])-?(.*)", name)
        if g:
            r.update(problem="ldos", side_wavelengths=float(g.group(1).replace("p", ".")), family="axis" if g.group(2) else "offset",
                     imchi=10.0 ** -int(g.group(3)), variant=g.group(4))
            v = g.group(4)
            r["method"] = ("fast GCD" if "gcd" in v else "sparse interior point" if "completion" in v or "sparse-ipm" in v
                           else "grid refinement (sparse interior point)" if "grid" in v else "dense interior point")
        else:
            r.update(problem="mode converter")
        rows.append(r)
    return rows


def designs():
    out = []
    for r in json.load(open(os.path.join(ROOT, "site", "data", "design-floors.json"))):
        out.append(dict(side_wavelengths=r["L"], imchi=r["imchi"], eta=r["best_eta"], ceiling=r["ceiling"], share=r["ratio"],
                        method="filtered density optimization (2026-11-02)", source=r["source"]))
    for r in json.load(open(os.path.join(ROOT, "site", "data", "low-loss-designs.json"))):
        out.append(dict(side_wavelengths=r["L"], imchi=r["imchi"], eta=r["scored_eta"], ceiling=r["ceiling"], share=r["ratio"],
                        method="seed from the bound, fixing, exact flips (2026-11-11)", source=r["source"]))
    return out


if __name__ == "__main__":
    b = bundle_rows()
    json.dump(b, open(os.path.join(HERE, "data", "bounds.json"), "w"), indent=1, ensure_ascii=False)
    d = designs()
    json.dump(d, open(os.path.join(HERE, "data", "designs.json"), "w"), indent=1, ensure_ascii=False)
    two = sum(1 for r in b if r["checkers"] == "two")
    print(f"{len(b)} bundles ({two} with two checkers), {len(d)} design rows")
    for r in sorted((r for r in b if r.get("problem") == "ldos"), key=lambda r: (r["imchi"], r["family"], r["side_wavelengths"])):
        print(f'  {r["imchi"]:g} {r["family"]:6} {r["side_wavelengths"]:>4}λ {r["method"]:38} {r["bound"]:<22} {r["checkers"]}')
