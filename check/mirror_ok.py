"""Passes when ipm/mirror_match.py found mirror and full iterates equal to rtol.

  mirror_ok.py OUT.json [--rtol 1e-9]
"""
import argparse
import json
import sys

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--rtol", type=float, default=1e-9)
a = ap.parse_args()
o = json.load(open(a.out))
d = o["diff"]
worst = max(max(v for k, v in d.items() if k != "y" and v is not None), max(d["y"]))
ok = o["compared"] >= o["iters"] and worst <= a.rtol
print(json.dumps(dict(check="ipm mirror iterate-match 21 cells", ok=ok, compared=o["compared"], worst=worst)))
sys.exit(0 if ok else 1)
