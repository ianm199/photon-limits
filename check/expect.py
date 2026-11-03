"""Asserts one certifier result against a known value.

  expect.py NAME CERT.json --ref 3.8100939958 [--rtol 1e-8] [--above MAXREL] [--allow-correction]
            [--trace-verified]

Default: the bound must be certified with no correction and within rtol of ref.
--above: the bound must lie in [ref (1 - 1e-9), ref (1 + MAXREL)], for few-constraint
duals that bound the tight value from above. --trace-verified: the result must also be R-free
with its trace bound proven by a --trace-dual. Prints one JSON line; exits 1 on failure.
"""
import argparse
import json
import sys

ap = argparse.ArgumentParser()
ap.add_argument("name")
ap.add_argument("cert")
ap.add_argument("--ref", type=float, required=True)
ap.add_argument("--rtol", type=float, default=1e-8)
ap.add_argument("--above", type=float)
ap.add_argument("--allow-correction", action="store_true")
ap.add_argument("--trace-verified", action="store_true")
a = ap.parse_args()
try:
    c = json.load(open(a.cert))
except (OSError, ValueError) as e:
    print(json.dumps(dict(check=a.name, ok=False, error=str(e))))
    sys.exit(1)
b = c.get("certified_physical_bound")
corr = bool((c.get("correction") or {}).get("applied"))
ok = c.get("status") == "certified" and b is not None and (a.allow_correction or not corr)
rd = c.get("r_dependence") or {}
tb = (rd.get("trace_bound") or {}).get("status")
if a.trace_verified:
    ok = ok and rd.get("r_free") is True and tb == "verified"
if ok and a.above is not None:
    ok = a.ref * (1 - 1e-9) <= b <= a.ref * (1 + a.above)
elif ok:
    ok = abs(b - a.ref) <= a.rtol * abs(a.ref)
rel = None if b is None else (b - a.ref) / a.ref
print(json.dumps(dict(check=a.name, ok=ok, status=c.get("status"), bound=b, ref=a.ref, rel=rel, correction=corr,
                      **({"trace_bound": tb} if a.trace_verified else {}))))
sys.exit(0 if ok else 1)
