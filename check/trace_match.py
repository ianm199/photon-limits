"""Iterate-match of a solver trace against a golden trace.

  trace_match.py NAME TRACE.jsonl GOLDEN.jsonl [--rtol 1e-5]

Compares pobj, dobj, pinf, dinf, mu, sigma, ap and ad over every iteration in the
golden file. Prints the largest relative difference per field; exits 1 above rtol or
when the trace is shorter than the golden file. Thread counts move the completion IPM
trace by up to 3e-7 in the first 10 iterations, so rtol sits well above that and well
below what a change to the iteration produces.
"""
import argparse
import json
import sys

FIELDS = ("pobj", "dobj", "pinf", "dinf", "mu", "sigma", "ap", "ad")


def records(path):
    out = []
    for line in open(path):
        r = json.loads(line)
        if "it" in r and "dobj" in r:
            out.append(r)
    return out


ap = argparse.ArgumentParser()
ap.add_argument("name")
ap.add_argument("trace")
ap.add_argument("golden")
ap.add_argument("--rtol", type=float, default=1e-5)
a = ap.parse_args()
gold, got = records(a.golden), records(a.trace)
diff = {}
for k in FIELDS:
    d = [abs(x[k] - y[k]) / max(abs(y[k]), 1e-300) for x, y in zip(got, gold) if k in y and k in x]
    diff[k] = max(d) if d else None
worst = max(v for v in diff.values() if v is not None)
ok = len(got) >= len(gold) and worst <= a.rtol
print(json.dumps(dict(check=a.name, ok=ok, iterations=len(gold), worst=worst, diff=diff)))
sys.exit(0 if ok else 1)
