"""Mean per-iteration phase times from completion/cipm.py traces.

Usage: pod/py.sh research/memory/phase_table.py RUN [RUN ...] [--from IT]
"""
import json, sys
args = [a for a in sys.argv[1:] if not a.startswith("--")]
it0 = int(sys.argv[sys.argv.index("--from") + 1]) if "--from" in sys.argv else 0
args = [a for a in args if not a.isdigit()]
for run in args:
    rows = [json.loads(l) for l in open(run + "/trace.jsonl") if '"phase_s"' in l]
    rows = [r for r in rows if r["it"] >= it0]
    tot = {}
    for r in rows:
        for k, v in r["phase_s"].items():
            tot[k] = tot.get(k, 0) + v
    n = len(rows)
    T = sum(tot.values())
    print(f"{run}: {n} iterations from {it0}, {T / n:.3f} s per iteration, last it {rows[-1]['it']} gap {rows[-1]['gap']:.2e}")
    for k, v in sorted(tot.items(), key=lambda kv: -kv[1]):
        print(f"  {k:16s} {v / n:7.3f} s  {100 * v / T:5.1f}%")
