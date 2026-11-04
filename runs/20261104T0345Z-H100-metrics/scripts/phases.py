import json, sys, statistics as st, datetime as dt
def load(p):
    rows = [json.loads(l) for l in open(p) if l.strip()]
    return [r for r in rows if "phase_s" in r]
runs = sys.argv[1:]
tabs = [load(p + "/trace.jsonl") for p in runs]
keys = []
for t in tabs:
    for r in t:
        for k in r["phase_s"]:
            if k not in keys: keys.append(k)
print("phase".ljust(18) + "".join(p.split("/")[-1][-22:].rjust(24) for p in runs))
for k in keys + ["iter_s"]:
    vals = []
    for t in tabs:
        xs = [r["phase_s"].get(k, 0) if k != "iter_s" else r.get("iter_s", 0) for r in t]
        vals.append(f"{st.mean(xs):.3f}" if xs else "-")
    print(k.ljust(18) + "".join(v.rjust(24) for v in vals))
print("iters".ljust(18) + "".join(str(len(t)).rjust(24) for t in tabs))
