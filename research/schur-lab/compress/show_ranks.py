import json, sys
def show(fn, key, kind="block", mode="weak"):
    d = json.load(open(fn))
    o = d[key] if key in d else d["pieces"][key]
    print(fn.split("/")[-1], key, mode, kind, "norm=%.3g" % o["norm"])
    print("depth blocks size  " + "  ".join("tol%g(med/max)" % t for t in o["tols"]))
    for dep, r in o.get(mode, {}).items():
        print("%3s %5d %5d  " % (dep, r["blocks"], r["size_median"]) + "  ".join("%6g/%-5d" % (r[kind][f"{t:g}"]["med"], r[kind][f"{t:g}"]["max"]) for t in o["tols"]))
if __name__ == "__main__":
    show(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "block", sys.argv[4] if len(sys.argv) > 4 else "weak")
