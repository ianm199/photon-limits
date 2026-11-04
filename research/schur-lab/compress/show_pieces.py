import json, glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
print("top-level block (rank / size, median over the one block), block-relative tolerances 1e-6 1e-8 1e-10 1e-12")
for f in sorted(glob.glob(os.path.join(HERE, "data", "ranks_*_pieces.json"))):
    d = json.load(open(f))
    for k, o in d["pieces"].items():
        w = o["weak"]["0"]
        sz = int(w["size_median"])
        print("%-5s it%-3d %-5s size %-5d " % (d["tag"], d["it"], k, sz) + "  ".join("%5d" % w["block"][t]["med"] for t in ("1e-06", "1e-08", "1e-10", "1e-12")))
