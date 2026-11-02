"""||P||^2 and eta of a saved binary mask across material loss.
Usage: python3 rmath/mask_loss.py --dense BASE --L-cells 80 --json phys_L80.json --key mask_norm2"""
import argparse, json
import numpy as np
import ldos_qc as L
import phys_max

ap = argparse.ArgumentParser()
ap.add_argument("--dense", required=True)
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--json", required=True)
ap.add_argument("--key", default="mask_norm2")
a = ap.parse_args()
prob = phys_max.load_dense(a.dense, a.L_cells ** 2)
m = np.array([c == "1" for c in json.load(open(a.json))[0][a.key]])
for ic in (1e-4, 1e-3, 1e-2, 1e-1):
    P = L.forward(prob, complex(5.0, ic), m)
    print(json.dumps(dict(imchi=ic, norm2_P=float(np.vdot(P, P).real), eta=L.eta_of(prob, P))), flush=True)
