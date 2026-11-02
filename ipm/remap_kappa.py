"""Re-expresses an SDPA-convention dual y for another normalization kappa.
F(y) depends only on a_j = y_{2j-1} - y_m w_re, b_j = y_{2j} - y_m w_im and t = kappa y_m,
so the remapped y gives the same matrix F(y) and the same bound.

  remap_kappa.py --y Y.npy --from-spec A.json --to-spec B.json --out Y2.npy
"""
import argparse, json
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--y", required=True)
ap.add_argument("--from-spec", required=True)
ap.add_argument("--to-spec", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
f = json.load(open(a.from_spec))["normalization"]
g = json.load(open(a.to_spec))["normalization"]
y = np.load(a.y)
N = (len(y) - 1) // 2
ym = y[2 * N]
ar = y[0:2 * N:2] - ym * f["w_re"]
br = y[1:2 * N:2] - ym * f["w_im"]
t = f["kappa"] * ym
ym2 = t / g["kappa"]
out = np.empty_like(y)
out[0:2 * N:2] = ar + ym2 * g["w_re"]
out[1:2 * N:2] = br + ym2 * g["w_im"]
out[2 * N] = ym2
np.save(a.out, out)
