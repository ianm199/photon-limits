"""Mirror symmetry of a dense LDOS instance about the design's horizontal midline.

Design pixel k = i * Lc + j (builder/ldos_g.py), j the row. The mirror maps j to
Lc - 1 - j. Reports how far G, the incident field E_i and the source row g are
from invariance, and how far a dual y is from symmetric.

Usage: pod/py.sh research/memory/mirror_check.py --spec S --g G [--y Y]
"""
import argparse, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "ipm"))
import numpy as np
import ldos_ipm as L

ap = argparse.ArgumentParser()
ap.add_argument("--spec", required=True); ap.add_argument("--g", required=True); ap.add_argument("--y")
a = ap.parse_args()
spec, G, E, g, chi = L.load_instance(a.spec, a.g)
N = G.shape[0]; Lc = int(round(N ** 0.5))
k = np.arange(N); i, j = divmod(k, Lc)
p = i * Lc + (Lc - 1 - j)
rel = lambda u, v: float(np.abs(u - v).max() / np.abs(v).max())
out = dict(N=N, Lc=Lc,
           G_dev=rel(G[np.ix_(p, p)], G),
           E_dev=rel(E[p], E), g_dev=rel(g[p], g))
if a.y:
    y = np.load(a.y); a_ = y[0:2*N:2]; b_ = y[1:2*N:2]
    out["y_re_dev"] = rel(a_[p], a_); out["y_im_dev"] = rel(b_[p], b_)
print(json.dumps(out))
