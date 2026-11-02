"""Singular values of the SDP-block primal factor V (row-major n x r) from a solver-rs checkpoint."""
import json, sys
import numpy as np
for p in sys.argv[1:]:
    meta = json.load(open(p[:-4] + ".json"))
    n, r = meta["n"][0], meta["ranks"][0]
    v = np.load(p)[: n * r].reshape(n, r)
    s = np.linalg.svd(v, compute_uv=False)
    lp = np.load(p)[n * r:]
    print(json.dumps({"iter": meta["iter"], "rank": r, "trX_sdp": float((s ** 2).sum()), "sum_lp": float((lp ** 2).sum()),
                      "s2_rel": [float(f"{x:.1e}") for x in (s ** 2 / s[0] ** 2)[[0, 1, 2, 3, 4, 5, 8, 12, 20, 30, 40, r - 1]]],
                      "n_s2_above_1e-6": int((s ** 2 > 1e-6 * s[0] ** 2).sum())}))
