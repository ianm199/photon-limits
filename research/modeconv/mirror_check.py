"""Is a mode-converter case invariant under the mirror about the waveguide axis?

Checks that the pixel set maps onto itself, and how far G_design, b_design, G_target, b_target and
c are from even (c odd) under that map. If they are, the SDP is invariant under the congruence
x -> (T y, alpha), so its optimum can be taken mirror-averaged even though a converting design is
not mirror-symmetric (purity |c^H z_t|^2 does not see the sign flip of the odd mode).

Usage: research/modeconv/mirror_check.py CASE [CASE ...]   (cases of modeconv_scale.CASES)
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
from modeconv_scale_design import problem  # noqa: E402


def mirror_perm(rc, nrows):
    key = {(int(r), int(c)): k for k, (r, c) in enumerate(rc)}
    return np.array([key.get((nrows - 1 - int(r), int(c)), -1) for r, c in rc])


def main():
    for case in sys.argv[1:]:
        p = problem(case)
        ph = p.phys
        nrows = p.params["grid_dims"][0]
        sig = mirror_perm(ph.design_idx, nrows)
        rel = lambda a, b: float(np.abs(a - b).max() / np.abs(b).max())  # noqa: E731
        out = dict(case=case, pixels=p.design_count, pixel_set_closed=bool(np.all(sig >= 0)))
        if out["pixel_set_closed"]:
            tsig = mirror_perm(ph.target_idx, nrows)
            out |= dict(G_design=rel(ph.G_design[np.ix_(sig, sig)], ph.G_design), b_design=rel(ph.b_design[sig], ph.b_design),
                        G_target=rel(ph.G_target[np.ix_(tsig, sig)], ph.G_target),
                        b_target=rel(ph.b_target[tsig], ph.b_target), c_odd=rel(-p.c[tsig], p.c))
        print(json.dumps(out))


if __name__ == "__main__":
    main()
