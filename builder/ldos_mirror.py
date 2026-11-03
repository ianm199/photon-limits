"""Mirror-averaged copy of a dense LDOS instance, for the two-block solver
(ipm/ldos_ipm_gpu.py --mirror).

The mirror maps design row j to Lc - 1 - j (pixel k = i * Lc + j, as in
builder/ldos_g.py). With an odd Lc and the source on the middle row, the instance
is mirror-invariant up to roundoff; this writes the exact average of G (also
symmetrized for reciprocity), E_i and g, and a dense-ldos-v1 spec for it.

  pod/py.sh builder/ldos_mirror.py --spec S.dense.json --g S.G.c128 --out DIR --name symavg-L41-imchi2

Writes DIR/NAME.G.c128 and DIR/NAME.dense.json; g_file in the spec is the file name.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "ipm"))
from ldos_ipm import load_instance  # noqa: E402


def mirror_perm(N):
    Lc = int(round(N ** 0.5))
    assert Lc * Lc == N
    k = np.arange(N)
    i, j = divmod(k, Lc)
    return i * Lc + (Lc - 1 - j)


def symmetrize(spec_path, g_path, out_dir, name):
    spec, G, E, g, chi = load_instance(spec_path, g_path)
    N = G.shape[0]
    p = mirror_perm(N)
    Gs = 0.5 * (G + G[np.ix_(p, p)])
    Gs = 0.5 * (Gs + Gs.T)  # reciprocity
    Es, gs = 0.5 * (E + E[p]), 0.5 * (g + g[p])
    os.makedirs(out_dir, exist_ok=True)
    gp = os.path.join(out_dir, name + ".G.c128")
    Gs.astype("<c16").tofile(gp)
    s = dict(spec)
    s["name"] = name
    s["g_file"] = os.path.basename(gp)
    s["g_sha256"] = hashlib.sha256(open(gp, "rb").read()).hexdigest()
    s["incident_field"] = dict(re=Es.real.tolist(), im=Es.imag.tolist())
    s["source_coupling"] = dict(re=gs.real.tolist(), im=gs.imag.tolist())
    s["provenance"] = (f"builder/ldos_mirror.py of {os.path.basename(spec_path)}: mirror average, "
                       f"max change G {np.abs(Gs - G).max() / np.abs(G).max():.2e}, "
                       f"E {np.abs(Es - E).max() / np.abs(E).max():.2e}")
    sp = os.path.join(out_dir, name + ".dense.json")
    json.dump(s, open(sp, "w"), indent=1)
    print(json.dumps(dict(spec=sp, g=gp, provenance=s["provenance"])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name", required=True)
    a = ap.parse_args()
    symmetrize(a.spec, a.g, a.out, a.name)


if __name__ == "__main__":
    main()
