"""Writes the certifier's sparse-ldos-v1 spec for a design-field instance.

Format: docs/sparse-certificate.md, "Proposal: the certifier's sparse-ldos-v1
interface", and certifier/README.md "sparse-ldos mode". The grid, PML and
source come from builder/ldos.py, the same definition ldos_field.py uses. The
incident field, rho_vac, scale and normalization come from the instance JSON
(which copies them from the dense spec when one was given).

  pod/py.sh builder/ldos_field_spec.py --inst instances/field/field-L1-imchi2.json --out S.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ldos_field  # noqa: E402  (first, so that it pins the BLAS threads before numpy loads)
import numpy as np  # noqa: E402

import ldos  # noqa: E402
from ldos_field import grid_layout  # noqa: E402


def cvec(z):
    z = np.asarray(z, dtype=np.complex128)
    return {"re": [float(v) for v in z.real], "im": [float(v) for v in z.imag]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inst", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--dense-spec", help="take E_i from this dense spec instead of rebuilding it")
    a = ap.parse_args()
    meta = json.load(open(a.inst))
    Lc = meta["L_cells"]
    geom = ldos.LdosGeometry(**meta["geometry"]) if "geometry" in meta else ldos.LdosGeometry(L_cells=Lc)
    nx, ny, src, design = grid_layout(geom)
    assert [nx, ny] == [meta["layout"]["nx"], meta["layout"]["ny"]] and list(src) == meta["layout"]["src"]
    h, p = geom.h, geom.pml_cells
    om = ldos.OMEGA

    def inv_s(n, half, axis):
        return cvec(ldos.inv_stretch(n, p, h, om, half, axis))

    if a.dense_spec:
        d = json.load(open(a.dense_spec))
        E = np.array(d["incident_field"]["re"]) + 1j * np.array(d["incident_field"]["im"])
    else:
        E = ldos_field.build(geom)["E_i"]
    N = meta["N"]
    spec = {
        "format": "sparse-ldos-v1",
        "name": meta["name"],
        "n_px": N,
        "grid": {"nx": nx, "ny": ny, "inv_h2": float(geom.res ** 2), "omega_sq": om**2,
                 "inv_s_x_int": inv_s(nx, False, "x"), "inv_s_x_half": inv_s(nx, True, "x"),
                 "inv_s_y_int": inv_s(ny, False, "y"), "inv_s_y_half": inv_s(ny, True, "y")},
        "design": {"x0": design[0][0], "y0": design[0][1], "lx": Lc, "ly": Lc},
        "source": {"ix": src[0], "iy": src[1]},
        "chi": meta["chi"],
        "incident_field": cvec(E),
        "rho_vac": meta["rho_vac"],
        "normalization": {k: meta["normalization"][k] for k in ("w_re", "w_im", "kappa")},
        "sense": meta["sense"],
        "identity_direction_index": 2 * N + 1,
        "provenance": f"builder/ldos_field_spec.py from {os.path.basename(a.inst)}",
    }
    json.dump(spec, open(a.out, "w"))


if __name__ == "__main__":
    main()
