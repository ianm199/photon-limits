"""Checks that gcd/make_spec_and_y.py builds the same sparse-ldos instance as builder/.

Fast GCD certifies its multipliers against a spec that gcd/make_spec_and_y.py builds with
its own copy of the grid, PML and source (kept so that its recorded certificates stay
bit-for-bit reproducible). This compares that spec with the builder's field-form spec of
the same size and loss: grid, PML profiles, design, source and chi must agree to roundoff,
and the incident field, rho_vac and the objective scale to 1e-12.

  pod/py.sh builder/check_agree.py instances/field/field-L0p5-imchi2.sparse-spec.json ...

Prints one JSON line per spec; exits 1 if any check fails.
"""

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "gcd"))
import make_spec_and_y  # noqa: E402


def cvec(d):
    return np.array(d["re"]) + 1j * np.array(d["im"])


def rel(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / max(np.max(np.abs(np.asarray(a))), 1e-300))


def check(path):
    b = json.load(open(path))
    lx = b["design"]["lx"]
    g, _, _, _ = make_spec_and_y.build_spec(lx, b["chi"]["im"], b["normalization"]["kappa"])
    r = {"spec": os.path.basename(path), "L_cells": lx}
    r["grid_equal"] = all(b["grid"][k] == g["grid"][k] for k in ("nx", "ny", "omega_sq"))
    r["inv_h2_rel"] = rel(b["grid"]["inv_h2"], g["grid"]["inv_h2"])
    r["pml_max_abs"] = max(float(np.max(np.abs(cvec(b["grid"][k]) - cvec(g["grid"][k]))))
                           for k in ("inv_s_x_int", "inv_s_x_half", "inv_s_y_int", "inv_s_y_half"))
    r["layout_equal"] = b["design"] == g["design"] and b["source"] == g["source"] and b["chi"] == g["chi"]
    r["E_inc_rel"] = rel(cvec(b["incident_field"]), cvec(g["incident_field"]))
    r["rho_vac_rel"] = rel(b["rho_vac"], g["rho_vac"])
    r["scale_rel"] = rel(b["sense"]["scale"], g["sense"]["scale"])
    r["ok"] = bool(r["grid_equal"] and r["layout_equal"] and r["inv_h2_rel"] < 1e-14 and r["pml_max_abs"] < 1e-15
                   and max(r["E_inc_rel"], r["rho_vac_rel"], r["scale_rel"]) < 1e-12)
    print(json.dumps(r), flush=True)
    return r["ok"]


if __name__ == "__main__":
    sys.exit(0 if all([check(p) for p in sys.argv[1:]]) else 1)
