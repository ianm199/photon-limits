"""Score a mask on the instance whose PML is graded to a given ln R (the fast GCD bundles use -30).

builder/ldos.py grades its PML to ln R = ln(1e-8) = -18.4. This script rebuilds the operator with
another ln R and reports eta at f = 1 and the nearby peak, so a design tuned on one operator can
be compared with a ceiling certified on the other.

Usage: python3 pmlcheck.py DESIGNS.jsonl [--ln-r -30] [--out results.jsonl]
"""
import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact  # noqa: E402
import ldos  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("designs")
ap.add_argument("--ln-r", type=float, default=-30.0)
ap.add_argument("--out")
a = ap.parse_args()


def stretch(n, npml, h, omega, at_half):
    m = 3
    sigma_max = -(m + 1) * a.ln_r / (2 * npml * h)
    x = np.arange(n) + (0.5 if at_half else 0.0)
    d = np.zeros(n)
    left, right = x < npml, x > n - 1 - npml
    d[left] = (npml - x[left]) / npml
    d[right] = (x[right] - (n - 1 - npml)) / npml
    return 1 + 1j * sigma_max * np.clip(d, 0, 1) ** m / omega


r = [json.loads(s) for s in open(a.designs) if s.strip()][-1]
mask, chi = exact.mask_from(r["mask"]), complex(5.0, r["imchi"])
base = float(exact.Geometry(r["L_cells"]).eta(chi, mask, 1.0))
ldos._pml_stretch = stretch
geom = exact.Geometry(r["L_cells"])
e1 = float(geom.eta(chi, mask, 1.0))
rec = dict(L_cells=r["L_cells"], ln_r=a.ln_r, eta_f1_default_pml=base, eta_f1=e1, source=a.designs)
print(json.dumps(rec), flush=True)
rec["peak"] = exact.peak(geom, chi, mask, span=2e-4, coarse=41)
print(json.dumps(rec), flush=True)
if a.out:
    with open(a.out, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
