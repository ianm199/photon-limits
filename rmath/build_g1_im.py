"""G1 mode converter with the per-pixel phase equality Im(conj(y_i) z_i) = 0
added to g1-modeconv-60x96 (b_factor 1, b_scale 256).

Layout: y_1..y_nd = lambda_i >= 0 (G1 inequalities, LP block), then 400 free
multipliers of the equalities (SDP block only), then lambda_Q (free,
tr(QX) = 1), then mu >= 0 with F_mu = I on both blocks and c_mu = R = 2300.
R stays valid: the equalities only shrink the feasible set, and the
trace bound R = 2300 holds on the larger set of g1-modeconv-60x96.

Usage: python3 rmath/build_g1_im.py --out DIR
"""
import argparse
import numpy as np
import scipy.sparse as sp
import qc  # noqa: F401
import build
from build import finish, g1_meta
from sdpa_write import SdpaProblem
import g1_small

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
a = ap.parse_args()
R = 2300.0
prob, p, nd = build.g1_modeconv(1.0, 256.0, R, "im")
Eqs = g1_small.im_constraints(p, nd)
mats = prob.mats[: nd + 1] + [{1: sp.csr_matrix(E)} for E in Eqs] + prob.mats[nd + 1:]
c = np.concatenate([prob.c[:nd], np.zeros(len(Eqs)), prob.c[nd:]])
new = SdpaProblem(prob.block_sizes, c, mats)
name = "g1-modeconv-60x96-im"
meta = g1_meta(name, "Adds Im(conj(y_i) z_i) = 0 per pixel (one real theta per pixel); rmath/build_g1_im.py.",
               1.0, 256.0, R, "trace bound of g1-modeconv-60x96, valid because the equalities shrink the feasible set",
               nd, p, dict(value=None, source="research instance, rmath"))
meta["identity_direction_index"] = new.m
meta["formulation"]["variables"] = (f"y_1..y_{nd} = lambda_i >= 0; y_{nd + 1}..y_{nd + len(Eqs)} free multipliers of "
                                    f"Im(conj(y_i) z_i) = 0; y_{new.m - 1} = lambda_Q; y_{new.m} = mu >= 0")
finish(name, new, meta, a.out)
