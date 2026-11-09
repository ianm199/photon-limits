#!/usr/bin/env python3
"""Checks that gcd/fast.py --operator spec optimizes the certifier's operator at one size.

    PML_LNR=-30 python3 spec_operator_check.py L IMCHI OUT.json

Runs on the pod, next to research/negeig/core.py, completion/field.py, gcd/fast_setup.py and
gcd/make_spec_and_y.py. L is in wavelengths (cells = 40 L). Three numbers go to OUT.json:

  A_rel      max |Ginv - A| / max |A|, with Ginv the design-block Green's operator that GCD
             uses under --operator spec and A the Schur complement of the spec's background
             block, refined with double-double residuals (core.Exterior).
  ei_rel     max |E_inc(GCD) - E_inc(spec)| / max |E_inc(spec)|.
  passivity  eigenvalues below zero of the passivity form (every pixel Im multiplier at -1) on
             the spec operator, which GCD's start needs to be positive definite.
"""
import json, os, sys, time
import numpy as np, scipy.sparse as sp

L, IM, OUT = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core, fast_setup, make_spec_and_y as msy

t0 = time.time()
Qd, VAC, n, mask, ei, info = fast_setup.setup(L, IM, operator="spec")
spec, scale, pvac, _ = msy.build_spec(int(round(40 * L)), IM, 1e11)
S = core.Spec(spec=spec)
ext = core.Exterior(S, iters=1, threads=int(os.environ.get("CHECK_THREADS", "8")))
A = ext.A(True)
spl = info["split"]
R_, C_, B_ = spl["rows"], spl["cols"], spl["B"]
G = (sp.csr_matrix(spl["Gs"]) + sp.coo_matrix((B_.ravel(), (np.repeat(R_, len(C_)), np.tile(C_, len(R_)))), shape=(n, n)).tocsr()).tocsr()
res = dict(L=L, imchi=IM, pml_lnr=os.environ.get("PML_LNR"), n_px=int(n), spec_name=spec["name"],
           A_rel=float(abs(G - A).max() / abs(A).max()), vac_gcd=float(VAC), pvac_spec=float(pvac),
           ei_rel=float(np.abs(scale * ei - S.Ei).max() / np.abs(S.Ei).max()))
U, r = ext.U_r(True)
pr = core.field_problem(S.meta, U, r)
Id = pr.Id.tocsc()
yp = np.concatenate([np.zeros(S.N), -np.ones(S.N), [0.0]])
Fp = pr.At(yp).tocsc()
res["passivity_below0_full"] = core.count_below(Fp, Id, 0.0, tag="passivity full")
res["passivity_below0_s0"] = core.count_below(Fp[:S.N, :S.N].tocsc(), Id[:S.N, :S.N].tocsc(), 0.0, tag="passivity s=0")
res["seconds"] = round(time.time() - t0, 1)
print(json.dumps(res), flush=True)
json.dump(res, open(OUT, "w"), indent=1)
