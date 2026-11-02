"""R study for the LDOS family at one size: theta-direction R (the builder's
choice), the aux-SDP optimum T* = max tr X for each constraint set, the bound
for each set, and binary designs that maximize ||P||^2 and eta.

Usage: python3 rmath/ldos_study.py --L-cells 8 10 --imchi 1e-4 --out FILE.json [--sets base base,nc]
"""

from __future__ import annotations

import argparse
import json
import os
import time

import numpy as np

import ldos_qc as L
import designs
import qc  # noqa: F401
import ldos
import build_g4


def describe_X(prob, chi, X, top=3):
    N = prob.G.shape[0]
    w, V = np.linalg.eigh(X)
    w, V = w[::-1], V[:, ::-1]
    out = dict(trace=float(np.trace(X)), eig_top=[float(v) for v in w[:6]],
               rank_99=int(np.searchsorted(np.cumsum(w) / np.sum(w), 0.99) + 1))
    v = V[:, 0] * np.sqrt(w[0])
    s = v[-1]
    P = (v[:N] + 1j * v[N:2 * N]) / (s if abs(s) > 1e-12 else 1.0)
    K = np.eye(N) / chi - prob.G
    l = K @ P - prob.E_i
    ratio = np.minimum(abs(P), abs(chi * l)) / np.maximum(np.maximum(abs(P), abs(chi * l)), 1e-300)
    out.update(top_vec_s2=float(s * s), top_vec_P_norm2_over_s2=float(np.vdot(P, P).real),
               binary_ratio_median=float(np.median(ratio)), binary_ratio_max=float(ratio.max()))
    # energy in radiating vs dark directions of Asym G
    A = (prob.G - prob.G.conj().T) / 2j
    a, U = np.linalg.eigh(A)
    XPP = X[:N, :N] + X[N:2 * N, N:2 * N]           # Re of the complex PP block (Hermitian part)
    XPPi = X[N:2 * N, :N] - X[:N, N:2 * N]
    Xc = XPP + 1j * XPPi
    d = np.real(np.einsum("ij,jk,ki->i", U.conj().T, Xc, U))
    order = np.argsort(a)
    cum = np.cumsum(d[order])
    out.update(asymG_eigs_min=float(a[0]), asymG_eigs_max=float(a[-1]),
               energy_in_darkest_10pct=float(cum[max(0, len(a) // 10 - 1)] / cum[-1]),
               radiated_power_over_trace=float(np.sum(a * d) / np.sum(d)))
    return out


def theta_R(prob, chi):
    F0, Cs, n = ldos.sdp_data_sparse(prob, chi)
    th, k, lam, _ = build_g4.best_direction(Cs, n)
    th0, k0, lam0, _ = build_g4.best_direction(Cs, n, theta_grid=[0.0, 1e-9])
    return dict(theta=th, kappa=k, R=k / lam, R_theta0=k0 / lam0)


def study(Lc, imchi, sets_list, workdir, threads, design_starts):
    t0 = time.time()
    prob, chi = L.build(Lc, imchi)
    N = prob.G.shape[0]
    res = dict(L_cells=Lc, L=Lc / 40, N=N, imchi=imchi)
    res["theta_direction"] = theta_R(prob, chi)
    v, m = designs.search(prob, chi, "norm2", starts=design_starts)
    res["design_max_norm2"] = dict(norm2_P=v, trace_xxT=1 + v, fill=float(m.mean()),
                                   eta=L.eta_of(prob, L.forward(prob, chi, m)))
    ve, me = designs.search(prob, chi, "eta", starts=design_starts)
    Pe = L.forward(prob, chi, me)
    res["design_max_eta"] = dict(eta=ve, norm2_P=float(np.vdot(Pe, Pe).real), fill=float(me.mean()))
    masks = {"max_norm2": m, "max_eta": me}
    for sets in sets_list:
        tag = "+".join(sets)
        cons = L.constraints(prob, chi, sets)
        r = dict(m=len(cons))
        r["validity"] = {k: L.check_design(prob, chi, mk, cons)["rel_violation"] for k, mk in masks.items()}
        a = L.aux_sdp(prob, chi, cons, os.path.join(workdir, f"aux-L{Lc}-{imchi:g}-{tag}"), threads)
        r["aux"] = {k: a[k] for k in ("R_dual", "lambda_min_S", "R_certified", "primal")}
        r["aux_X"] = describe_X(prob, chi, a["X"])
        b = L.bound_sdp(prob, chi, cons, os.path.join(workdir, f"bnd-L{Lc}-{imchi:g}-{tag}"), threads)
        r["bound"] = {k: b[k] for k in ("eta_primal", "eta_dual")}
        r["bound_X"] = describe_X(prob, chi, b["X"])
        res[tag] = r
        print(json.dumps({"L_cells": Lc, "set": tag, "T*": r["aux"]["R_certified"],
                          "eta": r["bound"]["eta_dual"], "valid": r["validity"]}), flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-cells", type=int, nargs="+", required=True)
    ap.add_argument("--imchi", type=float, nargs="+", default=[1e-4])
    ap.add_argument("--sets", nargs="+", default=["base", "base,nc"])
    ap.add_argument("--out", required=True)
    ap.add_argument("--workdir", default="/tmp/scratch/rm")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--design-starts", type=int, default=6)
    a = ap.parse_args()
    sets_list = [tuple(s.split(",")) for s in a.sets]
    allres = []
    for Lc in a.L_cells:
        for ic in a.imchi:
            r = study(Lc, ic, sets_list, a.workdir, a.threads, a.design_starts)
            allres.append(r)
            print(json.dumps({k: r[k] for k in ("L_cells", "imchi", "theta_direction", "design_max_norm2",
                                                "design_max_eta", "seconds")}), flush=True)
            with open(a.out, "w") as f:
                json.dump(allres, f, indent=1)


if __name__ == "__main__":
    main()
