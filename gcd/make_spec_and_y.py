#!/usr/bin/env python3
"""Builds the sparse-ldos-v1 spec of our LDOS instance at L and converts a dolphindes GCD
multiplier field into a dual y for `certify sparse-ldos`.

Instance: the builder's G4/G5b convention (h = 1/40, 20 PML cells with R = 1e-8, or e^PML_LNR when
that environment variable is set, 20 margin
cells, source 8 cells from the design square on design row L/2), PML profile and operator
as in certifier/scripts/make_sparse_spec.py; E_inc and rho_vac from a direct solve of that
operator, scaled so max |E_inc| = 1 on the design (rho_vac = scale^2 P_vac).

Multiplier map. dolphindes' Lagrangian adds lambda_k C_k with
C_d = -W Re sum_j conj(d_j) conj(P_j) l_j (W = h^2, physical units, objective in LDOS),
while F(y) = sum y_i F_i - F_0 carries the pixel forms Re and Im of conj(P_j) l_j with
P in units scaled by `scale` and the objective in eta - 1 over `scale`. Matching the two
Lagrangians: a_j = W Re d_j / (vac scale^3), b_j = W Im d_j / (vac scale^3),
y_m = (eta_D - 1) / (scale kappa) times (1 + margin), y_{2j-1} = a_j, y_{2j} = b_j + y_m.

Usage: make_spec_and_y.py L_CELLS IMCHI GCD_DIR OUT_DIR [kappa] [margin] [sign]
"""
import json, math, os, sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

def profile(n, npml, h, omega, half, lnR=math.log(1e-8)):
    pos = np.arange(n) + (0.5 if half else 0.0)
    smax = -(3 + 1) * lnR / (2 * npml * h)
    depth = np.maximum(npml - pos, 0) + np.maximum(pos - (n - 1 - npml), 0)
    depth = np.clip(depth / npml, 0, 1)
    return 1.0 / (1 + 1j * smax * depth**3 / omega)

def operator(px_i, px_h, py_i, py_h, inv_h2, w2):
    def axis(pi, ph):
        n = len(pi); cp = pi * ph; cm = np.concatenate([[0], pi[1:] * ph[:-1]])
        return sp.diags([-(cp + cm), cp[:-1], cm[1:]], [0, 1, -1], shape=(n, n)) * inv_h2
    Lx, Ly = axis(px_i, px_h), axis(py_i, py_h)
    nx, ny = len(px_i), len(py_i)
    return (-(sp.kron(Lx, sp.identity(ny)) + sp.kron(sp.identity(nx), Ly)) - w2 * sp.identity(nx * ny)).tocsc()

def build_spec(L, imchi, kappa, lnR=None):
    lnR = float(os.environ.get("PML_LNR", math.log(1e-8))) if lnR is None else lnR
    h, npml, margin, d = 0.025, 20, 20, 8
    omega = 2 * math.pi
    x0 = npml + margin + d
    nx, ny = x0 + L + margin + npml, npml + margin + L + margin + npml
    y0 = npml + margin
    src = (x0 - d, y0 + L // 2)
    prof = {k: profile(n, npml, h, omega, half, lnR) for k, n, half in
            [("inv_s_x_int", nx, False), ("inv_s_x_half", nx, True), ("inv_s_y_int", ny, False), ("inv_s_y_half", ny, True)]}
    M = operator(prof["inv_s_x_int"], prof["inv_s_x_half"], prof["inv_s_y_int"], prof["inv_s_y_half"], 1 / h**2, omega**2)
    b = np.zeros(nx * ny, complex); s_flat = src[0] * ny + src[1]; b[s_flat] = 1j * omega / h**2
    E = spla.splu(M).solve(b)
    pix = np.array([(x0 + i) * ny + (y0 + j) for i in range(L) for j in range(L)])
    scale = 1.0 / np.max(np.abs(E[pix]))
    pvac = -0.5 * E[s_flat].real
    cx = lambda v: {"re": [float(x) for x in v.real], "im": [float(x) for x in v.imag]}
    spec = {"format": "sparse-ldos-v1", "name": f"ldos-L{L}-imchi{imchi:g}-gcd" + ("" if lnR == math.log(1e-8) else f"-lnR{lnR:g}"),
            "grid": {"nx": nx, "ny": ny, "inv_h2": 1 / h**2, "omega_sq": omega**2, **{k: cx(v) for k, v in prof.items()}},
            "design": {"x0": x0, "y0": y0, "lx": L, "ly": L}, "source": {"ix": src[0], "iy": src[1]},
            "chi": {"re": 5.0, "im": imchi}, "incident_field": cx(scale * E[pix]),
            "rho_vac": float(scale**2 * pvac), "normalization": {"w_re": 0.0, "w_im": 1.0, "kappa": kappa},
            "sense": {"scale": float(scale), "offset": 1}, "identity_direction_index": 2 * L * L + 1,
            "provenance": "gcd/make_spec_and_y.py (builder G4/G5b convention, " + ("R = 1e-8 PML" if lnR == math.log(1e-8) else f"PML ln R = {lnR!r}") + ")"}
    return spec, scale, pvac, scale * E[pix]

if __name__ == "__main__":
    L, imchi, gdir, out = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4]
    kappa = float(sys.argv[5]) if len(sys.argv) > 5 else 1e11
    margin = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-9
    sign = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
    os.makedirs(out, exist_ok=True)
    spec, scale, pvac, Ei = build_spec(L, imchi, kappa)
    json.dump(spec, open(os.path.join(out, "spec.json"), "w"))
    res = json.load(open(os.environ.get("RES_FILE", os.path.join(gdir, "result.json"))))
    dd = np.load(os.environ.get("D_FILE", os.path.join(gdir, "d.npy")))
    ef = os.path.join(gdir, "ei_design.npy"); eid = np.load(ef) if os.path.exists(ef) else None
    W = 0.025 ** 2; vac = res["vac"]
    f = sign * W / (vac * scale**3)
    a, b = f * dd.real, f * dd.imag
    ym = (res["eta"] - 1) / (scale * kappa) * (1 + margin)
    y = np.empty(2 * L * L + 1); y[0:-1:2] = a; y[1:-1:2] = b + ym; y[-1] = ym
    np.save(os.path.join(out, "y.npy"), y)
    chk = dict(L=L, imchi=imchi, eta_gcd=res["eta"], scale=scale, pvac_ours=pvac, vac_theirs=vac,
               ei_pattern_rel=None if eid is None else float(np.max(np.abs(eid * scale - Ei)) / np.max(np.abs(Ei))), kappa=kappa, margin=margin, y_m=ym)
    json.dump(chk, open(os.path.join(out, "convert.json"), "w"), indent=1)
    print(json.dumps(chk))
