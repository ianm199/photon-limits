"""Start a design search from the field pattern that a certified dual implies.

For a dual-feasible y, the field-form matrix F(y) is positive definite on null(L). The point
z = (u, P, s = 1) that minimizes z^H F(y) z on null(L) is where the bound's own problem puts
the polarization: at the optimum of a tight relaxation it is the optimal design's field. This
script computes that point from a sparse-ldos spec and y with one sparse solve, reads a density
off it, and hands the density to builder/ldos_topopt.py's search as a start.

  rho_j = clip( Re(conj(chi E_j) P_j) / |chi E_j|^2, 0, 1 ),   E_j = E_i,j + u_j

Variants run from that seed (each writes one record to designs.jsonl, the format
builder/ldos_score.py scores):
  threshold   the seed thresholded at 0.5, then pixel-flip polish
  full        the full beta continuation from the seed
  late        the continuation from beta = 8, which keeps more of the seed

Usage: env/sparse.sh research/lowerbound/bound_seed.py --spec S.json --y Y.npy --out DIR
           [--stage-iter 100] [--flip-evals 300] [--radius 2] [--variants threshold,full,late]
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "builder"))
import ldos_topopt as topopt  # noqa: E402


def cplx(obj):
    return np.asarray(obj["re"], dtype=float) + 1j * np.asarray(obj["im"], dtype=float)


def axis_matrix(inv_s_int, inv_s_half):
    p, q = cplx(inv_s_int), cplx(inv_s_half)
    c_plus = p * q
    c_minus = np.zeros(len(p), dtype=complex)
    c_minus[1:] = p[1:] * q[:-1]
    return sp.diags([c_plus + c_minus, -c_plus[:-1], -c_minus[1:]], [0, 1, -1], format="csc")


def dual_point(spec, y):
    """The minimizer of z^H F(y) z over L z = 0 with s = 1, and what it implies."""
    g, d = spec["grid"], spec["design"]
    nx, ny, inv_h2, om2 = g["nx"], g["ny"], g["inv_h2"], g["omega_sq"]
    n = nx * ny
    chi = spec["chi"]["re"] + 1j * spec["chi"]["im"]
    e_inc = cplx(spec["incident_field"])
    rho_vac = spec["rho_vac"]
    nz = spec["normalization"]
    N = e_inc.size
    assert y.size == 2 * N + 1
    m_op = ((sp.kron(axis_matrix(g["inv_s_x_int"], g["inv_s_x_half"]), sp.identity(ny))
             + sp.kron(sp.identity(nx), axis_matrix(g["inv_s_y_int"], g["inv_s_y_half"]))) * inv_h2
            - om2 * sp.identity(n)).tocsc()
    ii, jj = np.meshgrid(np.arange(d["lx"]), np.arange(d["ly"]), indexing="ij")
    pix = ((d["x0"] + ii) * ny + (d["y0"] + jj)).ravel()
    src = spec["source"]["ix"] * ny + spec["source"]["iy"]

    ym = y[-1]
    a = y[0:2 * N:2] - ym * nz["w_re"]
    b = y[1:2 * N:2] - ym * nz["w_im"]
    gam = a - 1j * b
    inv_chi = 1.0 / chi
    pi = sp.csc_matrix((np.ones(N), (pix, np.arange(N))), shape=(n, N))
    a_pp = sp.diags(a * inv_chi.real + b * inv_chi.imag)
    a_pu = sp.csc_matrix((-gam / 2, (np.arange(N), pix)), shape=(N, n))
    l_u, l_p = m_op, -om2 * pi
    kkt = sp.bmat([[None, a_pu.conj().T, l_u.conj().T],
                   [a_pu, a_pp, l_p.conj().T],
                   [l_u, l_p, None]], format="csc")
    rhs = np.zeros(2 * n + N, dtype=complex)
    rhs[src] = -1.0 / (4 * rho_vac)
    rhs[n:n + N] = gam * e_inc / 2
    sol = splu(kkt).solve(rhs)
    u, p = sol[:n], sol[n:n + N]
    null_res = np.linalg.norm(m_op @ u - om2 * (pi @ p)) / np.linalg.norm(om2 * p)
    eta = spec["sense"]["offset"] + spec["sense"]["scale"] * (-u[src].real / (2 * rho_vac))
    bound = spec["sense"]["offset"] + spec["sense"]["scale"] * nz["kappa"] * ym
    # q = z^H F z at the minimizer: p^H App p + 2 Re(p^H Apu u) + 2 Re(f^H z') + kappa ym
    q = (np.vdot(p, a_pp @ p).real + 2 * np.vdot(p, a_pu @ u).real
         + 2 * (u[src].real / (4 * rho_vac)) + 2 * np.vdot(p, -gam * e_inc / 2).real + nz["kappa"] * ym)
    e_tot = e_inc + u[pix]
    con = np.conj(p) * (p / chi - e_tot)
    rho = np.clip((np.conj(chi * e_tot) * p).real / np.abs(chi * e_tot) ** 2, 0, 1)
    info = dict(bound=float(bound), eta_at_dual_point=float(eta), q_min=float(q), null_residual=float(null_res),
                constraint_residual_rel=float(np.linalg.norm(con) / np.linalg.norm(p) ** 2 * np.sqrt(N)),
                seed_mean=float(rho.mean()), seed_grey=float(np.mean(4 * rho * (1 - rho))),
                seed_fill_at_half=float((rho > 0.5).mean()))
    return rho, chi, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--y", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stage-iter", type=int, default=100)
    ap.add_argument("--flip-evals", type=int, default=300)
    ap.add_argument("--radius", type=float, default=2.0)
    ap.add_argument("--variants", default="threshold,full,late")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    spec = json.load(open(a.spec))
    y = np.load(a.y)
    t0 = time.time()
    rho, chi, info = dual_point(spec, y)
    info["seed_seconds"] = round(time.time() - t0, 1)
    L = spec["design"]["lx"]
    np.save(os.path.join(a.out, "seed_rho.npy"), rho)
    grid = topopt.Grid(L)
    eta_grey, _ = grid.eta_grad(chi, rho)
    eta_thr, _ = grid.eta_grad(chi, (rho > 0.5).astype(float))
    info.update(eta_seed_grey=float(eta_grey), eta_seed_thresholded=float(eta_thr))
    json.dump(dict(spec=a.spec, y=a.y, L_cells=L, imchi=chi.imag, **info), open(os.path.join(a.out, "seed.json"), "w"), indent=1)
    print(json.dumps(info), flush=True)

    tr = topopt.Tracer(os.path.join(a.out, "trace.jsonl"))
    W = topopt.conic_filter(L, a.radius)
    all_betas = topopt.BETAS
    for v in [s for s in a.variants.split(",") if s]:
        t1 = time.time()
        hist = []
        if v == "threshold":
            mask = rho > 0.5
        else:
            topopt.BETAS = all_betas if v == "full" else tuple(bt for bt in all_betas if bt >= 8)
            rp, hist = topopt.run_start(grid, chi, W, rho, a.stage_iter, tr, v)
            topopt.BETAS = all_betas
            mask = rp > 0.5
        e_thr, _ = grid.eta_grad(chi, mask.astype(float))
        mask, e_pol, evals = topopt.flip_polish(grid, chi, mask, a.flip_evals, tr, v)
        rec = dict(L_cells=L, imchi=chi.imag, radius=a.radius, start=f"bound-seed-{v}", stage_iter=a.stage_iter,
                   stages=hist, eta_threshold=float(e_thr), eta_polished=float(e_pol), flip_evals=evals,
                   fill=float(mask.mean()), seconds=round(time.time() - t1, 1),
                   mask="".join("1" if bit else "0" for bit in mask))
        with open(os.path.join(a.out, "designs.jsonl"), "a") as f:
            f.write(json.dumps(rec) + "\n")
        print(json.dumps({k: val for k, val in rec.items() if k not in ("mask", "stages")}), flush=True)


if __name__ == "__main__":
    main()
