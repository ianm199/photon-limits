"""X2: how much do full 3x3 voxel constraints tighten the 3D LDOS bound? (docs/3d-plan.md)

  x2.py --Lc 4 --res 12 --dc 2 --chi 5+0.1j --sets comp traced full [--solve] [--certify]

A z-dipole sits dc cells above the center of the top face of an Lc^3 voxel cube. G0 comes
from the 3D Yee FDFD (builder/ldos3d.py). Three constraint sets on the same instance:
  comp    conj(P_j)(P_j/chi - (G0 P)_j - E_j) = 0 per field component j    (2 real per component)
  traced  the sum of comp over the three components of a voxel             (2 real per voxel)
  full    conj(P_a)(P_b/chi - (G0 P)_b - E_b) = 0 for a, b in a voxel      (18 real per voxel)
A voxel is the Yee cell (i, j, k) with Ex(i+1/2, j, k), Ey(i, j+1/2, k), Ez(i, j, k+1/2).
That grouping is not invariant under the cube's mirrors; comp and traced do not depend on it.

Before solving, checks every constraint and the objective on random binary voxel designs
against independent FDFD forward solves, and checks that an anisotropic design (components
chosen independently) satisfies comp but violates full.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "builder"))
import ldos  # noqa: E402
import ldos3d as L  # noqa: E402
from build import finish  # noqa: E402
from build_g4 import best_direction  # noqa: E402
from sdpa_write import SdpaProblem  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


class Prob:
    pass


def build(Lc, res, dc, margin_wl, npml, batch=256, group="+++"):
    h = 1.0 / res
    mg = int(round(margin_wl / h))
    pad = mg + npml
    dims = (Lc + 2 * pad, Lc + 2 * pad, Lc + dc + 1 + 2 * pad)
    x0 = y0 = z0 = pad
    vox = [(x0 + i, y0 + j, z0 + k) for i in range(Lc) for j in range(Lc) for k in range(Lc)]
    # Component-major design order: all Ex, then all Ey, then all Ez, voxel order within each.
    # group picks, per axis, which of the two Yee edges along that axis at the voxel's corner
    # belongs to the voxel: '+' the edge at +h/2 (index i), '-' the edge at -h/2 (index i - 1).
    back = [1 if g == "-" else 0 for g in group]

    def comp(c, v):
        w = list(v)
        w[c] -= back[c]
        return L.unknown(dims, c, *w)
    idx = np.array([comp(c, v) for c in range(3) for v in vox])
    s = L.unknown(dims, 2, x0 + Lc // 2, y0 + Lc // 2, z0 + Lc - 1 + dc)
    return green_problem(dims, h, npml, idx, s, len(vox), batch)


def green_problem(dims, h, npml, idx, s, nvox, batch=256):
    """G0 on the design unknowns idx, the source coupling and incident field for a unit dipole
    on unknown s, normalized so max |E_i| = 1 on the design (scale is the source amplitude)."""
    t = time.perf_counter()
    M0 = L.vacuum_operator(dims, h, npml)
    f0 = L.Factor(M0, "mkl")
    # Solve in column batches and keep only the design and source rows: the full solution
    # block would be FDFD unknowns x (3V + 1) complex.
    cols = np.r_[s, idx]
    rows = np.r_[s, idx]
    Minv = np.empty((len(rows), len(cols)), dtype=np.complex128)
    resid = 0.0
    for b0 in range(0, len(cols), batch):
        cb = cols[b0:b0 + batch]
        rhs = np.zeros((M0.shape[0], len(cb)), dtype=np.complex128)
        rhs[cb, np.arange(len(cb))] = 1.0
        X = f0.solve(rhs)
        if b0 == 0:
            resid = float(np.linalg.norm(M0 @ X - rhs) / np.linalg.norm(rhs))
        Minv[:, b0:b0 + len(cb)] = X[rows]
        print(json.dumps({"case": "green-progress", "columns_done": b0 + len(cb), "columns": len(cols),
                          "seconds": round(time.perf_counter() - t, 1)}), flush=True)
    p = Prob()
    p.G = L.OMEGA**2 * Minv[1:, 1:]
    p.g_src = L.OMEGA**2 * Minv[0, 1:]
    E_i = 1j * L.OMEGA * Minv[1:, 0] / h**3
    E_src = 1j * L.OMEGA * Minv[0, 0] / h**3
    p.scale = 1.0 / np.max(np.abs(E_i))
    p.E_i = E_i * p.scale
    p.rho_vac = -0.5 * float(np.real(E_src)) * p.scale**2
    p.rho_vac_unscaled = -0.5 * float(np.real(E_src))
    p.dims, p.h, p.idx, p.s, p.M0, p.f0, p.nvox = dims, h, idx, s, M0, f0, nvox
    p.resid, p.perturbed = resid, f0.perturbed
    p.factor_s, p.solve_s, p.fill, p.peak_gb = f0.factor_s, f0.solve_s, f0.fill, (f0.peak_kb or 0) / 2**20
    p.build_s = time.perf_counter() - t
    return p


def load(path):
    z = np.load(path)
    p = Prob()
    p.G, p.E_i, p.g_src = z["G"], z["E_i"], z["g_src"]
    p.scale, p.rho_vac, p.rho_vac_unscaled = float(z["scale"]), float(z["rho_vac"]), float(z["rho_vac_unscaled"])
    p.idx, p.s, p.dims, p.h, p.nvox = z["idx"], int(z["s"]), tuple(int(v) for v in z["dims"]), float(z["h"]), int(z["nvox"])
    p.M0 = None
    return p


def row_constraint(N, n, j, k):
    """(Re, Im) real symmetric matrices of conj(z_j) (k . w), w = (z, s), x = (Re z, Im z, s).
    Same algebra as ldos.sdp_data_sparse, with the conjugated index and the row decoupled."""
    lN = np.arange(N)
    u = np.r_[lN, 2 * N]
    v = np.r_[N + lN]
    pr, qr = k.real, k.imag
    a, b = j, N + j
    pz, qz = pr[:N], qr[:N]
    ou, ov = np.ones(N + 1, dtype=int), np.ones(N, dtype=int)
    re = ldos._quad(n, np.r_[a * ou, a * ov, b * ov, b * ou], np.r_[u, v, v, u], np.r_[pr, -qz, pz, qr])
    im = ldos._quad(n, np.r_[a * ov, a * ou, b * ou, b * ov], np.r_[v, u, u, v], np.r_[pz, qr, -pr, qz])
    return re, im


def constraint_sets(p, chi, sets):
    F0, Cs, n = ldos.sdp_data_sparse(p, chi)
    N, V = p.G.shape[0], p.nvox
    comps = lambda v: (v, V + v, 2 * V + v)  # noqa: E731
    out = {}
    if "comp" in sets:
        out["comp"] = Cs
    if "traced" in sets:
        tr = []
        for v in range(V):
            js = comps(v)
            tr.append(sum(Cs[2 * j] for j in js))
            tr.append(sum(Cs[2 * j + 1] for j in js))
        out["traced"] = tr
    if "full" in sets:
        full = list(Cs)
        for v in range(V):
            for a in comps(v):
                for b in comps(v):
                    if a == b:
                        continue
                    k = np.r_[-p.G[b, :], -p.E_i[b]]
                    k[b] += 1.0 / chi
                    full.extend(row_constraint(N, n, a, k))
        out["full"] = full
    return F0, Cs, n, out


def forward_purcell(p, chi, comp_mask):
    """Independent check: FDFD with material on the masked design components."""
    chi_vec = np.zeros(p.M0.shape[0], dtype=np.complex128)
    chi_vec[p.idx[comp_mask]] = chi
    f = L.Factor(L.material_operator(p.M0, chi_vec), "mkl")
    rho, _ = L.point_source_ldos(f, p.dims, p.h, p.s)
    f.free()
    return rho / p.rho_vac_unscaled


def exactness(p, chi, F0, sets, rng, trials):
    N, V = p.G.shape[0], p.nvox
    out = []
    for t in range(trials + 1):
        aniso = t == trials
        mask = rng.random(N) < 0.5 if aniso else np.tile(rng.random(V) < 0.5, 3)
        D = np.where(mask, chi, 0)
        E = np.linalg.solve(np.eye(N) - p.G * D[None, :], p.E_i)
        P = D * E
        x = np.r_[P.real, P.imag, 1.0]
        eta_sdp = 1 + p.scale * float(x @ (F0 @ x))
        rec = {"design": "anisotropic" if aniso else "voxel", "eta_sdp": eta_sdp}
        if not aniso:
            rec["eta_fdfd"] = forward_purcell(p, chi, mask)
            rec["eta_relerr"] = eta_sdp / rec["eta_fdfd"] - 1
        scale = float(np.abs(P).max() ** 2)
        for name, Cl in sets.items():
            rec[f"max_resid_{name}"] = max(abs(float(x @ (C @ x))) for C in Cl) / scale
        out.append(rec)
    return out


def write_instance(p, chi, F0, Cs, n, name, Cl, theta, kappa, lam, Fnu, args, outdir):
    m = len(Cl) + 1
    mats = [{1: F0}] + [{1: C} for C in Cl] + [{1: sp.csr_matrix(Fnu)}]
    c = np.zeros(m)
    c[-1] = kappa
    sdpa = SdpaProblem([n], c, mats)
    meta = dict(
        description=(f"3D LDOS (Purcell) bound, z-dipole {args.dc} cells above the top-face center of a "
                     f"{args.Lc}^3 voxel cube, h = lambda/{args.res}, chi = {chi}, constraint set '{name}'."),
        source="research/3d/x2.py (docs/3d-plan.md X2)",
        sense=dict(scale=p.scale, offset=1.0, note="physical_bound = 1 + scale c^T y = eta"),
        identity_direction_index=m,
        expected=dict(value=None, source="no published value"),
        formulation=dict(constraint_set=name, theta=theta, kappa=kappa, lambda_min_F_nu=lam,
                         certification_cost_R=kappa / lam, chi=[chi.real, chi.imag], rho_vac=p.rho_vac,
                         grid=dict(h=p.h, Lc=args.Lc, dc=args.dc, fdfd_dims=list(p.dims), npml=args.npml)),
        provenance="Built by research/3d/x2.py from builder/ldos3d.py.",
    )
    return finish(name_of(args, chi, name), sdpa, meta, outdir)


def name_of(args, chi, setname):
    g = "" if args.group == "+++" else "-g" + args.group.replace("+", "p").replace("-", "m")
    return f"x2-Lc{args.Lc}-r{args.res}-dc{args.dc}{g}-chi{chi.real:g}+{chi.imag:g}i-{setname}"


def solve_and_certify(dat, args):
    rec = {}
    t = time.perf_counter()
    tag = f"x2p{os.getpid()}"
    r = subprocess.run([sys.executable, os.path.join(ROOT, "builder", "solve_cpu.py"), dat, "--solver", args.solver,
                        "--eps", str(args.eps), "--tag", tag], capture_output=True, text=True, cwd=ROOT)
    rec["solve_s"] = round(time.perf_counter() - t, 2)
    last = [l for l in r.stdout.splitlines() if l.startswith("{")]
    if r.returncode != 0 or not last:
        rec["solve_error"] = (r.stderr or r.stdout)[-800:]
        return rec
    res = json.loads(last[-1])
    name = os.path.basename(dat)[: -len(".dat-s")]
    rd = sorted(d for d in os.listdir(os.path.join(ROOT, "runs")) if d.endswith(f"-cpu-{name}-{args.solver}-{tag}"))[-1]
    rec.update(status=res.get("status"), objective=res.get("objective"),
               physical_bound=res.get("physical_bound"), run_dir=os.path.join("runs", rd))
    if args.certify:
        cert = os.path.join(ROOT, "certifier", "target", "release", "certify")
        out = os.path.join(ROOT, rec["run_dir"], "certificate.json")
        t = time.perf_counter()
        c = subprocess.run([cert, "--sdpa", dat, "--meta", dat[:-6] + ".json", "--y",
                            os.path.join(ROOT, rec["run_dir"], "y.txt"), "--out", out],
                           capture_output=True, text=True)
        rec["certify_s"] = round(time.perf_counter() - t, 2)
        if os.path.exists(out):
            cj = json.load(open(out))
            rec["certificate"] = {k: v for k, v in cj.items() if not isinstance(v, (list, dict))}
        else:
            rec["certify_error"] = (c.stderr or c.stdout)[-800:]
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Lc", type=int, required=True)
    ap.add_argument("--group", default="+++", help="Yee edge grouping per axis, e.g. +-+ (see build)")
    ap.add_argument("--problem", help="load a saved problem .npz instead of building G (skips the FDFD exactness check)")
    ap.add_argument("--res", type=int, default=12)
    ap.add_argument("--dc", type=int, default=2)
    ap.add_argument("--chi", type=complex, nargs="+", default=[5 + 0.1j])
    ap.add_argument("--sets", nargs="+", default=["comp", "traced", "full"])
    ap.add_argument("--margin", type=float, default=0.5)
    ap.add_argument("--npml", type=int, default=12)
    ap.add_argument("--eps", type=float, default=1e-9)
    ap.add_argument("--solver", default="csdp", choices=["csdp", "clarabel", "scs"])
    ap.add_argument("--exact-trials", type=int, default=1, help="random voxel designs checked against FDFD")
    ap.add_argument("--solve", action="store_true")
    ap.add_argument("--certify", action="store_true")
    args = ap.parse_args()
    outdir = os.path.join(RUN_DIR, "instances")
    os.makedirs(outdir, exist_ok=True)
    if args.problem:
        p = load(args.problem)
        args.exact_trials = 0
    else:
        p = build(args.Lc, args.res, args.dc, args.margin, args.npml, group=args.group)
    G = p.G
    if not args.problem:
        np.savez(os.path.join(outdir, name_of(args, 0j, "x")[: -len("-chi0+0i-x")] + "-problem.npz"), G=G, E_i=p.E_i,
             g_src=p.g_src, scale=p.scale, rho_vac=p.rho_vac, rho_vac_unscaled=p.rho_vac_unscaled,
             idx=p.idx, s=p.s, dims=np.array(p.dims), h=p.h, nvox=p.nvox, npml=args.npml)
    emit({"case": "x2-build", "group": args.group, "Lc": args.Lc, "res": args.res, "dc": args.dc, "voxels": p.nvox,
          "complex_unknowns": G.shape[0], "fdfd_unknowns": p.M0.shape[0] if p.M0 is not None else None, "build_s": round(getattr(p, "build_s", 0.0), 2),
          "threads": os.environ.get("OMP_NUM_THREADS"), "margin_wl": args.margin, "resid": getattr(p, "resid", None),
          "perturbed": p.perturbed if not args.problem else None, "problem": args.problem,
          "factor_s": getattr(p, "factor_s", None), "solve_s": getattr(p, "solve_s", None),
          "fill": getattr(p, "fill", None), "peak_gb": getattr(p, "peak_gb", None),
          "recip_relerr": float(np.linalg.norm(G - G.T) / np.linalg.norm(G)),
          "asym_min_eig_rel": float((lambda e: e[0] / e[-1])(np.linalg.eigvalsh((G - G.conj().T) / 2j)))})
    rng = np.random.default_rng(0)
    for chi in args.chi:
        t = time.perf_counter()
        F0, Cs, n, sets = constraint_sets(p, chi, args.sets)
        tg = None if n < 800 else np.linspace(-0.3, 0.3, 13)
        theta, kappa, lam, Fnu = best_direction(Cs, n, tg)
        emit({"case": "x2-sets", "chi": str(chi), "n": n, "m": {k: len(v) + 1 for k, v in sets.items()},
              "theta": theta, "kappa": kappa, "lambda_min_F_nu": lam, "sets_s": round(time.perf_counter() - t, 2)})
        for r in (exactness(p, chi, F0, sets, rng, args.exact_trials) if args.exact_trials else []):
            emit({"case": "x2-exact", "chi": str(chi), **r})
        for name, Cl in sets.items():
            full = write_instance(p, chi, F0, Cs, n, name, Cl, theta, kappa, lam, Fnu, args, outdir)
            rec = {"case": "x2-instance", "chi": str(chi), "set": name, "m": full["dims"]["m"], "n": n}
            if args.solve:
                rec.update(solve_and_certify(os.path.join(outdir, name_of(args, chi, name) + ".dat-s"), args))
            emit(rec)


if __name__ == "__main__":
    main()
