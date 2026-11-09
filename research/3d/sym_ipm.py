"""Per-component LDOS bound on a mirror-symmetric instance, solved and certified block by block.

  sym_ipm.py SYM.npz --out DIR [--certify] [--dense-check FULL.npz] [--tol 1e-10] [--max-iter 150]

SYM.npz comes from b1_sym.py: one Green's block G_eps per irrep, the orbit of each block row,
and E, g on the block of the source's irrep (eps0). With multipliers gamma_O constant on each
orbit O, the dense dual of ipm/ldos_ipm.py,
  S = Herm(diag(gamma) K) + t e_s e_s^T - C >= 0,   K = [chi^-1 I - G, -E],
is block diagonal in the adapted basis, and block eps is the same form with G_eps, the
multiplier of orbit O on the row of O, and E = g = 0 off eps0. The primal constraint of orbit O
sums (K_eps X_eps)_OO over the blocks that hold a row of O. Restricting the dual to
orbit-constant multipliers loses nothing, because the SDP is invariant under the mirrors
(averaging any dual point over the group keeps it feasible with the same t).

Every per-block operation is ldos_ipm's, so one iteration costs a handful of n_eps^3 products
per block plus a Cholesky of the (2 n_orb + 1) Schur matrix.

Certification (--certify) runs `certify dense-ldos` once per block. Block eps is written as a
dense-ldos spec with G_eps, its E and g (zero off eps0, so its s row is decoupled with entry t),
and the block's share of the dual y. All blocks share kappa and one F_nu weight per orbit
(normalization.w_rows, see block_direction), so a move along F_nu changes every block's copy of
an orbit's multiplier the same way. The certifier proves lambda_min(F_nu,eps) >= d_eps > 0 and F_eps(y with y_nu
-> y'_eps) >= 0. With y* = max_eps y'_eps, Weyl gives F_eps(y*) = F_eps(y'_eps) +
(y* - y'_eps) F_nu,eps >= 0 for every block, so (gamma, t* = kappa y*) is dual feasible for the
full problem and the certified bound is the largest per-block certified bound.

--dense-check runs ldos_ipm.solve on the unsplit problem (G0 on all region components, from
b1_sym.py --full-check) for comparison.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "ipm"))
import ldos_ipm  # noqa: E402
from ldos_ipm import centering, chol_ok, herm, max_step, step_fraction  # noqa: E402


class Block:
    def __init__(self, G, chi, orb, E=None, g=None, rho_vac=None):
        nP = G.shape[0]
        self.nP, self.has_s, self.orb = nP, E is not None, orb
        self.n = nP + 1 if self.has_s else nP
        K = np.zeros((nP, self.n), dtype=np.complex128)
        K[:, :nP] = -G
        K[np.arange(nP), np.arange(nP)] += 1.0 / chi
        C = np.zeros((self.n, self.n), dtype=np.complex128)
        if self.has_s:
            K[:, nP] = -E
            C[nP, :nP] = -g / (4 * rho_vac)
            C[:nP, nP] = -np.conj(g) / (4 * rho_vac)
        self.K, self.KH, self.C = K, K.conj().T.copy(), C


class SymProblem:
    def __init__(self, blocks, n_orb):
        self.blocks, self.n_orb = blocks, n_orb
        self.m = 2 * n_orb + 1
        self.b = np.zeros(self.m)
        self.b[-1] = 1.0
        self.ntot = sum(bl.n for bl in blocks)

    def A(self, Hs):
        out = np.zeros(self.m)
        no = self.n_orb
        for bl, H in zip(self.blocks, Hs):
            d = np.einsum("jl,lj->j", bl.K, H[:, :bl.nP])
            out[bl.orb] += d.real
            out[no + bl.orb] += d.imag
            if bl.has_s:
                out[-1] += H[bl.nP, bl.nP].real
        return out

    def At(self, y):
        no = self.n_orb
        gam = y[:no] - 1j * y[no:2 * no]
        out = []
        for bl in self.blocks:
            Y = np.zeros((bl.n, bl.n), dtype=np.complex128)
            Y[:bl.nP, :] = gam[bl.orb][:, None] * bl.K
            S = herm(Y)
            if bl.has_s:
                S[bl.nP, bl.nP] += y[-1]
            out.append(S)
        return out

    def schur(self, Xs, Ws):
        no = self.n_orb
        M = np.zeros((self.m, self.m))
        for bl, X, W in zip(self.blocks, Xs, Ws):
            N, K, KH, o = bl.nP, bl.K, bl.KH, bl.orb
            P1 = K @ X
            P2 = K @ W
            P3 = P1 @ KH
            P4 = P2 @ KH
            T1 = P1[:, :N] * P2[:, :N].T
            T2 = P3 * W[:N, :N].T
            T3 = X[:N, :N] * P4.T
            T4 = T1.conj().T
            r, i = o, no + o
            M[np.ix_(r, r)] += (T1 + T2 + T3 + T4).real / 4
            M[np.ix_(r, i)] += (-1j * T1 + 1j * T2 - 1j * T3 + 1j * T4).real / 4
            M[np.ix_(i, r)] += (-1j * T1 - 1j * T2 + 1j * T3 + 1j * T4).real / 4
            M[np.ix_(i, i)] += (-T1 + T2 + T3 - T4).real / 4
            if bl.has_s:
                s = N
                u = W[s, :N] * P1[:, s]
                v = np.conj(P2[:, s]) * X[:N, s]
                M[r, -1] += (u + v).real / 2
                M[i, -1] += (-1j * u + 1j * v).real / 2
                M[-1, -1] += (X[s, s] * W[s, s]).real
        M[-1, :-1] = M[:-1, -1]
        return M


def inner(As, Bs):
    return sum(float(np.real(np.vdot(A, B))) for A, B in zip(As, Bs))


def solve(pr, max_iter=150, tol=1e-10, ptol=1e-8, dstall=1e-11, x0=1000.0, s0=1000.0, log=None, on_iter=None):
    """ldos_ipm.solve with X and S block diagonal. on_iter(it, y, ys) runs after every step."""
    bls = pr.blocks
    X = [x0 * np.eye(bl.n, dtype=np.complex128) for bl in bls]
    S = [s0 * np.eye(bl.n, dtype=np.complex128) for bl in bls]
    C = [bl.C for bl in bls]
    y = np.zeros(pr.m)
    t0 = time.time()
    hist = []
    stall = 0
    nC = math.sqrt(inner(C, C))
    ys = []
    for it in range(max_iter):
        Rp = pr.b - pr.A(X)
        Rd = [a - s - c for a, s, c in zip(pr.At(y), S, C)]
        mu = inner(X, S) / pr.ntot
        pobj, dobj = inner(C, X), float(pr.b @ y)
        pinf = np.linalg.norm(Rp) / (1 + np.linalg.norm(pr.b))
        dinf = math.sqrt(inner(Rd, Rd)) / (1 + nC)
        gap = abs(pobj - dobj) / (1 + abs(pobj) + abs(dobj))
        rec = dict(it=it, pobj=pobj, dobj=dobj, pinf=pinf, dinf=dinf, gap=gap, mu=mu, wall=round(time.time() - t0, 2))
        if hist and log:
            print(json.dumps(hist[-1]), file=log, flush=True)
        hist.append(rec)
        if dinf < 1e-8:
            ys.append((it, y.copy()))
        if gap < tol and dinf < tol and pinf < ptol:
            rec["stop"] = "converged"
            break
        if dstall and len(hist) > 4 and dinf < tol and abs(hist[-4]["dobj"] - dobj) < dstall * (1 + abs(dobj)):
            rec["stop"] = "dual_converged"
            break
        try:
            Sc = [np.linalg.cholesky(s) for s in S]
            Xc = [np.linalg.cholesky(x) for x in X]
        except np.linalg.LinAlgError:
            rec["stop"] = "lost_definiteness"
            break
        W = []
        for sc in Sc:
            Si = sla.solve_triangular(sc, np.eye(sc.shape[0]), lower=True)
            W.append(Si.conj().T @ Si)
        M = pr.schur(X, W)
        msolve = None
        for reg in (0.0, 1e-15, 1e-13, 1e-11):
            try:
                Mc = sla.cho_factor(M + reg * np.abs(np.diag(M)).max() * np.eye(pr.m), lower=True)
                msolve = lambda r, Mc=Mc: sla.cho_solve(Mc, r)  # noqa: E731
                break
            except np.linalg.LinAlgError:
                continue
        if msolve is None:
            rec["stop"] = "schur_not_pd"
            break
        rec["schur_reg"] = reg
        XRdW = [herm(x @ rd @ w) for x, rd, w in zip(X, Rd, W)]
        AW = pr.A(W)
        base = -pr.b - pr.A(XRdW)

        def direction(sigma, corr):
            rhs = sigma * mu * AW + base
            Hc = None
            if corr is not None:
                Hc = [herm(c @ w) for c, w in zip(corr, W)]
                rhs = rhs - pr.A(Hc)
            dy = msolve(rhs)
            dS = [a + rd for a, rd in zip(pr.At(dy), Rd)]
            dX = [sigma * mu * w - x - herm(x @ ds @ w) for x, ds, w in zip(X, dS, W)]
            if Hc is not None:
                dX = [d - h for d, h in zip(dX, Hc)]
            return dX, dy, dS

        dXa, dya, dSa = direction(0.0, None)
        ap = min([1.0] + [max_step(c, d) for c, d in zip(Xc, dXa)])
        ad = min([1.0] + [max_step(c, d) for c, d in zip(Sc, dSa)])
        mu_aff = inner([x + ap * d for x, d in zip(X, dXa)], [s + ad * d for s, d in zip(S, dSa)]) / pr.ntot
        sigma = centering(mu_aff, mu, ap, ad)
        dX, dy, dS = direction(sigma, [a @ b for a, b in zip(dXa, dSa)])
        frac = step_fraction(hist[-2] if len(hist) > 1 else None)
        ap = min([1.0] + [frac * max_step(c, d) for c, d in zip(Xc, dX)])
        ad = min([1.0] + [frac * max_step(c, d) for c, d in zip(Sc, dS)])
        for _ in range(8):
            Xn = [herm(x + ap * d) for x, d in zip(X, dX)]
            if all(chol_ok(x) for x in Xn):
                break
            ap *= 0.7
        for _ in range(8):
            Sn = [herm(s + ad * d) for s, d in zip(S, dS)]
            if all(chol_ok(s) for s in Sn):
                break
            ad *= 0.7
        X, S = Xn, Sn
        y = y + ad * dy
        rec.update(sigma=sigma, ap=ap, ad=ad)
        if on_iter:
            on_iter(it, y, ys)
        stall = stall + 1 if min(ap, ad) < 1e-3 else 0
        if stall >= 4:
            rec["stop"] = "stalled"
            break
    if log:
        print(json.dumps(hist[-1]), file=log, flush=True)
    return X, y, S, hist, ys


def lmin(B):
    return float(sla.eigh(B, eigvals_only=True, subset_by_index=[0, 0], driver="evr", check_finite=False)[0])


def block_direction(blocks, ys, no, log=print):
    """Identity direction F_nu for the certifier: orbit-constant multipliers gamma_nu (so every
    block sees the same ones) plus kappa e_s e_s^T. For lossless chi the uniform choice of
    voxel_ipm.fast_direction can fail: its PSD part is Asym(G0), whose smallest eigenvalue is
    zero, and no single phase lifts every block at once. At a dual-feasible interior iterate the
    solver's S = Herm(diag(gamma) K) + t e_s e_s^T - C is positive definite, and C has no P block,
    so Herm(diag(gamma) K_P) >= lambda_min(S) > 0. A few such iterates (ys, from early to late)
    are tried first, then blends with the best uniform phase. The final iterate is useless here:
    complementarity makes its P block singular. kappa then minimizes
    kappa / lambda_min over all blocks (blocks without the source carry a decoupled s entry kappa).
    Returns per-orbit weights (w_re, w_im) with gamma_nu = -w_re + i w_im."""
    KPs = [bl.K[:, :bl.nP] for bl in blocks]

    def lam_P(c):
        return min(lmin(herm(c[bl.orb][:, None] * KP)) for bl, KP in zip(blocks, KPs))
    if not ys:
        raise SystemExit("no dual-feasible iterate to take the identity direction from")
    cands = []
    pick = sorted({ys[int(f * (len(ys) - 1))][0]: ys[int(f * (len(ys) - 1))] for f in (0.0, 0.25, 0.5)}.values(),
                  key=lambda r: r[0])
    for it, y in pick:
        if cands and max(r[2] for r in cands) > 0:
            break
        gam = y[:no] - 1j * y[no:2 * no]
        c = gam / np.max(np.abs(gam))
        cands.append((f"dual iterate {it}", c, lam_P(c)))
        log(json.dumps({"case": "direction-candidate", "name": cands[-1][0], "lambda_P": cands[-1][2]}))
    star = max(cands, key=lambda r: r[2])[1]
    if max(r[2] for r in cands) <= 0:
        grid = np.linspace(-math.pi, math.pi, 25)[:-1]
        uni = [np.full(no, -math.sin(t) + 1j * math.cos(t)) for t in grid]
        q = [lam_P(u) for u in uni]
        best = int(np.argmax(q))
        cands.append((f"uniform theta={grid[best]:.4f}", uni[best], q[best]))
        for al in (0.25, 0.5, 0.75):
            c = al * star + (1 - al) * uni[best]
            cands.append((f"blend {al}", c, lam_P(c)))
        for name, _, lam in cands[len(pick):]:
            log(json.dumps({"case": "direction-candidate", "name": name, "lambda_P": lam}))
    name, c, lam = max(cands, key=lambda r: r[2])
    if lam <= 0:
        raise SystemExit("no identity direction with a positive definite P block")
    k0 = next(i for i, bl in enumerate(blocks) if bl.has_s)
    bl = blocks[k0]
    Kpad = np.vstack([bl.K, np.zeros((1, bl.n))])
    cpad = np.r_[c[bl.orb], 0]
    base = herm(cpad[:, None] * Kpad)
    others = min(lmin(herm(c[b.orb][:, None] * KP)) for i, (b, KP) in enumerate(zip(blocks, KPs)) if i != k0)

    def lam_all(k):
        B = base.copy()
        B[bl.nP, bl.nP] += k
        return min(lmin(B), others, k)
    best = None
    for k in 10.0 ** np.linspace(-2, 8, 11):
        lk = lam_all(k)
        if lk > 0 and (best is None or k / lk < best[0]):
            best = (k / lk, k)
    for f in (10 ** -0.5, 10 ** -0.25, 10 ** 0.25, 10 ** 0.5):
        k = best[1] * f
        lk = lam_all(k)
        if lk > 0 and k / lk < best[0]:
            best = (k / lk, k)
    kappa = float(f"{best[1]:.2g}")
    return name, -c.real, c.imag, kappa, lam_all(kappa)


def load(path, c_scale=1.0):
    """Blocks with the objective C divided by c_scale. The dual y of the scaled problem times
    c_scale is a dual of the original one."""
    z = np.load(path)
    chi = complex(z["chi"])
    k0 = int(z["k0"])
    blocks = []
    for k in range(len(z["irreps"])):
        if k == k0:
            blocks.append(Block(z[f"G{k}"], chi, z[f"orb{k}"], z["E0"], z["g0"], c_scale * float(z["rho_vac"])))
        else:
            blocks.append(Block(z[f"G{k}"], chi, z[f"orb{k}"]))
    return z, chi, blocks


def certify_blocks(out, z, chi, blocks, y, w_re, w_im, kappa):
    """One `certify dense-ldos` per block, with per-row F_nu weights taken from the orbit
    weights (w_re, w_im). The SDPA y of row r is (a_r + y_m w_re_r, b_r + y_m w_im_r), y_m = t/kappa."""
    cert = os.path.join(ROOT, "certifier", "target", "release", "certify")
    no = int(z["n_orb"])
    res = []
    for k, bl in enumerate(blocks):
        d = os.path.join(out, f"block{k}")
        os.makedirs(d, exist_ok=True)
        N = bl.nP
        G = np.ascontiguousarray(z[f"G{k}"], dtype="<c16")
        raw = G.tobytes()
        open(os.path.join(d, "G.c128"), "wb").write(raw)
        E = z["E0"] if bl.has_s else np.zeros(N, dtype=np.complex128)
        g = z["g0"] if bl.has_s else np.zeros(N, dtype=np.complex128)
        spec = {"format": "dense-ldos-v1", "name": f"{os.path.basename(out)}-block{k}", "n_px": N,
                "g_sha256": hashlib.sha256(raw).hexdigest(), "g_file": "G.c128",
                "chi": {"re": chi.real, "im": chi.imag},
                "incident_field": {"re": [float(v) for v in E.real], "im": [float(v) for v in E.imag]},
                "source_coupling": {"re": [float(v) for v in g.real], "im": [float(v) for v in g.imag]},
                "rho_vac": float(z["rho_vac"]),
                "normalization": {"w_re": 0.0, "w_im": 0.0, "kappa": kappa,
                                  "w_rows": {"re": [float(v) for v in w_re[bl.orb]],
                                             "im": [float(v) for v in w_im[bl.orb]]}},
                "sense": {"scale": float(z["scale"]), "offset": 1.0}, "identity_direction_index": 2 * N + 1,
                "irrep": [int(v) for v in z["irreps"][k]], "provenance": "research/3d/sym_ipm.py"}
        json.dump(spec, open(os.path.join(d, "spec.json"), "w"))
        ym = y[-1] / kappa
        yd = np.empty(2 * N + 1)
        yd[0:2 * N:2] = y[:no][bl.orb] + ym * w_re[bl.orb]
        yd[1:2 * N:2] = y[no:2 * no][bl.orb] + ym * w_im[bl.orb]
        yd[2 * N] = ym
        np.save(os.path.join(d, "y_dense.npy"), yd)
        t = time.perf_counter()
        r = subprocess.run([cert, "dense-ldos", "--spec", os.path.join(d, "spec.json"), "--g", os.path.join(d, "G.c128"),
                            "--y", os.path.join(d, "y_dense.npy"), "--out", os.path.join(d, "certificate.json"),
                            "--threads", str(os.cpu_count())],
                           capture_output=True, text=True)
        cp = os.path.join(d, "certificate.json")
        cj = json.load(open(cp)) if os.path.exists(cp) else {}
        rec = {"block": k, "irrep": spec["irrep"], "n_px": N, "status": cj.get("status"), "exit": r.returncode,
               "certify_s": round(time.perf_counter() - t, 1)}
        rec.update({key: cj.get(key) for key in ("certified_physical_bound", "d", "delta", "raw_objective")})
        rec["y_nu_corrected"] = (cj.get("correction") or {}).get("y_nu_corrected")
        if r.returncode != 0:
            rec["stderr"] = (r.stderr or r.stdout)[-600:]
        res.append(rec)
        print(json.dumps({"case": "block-certificate", **rec}), flush=True)
    ok = all(r["status"] == "certified" and r["d"] is not None and r["d"] > 0 for r in res)
    return {"status": "certified" if ok else "refused",
            "certified_physical_bound": max(r["certified_physical_bound"] for r in res) if ok else None,
            "blocks": res}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("problem")
    ap.add_argument("--out", required=True)
    ap.add_argument("--certify", action="store_true")
    ap.add_argument("--dense-check", help="unsplit problem .npz from b1_sym.py --full-check")
    ap.add_argument("--tol", type=float, default=1e-10)
    ap.add_argument("--max-iter", type=int, default=150)
    ap.add_argument("--dstall", type=float, default=1e-11,
                    help="stop once the dual objective moved less than this (relative) over 3 iterations")
    ap.add_argument("--y-from", help="certify this saved internal dual (y_last.npy) instead of solving")
    ap.add_argument("--ys-from", help="with --y-from: the saved dual-feasible iterate (y_first_feasible.npy)")
    ap.add_argument("--x0", type=float, default=1000.0)
    ap.add_argument("--s0", type=float, default=1000.0)
    ap.add_argument("--c-scale", type=float,
                    help="divide the objective by this while solving (default: bring max |C| down to --c-max)")
    ap.add_argument("--c-max", type=float, default=1e3)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    z = np.load(a.problem)
    # The objective entries |g| / (4 rho_vac) grow as the grid is refined, since rho_vac carries
    # scale^2. Started from X = S = x0 I, a large C keeps every early step tiny.
    c_max = float(np.abs(z["g0"]).max() / (4 * float(z["rho_vac"])))
    c_scale = a.c_scale or max(1.0, c_max / a.c_max)
    z, chi, blocks = load(a.problem, c_scale)
    no = int(z["n_orb"])
    pr = SymProblem(blocks, no)
    scale = float(z["scale"])
    t = time.perf_counter()
    if a.y_from:
        # Certify a saved dual without solving: y alone fixes the dual point, and the identity
        # direction comes from the saved dual-feasible iterate.
        y = np.load(a.y_from)
        ys = [(0, np.load(a.ys_from))]
        hist = [{"stop": "loaded", "y_from": a.y_from}]
        res = dict(problem=a.problem, n_orb=no, block_sizes=[bl.nP for bl in blocks], iters=0, wall_s=0.0,
                   final=hist[-1], eta_dual_raw=1 + scale * float(y[-1]))
    with (open(os.path.join(a.out, "trace.jsonl"), "w") if not a.y_from else open(os.devnull, "w")) as log:
        def save(it, y, ys):
            np.save(os.path.join(a.out, "y_last.npy"), c_scale * y)
            if len(ys) == 1:
                np.save(os.path.join(a.out, "y_first_feasible.npy"), c_scale * ys[0][1])
        if not a.y_from:
            print(json.dumps({"case": "objective-scale", "c_max": c_max, "c_scale": c_scale}), file=log, flush=True)
            X, y, S, hist, ys = solve(pr, max_iter=a.max_iter, tol=a.tol, dstall=a.dstall, x0=a.x0, s0=a.s0, log=log,
                                      on_iter=save)
            y = c_scale * y
            ys = [(it, c_scale * v) for it, v in ys]
    if not a.y_from:
        res = dict(problem=a.problem, n_orb=no, block_sizes=[bl.nP for bl in blocks], iters=len(hist),
                   wall_s=round(time.perf_counter() - t, 1), final=hist[-1], eta_dual_raw=1 + scale * float(y[-1]),
                   c_scale=c_scale, threads=os.environ.get("OMP_NUM_THREADS"))
    np.save(os.path.join(a.out, "y_internal.npy"), y)
    print(json.dumps({k: res[k] for k in ("block_sizes", "iters", "wall_s", "eta_dual_raw")}), flush=True)
    if a.dense_check:
        zf = np.load(a.dense_check)
        pd = ldos_ipm.Problem(zf["G"], zf["E_i"], zf["g_src"], chi, float(zf["rho_vac"]))
        t = time.perf_counter()
        with open(os.path.join(a.out, "dense-trace.jsonl"), "w") as log:
            _, yd, _, hd = ldos_ipm.solve(pd, max_iter=a.max_iter, tol=a.tol, x0=a.x0, s0=a.s0, log=log)
        res["dense_check"] = dict(N=pd.N, iters=len(hd), wall_s=round(time.perf_counter() - t, 1),
                                  eta_dual_raw=1 + scale * float(yd[-1]), final=hd[-1])
        res["dense_check"]["relerr"] = res["eta_dual_raw"] / res["dense_check"]["eta_dual_raw"] - 1
        print(json.dumps({"case": "dense-check", **{k: v for k, v in res["dense_check"].items() if k != "final"}}),
              flush=True)
    if a.certify:
        t = time.perf_counter()
        name, w_re, w_im, kappa, lam = block_direction(blocks, ys, no, log=lambda m: print(m, flush=True))
        res["normalization"] = dict(direction=name, kappa=kappa, lambda_min_F_nu=lam,
                                    seconds=round(time.perf_counter() - t, 1))
        print(json.dumps({"case": "direction", **res["normalization"]}), flush=True)
        res["certificate"] = certify_blocks(a.out, z, chi, blocks, y, w_re, w_im, kappa)
        print(json.dumps({"case": "certificate", **{k: v for k, v in res["certificate"].items() if k != "blocks"}}),
              flush=True)
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
