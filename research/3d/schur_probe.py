"""Can the continuum complement theorem hold for a zone multiplier? A finite-model test.

  schur_probe.py --lam LAM.npy --lmax 24 --nfine 128 --ncoarse 32 [--m 0 1 2 ...]

docs/derivation-2026-11-06-continuum-complement.md splits Q on S + S_perp as [[A, B], [B^H, C]] and
needs C >= c I and B B^H <= theta c A with theta < 1. Then r^H Q^-1 r <= r_S^H A^-1 r_S
+ rho^2 / (c (1 - theta)), where rho = ||r_perp - B^H A^-1 r_S||.

Here S is the ncoarse-cell model and S_perp its complement inside the nfine-cell model, both at
lmax. The cells are uniform, so every coarse cell is a union of fine cells and S is an exact
subspace. The finite complement is a compression of the continuum one, so its c is an upper bound
on the continuum c and its theta a lower bound. A finite theta >= 1 or c <= 0 refutes the route for
this multiplier. Passing is necessary only. Float arithmetic: exploration, not an enclosure.

Per m block it reports lambda_min of Q, A, C and of the Schur complement C - B^H A^-1 B, and
theta = lambda_max(B^H A^-1 B) / c. For excited blocks it reports, in D units (mult / 4 times the
quadratic form): the base term, the exact Schur term s^H (C - B^H A^-1 B)^-1 s, the theorem's term
rho^2 / (c (1 - theta)), and the exact total r^H Q^-1 r.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zone_certify as zc  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()


def emit(rec):
    rec = {"wall_s": round(time.time() - T0, 2), **rec}
    print(json.dumps(zc._strict(rec)), flush=True)
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(zc._strict(rec)) + "\n")


def radial_split(R, nfine, ncoarse):
    """(Pr, Pc): orthonormal columns spanning the coarse cells, and their complement, in the fine
    normalized cell basis 1_j / sqrt(V_j)."""
    assert nfine % ncoarse == 0
    f = nfine // ncoarse
    e = np.linspace(0.0, R, nfine + 1)
    V = (e[1:] ** 3 - e[:-1] ** 3) / 3
    Pr = np.zeros((nfine, ncoarse))
    Pc = np.zeros((nfine, nfine - ncoarse))
    for I in range(ncoarse):
        j = slice(I * f, (I + 1) * f)
        w = np.sqrt(V[j] / V[j].sum())
        Pr[j, I] = w
        Pc[j, I * (f - 1):(I + 1) * (f - 1)] = sla.null_space(w[None, :])
    return Pr, Pc


def tau_weights(a, nfine):
    """Volume averages (13) of each comparison function tau over the fine cells: the seed and, for
    each --tau-fit c0, the flattest tau meeting the pointwise margin (10), as commutator_probe."""
    import types
    import commutator_probe as cpb
    ns = types.SimpleNamespace(tau_knots=cpb.TAU, tau_scale=[], tau_smooth=[], tau_fit=a.tau_fit, b=a.b,
                               b_span=0.2)
    margin = cpb.Margin(a.lam, complex(a.chi))
    e = np.linspace(0.0, a.R, nfine + 1)
    t, wq = np.polynomial.legendre.leggauss(8)
    out = {}
    for name, knots, _ in cpb.variants(ns, margin):
        r = e[:-1, None] + (e[1:] - e[:-1])[:, None] * 0.5 * (t + 1)
        w = (e[1:] - e[:-1])[:, None] * 0.5 * wq * r**2
        tau = np.interp(r, np.linspace(0, a.R, len(knots)), knots)
        out[name] = (w * tau).sum(1) / (w.sum(1))
    return out


def tensor_weights(a, nfine, lam, bands):
    """Per (zone weight b, fine cell) lower envelopes of the comparison symbol F_tau of (9)-(10), one
    per tau variant: F_tau is diagonal in (band, component), concave in tau, and tau is linear between
    knots, so its minimum over a cell is attained at the cell's ends or at a knot inside it."""
    import types
    import commutator_probe as cpb
    ns = types.SimpleNamespace(tau_knots=cpb.TAU, tau_scale=[], tau_smooth=[], tau_fit=a.tau_fit, b=a.b,
                               b_span=0.2)
    margin = cpb.Margin(a.lam, complex(a.chi), nb=bands)
    nb3, nr = 3 * bands, margin.nr
    l2 = lam[nb3 * nr:].reshape(nb3, nr).T
    # The backoff adds one constant to every lambda_2 (diag weights): b moves with it, so F_tau
    # changes only through the gamma lambda_2 term of D_0.
    shift = l2 - margin.l2
    assert np.ptp(shift) <= 1e-12 * max(1.0, np.abs(shift).max()), "backoff is not uniform in lambda_2"
    ns.b = a.b + float(shift.mean())
    margin.l1, margin.l2 = lam[:nb3 * nr].reshape(nb3, nr).T, l2
    margin.d = margin.beta - margin.alpha * margin.l1 + margin.gamma * margin.l2
    assert nfine % nr == 0
    e = np.linspace(0.0, a.R, nfine + 1)
    out = {}
    for name, knots, b in cpb.variants(ns, margin):
        kr = np.linspace(0, a.R, len(knots))
        w = np.empty((nb3, nfine))
        for i in range(nfine):
            k = i * nr // nfine
            rs = np.concatenate([[e[i], e[i + 1]], kr[(kr > e[i]) & (kr < e[i + 1])]])
            tau = np.interp(rs, kr, knots)[:, None]
            f = margin.d[k] - ((margin.l1[k] + tau) ** 2 + (margin.l2[k] - b) ** 2) / (4 * tau)
            w[:, i] = f.min(0)
        out[f"F_{name}"] = w
    return out


def lean_block(blk, l1, l2, inst, gpu=False):
    """lambda_min of Q and the block's D term only, assembled without the certifier's error matrices,
    for fine models too large for the split."""
    O, Um, rz, nr = blk["O"], blk["U"], inst["rz"], inst["nr"]
    na, nrad = O.shape[0], len(rz)
    onehot = np.stack([rz == k for k in range(nr)]).astype(float)
    n = len(Um)
    # U couples only the components of one l: blocks of 3 nrad (nrad for l = 0) along the diagonal.
    sizes = [nrad if l == 0 else 3 * nrad for l in sorted({l for l, _ in zc.sz.angular_index(blk["m"], len(inst["ms"]) - 1)})]
    edges = np.concatenate([[0], np.cumsum(sizes)])
    assert edges[-1] == n
    Ub = [Um[s:e, s:e].copy() for s, e in zip(edges[:-1], edges[1:])]
    rest = Um.copy()
    for s, e in zip(edges[:-1], edges[1:]):
        rest[s:e, s:e] = 0
    assert not rest.any(), "U is not block diagonal in l"
    del rest
    if gpu:
        import cupy as xp
        from cupyx.scipy.linalg import solve_triangular as trsm
    else:
        xp, trsm = np, sla.solve_triangular
    Ob = xp.asarray(O)
    Ub = [xp.asarray(u) for u in Ub]
    # Q = beta I - sum_k (V_k + V_k^H), V_1 = L_1 U / 2, V_2 = -i L_2 U / 2, as zone_certify.assemble.
    # W = L U is formed in place block column by block column, so the peak is three n x n arrays.
    Q = xp.zeros((n, n), dtype=np.complex128)
    for k, coef in enumerate((l1, l2)):
        wcell = xp.asarray(coef.reshape(na, nr) @ onehot)
        # L = sum_b kron(O_b, diag(w_b)) is diagonal in the cell index: write it through a view.
        A = n // nrad
        W = xp.zeros((n, n), dtype=np.complex128)
        T = xp.einsum("bxy,bi->ixy", Ob, wcell.astype(np.complex128))
        idx = xp.arange(nrad)
        W.reshape(A, nrad, A, nrad)[:, idx, :, idx] = T
        del T
        for (s, e), u in zip(zip(edges[:-1], edges[1:]), Ub):
            W[:, s:e] = W[:, s:e] @ u
        W *= 0.5 if k == 0 else -0.5j
        Q += W
        del W
        if gpu:
            xp.get_default_memory_pool().free_all_blocks()
    # A separate conjugate copy: CuPy does not guard a kernel that reads the transpose of its output.
    Qc = Q.conj().T.copy()
    Q += Qc
    del Qc
    Q *= -1
    Q[xp.arange(n), xp.arange(n)] += inst["beta"]
    r = zc.rhs(blk, l1, l2, inst["rho0"])[0] if blk["mult"] else None
    if gpu:
        # A full eigendecomposition needs ~90 GB of cuSOLVER workspace at n = 37k. A Cholesky factor
        # decides positivity; subspace iteration on Q^-1 with Rayleigh-Ritz estimates lambda_min.
        import cupyx
        try:
            with cupyx.errstate(linalg="raise"):
                L = xp.linalg.cholesky(Q)
        except Exception as e:
            return {"m": blk["m"], "n": n, "lmin_Q": None, "status": f"Cholesky failed: {e!r}", "device": "gpu"}
        del Q
        xp.get_default_memory_pool().free_all_blocks()

        def lh(Z):
            # L^H Z without a conjugated copy of L: conj(L^T conj(Z)).
            return (L.T @ Z.conj()).conj()

        def lhinv(Z):
            return trsm(L, Z.conj(), lower=True, trans="T").conj()

        X = xp.asarray(np.random.default_rng(5).standard_normal((n, 8)) + 0j)
        for _ in range(60):
            X = lhinv(trsm(L, X, lower=True))
            X, _ = xp.linalg.qr(X)
        Y = lh(X)
        T = Y.conj().T @ Y
        th, V = xp.linalg.eigh((T + T.conj().T) / 2)
        v = X @ V[:, :1]
        res = float(xp.linalg.norm(L @ lh(v) - th[0] * v))
        rec = {"m": blk["m"], "n": n, "lmin_Q": float(th[0]), "lmin_residual": res, "device": "gpu"}
        if r is not None:
            y = trsm(L, xp.asarray(r), lower=True)
            rec["D_total"] = blk["mult"] / 4 * float(xp.real(xp.vdot(y, y)))
        return rec
    lq = float(sla.eigh(Q, eigvals_only=True, subset_by_index=[0, 0])[0])
    rec = {"m": blk["m"], "n": n, "lmin_Q": lq}
    if r is not None and lq > 0:
        rec["D_total"] = blk["mult"] / 4 * float(np.real(np.vdot(r, sla.cho_solve(sla.cho_factor(Q), r))))
    return rec


def probe_block(blk, l1, l2, inst, Pr, Pc, weights=None, a_rank=()):
    Q, _ = zc.assemble(blk, l1, l2, inst["beta"], inst["rz"], inst["nr"])
    nfine = Pr.shape[0]
    na = len(Q) // nfine
    I = np.eye(na)
    P, Pp = np.kron(I, Pr), np.kron(I, Pc)
    A = P.T @ Q @ P
    B = P.T @ Q @ Pp
    C = Pp.T @ Q @ Pp
    A, C = (A + A.conj().T) / 2, (C + C.conj().T) / 2
    scale = float(np.abs(sla.eigh(Q, eigvals_only=True, subset_by_index=[len(Q) - 1, len(Q) - 1])[0]))
    lq = float(sla.eigh(Q, eigvals_only=True, subset_by_index=[0, 0])[0])
    la = float(sla.eigh(A, eigvals_only=True, subset_by_index=[0, 0])[0])
    lc = float(sla.eigh(C, eigvals_only=True, subset_by_index=[0, 0])[0])
    rec = {"m": blk["m"], "n": len(Q), "n_base": len(A), "scale": scale, "lmin_Q": lq, "lmin_A": la, "lmin_C": lc}
    if la <= 0:
        rec["status"] = "base not positive definite"
        return rec
    cf = sla.cho_factor(A)
    AiB = sla.cho_solve(cf, B)
    M = B.conj().T @ AiB
    M = (M + M.conj().T) / 2
    lm = float(sla.eigh(M, eigvals_only=True, subset_by_index=[len(M) - 1, len(M) - 1])[0])
    Sc = C - M
    ls = float(sla.eigh(Sc, eigvals_only=True, subset_by_index=[0, 0])[0])
    theta = lm / lc if lc > 0 else math.inf
    # B^H A^-1 B <= theta_rel C gives C - B^H A^-1 B >= (1 - theta_rel) C: a split that does not need
    # B^H A^-1 B below the smallest eigenvalue of C.
    theta_rel = float(sla.eigh(M, C, eigvals_only=True, subset_by_index=[len(M) - 1, len(M) - 1])[0]) if lc > 0 else math.inf
    rec.update({"lmax_BAiB": lm, "lmin_schur": ls, "theta": theta, "theta_rel": theta_rel,
                "status": "theorem holds on this model" if (lc > 0 and theta < 1) else "theorem fails on this model"})
    if blk["mult"]:
        r, _ = zc.rhs(blk, l1, l2, inst["rho0"])
        rS, rP = P.T @ r, Pp.T @ r
        x = sla.cho_solve(cf, rS)
        base = float(np.real(np.vdot(rS, x)))
        s = rP - B.conj().T @ x
        rho2 = float(np.real(np.vdot(s, s)))
        exact_schur = float(np.real(np.vdot(s, np.linalg.solve(Sc, s)))) if ls > 0 else math.nan
        total = float(np.real(np.vdot(r, np.linalg.solve(Q, r))))
        k = blk["mult"] / 4
        rec.update({"D_base": k * base, "D_schur_exact": k * exact_schur, "D_total": k * total,
                    "rho2": rho2, "D_theorem_term": k * rho2 / (lc * (1 - theta)) if theta < 1 else math.inf,
                    "D_schur_lmin_term": k * rho2 / ls if ls > 0 else math.inf})
    # Weighted Schur test (derivation 2026-11-07, (13)-(15)): kappa* = lambda_min(Sigma, W_E) for the
    # compressed multiplication weight W_E = Pp^T diag(wbar) Pp, and Delta_w = mult/4 s^H W_E^-1 s / kappa*.
    for name, wbar in (weights or {}).items():
        if wbar.ndim == 1:
            We = Pp.T @ (np.tile(wbar, na)[:, None] * Pp)
        else:
            # Tensor weight sum_b w_b(r) chi_b: assembled through the zone overlaps like L in assemble.
            if wbar.min() <= 0:
                rec[f"weight_{name}"] = {"status": "symbol not positive", "w_min": float(wbar.min())}
                continue
            O = blk["O"]
            Wf = np.zeros((len(Q), len(Q)), dtype=np.complex128)
            for bz in range(len(O)):
                for cell in range(nfine):
                    Wf[cell::nfine, cell::nfine] += O[bz] * wbar[bz, cell]
            Wf = (Wf + Wf.conj().T) / 2
            We = Pp.T @ Wf @ Pp
            We = (We + We.conj().T) / 2
            rec.setdefault("overlap_partition_err", float(np.abs(O.sum(0) - np.eye(na)).max()))
        if not (blk["mult"] and a_rank):
            kap = float(sla.eigh(Sc, We, eigvals_only=True, subset_by_index=[0, 0])[0])
        else:
            mu, V = sla.eigh(Sc, We)
            kap = float(mu[0])
        out = {"kappa": kap, "w_min": float(wbar.min()), "w_max": float(wbar.max())}
        if blk["mult"] and kap > 0:
            dw = blk["mult"] / 4 * float(np.real(np.vdot(s, sla.cho_solve(sla.cho_factor(We), s)))) / kap
            out.update({"D_weighted": dw, "looseness": dw / rec["D_schur_exact"]})
            if a_rank:
                # Oracle rank profile: V is We-orthonormal, so s^H We^-1 s / kappa = sum |c|^2 / kappa and the
                # exact term is sum |c|^2 / mu. Adding a rank-k positive term to the weight along the k
                # directions with the largest gain |c|^2 (1/kappa - 1/mu) recovers them exactly. The
                # minimal k for a given looseness says how much finite-rank structure a weight must carry.
                c2 = np.abs(V.conj().T @ s) ** 2
                gain = np.sort(c2 * (1 / kap - 1 / mu))[::-1]
                k4 = blk["mult"] / 4
                dk = k4 * (c2.sum() / kap - np.concatenate([[0.0], np.cumsum(gain)]))
                loose = dk / rec["D_schur_exact"]
                out["rank_profile"] = {str(k): float(loose[min(k, len(loose) - 1)]) for k in a_rank}
                for target in (2.0, 1.5, 1.2):
                    hit = np.nonzero(loose <= target)[0]
                    out[f"rank_for_{target:g}x"] = int(hit[0]) if len(hit) else None
        rec[f"weight_{name}"] = out
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--lmax", type=int, default=24)
    ap.add_argument("--nfine", type=int, default=128)
    ap.add_argument("--ncoarse", type=int, nargs="+", default=[32])
    ap.add_argument("--bands", type=int, default=4)
    ap.add_argument("--rzones", default="16")
    ap.add_argument("--lam", required=True)
    ap.add_argument("--m", type=int, nargs="*", default=None, help="blocks to probe (default all)")
    ap.add_argument("--backoff", type=float, nargs="+", default=[0.0])
    ap.add_argument("--tau", action="store_true", help="weighted Schur test with the tau seed and --tau-fit variants")
    ap.add_argument("--tensor", action="store_true",
                    help="weighted Schur test with the per-(band, component) symbol F_tau of each tau variant")
    ap.add_argument("--rank", type=int, nargs="*", default=[], help="oracle rank profile of each weight at these k")
    ap.add_argument("--tau-fit", type=float, nargs="*", default=[0.002])
    ap.add_argument("--b", type=float, default=2.56249)
    ap.add_argument("--lean", action="store_true", help="lambda_min(Q) and the D term only, no split")
    ap.add_argument("--gpu", action="store_true", help="with --lean: eigenvalue and Cholesky on the GPU")
    ap.add_argument("--qscale", type=float, default=1.9209, help="backoff unit: the m = 1 block norm at the 16.49 point")
    a = ap.parse_args()
    lsrc = max(a.lmax + 32, 64)
    be = np.linspace(0, math.pi, a.bands + 1)
    inst = zc.build_instance(a.R, a.d, a.chi, a.lmax, a.nfine, be, "diag", a.rzones, lsrc, stream=True)
    lam0 = np.load(a.lam)
    Z = inst["na"] * inst["nr"]
    emit({"case": "schur-instance", "lam": a.lam, "lmax": a.lmax, "nfine": a.nfine, "ncoarse": a.ncoarse,
          "rzones": a.rzones, "bands": a.bands, "source_lmax": lsrc, "backoff": a.backoff, "qscale": a.qscale})
    ms = a.m if a.m is not None else inst["ms"]
    # Backoff moves lam along the certifier's anchor direction by t * qscale, as zone_certify --backoff.
    lams = [lam0 + t * a.qscale * zc.anchor_dir(inst) for t in a.backoff]
    if a.lean:
        for m in ms:
            blk = inst["block"](m)
            for tb, lam in zip(a.backoff, lams):
                t = time.perf_counter()
                rec = lean_block(blk, lam[:Z], lam[Z:], inst, gpu=a.gpu)
                emit({"case": "lean-block", "nfine": a.nfine, "backoff_rel": tb, **rec,
                      "seconds": round(time.perf_counter() - t, 1)})
        return
    splits = {nc: radial_split(a.R, a.nfine, nc) for nc in a.ncoarse}
    weights = tau_weights(a, a.nfine) if a.tau else {}
    if weights:
        emit({"case": "schur-weights", **{k: [round(float(x), 6) for x in v] for k, v in weights.items()}})
    tensors = {}
    if a.tensor:
        for tb, lam in zip(a.backoff, lams):
            tensors[tb] = tensor_weights(a, a.nfine, lam, a.bands)
            emit({"case": "schur-tensor-weights", "backoff_rel": tb,
                  **{k: {"min": float(v.min()), "max": float(v.max()), "argmin": [int(i) for i in np.unravel_index(v.argmin(), v.shape)]}
                     for k, v in tensors[tb].items()}})
    tot = {(t, nc): {"D_base": 1.0, "D_schur_exact": 0.0, "D_total": 1.0, "D_theorem_term": 0.0}
           for t in a.backoff for nc in a.ncoarse}
    worst = {k: {"theta": -math.inf, "lmin_C": math.inf, "lmin_Q": math.inf} for k in tot}
    for m in ms:
        blk = inst["block"](m)
        for tb, lam in zip(a.backoff, lams):
            for nc, (Pr, Pc) in splits.items():
                t = time.perf_counter()
                rec = probe_block(blk, lam[:Z], lam[Z:], inst, Pr, Pc, {**weights, **tensors.get(tb, {})}, a.rank)
                rec.update({"case": "schur-block", "ncoarse": nc, "backoff_rel": tb,
                            "seconds": round(time.perf_counter() - t, 1)})
                emit(rec)
                for k in tot[tb, nc]:
                    if k in rec:
                        tot[tb, nc][k] += rec[k]
                w = worst[tb, nc]
                w["theta"] = max(w["theta"], rec.get("theta", math.inf))
                w["lmin_C"] = min(w["lmin_C"], rec["lmin_C"])
                w["lmin_Q"] = min(w["lmin_Q"], rec["lmin_Q"])
    for (tb, nc), v in tot.items():
        emit({"case": "schur-summary", "ncoarse": nc, "nfine": a.nfine, "backoff_rel": tb, "m_probed": ms, **v,
              "theta_max": worst[tb, nc]["theta"], "lmin_C_min": worst[tb, nc]["lmin_C"],
              "lmin_Q_min": worst[tb, nc]["lmin_Q"]})


if __name__ == "__main__":
    main()
