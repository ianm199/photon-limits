"""Builds the G0 and G1 instances: instances/<name>.dat-s plus <name>.json.

Usage: python3 builder/build.py [--out instances] [--only NAME ...]

Every instance is deterministic: fixed seeds, fixed formulas, and a writer
that sorts entries and prints "%.17g". Run it twice and compare hashes with
builder/check_determinism.sh.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sdpa_write import SdpaProblem, write_sdpa  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

EMBEDDING_NOTE = ("Complex Hermitian H = A + iB is embedded as the real symmetric "
                  "[[A, -B], [B, A]]; each eigenvalue of H appears twice.")


def herm_embed(H):
    return np.block([[H.real, -H.imag], [H.imag, H.real]])


def sym(a):
    return 0.5 * (a + a.T)


# ---------------------------------------------------------------- G0 ----


def g0_maxeig_real():
    rng = np.random.default_rng(20261101)
    n = 8
    M = sym(rng.standard_normal((n, n)))
    lam = float(np.linalg.eigvalsh(M)[-1])
    prob = SdpaProblem([n], np.array([1.0]),
                       [{1: sp.csr_matrix(M)}, {1: sp.identity(n, format="csr")}])
    meta = dict(
        description="Maximum eigenvalue of a random real symmetric 8x8 matrix M: "
                    "minimize t subject to t I - M PSD.",
        source="known-answer test; M = sym(randn) from numpy default_rng(20261101)",
        sense=dict(scale=1.0, offset=0.0, note="physical_bound = t = lambda_max(M)"),
        identity_direction_index=1,
        expected=dict(value=lam, source="numpy.linalg.eigvalsh(M)[-1] in float64"),
        provenance="Tests the SDP block path with real data.",
    )
    return prob, meta


def g0_maxeig_herm():
    rng = np.random.default_rng(20261102)
    n = 6
    Z = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    H = 0.5 * (Z + Z.conj().T)
    lam = float(np.linalg.eigvalsh(H)[-1])
    E = herm_embed(H)
    prob = SdpaProblem([2 * n], np.array([1.0]),
                       [{1: sp.csr_matrix(sym(E))}, {1: sp.identity(2 * n, format="csr")}])
    meta = dict(
        description="Maximum eigenvalue of a random complex Hermitian 6x6 matrix H, "
                    "embedded as a real symmetric 12x12 block: minimize t subject to "
                    "t I - [[Re H, -Im H], [Im H, Re H]] PSD.",
        source="known-answer test; H = (Z + Z^H)/2, Z complex randn from numpy default_rng(20261102)",
        sense=dict(scale=1.0, offset=0.0, note="physical_bound = t = lambda_max(H)"),
        identity_direction_index=1,
        expected=dict(value=lam, source="numpy.linalg.eigvalsh(H)[-1] on the complex matrix"),
        provenance="Tests the complex-to-real embedding. " + EMBEDDING_NOTE,
    )
    return prob, meta


def g0_lp_minimax():
    # minimize t over (x, t) subject to |x - p_j| <= t, j = 1..k.
    p = np.array([0.3, -1.7, 2.25, 0.9, -0.4, 1.1, 3.05])
    k = p.shape[0]
    expected = 0.5 * (p.max() - p.min())
    # LP rows: t + x - p_j >= 0 (rows 0..k-1), t - x + p_j >= 0 (rows k..2k-1)
    F0 = np.concatenate([p, -p])
    Fx = np.concatenate([np.ones(k), -np.ones(k)])
    Ft = np.ones(2 * k)
    prob = SdpaProblem([-2 * k], np.array([0.0, 1.0]), [{1: F0}, {1: Fx}, {1: Ft}])
    meta = dict(
        description="Pure LP block: minimize t subject to t >= |x - p_j| for 7 points p_j "
                    "on a line (y = (x, t)).",
        source="known-answer test; p = [0.3, -1.7, 2.25, 0.9, -0.4, 1.1, 3.05]",
        sense=dict(scale=1.0, offset=0.0, note="physical_bound = t = (max p - min p) / 2"),
        identity_direction_index=2,
        expected=dict(value=float(expected), source="(max p - min p)/2 = (3.05 + 1.7)/2"),
        provenance="Tests the LP block path (negative block size in SDPA).",
    )
    return prob, meta


def g0_qcqp_shor():
    """Shor relaxation of a random nonconvex box QP.

    maximize x^T P x + 2 p^T x subject to x_i^2 <= 1, x in R^8.
    Lifted variable Xh = [[X, x], [x^T, 1]] (9x9). Primal SDP:
      maximize tr(Ph Xh) s.t. Xh_ii <= 1 (i <= 8), Xh_99 = 1, Xh PSD.
    Dual y-problem: multipliers y_1..y_8 >= 0 (LP block), y_9 free, plus
    y_10 = mu for the redundant constraint tr(Xh) + sum_i s_i <= 10, where
    s_i = 1 - Xh_ii are the slacks. Since tr(Xh) + sum_i s_i = 9 for every
    feasible Xh, the constraint never binds; it exists to give the identity
    direction F_10 = I on both blocks.
    """
    rng = np.random.default_rng(20261103)
    n = 8
    P = sym(rng.standard_normal((n, n)))
    pv = rng.standard_normal(n)
    Ph = np.zeros((n + 1, n + 1))
    Ph[:n, :n] = P
    Ph[:n, n] = pv
    Ph[n, :n] = pv
    mats = [{1: sp.csr_matrix(Ph), 2: np.zeros(n + 1)}]
    for i in range(n):
        e = sp.csr_matrix(([1.0], ([i], [i])), shape=(n + 1, n + 1))
        lp = np.zeros(n + 1)
        lp[i] = 1.0
        mats.append({1: e, 2: lp})
    mats.append({1: sp.csr_matrix(([1.0], ([n], [n])), shape=(n + 1, n + 1))})
    mats.append({1: sp.identity(n + 1, format="csr"), 2: np.ones(n + 1)})
    c = np.concatenate([np.ones(n), [1.0, 10.0]])
    prob = SdpaProblem([n + 1, -(n + 1)], c, mats)
    meta = dict(
        description="Shor SDP relaxation of a random nonconvex box-constrained QP in 8 "
                    "variables: maximize x^T P x + 2 p^T x subject to x_i^2 <= 1.",
        source="known-answer test; P = sym(randn(8,8)), p = randn(8) from numpy default_rng(20261103)",
        sense=dict(scale=1.0, offset=0.0,
                   note="physical_bound = c^T y = upper bound on the QP maximum"),
        identity_direction_index=n + 2,
        expected=dict(value=None,
                      source="no closed form; pass condition is SCS, Clarabel and CSDP agreeing to 1e-6"),
        provenance=g0_qcqp_shor.__doc__.strip().replace("\n    ", " "),
    )
    return prob, meta


# ---------------------------------------------------------------- G1 ----


def g1_modeconv(b_factor: float, b_scale: float, trace_bound: float, variant: str,
                lp_weight: float = 1.0):
    """The 2204.05243 mode-converter purity bound as an SDPA y-problem.

    Variables, 1-based as in the file:
      1..nd       lambda_i >= 0, multipliers of tr(A_i X) <= 0 (nd = 800)
      nd+1        lambda_Q free, multiplier of tr(Q X) = 1
      nd+2        mu >= 0, multiplier of the redundant trace constraint
    Blocks: block 1 is the (nd+1) x (nd+1) SDP block, block 2 the LP block of
    size nd+1 (lambda_1..lambda_nd, then mu).
    F(y) = sum_i lambda_i A_i + lambda_Q Q + mu I - P on block 1, and
    (lambda_1 + w mu, ..., lambda_nd + w mu, w mu) on block 2, w = lp_weight.
    Objective: lambda_Q + R mu. The redundant primal constraint is
    tr(X) + w sum_i s_i <= R, with s_i = -tr(A_i X) the LP slacks.
    """
    import modeconv as mc

    p = mc.paper_mode_converter()
    p.phys.b_design = p.phys.b_design * b_scale
    p.phys.b_target = p.phys.b_target * b_scale
    P, Q, A_list, nd = mc.construct_matrices(p.phys, p.c, b_factor=b_factor)
    N = nd + 1
    mats = [{1: sp.csr_matrix(P)}]
    for rows, cols, vals in A_list:
        Ai = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
        Ai = sym(Ai)
        lp = np.zeros(N)
        lp[len(mats) - 1] = 1.0
        mats.append({1: sp.csr_matrix(Ai), 2: lp})
    mats.append({1: sp.csr_matrix(Q)})
    mats.append({1: sp.identity(N, format="csr"), 2: lp_weight * np.ones(N)})
    c = np.zeros(nd + 2)
    c[nd] = 1.0
    c[nd + 1] = trace_bound
    prob = SdpaProblem([N, -N], c, mats)
    return prob, p, nd


def g1_meta(name, variant, b_factor, b_scale, R, R_note, nd, p, expected):
    return dict(
        description=(
            "Upper bound on mode-conversion purity |c^H z_t|^2 / ||z_t||^2 for the 2D "
            "mode converter of Angeris, Diamandis, Vuckovic, Boyd (arXiv 2204.05243, Sec. 4.2): "
            "1 x 1.6 wavelength domain, h = 1/60 (61 x 97 grid points), waveguide contrast 10 "
            "of width 1/4, 20 x 20 pixel design square of side 1/3 with contrast in [0, 10], "
            "mode-1 line source at x = 0, purity into mode 2 on the line x = 1.6. "
            "Dual of SDP (4.4)/(eq:sdp) with a redundant trace constraint. " + variant),
        source=("arXiv 2204.05243 Sec. 3 (homogenization, SDP relaxation, dual eq:sdp-dual), "
                "Sec. 4 and App. A; problem data from cvxgrp/PhysicalBounds.jl commit d211344 "
                "paper/mode-converter.jl and src/construct_sdp.jl, cvxgrp/WaveOperators.jl "
                "commit 2a5c2f4, ported to Python in builder/modeconv.py"),
        sense=dict(scale=1.0, offset=0.0,
                   note="physical_bound = lambda_Q + R mu = upper bound on purity (between 0 and 1)"),
        identity_direction_index=nd + 2,
        expected=expected,
        formulation=dict(
            variables="y_1..y_nd = lambda_i >= 0 (physics constraints), y_{nd+1} = lambda_Q "
                      "(free, normalization tr(QX) = 1), y_{nd+2} = mu >= 0 (trace constraint)",
            sdp_variable="X approximates x x^T with x = (y_re, y_im, alpha): y = theta .* z is "
                         "the design-region polarization in real coordinates [Re; Im], alpha the "
                         "Charnes-Cooper excitation scale",
            constraint_i=f"x^T A_i x = y_i^2 + y_i (G_d y)_i - {b_factor:g} b_i y_i alpha <= 0",
            b_factor=b_factor,
            b_scale=b_scale,
            trace_bound_R=R,
            trace_bound_note=R_note,
            embedding="real coordinates [Re; Im] with operators [[Re G, -Im G], [Im G, Re G]] "
                      "(PhysicalBounds.to_real); theta is relaxed independently for the real "
                      "and imaginary coordinate as in the paper's Sec. 4.1",
        ),
        provenance=(f"Built by builder/build.py from builder/modeconv.py. Python port matches the "
                    f"Julia matrices to 6e-14 relative (G_design, G_target, b_design, b_target). "
                    f"{p.design_count} design pixels."),
    )


# ------------------------------------------------------------- driver ----


def finish(name, prob, meta, outdir, check_identity=True):
    path = os.path.join(outdir, name + ".dat-s")
    comments = [f"{name}", "SDPA y-problem: minimize c^T y s.t. sum_i y_i F_i - F_0 PSD; see "
                f"{name}.json"]
    digest = write_sdpa(prob, path, comments)
    nnz = sum(1 for _ in open(path)) - 4 - len(comments)
    full = dict(name=name, **meta)
    full["dims"] = dict(m=prob.m, block_sizes=prob.block_sizes,
                        n_per_block=[abs(b) for b in prob.block_sizes],
                        block_kind=["lp" if b < 0 else "sdp" for b in prob.block_sizes],
                        nnz_entries=nnz)
    full["sha256"] = digest
    # Same value under the key the certifier reads.
    full["sdpa_sha256"] = digest
    full["file_bytes"] = os.path.getsize(path)
    full["embedding"] = EMBEDDING_NOTE
    if check_identity:
        _check_identity_direction(prob, full["identity_direction_index"])
    with open(os.path.join(outdir, name + ".json"), "w") as f:
        json.dump(full, f, indent=2, sort_keys=False)
        f.write("\n")
    print(f"{name}: m={prob.m} blocks={prob.block_sizes} sha256={digest}")
    return full


def _check_identity_direction(prob, nu):
    for b, size in enumerate(prob.block_sizes, start=1):
        blk = prob.mats[nu].get(b)
        if blk is None:
            raise ValueError(f"identity direction has no block {b}")
        if size < 0:
            lo = float(np.min(blk))
        else:
            lo = float(np.linalg.eigvalsh(sp.csr_matrix(blk).toarray())[0])
        if not lo > 0:
            raise ValueError(f"identity direction min eig {lo} on block {b}")


G1_TRACE_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "g1_trace_bounds.json")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "instances"))
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    g0 = {
        "g0-maxeig-real": g0_maxeig_real,
        "g0-maxeig-herm": g0_maxeig_herm,
        "g0-lp-minimax": g0_lp_minimax,
        "g0-qcqp-shor": g0_qcqp_shor,
    }
    for name, fn in g0.items():
        if args.only and name not in args.only:
            continue
        prob, meta = fn()
        finish(name, prob, meta, args.out)

    tb = {"instances": {}}
    if os.path.exists(G1_TRACE_FILE):
        with open(G1_TRACE_FILE) as f:
            tb = json.load(f)
    for name, spec in tb["instances"].items():
        if args.only and name not in args.only:
            continue
        prob, p, nd = g1_modeconv(spec["b_factor"], spec["b_scale"], spec["trace_bound_R"],
                                  spec["variant"], spec.get("lp_weight", 1.0))
        meta = g1_meta(name, spec["variant"], spec["b_factor"], spec["b_scale"],
                       spec["trace_bound_R"], spec["trace_bound_note"], nd, p, spec["expected"])
        if "lp_weight" in spec:
            meta["formulation"]["identity_direction_lp_weight"] = spec["lp_weight"]
            meta["formulation"]["identity_direction"] = spec["identity_direction_note"]
            meta["provenance"] += " " + spec["validity_argument"]
        finish(name, prob, meta, args.out)


if __name__ == "__main__":
    main()
