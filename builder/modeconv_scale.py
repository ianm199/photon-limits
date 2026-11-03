"""Scaled variants of the G1 mode converter (G5a): finer grids and larger design regions.

The physics is the corrected g1-modeconv-60x96 instance (b_factor = 1) with two knobs that
modeconv.paper_mode_converter already takes: the grid density n (points per wavelength) and
the design-square side d_size (wavelengths). Everything else (domain 1 x 1.6, waveguide,
source, target line, purity objective, identity direction) is unchanged.

The SDPA files are written with the same matrices and the same entry formatting as
build.py and trace_bound.py, but streamed to disk: a 3660-pixel instance has about 1e8
entries, which the in-memory writer would hold as Python strings. With the G1 parameters
this module reproduces instances/g1-modeconv-60x96.dat-s byte for byte (`selfcheck`).

Usage (always through builder/env.sh, so BLAS runs single-threaded):
  python3 builder/modeconv_scale.py selfcheck --workdir DIR
  python3 builder/modeconv_scale.py aux --case 120x192 --workdir DIR
  python3 builder/modeconv_scale.py aux-certify --case 120x192 --workdir DIR --y Y.txt
  python3 builder/modeconv_scale.py build --case 120x192 [--out instances]

`build` reads R from builder/modeconv_scale_cases.json, which `aux-certify --record` fills.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import modeconv as mc  # noqa: E402
import trace_bound  # noqa: E402
from build import EMBEDDING_NOTE, sym  # noqa: E402
from sdpa_write import _block_entries, _fmt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "modeconv_scale_cases.json")

# name -> (points per wavelength, design side in wavelengths, b_scale).
# b_scale is a power of two that keeps ||b_target|| * b_scale near the G1 value 0.42, so
# alpha stays of order 1. The SDP value does not depend on it.
CASES = {
    "60x96": dict(name="g1-modeconv-60x96", n=60, d_size=1 / 3, b_scale=256.0),
    "120x192": dict(name="g1-modeconv-120x192", n=120, d_size=1 / 3, b_scale=512.0),
    "60x96-d2": dict(name="g1-modeconv-60x96-d2", n=60, d_size=2 / 3, b_scale=512.0),
    "60x96-d3": dict(name="g1-modeconv-60x96-d3", n=60, d_size=1.0, b_scale=512.0),
    "20x32-d2": dict(name="g1-modeconv-20x32-d2", n=20, d_size=2 / 3, b_scale=256.0),
    "20x32-d3": dict(name="g1-modeconv-20x32-d3", n=20, d_size=1.0, b_scale=256.0),
    "30x48-d2": dict(name="g1-modeconv-30x48-d2", n=30, d_size=2 / 3, b_scale=256.0),
    "30x48-d3": dict(name="g1-modeconv-30x48-d3", n=30, d_size=1.0, b_scale=256.0),
}


class Data:
    """P, Q and the constraint rows of one case, as build.g1_modeconv makes them."""

    def __init__(self, n, d_size, b_scale, b_factor=1.0):
        t0 = time.time()
        self.p = mc.paper_mode_converter(n=n, d_size=d_size)
        self.p.phys.b_design = self.p.phys.b_design * b_scale
        self.p.phys.b_target = self.p.phys.b_target * b_scale
        self.P, self.Q, self.A_raw, self.nd = mc.construct_matrices(self.p.phys, self.p.c, b_factor=b_factor)
        self.N = self.nd + 1
        self.setup_seconds = time.time() - t0

    def A(self, i):
        """Block-1 part of the i-th physics constraint (0-based), exactly as build.g1_modeconv."""
        rows, cols, vals = self.A_raw[i]
        Ai = sp.csr_matrix((vals, (rows, cols)), shape=(self.N, self.N))
        return sp.csr_matrix(sym(Ai))


def stream_sdpa(path, block_sizes, c, mats, comments):
    """Same bytes as sdpa_write.write_sdpa, written line by line. mats yields F_0..F_m.

    Returns (sha256, number of entry lines).
    """
    h = hashlib.sha256()
    nnz = 0
    with open(path, "wb", buffering=1 << 24) as f:
        def put(lines):
            data = ("\n".join(lines) + "\n").encode("ascii")
            h.update(data)
            f.write(data)
        head = ['" ' + cmt for cmt in comments]
        head += [str(len(c)), str(len(block_sizes)), " ".join(str(b) for b in block_sizes),
                 " ".join(_fmt(float(v)) for v in c)]
        put(head)
        count = 0
        for k, blocks in enumerate(mats):
            buf = []
            for b in sorted(blocks):
                size = block_sizes[b - 1]
                for i, j, v in _block_entries(blocks[b], size):
                    buf.append(f"{k} {b} {i} {j} {_fmt(v)}")
            if buf:
                put(buf)
                nnz += len(buf)
            count += 1
        if count != len(c) + 1:
            raise ValueError(f"wrote {count} matrices, expected {len(c) + 1}")
    return h.hexdigest(), nnz


def main_mats(d: Data, lp_weight=1.0):
    N, nd = d.N, d.nd
    yield {1: sp.csr_matrix(d.P)}
    for i in range(nd):
        lp = np.zeros(N)
        lp[i] = 1.0
        yield {1: d.A(i), 2: lp}
    yield {1: sp.csr_matrix(d.Q)}
    yield {1: sp.identity(N, format="csr"), 2: lp_weight * np.ones(N)}


def aux_M(d: Data, lp_weight=1.0):
    """M = I - w sum_i A_i, bit-identical to trace_bound.aux_problem.

    Every entry of sum_i A_i has at most two terms (entry (i, j) gets one from A_i and one
    from A_j), so the summation order does not change the float result.
    """
    S = np.zeros((d.N, d.N))
    for i in range(d.nd):
        a = d.A(i).tocoo()
        S[a.row, a.col] += a.data
    return sp.csr_matrix(sp.identity(d.N, format="csr") - lp_weight * sp.csr_matrix(S))


def aux_mats(d: Data, M):
    yield {1: M}
    for i in range(d.nd):
        lp = np.zeros(d.nd)
        lp[i] = 1.0
        yield {1: d.A(i), 2: lp}
    yield {1: sp.csr_matrix(d.Q)}


def describe(case, d: Data):
    p = d.p
    return dict(case=case, n=CASES[case]["n"], d_size=CASES[case]["d_size"], b_scale=CASES[case]["b_scale"],
                grid_dims=p.params["grid_dims"], design_pixels=p.design_count, nd=d.nd, sdp_block=d.N)


def cmd_aux(args):
    spec = CASES[args.case]
    os.makedirs(args.workdir, exist_ok=True)
    t0 = time.time()
    d = Data(spec["n"], spec["d_size"], spec["b_scale"])
    M = aux_M(d, args.lp_weight)
    path = os.path.join(args.workdir, "aux.dat-s")
    c = np.zeros(d.nd + 1)
    c[d.nd] = 1.0
    digest, nnz = stream_sdpa(path, [d.N, -d.nd], c, aux_mats(d, M), ["aux trace-bound problem"])
    with open(os.path.join(args.workdir, "param.csdp"), "w") as f:
        f.write(trace_bound.CSDP_PARAM)
    info = describe(args.case, d) | dict(lp_weight=args.lp_weight, aux_sha256=digest, aux_bytes=os.path.getsize(path),
                                         aux_nnz_entries=nnz, build_seconds=round(time.time() - t0, 1))
    with open(os.path.join(args.workdir, "aux_build.json"), "w") as f:
        json.dump(info, f, indent=2)
    print(json.dumps(info))


def read_y(path, m):
    if path.endswith(".npy"):
        y = np.load(path).astype(np.float64).ravel()
    else:
        with open(path) as f:
            first = f.readline().split()
            if len(first) >= m:  # CSDP .sol: y on the first line
                y = np.array([float(v) for v in first[:m]])
            else:
                f.seek(0)
                y = np.array([float(v) for v in f.read().replace(",", " ").split()])
    if y.shape[0] != m:
        raise SystemExit(f"y has length {y.shape[0]}, expected {m}")
    return y


def cmd_aux_certify(args):
    spec = CASES[args.case]
    t0 = time.time()
    d = Data(spec["n"], spec["d_size"], spec["b_scale"])
    M = aux_M(d, args.lp_weight)
    A = [d.A(i) for i in range(d.nd)]
    y = read_y(args.y, d.nd + 1)
    lamQ, lmin, eps, R_cert = trace_bound.certify(A, sp.csr_matrix(d.Q), M, y, d.nd)
    out = describe(args.case, d) | dict(
        b_factor=1.0, lp_weight=args.lp_weight, y_source=args.y_source or args.y, lambda_Q=lamQ, lambda_min_S=lmin,
        eps=eps, R_certified=R_cert, R_rounded=trace_bound.round_up_2sig(R_cert),
        certify_seconds=round(time.time() - t0, 1))
    os.makedirs(args.workdir, exist_ok=True)
    with open(os.path.join(args.workdir, "trace_bound.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out))
    if args.record:
        cases = {}
        if os.path.exists(CASES_FILE):
            with open(CASES_FILE) as f:
                cases = json.load(f)
        note = (f"modeconv_scale.py aux-certify on a dual of the auxiliary SDP from {out['y_source']}: "
                f"lambda_Q = {lamQ!r}, lambda_min(S) = {lmin:.2g}, eps = {eps:.2g}, "
                f"R_certified = {R_cert:.8g}, rounded up to {out['R_rounded']:g}. Validity argument as in "
                f"builder/trace_bound.py: R bounds tr(X) + sum_i s_i over the relaxation's feasible set, so the "
                f"redundant constraint holds for every physical design.")
        cases[args.case] = dict(name=spec["name"], trace_bound_R=float(out["R_rounded"]), trace_bound_note=note,
                                trace_bound=out)
        with open(CASES_FILE, "w") as f:
            json.dump(cases, f, indent=2)
            f.write("\n")


def meta_for(case, d: Data, R, R_note, expected):
    spec = CASES[case]
    p = d.p
    side = spec["d_size"]
    k = round(side * 3)
    rows, cols = p.params["grid_dims"]
    return dict(
        description=(
            "Upper bound on mode-conversion purity |c^H z_t|^2 / ||z_t||^2 for the 2D mode converter of "
            "Angeris, Diamandis, Vuckovic, Boyd (arXiv 2204.05243, Sec. 4.2), scaled for the G5a study: "
            f"1 x 1.6 wavelength domain, h = 1/{spec['n']} ({rows} x {cols} grid points), waveguide contrast 10 "
            f"of width 1/4, {p.design_count}-pixel design square of side {k}/3 wavelength with contrast in [0, 10], "
            "mode-1 line source at x = 0, purity into mode 2 on the line x = 1.6. Corrected physics constraint "
            "(b_factor = 1), as g1-modeconv-60x96. Dual of SDP (4.4) with a redundant trace constraint."),
        source=("arXiv 2204.05243 Sec. 3-4; problem data from cvxgrp/PhysicalBounds.jl d211344 and "
                "cvxgrp/WaveOperators.jl 2a5c2f4 via builder/modeconv.py, with n and d_size changed by "
                "builder/modeconv_scale.py"),
        sense=dict(scale=1.0, offset=0.0,
                   note="physical_bound = lambda_Q + R mu = upper bound on purity (between 0 and 1)"),
        identity_direction_index=d.nd + 2,
        expected=expected,
        formulation=dict(
            variables="y_1..y_nd = lambda_i >= 0 (physics constraints), y_{nd+1} = lambda_Q "
                      "(free, normalization tr(QX) = 1), y_{nd+2} = mu >= 0 (trace constraint)",
            sdp_variable="X approximates x x^T with x = (y_re, y_im, alpha)",
            constraint_i="x^T A_i x = y_i^2 + y_i (G_d y)_i - 1 b_i y_i alpha <= 0",
            b_factor=1.0, b_scale=spec["b_scale"], trace_bound_R=R, trace_bound_note=R_note,
            embedding="real coordinates [Re; Im]; theta relaxed independently per real coordinate",
            grid_points_per_wavelength=spec["n"], design_side_wavelengths=side, design_pixels=p.design_count,
            grid_dims=[rows, cols],
        ),
        provenance=(f"Built by builder/modeconv_scale.py (case {case}) from builder/modeconv.py. With n = 60 and "
                    f"d_size = 1/3 the same code reproduces instances/g1-modeconv-60x96.dat-s byte for byte."),
    )


def build_case(case, outdir, R, R_note, expected=None, suffix=""):
    spec = CASES[case]
    t0 = time.time()
    d = Data(spec["n"], spec["d_size"], spec["b_scale"])
    name = spec["name"] + suffix
    path = os.path.join(outdir, name + ".dat-s")
    c = np.zeros(d.nd + 2)
    c[d.nd] = 1.0
    c[d.nd + 1] = R
    comments = [name, f"SDPA y-problem: minimize c^T y s.t. sum_i y_i F_i - F_0 PSD; see {name}.json"]
    digest, nnz = stream_sdpa(path, [d.N, -d.N], c, main_mats(d), comments)
    secs = time.time() - t0
    full = dict(name=name, **meta_for(case, d, R, R_note, expected or dict(value=None, source="")))
    if suffix:
        full["description"] = ("NOT A BOUND. Solver-timing instance: R is a placeholder, not a valid trace bound, so "
                               "c^T y of any dual is not an upper bound on purity. " + full["description"])
        full["sense"]["note"] = "NOT A BOUND: R is a placeholder; use this file for solver timing only"
    full["dims"] = dict(m=d.nd + 2, block_sizes=[d.N, -d.N], n_per_block=[d.N, d.N], block_kind=["sdp", "lp"],
                        nnz_entries=nnz)
    full["sha256"] = digest
    full["sdpa_sha256"] = digest
    full["file_bytes"] = os.path.getsize(path)
    full["embedding"] = EMBEDDING_NOTE
    with open(os.path.join(outdir, name + ".json"), "w") as f:
        json.dump(full, f, indent=2, sort_keys=False)
        f.write("\n")
    print(json.dumps(dict(name=name, sha256=digest, file_bytes=full["file_bytes"], nnz_entries=nnz,
                          build_seconds=round(secs, 1), setup_seconds=round(d.setup_seconds, 1))))
    return full


def cmd_build(args):
    with open(CASES_FILE) as f:
        cases = json.load(f)
    if args.timing_R is not None:
        build_case(args.case, args.out, args.timing_R,
                   f"Placeholder R = {args.timing_R:g} for solver timing. No valid trace bound is known for this case "
                   "(the auxiliary SDP did not converge and its objective exceeded 1e10), so the redundant constraint "
                   "may cut off part of the relaxation and c^T y is not a bound.", suffix=f"-timing")
        return
    spec = cases[args.case]
    build_case(args.case, args.out, spec["trace_bound_R"], spec["trace_bound_note"], spec.get("expected"))


def cmd_selfcheck(args):
    """Rebuilds g1-modeconv-60x96 (R = 2300) and its lp_weight 1e-3 aux file and compares hashes."""
    os.makedirs(args.workdir, exist_ok=True)
    with open(os.path.join(ROOT, "instances", "g1-modeconv-60x96.json")) as f:
        want = json.load(f)["sha256"]
    t0 = time.time()
    d = Data(60, 1 / 3, 256.0)
    c = np.zeros(d.nd + 2)
    c[d.nd] = 1.0
    c[d.nd + 1] = 2300.0
    name = "g1-modeconv-60x96"
    got, nnz = stream_sdpa(os.path.join(args.workdir, name + ".dat-s"), [d.N, -d.N], c, main_mats(d),
                           [name, f"SDPA y-problem: minimize c^T y s.t. sum_i y_i F_i - F_0 PSD; see {name}.json"])
    print(f"main: {'OK' if got == want else 'FAIL'} {got} (want {want}), {nnz} entries, {time.time() - t0:.1f} s")
    want_aux = "da0b30e5d40ea9f7bbe773b8e136164c0a22259aaf3837de9d69fa3fa72fd66c"  # runs/*-wid-aux-lpw1e-3-csdp
    ca = np.zeros(d.nd + 1)
    ca[d.nd] = 1.0
    got_aux, _ = stream_sdpa(os.path.join(args.workdir, "aux.dat-s"), [d.N, -d.nd], ca, aux_mats(d, aux_M(d, 1e-3)),
                             ["aux trace-bound problem"])
    print(f"aux (lp_weight 1e-3): {'OK' if got_aux == want_aux else 'FAIL'} {got_aux}")
    if got != want or got_aux != want_aux:
        raise SystemExit(1)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("selfcheck")
    s.add_argument("--workdir", required=True)
    s = sub.add_parser("aux")
    s.add_argument("--case", choices=CASES, required=True)
    s.add_argument("--workdir", required=True)
    s.add_argument("--lp-weight", type=float, default=1.0)
    s = sub.add_parser("aux-certify")
    s.add_argument("--case", choices=CASES, required=True)
    s.add_argument("--workdir", required=True)
    s.add_argument("--y", required=True, help="SDPA y of the aux problem: CSDP .sol, text or .npy")
    s.add_argument("--y-source", help="where y came from, for the provenance note")
    s.add_argument("--lp-weight", type=float, default=1.0)
    s.add_argument("--record", action="store_true", help=f"write R into {os.path.basename(CASES_FILE)}")
    s = sub.add_parser("build")
    s.add_argument("--case", choices=CASES, required=True)
    s.add_argument("--out", default=os.path.join(ROOT, "instances"))
    s.add_argument("--timing-R", type=float, help="build <name>-timing with this placeholder R (not a bound)")
    args = ap.parse_args()
    {"selfcheck": cmd_selfcheck, "aux": cmd_aux, "aux-certify": cmd_aux_certify, "build": cmd_build}[args.cmd](args)


if __name__ == "__main__":
    main()
