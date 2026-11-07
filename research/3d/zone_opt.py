"""Strictly feasible, structured Newton path following for the stored zone dual.

Read zone_opt.md for formulas, costs, validation commands and numerical limitations.
Only the public instance builder and anchor from zone_certify are used; no proof is
claimed here. All real arithmetic is float64 and complex arithmetic is complex128.
The barrier is -sum_active logdet(Q_m), with positive weights even for unexcited
blocks. All blocks are checked for every accepted step; obstructing blocks enter
the active set permanently. --barrier-blocks all uses the full barrier throughout.
The objective alone uses mult. No derivative coefficient matrices are stored.

Examples (production jobs belong on the pod):
  RUN_DIR=runs/opt-check python research/3d/zone_opt.py --check
  RUN_DIR=runs/opt16 python research/3d/zone_opt.py --device gpu --lmax 24 --nrad 16
  RUN_DIR=runs/opt64 python research/3d/zone_opt.py --device gpu --nrad 64 --rzones 16 --lam LAM.npy
  RUN_DIR=runs/backoff python research/3d/zone_opt.py --backoff-only --lam LAM.npy --backoff 0 1e-10 1e-9
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import sys
import time

# This directory also contains select.py, which must not shadow the stdlib
# extension when SciPy imports subprocess. Works with and without python -I.
_HERE = str(Path(__file__).resolve().parent)
sys.path[:] = [p for p in sys.path if os.path.abspath(p) != _HERE]
import numpy as np
import scipy.linalg as sla

sys.path.insert(0, _HERE)
import zone_certify as zc


class Backend:
    def __init__(self, device="cpu"):
        self.device, self.xp, self.tri = device, np, sla.solve_triangular
        self.linalg_context = None
        self.pool_peak = 0
        if device == "gpu":
            # Native FP64, including CUDA 13 environments. No mixed precision.
            settings = {"NVIDIA_TF32_OVERRIDE": "0", "CUBLAS_EMULATE_DOUBLE_PRECISION": "0",
                        "CUBLAS_EMULATE_SINGLE_PRECISION": "0", "CUPY_ACCELERATORS": ""}
            if "cupy" in sys.modules and any(os.environ.get(k) != v for k, v in settings.items()):
                raise RuntimeError("start a fresh process with native FP64 CUDA settings")
            os.environ.update(settings)
            import cupy as cp
            import cupyx
            from cupyx.scipy.linalg import solve_triangular
            from cupy.cuda import cublas
            self.xp, self.tri, self.linalg_context = cp, solve_triangular, cupyx.errstate
            cublas.setMathMode(cp.cuda.device.get_cublas_handle(),
                               getattr(cublas, "CUBLAS_PEDANTIC_MATH", 2))

    def sync(self):
        if self.device == "gpu":
            self.xp.cuda.get_current_stream().synchronize()
            self.pool_peak = max(self.pool_peak, self.xp.get_default_memory_pool().total_bytes())

    def host(self, x):
        return self.xp.asnumpy(x) if self.device == "gpu" else np.asarray(x)

    def clear(self):
        if self.device == "gpu":
            self.xp.get_default_memory_pool().free_all_blocks()

    def chol(self, Q):
        if self.device == "cpu":
            return sla.cholesky(Q, lower=True, check_finite=False)
        with self.linalg_context(linalg="raise"):
            return self.xp.linalg.cholesky(Q)

    def solve(self, L, b):
        y = self.tri(L, b, lower=True, check_finite=False)
        # Avoid a conjugated n-by-n copy of L on GPU.
        return self.tri(L, y.conj(), lower=True, trans="T", check_finite=False).conj()


@contextmanager
def phase(ops, times, name):
    ops.sync()
    start = time.perf_counter()
    try:
        yield
    finally:
        ops.sync()
        times[name] = times.get(name, 0.0) + time.perf_counter() - start


def clean_json(x):
    if isinstance(x, dict):
        return {str(k): clean_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean_json(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean_json(x.tolist())
    if isinstance(x, np.generic):
        return clean_json(x.item())
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


class Trace:
    def __init__(self, path):
        self.path, self.start = Path(path), time.perf_counter()
        self.path.mkdir(parents=True, exist_ok=True)
        if (any(self.path.glob("lam*.npy")) or
                any((self.path / p).exists() for p in ("result.json", "check.json", "backoffs.json"))):
            raise FileExistsError("choose a fresh RUN_DIR; optimizer outputs already exist")
        # Never append to another program's trace or overwrite an earlier run.
        self.file = (self.path / "trace.jsonl").open("x")

    def __call__(self, rec):
        line = json.dumps(clean_json({"wall_s": time.perf_counter() - self.start, **rec}), allow_nan=False)
        self.file.write(line + "\n")
        self.file.flush()
        print(line, flush=True)


class Source:
    """Build once with the certifier, retain only compact CPU data, stream to device.

    CPU construction has one dense U transient. Repeated iterations never rebuild
    Green matrices or angular quadratures. No dense collection of all m is retained.
    """
    def __init__(self, inst):
        self.inst, self.blocks = inst, []
        N = len(inst["rz"])
        for m in inst["ms"]:
            b = inst["block"](m) if "block" in inst else inst["blocks"][m]
            n = len(b["U"])
            sizes = b.get("l_sizes", ([N] if m == 0 else []) + [3 * N] * ((n - (N if m == 0 else 0)) // (3 * N)))
            ends = np.cumsum([0, *sizes])
            if ends[-1] != n or any(s % N for s in sizes):
                raise ValueError("invalid angular block partition")
            spans = [(int(s), int(e)) for s, e in zip(ends[:-1], ends[1:])]
            for s, e in spans:
                if np.any(b["U"][s:e, :s]) or np.any(b["U"][s:e, e:]):
                    raise ValueError("U is not block diagonal in l")
            self.blocks.append({"m": m, "n": n, "spans": spans, "mult": b["mult"],
                                "Ub": [b["U"][s:e, s:e].copy() for s, e in spans],
                                "O": np.asarray(b["O"], dtype=np.complex128),
                                "g": b["g"], "PE": b["PE"]})

    def load(self, m, ops):
        b = self.blocks[m]
        return {**b, "Ub": [ops.xp.asarray(u) for u in b["Ub"]],
                **{k: None if b[k] is None else ops.xp.asarray(b[k]) for k in ("O", "g", "PE")}}

    def dense(self, m):
        """Only used by the small SQP comparison."""
        b = self.blocks[m]
        U = np.zeros((b["n"], b["n"]), dtype=np.complex128)
        for (s, e), u in zip(b["spans"], b["Ub"]):
            U[s:e, s:e] = u
        return U


def u_apply(b, v, xp, adjoint=False):
    out = xp.empty_like(v)
    for (s, e), u in zip(b["spans"], b["Ub"]):
        out[s:e] = (u.conj().T if adjoint else u) @ v[s:e]
    return out


def assemble(b, lam, inst, xp, affine=True):
    """Q, or dQ when affine=False, in O(B N A^2 + 3 n^2) operations.

    Form L1-i L2 one cell at a time and contract only U's nonzero angular
    columns. L is never materialized as an n-by-n array.
    """
    N, B, R = len(inst["rz"]), inst["na"], inst["nr"]
    A, n = b["O"].shape[1], b["n"]
    c = lam.reshape(2, B, R)
    w = (c[0] - 1j * c[1])[:, xp.asarray(inst["rz"])]
    Lcell = xp.einsum("bac,bi->iac", b["O"], w)
    W = xp.empty((n, n), dtype=xp.complex128)
    W4 = W.reshape(A, N, A, N)
    for (s, e), u in zip(b["spans"], b["Ub"]):
        a, z = s // N, e // N
        W4[:, :, a:z, :] = xp.einsum("iac,cibj->aibj", Lcell[:, :, a:z],
                                      u.reshape(z - a, N, z - a, N))
    # Separate transpose temporary avoids GPU read/write aliasing.
    Q = -0.5 * (W + W.conj().T)
    if affine:
        Q[xp.arange(n), xp.arange(n)] += inst["beta"]
    return Q


def pi_apply(O, v, masks, xp, adjoint=False):
    if adjoint:
        O = O.conj().transpose(0, 2, 1)
    y = O @ v.reshape(O.shape[1], masks.shape[1])
    return (y[:, None, :, :] * masks[None, :, None, :]).reshape(-1, v.size)


def objective(b, lam, L, inst, masks, ops, derivatives):
    xp, p = ops.xp, lam.size
    if not b["mult"]:
        return 0.0, None, None
    z = p // 2
    r = -b["g"].conj() / (2 * inst["rho0"]) - (lam[:z] - 1j * lam[z:]) @ b["PE"]
    y = ops.solve(L, r)
    value = b["mult"] * float(xp.vdot(r, y).real) / 4
    if not derivatives:
        return value, None, None
    P = pi_apply(b["O"], u_apply(b, y, xp), masks, xp)
    R = u_apply(b, pi_apply(b["O"], y, masks, xp, adjoint=True).T, xp, adjoint=True).T
    d = (y.conj()[None, :] * (P - 2 * b["PE"])).sum(axis=1)
    g = b["mult"] / 4 * xp.concatenate((d.real, d.imag))
    V = xp.concatenate((-b["PE"] + 0.5 * (P + R),
                        1j * b["PE"] - 0.5j * (P - R)), axis=0).T
    V = ops.tri(L, V, lower=True, check_finite=False)
    H = b["mult"] / 2 * (V.conj().T @ V).real
    return value, g, H


def barrier_derivatives(b, L, inst, masks, ops, tile_mib, times):
    """Exact cell-pair contraction, including non-Hermitian stored overlaps.

    X=Q^-1, Y=UX, W=UXU^H. For cell pair (i,j):
      T_bc=tr(O_b Y_ij O_c Y_ji), V_bc=tr(O_b W_ij O_c^H X_ji).
    H=1/2 [[Re(T+V), Im(T-V)], [Im(T+V), Re(V-T)]], summed
    into radial zones. See the note for costs and the conjugation convention.
    """
    xp, O = ops.xp, b["O"]
    B, A, _ = O.shape
    N, R, n = len(inst["rz"]), inst["nr"], b["n"]
    with phase(ops, times, "inverse_and_U"):
        X = ops.solve(L, xp.eye(n, dtype=xp.complex128))
        X = 0.5 * (X + X.conj().T)
        Y = u_apply(b, X, xp)
        W = xp.empty_like(Y)
        for (s, e), u in zip(b["spans"], b["Ub"]):
            W[:, s:e] = Y[:, s:e] @ u.conj().T
    with phase(ops, times, "barrier_contractions"):
        # Cell-major views; only the current tile is gathered contiguously.
        X4, Y4, W4 = (M.reshape(A, N, A, N).transpose(1, 3, 0, 2) for M in (X, Y, W))
        ix = xp.arange(N)
        dcell = xp.einsum("bac,ica->bi", O, Y4[ix, ix])
        d = (dcell @ masks.T).ravel()
        g = xp.concatenate((d.real, d.imag))
        Tc = xp.empty((N * N, B, B), dtype=xp.complex128)
        Vc = xp.empty_like(Tc)
        tile = max(1, min(N * N, int(tile_mib * 1024**2 / (16 * A * A * (3 * B + 6)))))
        Of = O.reshape(B, A * A).T
        Oh = O.conj().transpose(0, 2, 1)
        for start in range(0, N * N, tile):
            stop = min(start + tile, N * N)
            ij = xp.arange(start, stop)
            i, j = ij // N, ij % N
            # AxA batched GEMMs; never B separate n-by-n solves.
            tmp = (Y4[i, j, None] @ O[None]) @ Y4[j, i, None]
            vals = tmp.transpose(0, 1, 3, 2).reshape(-1, A * A) @ Of
            Tc[start:stop] = vals.reshape(-1, B, B).transpose(0, 2, 1)
            del tmp, vals
            tmp = (W4[i, j, None] @ Oh[None]) @ X4[j, i, None]
            vals = tmp.transpose(0, 1, 3, 2).reshape(-1, A * A) @ Of
            Vc[start:stop] = vals.reshape(-1, B, B).transpose(0, 2, 1)
            del tmp, vals

        def zone_sum(C):
            C = C.reshape(N, N, B, B).transpose(2, 0, 3, 1)
            # No scatter-add atomics: both backends accumulate in binary64.
            C = C @ masks.T
            C = (C.transpose(0, 2, 3, 1) @ masks.T).transpose(0, 3, 1, 2)
            return C.reshape(B * R, B * R)

        T, V = zone_sum(Tc), zone_sum(Vc)
        del Tc, Vc
        H = xp.empty((2 * B * R, 2 * B * R), dtype=xp.float64)
        z = B * R
        H[:z, :z], H[:z, z:] = 0.5 * (T + V).real, 0.5 * (T - V).imag
        H[z:, :z], H[z:, z:] = 0.5 * (T + V).imag, 0.5 * (V - T).real
    return g, H


def minimum_eigenvalue(Q, L, ops, method="inverse", steps=8, previous=None):
    """Diagnostic only. Inverse subspace Ritz estimate and absolute residual.

    An unresolved estimate is explicitly flagged; it never decides feasibility.
    Cholesky of every full Q decides trial acceptance. --eig-method exact is
    useful for comparison but adds a cubic eigensolve per block and iteration.
    """
    xp, n = ops.xp, len(Q)
    if method == "exact":
        if ops.device == "cpu":
            ev, v = sla.eigh(Q, subset_by_index=[0, 0], check_finite=False)
        else:
            ev, v = xp.linalg.eigh(Q)
        val, v = float(ev[0]), v[:, :1]
        residual = float(xp.linalg.norm(Q @ v - val * v))
        return {"lambda_min": val, "eigen_residual": residual, "eigen_method": "eigh"}, None
    if previous is None:
        rng = np.random.default_rng(1741 + n)
        V = xp.asarray(rng.standard_normal((n, min(4, n))) + 1j * rng.standard_normal((n, min(4, n))))
    else:
        V = xp.asarray(previous)
    for _ in range(steps):
        V, _ = xp.linalg.qr(ops.solve(L, V), mode="reduced")
    QV = Q @ V
    M = V.conj().T @ QV
    ev, evec = xp.linalg.eigh(0.5 * (M + M.conj().T))
    v = V @ evec[:, 0]
    val = float(ev[0])
    residual = float(xp.linalg.norm(Q @ v - val * v))
    scale = float(xp.max(xp.sum(xp.abs(Q), axis=1)))
    return {"lambda_min": val, "eigen_residual": residual,
            "eigen_resolved": residual <= max(abs(val) * 1e-3, 1e-13 * scale),
            "eigen_method": "inverse_ritz_upper_estimate"}, ops.host(V)


class Evaluator:
    def __init__(self, source, ops, tile_mib=128, eig_method="inverse", eig_steps=8):
        self.source, self.inst, self.ops = source, source.inst, ops
        self.tile_mib, self.eig_method, self.eig_steps = tile_mib, eig_method, eig_steps
        self.masks = ops.xp.asarray(np.arange(self.inst["nr"])[:, None] == self.inst["rz"][None, :], dtype=ops.xp.float64)
        self.vectors = {}
        self.active = set(self.inst["ms"])

    def __call__(self, lam, t, derivatives=False, eigenvalues=False):
        xp, ops, inst = self.ops.xp, self.ops, self.inst
        lam = xp.asarray(lam, dtype=xp.float64)
        p = lam.size
        g = xp.zeros(p, dtype=xp.float64) if derivatives else None
        H = xp.zeros((p, p), dtype=xp.float64) if derivatives else None
        D, bar, times, records = 1.0, 0.0, {}, []
        # Check the active domain first: a wildly infeasible Newton trial should
        # be backtracked before it can cause unnecessary constraint activation.
        order = sorted(self.active) + [m for m in inst["ms"] if m not in self.active]
        for m in order:
            with phase(ops, times, "transfer"):
                b = self.source.load(m, ops)
            with phase(ops, times, "assembly"):
                Q = assemble(b, lam, inst, xp)
            try:
                with phase(ops, times, "cholesky"):
                    L = ops.chol(Q)
            except (np.linalg.LinAlgError, xp.linalg.LinAlgError):
                return {"feasible": False, "failed_m": m, "F": math.inf, "D": math.inf, "seconds": times}
            if not bool(xp.all(xp.isfinite(L))) or not bool(xp.all(xp.diag(L).real > 0)):
                return {"feasible": False, "failed_m": m, "F": math.inf, "D": math.inf, "seconds": times}
            if m in self.active:
                bar -= 2 * float(xp.log(xp.diag(L).real).sum())
            with phase(ops, times, "objective"):
                value, gd, hd = objective(b, lam, L, inst, self.masks, ops, derivatives)
                D += value
                if derivatives and gd is not None:
                    g += gd
                    H += hd
                del gd, hd
            if derivatives and t and m in self.active:
                gb, hb = barrier_derivatives(b, L, inst, self.masks, ops, self.tile_mib, times)
                g += t * gb
                H += t * hb
                del gb, hb
            if eigenvalues:
                with phase(ops, times, "lambda_min"):
                    rec, vec = minimum_eigenvalue(Q, L, ops, self.eig_method, self.eig_steps, self.vectors.get(m))
                    self.vectors[m] = vec
                    records.append({"m": m, "n": b["n"], **rec})
            del Q, L, b
            ops.clear()
        F = D + t * bar
        finite = math.isfinite(F) and math.isfinite(D)
        if derivatives:
            H = 0.5 * (H + H.T)
            finite = finite and bool(xp.all(xp.isfinite(g))) and bool(xp.all(xp.isfinite(H)))
        return {"feasible": finite, "D": D, "barrier": bar, "F": F, "g": g, "H": H,
                "blocks": sorted(records, key=lambda r: r["m"]), "seconds": times}


def newton_step(g, H, ops):
    xp = ops.xp
    scale = xp.sqrt(xp.maximum(xp.diag(H), float(xp.max(xp.diag(H))) * 1e-30))
    if not bool(xp.all(xp.isfinite(scale))) or bool(xp.any(scale <= 0)):
        raise ArithmeticError("invalid Newton diagonal")
    A, b = H / scale[:, None] / scale[None, :], -g / scale
    ridge = 0.0
    for _ in range(14):
        try:
            C = A.copy()
            C[xp.arange(len(g)), xp.arange(len(g))] += ridge
            L = ops.chol(C)
            y = ops.solve(L, b)
            # Refinement is against the original, unregularized system.
            for _ in range(2):
                r = b - A @ y
                if float(xp.linalg.norm(r)) <= 1e-9 * max(float(xp.linalg.norm(b)), 1e-300):
                    break
                yn = y + ops.solve(L, r)
                if float(xp.linalg.norm(b - A @ yn)) >= float(xp.linalg.norm(r)):
                    break
                y = yn
            step = y / scale
            dec2 = float(-xp.dot(g, step))
            residual = float(xp.linalg.norm(A @ y - b) / xp.maximum(xp.linalg.norm(b), 1e-300))
            if math.isfinite(dec2) and dec2 >= 0 and bool(xp.all(xp.isfinite(step))):
                return ops.host(step), dec2, ridge, residual
        except (np.linalg.LinAlgError, xp.linalg.LinAlgError):
            pass
        ridge = max(1e-14, ridge * 10)
    raise ArithmeticError("Newton system could not produce a finite descent direction")


def repair_start(lam, ev, log):
    """Add the exact certifier anchor; never silently interpolate a warm start."""
    anchor = zc.anchor_dir(ev.inst)
    for shift in [0.0, *np.logspace(-14, 2, 17)]:
        trial = lam + shift * anchor
        out = ev(trial, 0.0)
        if out["feasible"]:
            log({"case": "start", "anchor_shift": shift, "D": out["D"]})
            return trial, out
    raise ArithmeticError("no strictly feasible start found along the anchor")


def optimize(lam, ev, a, log, directory=None):
    start = time.perf_counter()
    ops, xp = ev.ops, ev.ops.xp
    ev.active = (set(ev.inst["ms"]) if a.barrier_blocks == "all" else
                 {b["m"] for b in ev.source.blocks if b["mult"]})
    lam, initial = repair_start(lam, ev, log)
    nu = sum(b["n"] for b in ev.source.blocks if b["m"] in ev.active)
    t = a.barrier_start or 0.05 * max(1.0, abs(initial["D"] - 1)) / nu
    best, bestD = lam.copy(), initial["D"]
    if directory is not None:
        np.save(directory / "lam-last.npy", lam)
        np.save(directory / "lam-best.npy", best)
    status, stage = "iteration_limit", 0
    final = initial
    for it in range(a.max_iters):
        tick = time.perf_counter()
        nu = sum(b["n"] for b in ev.source.blocks if b["m"] in ev.active)
        active_before = sorted(ev.active)
        out = ev(lam, t, derivatives=True, eigenvalues=True)
        if not out["feasible"]:
            raise ArithmeticError("accepted iterate lost feasibility on reevaluation")
        if out["D"] < bestD:
            best, bestD = lam.copy(), out["D"]
        with phase(ops, out["seconds"], "newton_system"):
            step, dec2, ridge, solve_residual = newton_step(out["g"], out["H"], ops)
        centered = dec2 <= a.center_tol * t and solve_residual <= 1e-5
        gap_scale = nu * t
        converged = centered and gap_scale <= a.gap_tol * max(1.0, abs(out["D"]))
        alpha, trials, action = 0.0, 0, "converged" if converged else "reduce_barrier" if centered else "step"
        accepted, activate = None, None
        if not centered:
            with phase(ops, out["seconds"], "line_search"):
                alpha = 1.0
                for trials in range(1, a.max_backtracks + 1):
                    candidate = lam + alpha * step
                    if np.array_equal(candidate, lam):
                        accepted = None
                        break
                    accepted = ev(candidate, t)
                    if not accepted["feasible"] and accepted.get("failed_m") not in ev.active:
                        activate = accepted.get("failed_m")
                        if activate is not None:
                            action = "activate_block"
                            accepted = None
                            break
                    # No tolerance that permits an uphill step. Near numerical limits
                    # report a stall and preserve the feasible incumbent instead.
                    if accepted["feasible"] and accepted["F"] <= out["F"] - 0.01 * alpha * dec2:
                        break
                    accepted = None
                    alpha *= 0.5
                if accepted is None and activate is None:
                    action, status = "line_search_stalled", "line_search_stalled"
        log({"case": "iteration", "iteration": it, "stage": stage, "D": out["D"], "F": out["F"],
             "barrier_t": t, "barrier_gap_scale": gap_scale, "centered": centered,
             "newton_decrement": math.sqrt(max(0.0, dec2)), "newton_decrement_squared": dec2,
             "normalized_decrement_squared": dec2 / t, "newton_ridge": ridge,
             "newton_relative_residual": solve_residual, "alpha": alpha, "line_search_trials": trials,
             "gradient_inf": float(xp.max(xp.abs(out["g"]))),
             "action": action, "blocks": out["blocks"], "seconds": out["seconds"],
             "barrier_blocks": active_before, "activate_m": activate,
             "iteration_s": time.perf_counter() - tick,
             "gpu_pool_highwater_bytes": ops.pool_peak if ops.device == "gpu" else None,
             "accepted_D": None if accepted is None else accepted["D"]})
        final = out
        del out["g"], out["H"]
        if converged:
            status = "converged"
            break
        if action == "line_search_stalled":
            break
        if activate is not None:
            ev.active.add(activate)
        elif centered:
            t *= a.barrier_factor
            stage += 1
        else:
            lam = candidate
            if accepted["D"] < bestD:
                best, bestD = lam.copy(), accepted["D"]
        if directory is not None:
            np.save(directory / "lam-last.npy", lam)
            np.save(directory / "lam-best.npy", best)
    # lam.npy is the final central iterate; lam-best.npy can have smaller D.
    final = ev(lam, t, eigenvalues=True)
    if final["D"] < bestD:
        best, bestD = lam.copy(), final["D"]
    nu = sum(b["n"] for b in ev.source.blocks if b["m"] in ev.active)
    result = {"case": "result", "status": status, "iterations": it + 1, "stages": stage + 1,
              "D": final["D"], "best_D": bestD, "barrier_t": t, "barrier_gap_scale": nu * t,
              "seconds": time.perf_counter() - start, "blocks": final["blocks"],
              "barrier_blocks": sorted(ev.active),
              "note": "floating-point centrality/gap scale; not an optimality or feasibility certificate"}
    log(result)
    if directory is not None:
        np.save(directory / "lam.npy", lam)
        np.save(directory / "lam-best.npy", best)
        (directory / "result.json").write_text(json.dumps(clean_json(result), indent=2) + "\n")
    return lam, result


def shell_start(a, inst):
    sz = zc.sz
    edges = np.linspace(0.0, a.R, a.nrad + 1)
    bl = sz.sb.build(a.R, a.d, a.chi, a.lmax, a.nrad, "tangential", edges=edges)
    _, global_lam, _, _ = sz.sb.dual(bl, a.chi, "radiative")
    R = inst["nr"]
    _, s, _ = sz.sb.shells_dual(bl, a.chi, "radiative", inst["rz"], R,
                               np.concatenate((np.full(R, global_lam[0]), np.full(R, global_lam[1]))))
    return np.concatenate([np.outer(inst["diag_on"], half).ravel() for half in (s[:R], s[R:])])


def backoff_scan(lam, ev, values, units, log, directory):
    """Assemble Q and dQ once per block, then factor Q+s*dQ for each s.

    absolute: s=t exactly. relative: s=t*||Q_excited||_inf, as in the
    current certifier (a row-sum norm). Record the actual s in either case.
    """
    ops, xp, inst = ev.ops, ev.ops.xp, ev.inst
    anchor = zc.anchor_dir(inst)
    scale = 1.0
    if units == "relative":
        m = next(b["m"] for b in ev.source.blocks if b["mult"])
        b = ev.source.load(m, ops)
        Q = assemble(b, xp.asarray(lam), inst, xp)
        scale = float(xp.max(xp.sum(xp.abs(Q), axis=1)))
        del Q, b
    shifts = [float(v * scale) for v in values]
    points = [lam + s * anchor for s in shifts]
    totals, feasible = [1.0] * len(points), [True] * len(points)
    blocks = [[] for _ in points]
    start = time.perf_counter()
    for m in inst["ms"]:
        b = ev.source.load(m, ops)
        Q0 = assemble(b, xp.asarray(lam), inst, xp)
        Qa = assemble(b, xp.asarray(anchor), inst, xp, affine=False)
        for i, (point, shift) in enumerate(zip(points, shifts)):
            Q = Q0 + shift * Qa
            try:
                L = ops.chol(Q)
                if not bool(xp.all(xp.isfinite(L))):
                    raise np.linalg.LinAlgError("nonfinite factor")
                rec, _ = minimum_eigenvalue(Q, L, ops, ev.eig_method, ev.eig_steps)
                value, _, _ = objective(b, xp.asarray(point), L, inst, ev.masks, ops, False)
                totals[i] += value
                del L
            except (np.linalg.LinAlgError, xp.linalg.LinAlgError):
                feasible[i] = False
                rec = {"lambda_min": None, "status": "cholesky_failed"}
            blocks[i].append({"m": m, **rec})
            del Q
        del Q0, Qa, b
        ops.clear()
    results = []
    for i, (value, shift, point) in enumerate(zip(values, shifts, points)):
        filename = f"lam-backoff-{i:02d}.npy"
        np.save(directory / filename, point)
        rec = {"case": "backoff", "index": i, "requested_t": value, "units": units,
               "anchor_t": shift, "scale": scale, "D": totals[i] if feasible[i] else None,
               "feasible_float": feasible[i], "lam": filename, "blocks": blocks[i]}
        results.append(rec)
        log(rec)
    (directory / "backoffs.json").write_text(json.dumps(clean_json(results), indent=2) + "\n")
    log({"case": "backoff_done", "seconds": time.perf_counter() - start})
    return results


def cost_plan(lmax, N, B, R):
    """Real FLOP model, not a benchmark. Complex multiply-add counted as 8."""
    As = [3 * lmax + 1] + [3 * (lmax - m + 1) for m in range(1, lmax + 1)]
    ns, p = [A * N for A in As], 2 * B * R
    # Cholesky 4/3 n^3; inverse via two complex triangular solves ~8 n^3.
    factor_inverse = (4 / 3 + 8) * sum(n**3 for n in ns)
    contractions = 8 * N**2 * sum(4 * B * A**3 + 2 * B**2 * A**2 for A in As)
    u_products = 48 * N * sum(n*n for n in ns)
    objective = 4 * ns[1]**2 * p + 8 * ns[1] * p*p
    newton = p**3 / 3
    n = max(ns)
    # Conservative live arrays plus runtime allowance; not a solver-workspace guarantee.
    memory = 16 * (8*n*n + 4*n*p + 2*N*N*B*B) + 8 * (6*p*p) + 2 * 128 * 1024**2
    total = factor_inverse + contractions + u_products + objective + newton
    active_n, active_A = ns[1], As[1]
    scan = 4 / 3 * sum(n**3 for n in ns)
    active = (scan + 8 * active_n**3 + 48 * N * active_n**2 + objective + newton
              + 8 * N**2 * (4 * B * active_A**3 + 2 * B**2 * active_A**2))
    return {"lmax": lmax, "nrad": N, "B": B, "rzones": R, "multipliers": p,
            "largest_block": n, "factor_inverse_Tflop": factor_inverse / 1e12,
            "barrier_contractions_Tflop": contractions / 1e12, "total_Tflop": total / 1e12,
            "initial_adaptive_Tflop": active / 1e12, "all_block_cholesky_scan_Tflop": scan / 1e12,
            "modeled_array_GB": memory / 1e9, "runtime_allowance_GB": 8,
            "arithmetic_seconds_at_2_to_10_Tflops": [total / 10e12, total / 2e12],
            "initial_adaptive_seconds_at_2_to_10_Tflops": [active / 10e12, active / 2e12],
            "extra_cost": "CPU build, transfers, eigen diagnostics and line-search factorizations; batched GEMM throughput is hardware dependent"}


def check_comparison(a, source, ev, start, log, directory):
    """Same stored instance, same start, independent SQP run, with nonzero failure exit."""
    lam, result = optimize(start.copy(), ev, a, log, directory)
    blocks = [(source.dense(m), np.zeros(b["n"], dtype=np.complex128), b["g"], b["mult"])
              for m, b in enumerate(source.blocks)]
    Os, PEs = [b["O"] for b in source.blocks], [b["PE"] for b in source.blocks]
    inst = source.inst
    tic = time.perf_counter()
    D, sqp_lam, hist = zc.sz.zones_dual(
        blocks, Os, inst["rz"], inst["na"], inst["nr"], a.chi, "radiative", start.copy(),
        iters=a.sqp_iters, tol=1e-13, diag_mask=inst["diag_on"], method="sqp", PEs=PEs,
        log=lambda rec: log({**rec, "case": "check_sqp", "sqp_case": rec.get("case")}))
    sqp_s = time.perf_counter() - tic
    np.save(directory / "lam-sqp.npy", sqp_lam)
    cross_D, _, _ = zc.sz.zones_dual(blocks, Os, inst["rz"], inst["na"], inst["nr"], a.chi,
                                     "radiative", lam, iters=0, PEs=PEs)
    relative = abs(result["D"] - D) / max(1.0, abs(D))
    cross_relative = abs(result["D"] - cross_D) / max(1.0, abs(cross_D))
    passed = (result["status"] == "converged" and math.isfinite(D) and relative <= 1e-6
              and cross_relative <= 1e-9)
    comparison = {"case": "check_comparison", "passed": passed, "D_newton": result["D"], "D_sqp": D,
                  "relative_difference": relative, "cross_evaluation_relative_difference": cross_relative,
                  "newton_seconds": result["seconds"], "sqp_seconds": sqp_s,
                  "speedup": sqp_s / result["seconds"], "sqp_accepted_iterations": len(hist),
                  "timing_scope": "same stored instance and shell start; excludes common build/initialization"}
    log(comparison)
    (directory / "check.json").write_text(json.dumps(clean_json(comparison), indent=2) + "\n")
    return lam, passed


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    p.add_argument("--R", type=float, default=0.3)
    p.add_argument("--d", type=float, default=0.1)
    p.add_argument("--chi", type=complex, default=10 + 0.01j)
    p.add_argument("--lmax", type=int, default=24)
    p.add_argument("--nrad", type=int, default=16)
    p.add_argument("--bands", type=int, default=4)
    p.add_argument("--band-edges-deg", type=float, nargs="+")
    p.add_argument("--rzones", default="cell")
    p.add_argument("--weights", choices=["iso", "pol", "diag", "sym"], default="diag")
    p.add_argument("--source-lmax", type=int)
    p.add_argument("--lam", help="same layout as zone_certify; nrad/lmax may change if zones stay fixed")
    p.add_argument("--start", choices=["shell", "zero"], default="shell")
    p.add_argument("--max-iters", type=int, default=250)
    p.add_argument("--gap-tol", type=float, default=1e-8)
    p.add_argument("--barrier-start", type=float)
    p.add_argument("--barrier-factor", type=float, default=0.3)
    p.add_argument("--barrier-blocks", choices=["adaptive", "all"], default="adaptive",
                   help="adaptive adds obstructing blocks; both modes check ALL blocks for every accepted step")
    p.add_argument("--center-tol", type=float, default=0.01)
    p.add_argument("--max-backtracks", type=int, default=45)
    p.add_argument("--tile-mib", type=float, default=128)
    p.add_argument("--eig-method", choices=["inverse", "exact"], default="inverse")
    p.add_argument("--eig-steps", type=int, default=8)
    p.add_argument("--backoff", nargs="*", type=float, default=[0, 1e-11, 1e-10, 3e-10, 1e-9])
    p.add_argument("--backoff-units", choices=["absolute", "relative"], default="absolute")
    p.add_argument("--backoff-only", action="store_true")
    p.add_argument("--check", action="store_true", help="pod validation: fixes lmax=8,nrad=16,bands=4,diag,cell")
    p.add_argument("--sqp-iters", type=int, default=800)
    p.add_argument("--dry-plan", action="store_true", help="cost/memory model without building or importing CuPy")
    p.add_argument("--run-dir", default=os.environ.get("RUN_DIR"))
    return p


def main():
    a = parser().parse_args()
    if a.check:
        a.lmax, a.nrad, a.bands, a.weights, a.rzones = 8, 16, 4, "diag", "cell"
        a.band_edges_deg, a.lam, a.source_lmax, a.start = None, None, 64, "shell"
    if min(a.lmax, a.nrad, a.bands, a.max_iters, a.eig_steps, a.max_backtracks) < 1:
        raise SystemExit("sizes and iteration limits must be positive")
    if not 0 < a.barrier_factor < 1 or min(a.gap_tol, a.center_tol, a.tile_mib) <= 0:
        raise SystemExit("invalid barrier or tile parameters")
    if a.barrier_start is not None and a.barrier_start <= 0:
        raise SystemExit("barrier-start must be positive")
    if a.chi.imag <= 0 or any(t < 0 or not math.isfinite(t) for t in a.backoff):
        raise SystemExit("passive chi and finite nonnegative backoffs required")
    nr = a.nrad if a.rzones == "cell" else int(a.rzones)
    if not 1 <= nr <= a.nrad:
        raise SystemExit("rzones must lie between 1 and nrad")
    be = np.radians(a.band_edges_deg) if a.band_edges_deg else np.linspace(0, math.pi, a.bands + 1)
    if len(be) < 2 or abs(be[0]) > 1e-14 or abs(be[-1] - math.pi) > 1e-14 or np.any(np.diff(be) <= 0):
        raise SystemExit("band edges must increase from 0 to 180 degrees")
    B = (len(be) - 1) * len(zc.sz.weight_tensors(a.weights))
    if a.dry_plan:
        print(json.dumps(cost_plan(a.lmax, a.nrad, B, nr), indent=2))
        return
    if a.backoff_only and not a.lam:
        raise SystemExit("--backoff-only requires --lam")
    directory = Path(a.run_dir or f"runs/{datetime.now(timezone.utc):%Y%m%dT%H%M%S.%fZ}-zone-opt")
    log = Trace(directory)
    log({"case": "configuration", **{k: str(v) if isinstance(v, complex) else v for k, v in vars(a).items()},
         "plan": cost_plan(a.lmax, a.nrad, B, nr), "numpy": np.__version__})
    if a.check:
        try:
            import clarabel  # The existing SQP implementation requires it.
        except ImportError as exc:
            raise SystemExit("--check requires clarabel for the independent SQP reference") from exc
        # Run the independent tiny dense-reference gates before the pod job.
        import test_zone_opt
        tic = time.perf_counter()
        test_zone_opt.run(a.device, verbose=False)
        log({"case": "derivative_and_optimizer_checks", "passed": True, "seconds": time.perf_counter() - tic})
    ops = Backend(a.device)
    if a.device == "gpu":
        free, total = ops.xp.cuda.runtime.memGetInfo()
        log({"case": "gpu", "cupy": ops.xp.__version__,
             "cuda_runtime": ops.xp.cuda.runtime.runtimeGetVersion(),
             "free_bytes": free, "total_bytes": total,
             "arithmetic": "native float64/complex128; no mixed precision"})
    start = time.perf_counter()
    inst = zc.build_instance(a.R, a.d, a.chi, a.lmax, a.nrad, be, a.weights, a.rzones,
                             a.source_lmax or max(a.lmax + 32, 64), stream=True)
    source = Source(inst)
    log({"case": "built", "seconds": time.perf_counter() - start,
         "block_sizes": [b["n"] for b in source.blocks]})
    ev = Evaluator(source, ops, a.tile_mib, a.eig_method, a.eig_steps)
    tic = time.perf_counter()
    lam = np.load(a.lam, allow_pickle=False) if a.lam else (shell_start(a, inst) if a.start == "shell" else np.zeros(2 * B * nr))
    if lam.shape != (2 * B * nr,) or np.iscomplexobj(lam) or not np.all(np.isfinite(lam)):
        raise SystemExit(f"expected finite real lam of shape {(2 * B * nr,)}")
    lam = np.asarray(lam, dtype=np.float64)
    log({"case": "initialized", "seconds": time.perf_counter() - tic, "multipliers": lam.size})
    success = True
    if a.check:
        lam, success = check_comparison(a, source, ev, lam, log, directory)
    elif not a.backoff_only:
        lam, result = optimize(lam, ev, a, log, directory)
        success = result["status"] == "converged"
    else:
        np.save(directory / "lam.npy", lam)
    if a.backoff:
        backoff_scan(lam, ev, a.backoff, a.backoff_units, log, directory)
    if not success:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
