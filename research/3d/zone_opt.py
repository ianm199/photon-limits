"""Strictly feasible, structured Newton path following for the stored zone dual.

Read zone_opt.md for formulas, costs, validation commands and numerical limitations.
Only the public instance builder and anchor from zone_certify are used; no proof is
claimed here. All real arithmetic is float64 and complex arithmetic is complex128.
The barrier is -sum_active logdet(Q_m), with positive weights even for unexcited
blocks. All blocks are checked for every accepted step; obstructing blocks enter
the active set permanently. --barrier-blocks all uses the full barrier throughout.
The objective alone uses mult. No derivative coefficient matrices are stored.
A temporary affine term centers initialization; it is removed before testing
convergence of the original barrier problem. See initialization_homotopy in the trace.
E34>symbol_margin is mandatory, via three exact 2x2 symbol LMIs per band/zone.
This supports diagonal local tensors (iso/pol/diag); sym is refused. A final
rational check verifies the small symbol LMIs only, not full continuum positivity.

Examples (production jobs belong on the pod):
  RUN_DIR=runs/opt-check python research/3d/zone_opt.py --check
  RUN_DIR=runs/opt16 python research/3d/zone_opt.py --device gpu --lmax 24 --nrad 16
  RUN_DIR=runs/opt64 python research/3d/zone_opt.py --device gpu --nrad 64 --rzones 16 --warm-from LAM.npy --pole-iso
  RUN_DIR=runs/backoff python research/3d/zone_opt.py --backoff-only --lam LAM.npy --backoff 0 1e-10 1e-9
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
from fractions import Fraction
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


class Parameters:
    """Binary expansion lam=T p; each column has one or two nonzero entries.

    Projection is (T^T T)^-1 T^T lam (average each tied pair). Derivatives use
    SUMS, not averages. Unique gather/add indices avoid GPU scatter atomics.
    The ordinary full multiplier layout is retained everywhere on disk.
    """
    def __init__(self, bands, weights, nr, pole_iso=False, auxiliary=0):
        nw = len(zc.sz.weight_tensors(weights))
        self.lam_size = 2 * bands * nw * nr
        self.full_size = self.lam_size + auxiliary
        ids = np.arange(self.lam_size).reshape(2, bands, nw, nr)
        leaders, slaves = [], []
        if pole_iso and weights in ("diag", "sym"):
            for band in sorted({0, bands - 1}):
                leaders.extend(ids[:, band, 1, :].ravel())
                slaves.extend(ids[:, band, 2, :].ravel())
        leaders, self.slaves = np.asarray(leaders, dtype=int), np.asarray(slaves, dtype=int)
        self.keep = np.setdiff1d(np.arange(self.full_size), self.slaves)
        self.size = len(self.keep)
        self.group = np.empty(self.full_size, dtype=int)
        self.group[self.keep] = np.arange(self.size)
        self.group[self.slaves] = self.group[leaders]
        self.pairs = self.group[leaders]
        self.counts = np.bincount(self.group)

    def expand(self, p, xp=np):
        return p[xp.asarray(self.group)]

    def gradient(self, g, xp=np):
        out = g[xp.asarray(self.keep)].copy()
        out[xp.asarray(self.pairs)] += g[xp.asarray(self.slaves)]
        return out

    def hessian(self, H, xp=np):
        rows = H[xp.asarray(self.keep), :].copy()
        rows[xp.asarray(self.pairs), :] += H[xp.asarray(self.slaves), :]
        out = rows[:, xp.asarray(self.keep)].copy()
        out[:, xp.asarray(self.pairs)] += rows[:, xp.asarray(self.slaves)]
        return out

    def project(self, lam):
        return self.gradient(lam) / self.counts


class SymbolConstraint:
    """Exact all-direction E34 lift for diagonal local tensors; see zone_opt.md.

    At each band/zone, three 2x2 complex LMIs share tau>0 and b:
      [[d_j-c, (tau+a_j + i*(b-v_j))/2], [conjugate, tau]] > 0.
    Here a=lambda1, v=lambda2, d=3*gamma-alpha*a+gamma*v.
    The lift is equivalent to Q_infinity(x,xi)>cI for EVERY real direction.
    These site-local auxiliaries are not the continuum proof's radial tau.
    """
    def __init__(self, bands, nr, weights, chi, margin=1e-6):
        if weights not in ("iso", "pol", "diag"):
            raise ValueError("exact E34 barrier supports iso/pol/diag; sym has off-diagonal tensors and is not supported")
        if not math.isfinite(margin) or margin <= 0:
            raise ValueError("symbol-margin must be finite and strictly positive")
        self.bands, self.nr, self.margin = bands, nr, margin
        self.W = np.array([np.diag(w).real for w in zc.sz.weight_tensors(weights)])
        self.nw, self.sites = len(self.W), bands * nr
        self.alpha, self.gamma = chi.real / abs(chi)**2, chi.imag / abs(chi)**2
        self.chi_decimals = (str(chi.real), str(chi.imag))
        self.beta = 3 * self.gamma  # E34 normalization, exactly beta=3 gamma.
        self.lam_size, self.aux_size = 2 * self.nw * self.sites, 2 * self.sites
        self.size, self.nu = self.lam_size + self.aux_size, 6 * self.sites
        ids = np.arange(self.lam_size).reshape(2, bands, self.nw, nr)
        self.indices = np.concatenate([ids[k].transpose(0, 2, 1).reshape(self.sites, self.nw)
                                       for k in (0, 1)] +
                                      [np.arange(self.lam_size, self.size).reshape(self.sites, 2)], axis=1)
        k = 2 * self.nw + 2
        self.dg, self.qg, self.rg, self.et = np.zeros((3,k)), np.zeros((3,k)), np.zeros((3,k)), np.zeros(k)
        self.dg[:, :self.nw], self.dg[:, self.nw:2*self.nw] = -self.alpha*self.W.T, self.gamma*self.W.T
        self.qg[:, :self.nw], self.qg[:, -2] = self.W.T, 1
        self.rg[:, self.nw:2*self.nw], self.rg[:, -1] = -self.W.T, 1
        self.et[-2] = 1
        self.detH = (self.et[None,:,None]*self.dg[:,None,:] + self.dg[:,:,None]*self.et[None,None,:]
                     - 0.5*(self.qg[:,:,None]*self.qg[:,None,:] + self.rg[:,:,None]*self.rg[:,None,:]))

    def components(self, lam):
        coeff = np.asarray(lam).reshape(2, self.bands, self.nw, self.nr)
        return [coeff[k].transpose(0,2,1).reshape(self.sites, self.nw) @ self.W for k in (0,1)]

    def minimum(self, lam):
        """All-direction minimum via a convex problem on a 3-vertex simplex.

        Enumerate its edges and interior stationary point, not a direction grid.
        The primal value and the common-(tau,b) dual value bracket the minimum
        in exact arithmetic; the returned gap exposes floating-point accuracy.
        Edge derivatives are bisected with a fixed 55-step vectorized loop.
        """
        a, v = self.components(lam)
        d = self.beta - self.alpha*a + self.gamma*v
        linear = d - a/2
        S = self.sites
        candidates = [np.broadcast_to(row, (S,3)).copy() for row in np.eye(3)]
        for i, j in ((0,1), (0,2), (1,2)):
            lo, hi = np.zeros(S), np.ones(S)
            dv, da2, q = linear[:,i]-linear[:,j], a[:,i]**2-a[:,j]**2, (v[:,i]-v[:,j])**2
            for _ in range(55):
                u = (lo+hi)/2
                s = u*a[:,i]**2 + (1-u)*a[:,j]**2 + u*(1-u)*q
                negative = 4*dv*np.sqrt(np.maximum(s,0)) < da2+(1-2*u)*q
                lo, hi = np.where(negative,u,lo), np.where(negative,hi,u)
            w = np.zeros((S,3))
            w[:,i], w[:,j] = (lo+hi)/2, 1-(lo+hi)/2
            candidates.append(w)
        # Interior: 4*sqrt(s)*delta(linear) + 2*b*delta(v) = delta(a^2+v^2).
        dl = linear[:,:2]-linear[:,2,None]
        dv = v[:,:2]-v[:,2,None]
        dc = (a[:,:2]-a[:,2,None])*(a[:,:2]+a[:,2,None]) + dv*(v[:,:2]+v[:,2,None])
        det = 8*(dl[:,0]*dv[:,1]-dl[:,1]*dv[:,0])
        with np.errstate(divide="ignore", invalid="ignore"):
            root = 2*(dc[:,0]*dv[:,1]-dc[:,1]*dv[:,0])/det
            mean = 4*(dl[:,0]*dc[:,1]-dl[:,1]*dc[:,0])/det
            rhs0, rhs1 = root**2+(mean-v[:,2])*(mean+v[:,2])-a[:,2]**2, mean-v[:,2]
            det2 = dc[:,0]*dv[:,1]-dc[:,1]*dv[:,0]
            y0 = (rhs0*dv[:,1]-rhs1*dc[:,1])/det2
            y1 = (dc[:,0]*rhs1-dv[:,0]*rhs0)/det2
        w = np.stack((y0,y1,1-y0-y1),axis=1)
        valid = (root > 0) & np.all(np.isfinite(w) & (w >= 0) & (w <= 1),axis=1)
        candidates.append(np.where(valid[:,None],w,np.array([1.,0.,0.])))
        weights = np.stack(candidates,axis=1)
        mean = (weights*v[:,None,:]).sum(axis=2)
        variance = (weights*(v[:,None,:]-mean[:,:,None])**2).sum(axis=2)
        root = np.sqrt(np.maximum((weights*a[:,None,:]**2).sum(axis=2)+variance,0))
        values = (weights*linear[:,None,:]).sum(axis=2)-root/2
        pick = np.argmin(values,axis=1)
        row = np.arange(S)
        # Purely imaginary scalar L has its dual supremum at tau=0; any
        # sufficiently small positive tau yields a strict interior lift.
        tau = np.maximum(root[row,pick], 1e-12)
        b = mean[row,pick]
        lower = np.min(d-((tau[:,None]+a)**2+(b[:,None]-v)**2)/(4*tau[:,None]),axis=1)
        upper = values[row,pick]
        return upper, lower, np.stack((tau,b),axis=1)

    def report(self, lam):
        upper, lower, _ = self.minimum(lam)
        site = int(np.argmin(upper))
        return {"symbol_min": float(upper.min()), "symbol_min_lower": float(lower.min()),
                "symbol_min_bracket_width": float(np.max(upper-lower)), "symbol_margin": self.margin,
                "symbol_slack_min": float(lower.min()-self.margin),
                "symbol_worst_band": site//self.nr, "symbol_worst_zone": site%self.nr,
                "symbol_feasible": bool(np.all(lower > self.margin)),
                "symbol_scope": "all directions, all band vertices; floating arithmetic, not a continuum certificate"}

    def initialize(self, lam):
        _, _, aux = self.minimum(lam)
        return np.concatenate((lam, aux.ravel()))

    def verify_lift(self, lam, aux):
        """Exact rational E34-only verification of the small saved LMIs.

        Treat binary64 lambda/aux as exact and physical chi/margin as their
        printed decimals, matching the continuum checker's default constants.
        This proves no statement about the compact part or finite Q blocks.
        """
        F = Fraction
        cr,ci = map(F,self.chi_decimals)
        alpha,gamma,c = cr/(cr*cr+ci*ci),ci/(cr*cr+ci*ci),F(str(self.margin))
        coeff = np.asarray(lam).reshape(2,self.bands,self.nw,self.nr)
        for site,(tau,b) in enumerate(np.asarray(aux).reshape(self.sites,2)):
            tau,b = F(float(tau)),F(float(b))
            if tau <= 0:
                return False
            band,zone = divmod(site,self.nr)
            for j in range(3):
                a,v = [sum((F(float(coeff[k,band,w,zone]))*F(float(self.W[w,j]))
                            for w in range(self.nw)), F(0)) for k in (0,1)]
                d = 3*gamma-alpha*a+gamma*v-c
                if tau*d-((tau+a)**2+(b-v)**2)/4 <= 0:
                    return False
        return True

    def center_auxiliary(self, x):
        """Center the two lift variables at fixed lam before affine homotopy.

        An affine forcing on a variable absent from D would remain O(1) in
        normalized centrality as t->0. Keep that forcing identically zero.
        Site-local 2x2 Newton solves cost O(sites), on the host only at startup.
        """
        x = x.copy()
        a,v = self.components(x[:self.lam_size])
        d = self.beta-self.alpha*a+self.gamma*v-self.margin
        aux = x[self.lam_size:].reshape(self.sites,2)
        for _ in range(60):
            tau,b = aux[:,0,None],aux[:,1,None]
            q,r = tau+a,b-v
            det = tau*d-(q*q+r*r)/4
            if np.any(det <= 0) or np.any(tau <= 0):
                raise ArithmeticError("symbol lift must be feasible before centering")
            dg = np.stack((d-q/2,-r/2),axis=2)
            scaled = dg/det[:,:,None]
            g = -scaled.sum(axis=1)
            H = np.einsum("sji,sjk->sik",scaled,scaled) + np.eye(2)[None]*np.sum(.5/det,axis=1)[:,None,None]
            step = np.linalg.solve(H,-g[:,:,None])[:,:,0]
            dec = -np.sum(g*step,axis=1)
            moving = dec > 1e-16
            if not np.any(moving):
                return x
            step[~moving] = 0
            old = -np.log(det).sum(axis=1)
            alpha = np.ones(self.sites)
            for _ in range(50):
                trial = aux+alpha[:,None]*step
                tt,bb = trial[:,0,None],trial[:,1,None]
                detn = tt*d-((tt+a)**2+(bb-v)**2)/4
                valid = np.all(detn > 0,axis=1) & (trial[:,0] > 0)
                vals = -np.log(np.maximum(detn,np.finfo(float).tiny)).sum(axis=1)
                valid &= (vals <= old-.01*alpha*dec + 1e-14*np.maximum(1,abs(old))) | ~moving
                if np.all(valid):
                    aux[:] = trial
                    break
                alpha[~valid] *= .5
            else:
                raise ArithmeticError("could not center symbol lift")
        raise ArithmeticError("symbol lift centering iteration limit")

    def anchor(self, inst):
        return np.r_[zc.anchor_dir(inst), np.tile([0.,1/self.gamma], self.sites)]

    def evaluate(self, x, ops, derivatives=False):
        xp = ops.xp
        ix, W = xp.asarray(self.indices), xp.asarray(self.W)
        local = x[ix]
        a, v = local[:,:self.nw] @ W, local[:,self.nw:2*self.nw] @ W
        tau, b = local[:,-2,None], local[:,-1,None]
        d = self.beta-self.alpha*a+self.gamma*v-self.margin
        q, r = tau+a, b-v
        det = tau*d-(q*q+r*r)/4
        feasible = bool(xp.all(tau > 0) & xp.all(det > 0) & xp.all(xp.isfinite(det)))
        if not feasible:
            return {"feasible": False, "failed_symbol": True}
        out = {"feasible": True, "barrier": -float(xp.log(det).sum()),
               "symbol_lift_slack_min": float(xp.min(det/tau))}
        if derivatives:
            dg, qg, rg, et = [xp.asarray(z) for z in (self.dg,self.qg,self.rg,self.et)]
            grad = tau[:,:,None]*dg + d[:,:,None]*et - (q[:,:,None]*qg+r[:,:,None]*rg)/2
            scaled = grad/det[:,:,None]
            localg = -scaled.sum(axis=1)
            localH = xp.einsum("sji,sjk->sik",scaled,scaled) - xp.einsum("jik,sj->sik",xp.asarray(self.detH),1/det)
            g, H = xp.zeros(self.size), xp.zeros((self.size,self.size))
            g[ix] = localg
            H[ix[:,:,None],ix[:,None,:]] = localH
            out.update(g=g,H=H)
        return out


class Evaluator:
    def __init__(self, source, ops, tile_mib=128, eig_method="inverse", eig_steps=8, parameters=None, symbol=None):
        self.source, self.inst, self.ops = source, source.inst, ops
        self.tile_mib, self.eig_method, self.eig_steps = tile_mib, eig_method, eig_steps
        self.masks = ops.xp.asarray(np.arange(self.inst["nr"])[:, None] == self.inst["rz"][None, :], dtype=ops.xp.float64)
        self.vectors = {}
        self.active = set(self.inst["ms"])
        self.calls = self.derivative_calls = 0
        self.linear = self.linear_reference = None
        self.parameters = parameters
        self.symbol = symbol

    def apply_linear(self, out, lam, t):
        """Temporary affine homotopy; never changes D, Q, or the Hessian.

        F = D + t*(B - c.(lam-reference)). Keep the physical derivatives so
        initialization can be removed and checked without another Hessian.
        """
        out["F"] = out["unshifted_F"]
        out["g"], out["barrier_g"] = out["unshifted_g"], out["unshifted_barrier_g"]
        if self.linear is not None:
            out["F"] -= t * float(self.ops.xp.dot(self.linear,
                                                self.ops.xp.asarray(lam) - self.linear_reference))
            if out["g"] is not None:
                out["g"] = out["g"] - t * self.linear
                out["barrier_g"] = out["barrier_g"] - self.linear
        out["feasible"] = out["feasible"] and math.isfinite(out["F"])
        if out["g"] is not None:
            out["feasible"] = out["feasible"] and bool(self.ops.xp.all(self.ops.xp.isfinite(out["g"])))
        return out

    def __call__(self, lam, t, derivatives=False, eigenvalues=False):
        self.calls += 1
        self.derivative_calls += int(derivatives)
        xp, ops, inst = self.ops.xp, self.ops, self.inst
        lam = xp.asarray(lam, dtype=xp.float64)
        coordinates = lam
        if self.parameters is not None:
            lam = self.parameters.expand(coordinates, xp)
        p = lam.size
        g = xp.zeros(p, dtype=xp.float64) if derivatives else None
        barrier_g = xp.zeros(p, dtype=xp.float64) if derivatives else None
        H = xp.zeros((p, p), dtype=xp.float64) if derivatives else None
        D, bar, times, records = 1.0, 0.0, {}, []
        symbol_info = {}
        if self.symbol is not None:
            with phase(ops, times, "symbol_barrier"):
                sy = self.symbol.evaluate(lam, ops, derivatives and bool(t))
                if not sy["feasible"]:
                    return {"feasible": False, "failed_symbol": True, "F": math.inf, "D": math.inf, "seconds": times}
                bar += sy["barrier"]
                symbol_info["symbol_lift_slack_min"] = sy["symbol_lift_slack_min"]
                if derivatives and t:
                    barrier_g += sy["g"]
                    g += t*sy["g"]
                    H += t*sy["H"]
                del sy
            lam = lam[:self.symbol.lam_size]
            if eigenvalues:
                with phase(ops, times, "symbol_margin"):
                    symbol_info.update(self.symbol.report(ops.host(lam)))
        z = len(lam)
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
                    g[:z] += gd
                    H[:z,:z] += hd
                del gd, hd
            if derivatives and t and m in self.active:
                gb, hb = barrier_derivatives(b, L, inst, self.masks, ops, self.tile_mib, times)
                barrier_g[:z] += gb
                g[:z] += t * gb
                H[:z,:z] += t * hb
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
            if self.parameters is not None:
                with phase(ops, times, "parameter_reduction"):
                    g = self.parameters.gradient(g, xp)
                    barrier_g = self.parameters.gradient(barrier_g, xp)
                    H = self.parameters.hessian(H, xp)
            finite = finite and bool(xp.all(xp.isfinite(g))) and bool(xp.all(xp.isfinite(H)))
        return self.apply_linear({"feasible": finite, "D": D, "barrier": bar, "H": H,
                                  "unshifted_F": F, "unshifted_g": g, "unshifted_barrier_g": barrier_g,
                                  "blocks": sorted(records, key=lambda r: r["m"]), "seconds": times,
                                  "symbol": symbol_info}, coordinates, t)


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


def repair_start(lam, ev, log, minimum_shift=0.0):
    """Add the exact certifier anchor; never silently interpolate a warm start."""
    anchor = zc.anchor_dir(ev.inst) if ev.symbol is None else ev.symbol.anchor(ev.inst)
    if ev.parameters is not None:
        reduced_anchor = ev.parameters.project(anchor)
        if not np.array_equal(ev.parameters.expand(reduced_anchor), anchor):
            raise ArithmeticError("certifier anchor does not preserve the parameter constraints")
        anchor = reduced_anchor
    first_failure, first_symbol_failure = None, False
    shifts = [minimum_shift, *[s for s in np.logspace(-14, 4, 19) if s > minimum_shift]]
    for attempt, shift in enumerate(shifts, 1):
        trial = lam + shift * anchor
        out = ev(trial, 0.0)
        if out["feasible"]:
            log({"case": "start", "anchor_shift": shift, "D": out["D"],
                 "feasibility_trials": attempt, "initial_failed_m": first_failure,
                 "initial_failed_symbol": first_symbol_failure, **out.get("symbol", {})})
            return trial, out
        if attempt == 1:
            first_failure = out.get("failed_m")
            first_symbol_failure = out.get("failed_symbol", False)
    raise ArithmeticError("no strictly feasible start found along the anchor")


def barrier_predictor(lam, t, out, ev, a, fraction=None):
    """Differentiate g_D + t*g_bar = 0, then safeguard the new center.

    dlam/dt = -H_t^-1 g_bar. A fixed reduction in t can leave the local
    Newton neighborhood even with this tangent. Check the *new* decrement
    squared / t using its exact Hessian; halve dt until it is small. Reuse
    the accepted derivatives on the next iteration. No objective comparison
    between different t's is meaningful or used for accepting the predictor.
    """
    ops = ev.ops
    with phase(ops, out["seconds"], "predictor_system"):
        tangent, _, tangent_ridge, tangent_residual = newton_step(out["barrier_g"], out["H"], ops)
    dt = -min(1 - a.barrier_factor, fraction if fraction is not None else 1.0) * t
    info = {"predictor_tangent_ridge": tangent_ridge,
            "predictor_tangent_residual": tangent_residual}
    for trial in range(1, a.max_backtracks + 1):
        next_t = t + dt
        candidate = lam + dt * tangent
        nxt = ev(candidate, next_t, derivatives=True, eigenvalues=True)
        for name, seconds in nxt["seconds"].items():
            key = "predictor_" + name
            out["seconds"][key] = out["seconds"].get(key, 0.0) + seconds
        info["predictor_trials"] = trial
        if not nxt["feasible"]:
            m = nxt.get("failed_m")
            if m is not None and m not in ev.active:
                return None, None, None, info, m
        else:
            with phase(ops, out["seconds"], "predictor_system"):
                _, dec2, ridge, residual = newton_step(nxt["g"], nxt["H"], ops)
            info.update(predictor_normalized_decrement_squared=dec2 / next_t,
                        predictor_ridge=ridge, predictor_residual=residual)
            if dec2 <= a.predictor_tol * next_t and residual <= 1e-5:
                info.update(next_barrier_t=next_t, barrier_ratio=next_t / t, predictor_D=nxt["D"])
                # The tangent's residual is second order in dt, so its squared
                # decrement is fourth order locally. Carry a conservative step
                # estimate forward instead of repeating expensive rejected
                # Hessian evaluations at every new center. Acceptance always
                # uses the actual decrement, never this prediction.
                growth = min(1.5, max(0.5, (0.4 * a.predictor_tol / max(dec2 / next_t, 1e-30))**0.25))
                info["next_predictor_fraction"] = min(1 - a.barrier_factor, (-dt / t) * growth)
                # Charge all look-ahead work to this iteration, exactly once.
                nxt["seconds"] = {}
                return candidate, next_t, nxt, info, None
        del nxt
        dt *= 0.5
    return None, None, None, info, None


def optimize(lam, ev, a, log, directory=None):
    start = time.perf_counter()
    # Public inputs/outputs are always full lam. Only this solve's evaluator
    # takes reduced coordinates; the caller can still evaluate/certify full lam.
    nw = len(zc.sz.weight_tensors(a.weights))
    bands = ev.inst["na"] // nw
    symbol = SymbolConstraint(bands, ev.inst["nr"], a.weights, a.chi, a.symbol_margin)
    base = Parameters(bands, a.weights, ev.inst["nr"], a.pole_iso)
    projected = base.expand(base.project(lam))
    parameters = Parameters(bands, a.weights, ev.inst["nr"], a.pole_iso, symbol.aux_size)
    p = parameters.project(symbol.initialize(projected))
    log({"case": "parameterization", "pole_iso": a.pole_iso,
         "full_multipliers": symbol.lam_size, "free_parameters": parameters.size,
         "free_multipliers": base.size, "symbol_auxiliary_parameters": symbol.aux_size,
         "tied_pairs": len(parameters.slaves),
         "projection_inf": float(np.max(np.abs(projected - lam)))})
    symbol_start = symbol.report(projected)
    log({"case": "symbol_start", **symbol_start})
    lam = p
    ev = Evaluator(ev.source, ev.ops, ev.tile_mib, ev.eig_method, ev.eig_steps, parameters, symbol)
    def full_lam(point):
        return parameters.expand(point)[:symbol.lam_size]
    ops, xp = ev.ops, ev.ops.xp
    ev.active = (set(ev.inst["ms"]) if a.barrier_blocks == "all" else
                 {b["m"] for b in ev.source.blocks if b["mult"]})
    ev.linear = ev.linear_reference = None
    calls, derivative_calls = ev.calls, ev.derivative_calls
    start_backoff = a.start_backoff if a.start_backoff is not None else (0.0 if a.warm_from else 1e-3)
    if not symbol_start["symbol_feasible"]:
        # The anchor adds s I to E34: tau is unchanged and b increases s/gamma.
        start_backoff = max(start_backoff, a.symbol_margin-symbol_start["symbol_min_lower"]
                            + max(1e-8, 0.1*a.symbol_margin))
    lam, initial = repair_start(lam, ev, log, start_backoff)
    lam = parameters.project(symbol.center_auxiliary(parameters.expand(lam)))
    nu = symbol.nu + sum(b["n"] for b in ev.source.blocks if b["m"] in ev.active)
    # A feasible shell point is not a barrier center, even at a large t.
    # The affine initialization below starts an exactly centered homotopy.
    t = a.barrier_start or max(1.0, abs(initial["D"] - 1) / nu)
    best, bestD = lam.copy(), initial["D"]
    if directory is not None:
        np.save(directory / "lam-last.npy", full_lam(lam))
        np.save(directory / "lam-best.npy", full_lam(best))
    status, stage = "iteration_limit", 0
    final = initial
    cached = None
    predictor_fraction = None
    initialize_linear = True
    for it in range(a.max_iters):
        tick = time.perf_counter()
        nu = symbol.nu + sum(b["n"] for b in ev.source.blocks if b["m"] in ev.active)
        active_before = sorted(ev.active)
        reused = cached is not None
        out = cached if reused else ev(lam, t, derivatives=True, eigenvalues=True)
        cached = None
        if not out["feasible"]:
            raise ArithmeticError("accepted iterate lost feasibility on reevaluation")
        if initialize_linear:
            ev.linear = out["unshifted_g"] / t
            # Lift variables have no objective term. Forcing their barrier
            # stationarity would never disappear relative to t's curvature.
            ev.linear[base.size:] = 0
            ev.linear_reference = xp.asarray(lam).copy()
            ev.apply_linear(out, lam, t)
        linear_reset, initialize_linear = initialize_linear, False
        homotopy = ev.linear is not None
        if out["D"] < bestD:
            best, bestD = lam.copy(), out["D"]
        with phase(ops, out["seconds"], "newton_system"):
            step, dec2, ridge, solve_residual = newton_step(out["g"], out["H"], ops)
            if homotopy:
                _, original_dec2, _, original_residual = newton_step(out["unshifted_g"], out["H"], ops)
            else:
                original_dec2, original_residual = dec2, solve_residual
        centered = dec2 <= a.center_tol * t and solve_residual <= 1e-5
        finish_initialization = (homotopy and centered and original_dec2 <= a.predictor_tol * t
                                 and original_residual <= 1e-5)
        curvature = float(xp.asarray(step) @ out["H"] @ xp.asarray(step))
        gap_scale = nu * t
        converged = not homotopy and centered and gap_scale <= a.gap_tol * max(1.0, abs(out["D"]))
        alpha, trials, action = 0.0, 0, "converged" if converged else "reduce_barrier" if centered else "step"
        accepted, activate = None, None
        predictor_info = {}
        if finish_initialization:
            action = "finish_initialization"
        elif centered and not converged:
            candidate, next_t, cached, predictor_info, activate = barrier_predictor(lam, t, out, ev, a,
                                                                                  predictor_fraction)
            if activate is not None:
                action = "activate_block"
            elif cached is None:
                action = status = "predictor_stalled"
            else:
                action = "predict_barrier"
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
        predicted = alpha * dec2 - 0.5 * alpha**2 * curvature
        actual = None if accepted is None else out["F"] - accepted["F"]
        log({"case": "iteration", "iteration": it, "stage": stage, "D": out["D"], "F": out["F"],
             "unshifted_F": out["unshifted_F"], "initialization_homotopy": homotopy,
             "initialization_reset": linear_reset, "gap_scale_applicable": not homotopy,
             "original_normalized_decrement_squared": original_dec2 / t,
             "barrier_t": t, "barrier_gap_scale": gap_scale, "centered": centered,
             "newton_decrement": math.sqrt(max(0.0, dec2)), "newton_decrement_squared": dec2,
             "normalized_decrement_squared": dec2 / t, "newton_ridge": ridge,
             "normalized_decrement": math.sqrt(max(0.0, dec2 / t)),
             "quadratic_predicted_decrease": predicted, "actual_decrease": actual,
             "actual_over_predicted": actual / predicted if actual is not None and predicted > 0 else None,
             "lam_inf": float(np.max(np.abs(full_lam(lam)))), "step_inf": float(np.max(np.abs(full_lam(step)))),
             "newton_relative_residual": solve_residual, "alpha": alpha, "line_search_trials": trials,
             "gradient_inf": float(xp.max(xp.abs(out["g"]))),
             "gradient_coordinates": "reduced" if parameters.size != parameters.full_size else "full",
             "original_gradient_inf": float(xp.max(xp.abs(out["unshifted_g"]))),
             "action": action, "blocks": out["blocks"], "seconds": out["seconds"], **out["symbol"],
             "barrier_blocks": active_before, "activate_m": activate,
             "derivatives_reused": reused, **predictor_info,
             "iteration_s": time.perf_counter() - tick,
             "gpu_pool_highwater_bytes": ops.pool_peak if ops.device == "gpu" else None,
             "accepted_D": None if accepted is None else accepted["D"]})
        final = out
        if finish_initialization:
            ev.linear = ev.linear_reference = None
            cached = ev.apply_linear(out, lam, t)
            cached["seconds"] = {}
        else:
            del out["g"], out["H"], out["barrier_g"]
        if converged:
            status = "converged"
            break
        if action in ("line_search_stalled", "predictor_stalled"):
            break
        if activate is not None:
            ev.active.add(activate)
            predictor_fraction = None
            # Adding a barrier changes stationarity. During initialization,
            # recenter the artificial objective exactly at this feasible point.
            initialize_linear = homotopy
        elif finish_initialization:
            pass  # Recenter the original barrier at the same lam and t.
        elif centered:
            lam, t = candidate, next_t
            predictor_fraction = predictor_info["next_predictor_fraction"]
            stage += 1
        else:
            lam = candidate
            if accepted["D"] < bestD:
                best, bestD = lam.copy(), accepted["D"]
        if directory is not None:
            np.save(directory / "lam-last.npy", full_lam(lam))
            np.save(directory / "lam-best.npy", full_lam(best))
    # lam.npy is the final central iterate; lam-best.npy can have smaller D.
    final = ev(lam, t, eigenvalues=True)
    exact_symbol = symbol.verify_lift(full_lam(lam), parameters.expand(lam)[symbol.lam_size:])
    if status == "converged" and not exact_symbol:
        status = "symbol_verification_failed"
    if final["D"] < bestD:
        best, bestD = lam.copy(), final["D"]
    nu = symbol.nu + sum(b["n"] for b in ev.source.blocks if b["m"] in ev.active)
    result = {"case": "result", "status": status, "iterations": it + 1, "stages": stage + 1,
              "D": final["D"], "best_D": bestD, "barrier_t": t, "barrier_gap_scale": nu * t,
              "seconds": time.perf_counter() - start, "blocks": final["blocks"],
              "barrier_blocks": sorted(ev.active),
              "initialization_complete": ev.linear is None,
              "full_multipliers": symbol.lam_size, "free_parameters": parameters.size,
              "free_multipliers": base.size, "symbol_auxiliary_parameters": symbol.aux_size,
              "symbol_barrier_degree": symbol.nu, **final["symbol"],
              "symbol_exact_lift_verified": exact_symbol, "symbol_chi_decimals": symbol.chi_decimals,
              "pole_iso": a.pole_iso,
              "gap_scale_applicable": ev.linear is None,
              "evaluations": ev.calls - calls, "derivative_evaluations": ev.derivative_calls - derivative_calls,
              "note": "floating-point centrality/gap scale; not an optimality or feasibility certificate"}
    log(result)
    if directory is not None:
        np.save(directory / "lam.npy", full_lam(lam))
        np.save(directory / "lam-best.npy", full_lam(best))
        np.save(directory / "symbol-aux.npy", parameters.expand(lam)[symbol.lam_size:].reshape(symbol.sites, 2))
        (directory / "result.json").write_text(json.dumps(clean_json(result), indent=2) + "\n")
    return full_lam(lam), result


def shell_start(a, inst):
    sz = zc.sz
    edges = np.linspace(0.0, a.R, a.nrad + 1)
    bl = sz.sb.build(a.R, a.d, a.chi, a.lmax, a.nrad, "tangential", edges=edges)
    _, global_lam, _, _ = sz.sb.dual(bl, a.chi, "radiative")
    R = inst["nr"]
    _, s, _ = sz.sb.shells_dual(bl, a.chi, "radiative", inst["rz"], R,
                               np.concatenate((np.full(R, global_lam[0]), np.full(R, global_lam[1]))))
    return np.concatenate([np.outer(inst["diag_on"], half).ravel() for half in (s[:R], s[R:])])


def backoff_scan(lam, ev, values, units, log, directory, symbol=None):
    """Assemble Q and dQ once per block, then factor Q+s*dQ for each s.

    absolute: s=t exactly. relative: s=t*||Q_excited||_inf, as in the
    GPU certifier (a row-sum norm); the CPU certifier uses a spectral norm.
    Record the actual s in either case.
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
    symbols = [{} for _ in points] if symbol is None else [symbol.report(point) for point in points]
    if symbol is not None:
        feasible = [r["symbol_feasible"] for r in symbols]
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
               "feasible_float": feasible[i], "lam": filename, "blocks": blocks[i], **symbols[i]}
        results.append(rec)
        log(rec)
    (directory / "backoffs.json").write_text(json.dumps(clean_json(results), indent=2) + "\n")
    log({"case": "backoff_done", "seconds": time.perf_counter() - start})
    return results


def cost_plan(lmax, N, B, R, free_parameters=None, tile_mib=128, eig_steps=8, symbol_sites=0):
    """Streamed FP64 arithmetic/memory model; H100 time assumptions, not timings."""
    As = [3 * lmax + 1] + [3 * (lmax - m + 1) for m in range(1, lmax + 1)]
    ns, p = [A * N for A in As], 2 * B * R
    q = (free_parameters if free_parameters is not None else p) + 2*symbol_sites
    # Cholesky 4/3 n^3; inverse via two complex triangular solves ~8 n^3.
    factor_inverse = (4 / 3 + 8) * sum(n**3 for n in ns)
    contractions = 8 * N**2 * sum(4 * B * A**3 + 2 * B**2 * A**2 for A in As)
    u_products = 48 * N * sum(n*n for n in ns)
    objective = 4 * ns[1]**2 * p + 8 * ns[1] * p*p
    newton = q**3 / 3
    n = max(ns)
    # Conservative live arrays plus runtime allowance; not a solver-workspace guarantee.
    memory = (16 * (8*n*n + 4*n*p + 2*N*N*B*B) + 8 * (8*(p+2*symbol_sites)**2 + 4*q*q)
              + 2 * tile_mib * 1024**2)
    total = factor_inverse + contractions + u_products + objective + newton
    scan = 4 / 3 * sum(n**3 for n in ns)
    eigen = 8 * 4 * (eig_steps + 1) * sum(n*n for n in ns)
    total += eigen

    def derivative(active):
        return (scan + objective + newton + eigen
                + sum(8*ns[m]**3 + 48*N*ns[m]**2
                      + 8*N*N*(4*B*As[m]**3 + 2*B*B*As[m]**2) for m in active))

    def seconds(flops):
        return [flops / 10e12, flops / 2e12]

    def wall_seconds(flops):
        # Explicit scheduling allowance in addition to assumed kernel rates.
        return [flops / 10e12 + 0.5, 2 * flops / 2e12 + 2]

    scenarios = []
    for blocks in ([1], [0, 1], list(range(min(4, lmax + 1))), list(range(lmax + 1))):
        if any(s["barrier_blocks"] == blocks for s in scenarios):
            continue
        work = derivative(blocks)
        # Typical centered predictor + cached corrector pair: two derivative
        # evaluations and one value/feasibility scan across two recorded iters.
        average = work + scan / 2
        scenarios.append({"barrier_blocks": blocks, "derivative_Tflop": work / 1e12,
                          "derivative_arithmetic_seconds": seconds(work),
                          "predicted_amortized_iteration_seconds": wall_seconds(average),
                          "predicted_fresh_predictor_two_trials_seconds": wall_seconds(3 * work),
                          "cached_corrector_scan_arithmetic_seconds": seconds(scan)})
    compact_host = 16 * (N*N*(1 + 9*lmax + 9*lmax*(lmax+1)//2)
                         + B*sum(A*A for A in As) + B*R*ns[1])
    active = derivative([1])
    return {"lmax": lmax, "nrad": N, "B": B, "rzones": R, "multipliers": p,
            "free_parameters": q, "tile_mib": tile_mib, "block_count": len(ns),
            "symbol_sites": symbol_sites, "symbol_LMIs_2_by_2": 3*symbol_sites,
            "symbol_barrier_degree": 6*symbol_sites,
            "largest_block": n, "factor_inverse_Tflop": factor_inverse / 1e12,
            "barrier_contractions_Tflop": contractions / 1e12, "total_Tflop": total / 1e12,
            "initial_adaptive_Tflop": active / 1e12, "all_block_cholesky_scan_Tflop": scan / 1e12,
            "modeled_array_GB": memory / 1e9, "runtime_allowance_GB": 8,
            "predicted_device_GB": memory / 1e9 + 8,
            "compact_host_cache_GB": compact_host / 1e9,
            "predicted_host_build_GB": (compact_host + 64*n*n) / 1e9 + 2,
            "eigen_diagnostic_model": f"four-vector inverse iteration, {eig_steps} steps; exact eigensolver costs excluded",
            "iteration_scenarios": scenarios,
            "time_assumptions": {"effective_native_FP64_Tflops": [2, 10],
                                 "wall_time_factor": [1, 2], "fixed_seconds_per_iteration": [0.5, 2],
                                 "amortized_work": "one derivative plus half an all-block scan per recorded iteration",
                                 "excludes": "build, CUDA startup, backoff scan, retries beyond the stated scenario"},
            "arithmetic_seconds_at_2_to_10_Tflops": [total / 10e12, total / 2e12],
            "initial_adaptive_seconds_at_2_to_10_Tflops": [active / 10e12, active / 2e12],
            "extra_cost": "CPU build, transfers, extra predictor/line-search retries and exact eigensolves; batched GEMM throughput is hardware dependent"}


def load_multiplier(path, size):
    lam = np.load(path, allow_pickle=False)
    if (lam.shape != (size,) or not np.issubdtype(lam.dtype, np.number)
            or np.iscomplexobj(lam) or not np.all(np.isfinite(lam))):
        raise ValueError(f"expected finite real lam of shape {(size,)}; keep bands, weights and rzones fixed when changing nrad")
    return np.asarray(lam, dtype=np.float64)


def sqp_coordinates(source, a):
    """Equivalent reduced O/PE coefficients for the independent SQP check."""
    inst = source.inst
    nw = len(zc.sz.weight_tensors(a.weights))
    parameters = Parameters(inst["na"] // nw, a.weights, inst["nr"], a.pole_iso)
    angular = Parameters(inst["na"] // nw, a.weights, 1, a.pole_iso)
    na = angular.size // 2
    T = np.eye(na)[angular.group[:inst["na"]]]
    Os = [np.einsum("ba,bij->aij", T, b["O"]) for b in source.blocks]
    PEs = [None if b["PE"] is None else
           np.einsum("ba,brn->arn", T, b["PE"].reshape(inst["na"], inst["nr"], b["n"])).reshape(-1, b["n"])
           for b in source.blocks]
    return parameters, Os, PEs, inst["diag_on"][angular.keep[:na]]


def check_comparison(a, source, ev, start, log, directory):
    """Constrained check; optional unconstrained SQP timing is only a reference."""
    lam, result = optimize(start.copy(), ev, a, log, directory)
    blocks = [(source.dense(m), np.zeros(b["n"], dtype=np.complex128), b["g"], b["mult"])
              for m, b in enumerate(source.blocks)]
    inst = source.inst
    cross_D, z = 1., len(lam)//2
    for m, data in enumerate(source.blocks):
        block = {**data, "U": blocks[m][0]}
        Q, _ = zc.assemble(block, lam[:z], lam[z:], inst["beta"], inst["rz"], inst["nr"])
        L = sla.cholesky(Q, lower=True, check_finite=False)
        if data["mult"]:
            rhs, _ = zc.rhs(block, lam[:z], lam[z:], inst["rho0"])
            cross_D += data["mult"]*np.vdot(rhs, sla.cho_solve((L,True),rhs)).real/4
    cross_relative = abs(result["D"] - cross_D) / max(1.0, abs(cross_D))
    passed = (result["status"] == "converged" and result["symbol_feasible"]
              and cross_relative <= 1e-9)
    comparison = {"case": "check_comparison", "passed": passed, "D_newton": result["D"],
                  "cross_evaluation_relative_difference": cross_relative,
                  "pole_iso": a.pole_iso, "symbol_min": result["symbol_min"],
                  "criterion": "converged with E34 margin and independent finite objective agreement",
                  "newton_seconds": result["seconds"]}
    if a.sqp_reference:
        parameters, Os, PEs, diag_on = sqp_coordinates(source, a)
        tic = time.perf_counter()
        D, sqp_lam, hist = zc.sz.zones_dual(
            blocks, Os, inst["rz"], parameters.size // (2*inst["nr"]), inst["nr"], a.chi,
            "radiative", parameters.project(start), iters=a.sqp_iters, tol=1e-13,
            diag_mask=diag_on, method="sqp", PEs=PEs,
            log=lambda rec: log({**rec,"case":"check_sqp","sqp_case":rec.get("case")}))
        sqp_s = time.perf_counter()-tic
        sqp_lam = parameters.expand(sqp_lam)
        # This reference may fail E34; do not publish it as an optimizer lam.
        np.save(directory / "sqp-reference.npy", sqp_lam)
        sy = SymbolConstraint(a.bands,inst["nr"],a.weights,a.chi,a.symbol_margin).report(sqp_lam)
        comparison.update(D_sqp=D,sqp_seconds=sqp_s,sqp_minus_newton=D-result["D"],
                          sqp_accepted_iterations=len(hist),sqp_symbol=sy,
                          reference_scope="SQP has no E34 constraint; objective equality is not required")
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
    p.add_argument("--band-smooth", type=float, default=0.0,
                   help="transition half-width in radians, passed unchanged to zone_certify.build_instance")
    p.add_argument("--pole-iso", action="store_true",
                   help="tie theta/theta and phi/phi in both end bands and both lambda halves via reduced coordinates")
    p.add_argument("--symbol-margin", type=float, default=1e-6,
                   help="strict absolute E34 floor, enforced for every direction and band/zone (default 1e-6)")
    p.add_argument("--symbol-check", action="store_true",
                   help="check a --lam against all-direction E34 only; no instance build, exit 2 on refusal")
    p.add_argument("--rzones", default="cell")
    p.add_argument("--weights", choices=["iso", "pol", "diag", "sym"], default="diag")
    p.add_argument("--source-lmax", type=int)
    starts = p.add_mutually_exclusive_group()
    starts.add_argument("--lam", help="full multiplier; default start-backoff remains 1e-3 for compatibility")
    starts.add_argument("--warm-from", metavar="LAM", help="full multiplier; project ties, then restore feasibility if needed; keep zone layout fixed")
    p.add_argument("--start", choices=["shell", "zero"], default="shell")
    p.add_argument("--start-backoff", type=float,
                   help="initial absolute anchor shift (default 0 with --warm-from, otherwise 1e-3)")
    p.add_argument("--max-iters", type=int, default=250)
    p.add_argument("--gap-tol", type=float, default=1e-8)
    p.add_argument("--barrier-start", type=float, help="initial t (default max(1, (D_start-1)/active_dimension))")
    p.add_argument("--barrier-factor", type=float, default=0.3,
                   help="smallest proposed t ratio; the predictor shortens this change if needed")
    p.add_argument("--predictor-tol", type=float, default=0.25,
                   help="maximum normalized decrement squared at an accepted path predictor")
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
    p.add_argument("--check", action="store_true", help="E34 validation: fixes lmax=8,nrad=16,bands=4,diag,cell; no Clarabel needed")
    p.add_argument("--sqp-reference", action="store_true", help="with --check, time SQP without E34 (requires Clarabel); reference only")
    p.add_argument("--sqp-iters", type=int, default=800)
    p.add_argument("--dry-plan", action="store_true", help="cost/memory model without building or importing CuPy")
    p.add_argument("--run-dir", default=os.environ.get("RUN_DIR"))
    return p


def main():
    a = parser().parse_args()
    if a.sqp_reference and not a.check:
        raise SystemExit("--sqp-reference is only meaningful with --check")
    if a.check:
        if a.lam or a.warm_from:
            raise SystemExit("--check uses a shared shell start; omit --lam/--warm-from")
        a.lmax, a.nrad, a.bands, a.weights, a.rzones = 8, 16, 4, "diag", "cell"
        a.band_edges_deg, a.lam, a.source_lmax, a.start = None, None, 64, "shell"
    # Resolve before logging, exactly as in zone_certify.main. Previously null
    # in the configuration denoted this same default, not a truncated source.
    a.source_lmax = a.source_lmax or max(a.lmax + 32, 64)
    if a.start_backoff is None:
        a.start_backoff = 0.0 if a.warm_from else 1e-3
    if min(a.lmax, a.nrad, a.bands, a.max_iters, a.eig_steps, a.max_backtracks) < 1:
        raise SystemExit("sizes and iteration limits must be positive")
    if not 0 < a.barrier_factor < 1 or min(a.gap_tol, a.center_tol, a.tile_mib) <= 0:
        raise SystemExit("invalid barrier or tile parameters")
    if a.barrier_start is not None and a.barrier_start <= 0:
        raise SystemExit("barrier-start must be positive")
    if not 0 <= a.start_backoff < math.inf or not a.center_tol < a.predictor_tol <= 1:
        raise SystemExit("need finite nonnegative start-backoff and center-tol < predictor-tol <= 1")
    if a.chi.imag <= 0 or any(t < 0 or not math.isfinite(t) for t in a.backoff):
        raise SystemExit("passive chi and finite nonnegative backoffs required")
    nr = a.nrad if a.rzones == "cell" else int(a.rzones)
    if not 1 <= nr <= a.nrad:
        raise SystemExit("rzones must lie between 1 and nrad")
    be = np.radians(a.band_edges_deg) if a.band_edges_deg else np.linspace(0, math.pi, a.bands + 1)
    if len(be) < 2 or abs(be[0]) > 1e-14 or abs(be[-1] - math.pi) > 1e-14 or np.any(np.diff(be) <= 0):
        raise SystemExit("band edges must increase from 0 to 180 degrees")
    B = (len(be) - 1) * len(zc.sz.weight_tensors(a.weights))
    symbol = SymbolConstraint(len(be)-1, nr, a.weights, a.chi, a.symbol_margin)
    parameters = Parameters(len(be) - 1, a.weights, nr, a.pole_iso)
    plan = cost_plan(a.lmax, a.nrad, B, nr, parameters.size, a.tile_mib, a.eig_steps, symbol.sites)
    zc.sz.validate_band_smooth(list(zip(be[:-1], be[1:])), a.band_smooth)
    if a.dry_plan:
        print(json.dumps({**plan, "pole_iso": a.pole_iso, "band_smooth": a.band_smooth}, indent=2))
        return
    if a.symbol_check:
        if not a.lam:
            raise SystemExit("--symbol-check requires --lam; it checks the file unchanged")
        point = load_multiplier(a.lam, symbol.lam_size)
        report = symbol.report(point)
        report["symbol_exact_lift_verified"] = symbol.verify_lift(point,symbol.initialize(point)[symbol.lam_size:])
        print(json.dumps({"case":"symbol_check", "lam":a.lam, **report}, indent=2))
        if not report["symbol_feasible"] or not report["symbol_exact_lift_verified"]:
            raise SystemExit(2)
        return
    if a.backoff_only and not a.lam:
        raise SystemExit("--backoff-only requires --lam")
    directory = Path(a.run_dir or f"runs/{datetime.now(timezone.utc):%Y%m%dT%H%M%S.%fZ}-zone-opt")
    log = Trace(directory)
    log({"case": "configuration", **{k: str(v) if isinstance(v, complex) else v for k, v in vars(a).items()},
         "plan": plan, "numpy": np.__version__})
    if a.check and a.sqp_reference:
        try:
            import clarabel  # The existing SQP implementation requires it.
        except ImportError as exc:
            raise SystemExit("--sqp-reference requires clarabel") from exc
    if a.check:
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
             "predicted_device_GB": plan["predicted_device_GB"],
             "modeled_memory_fits_free": plan["predicted_device_GB"] * 1e9 < free,
             "arithmetic": "native float64/complex128; no mixed precision"})
    start = time.perf_counter()
    inst = zc.build_instance(a.R, a.d, a.chi, a.lmax, a.nrad, be, a.weights, a.rzones,
                             a.source_lmax, stream=True, band_smooth=a.band_smooth)
    source = Source(inst)
    log({"case": "built", "seconds": time.perf_counter() - start,
         "block_sizes": [b["n"] for b in source.blocks]})
    ev = Evaluator(source, ops, a.tile_mib, a.eig_method, a.eig_steps)
    tic = time.perf_counter()
    filename = a.warm_from or a.lam
    lam = load_multiplier(filename, 2 * B * nr) if filename else (shell_start(a, inst) if a.start == "shell" else np.zeros(2 * B * nr))
    log({"case": "initialized", "seconds": time.perf_counter() - tic, "multipliers": lam.size,
         "warm_from": a.warm_from})
    success = True
    if a.check:
        lam, success = check_comparison(a, source, ev, lam, log, directory)
    elif not a.backoff_only:
        lam, result = optimize(lam, ev, a, log, directory)
        success = result["status"] == "converged"
    else:
        if not symbol.report(lam)["symbol_feasible"]:
            raise SystemExit("--backoff-only input fails E34; use --warm-from for restoration/reoptimization")
        if a.pole_iso and not np.array_equal(parameters.expand(parameters.project(lam)), lam):
            raise SystemExit("--backoff-only --pole-iso requires an already tied multiplier; use --warm-from to project and optimize")
        np.save(directory / "lam.npy", lam)
    if a.backoff:
        backoff_scan(lam, ev, a.backoff, a.backoff_units, log, directory, symbol)
    if not success:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
