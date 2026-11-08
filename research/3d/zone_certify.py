"""Verified upper bound for a zone dual point of sphere_zones.py, in bounded floating-point arithmetic.

  zone_certify.py --R 0.3 --lmax 24 --nrad 16 --bands 4 --weights diag --lam LAM.npy [--backoff ...] [--stream]
  zone_certify.py --selftest
  python -I research/3d/zone_certify.py --device gpu --stream --screen --lam LAM.npy --lmax 128 --nrad 32 --rzones 16
  python -I research/3d/zone_certify.py --probe-gpu --lmax 128 --nrad 32
  python -I research/3d/zone_certify.py --selftest-gpu --lmax 128 --nrad 32
  python -I research/3d/zone_certify.py --dry-plan --lmax 128 --nrad 64
  python -I research/3d/zone_certify.py --dry-plan --lmax 24 --nrad 512

The instance is the stored float64 data of the l <= lmax model: per m block U_m, the zone overlaps
O_m, the zone sources c_z (PE_m), the objective vector g_m, and the scalars beta and rho0. At
multipliers lam, the dual is

  D(lam) = 1 + sum_m mult_m r_m^H Q_m^-1 r_m / 4,    valid when every Q_m is positive definite,
  Q_m = beta I - (W1 + W1^H) / 2 - (W2 - W2^H) / 2i,   W_k = L_k U_m,
  r_m = -conj(g_m) / (2 rho0) - (l1 - i l2) PE_m,

with L1, L2 the zone-weighted overlaps of sphere_zones.zones_dual. The stored overlaps need not be
exactly Hermitian. The check proves, for the exact real numbers denoted by the stored floats and
by lam:

  1. lambda_min(Q_m) >= mu_m > 0 on every block. Q_m is assembled in float with an entrywise bound
     on its distance from the exact Q_m. A float Cholesky factor L of Q~ - s I is an untrusted
     witness: L L^H is PSD for any L, so lambda_min(Q~ - s I) >= -||L L^H - (Q~ - s I)||_2, and the
     residual is recomputed with a componentwise rounding bound.
  2. r^H Q^-1 r <= 2 Re(r^H x) - x^H Q x + ||r - Q x||^2 / mu for any vector x (exact identity
     plus s^H Q^-1 s <= ||s||^2 / mu). A float solve gives x; every term carries a rounding bound.

Rounding bounds use gamma_n = n u / (1 - n u), u = 2^-53, valid for any summation order and with
FMA. Complex products are formed from real matrix products so that the real bound applies to each
component. Every computed bound is multiplied by SAFE = 2 to cover rounding in the bound itself;
that covers the bound's own O(n) operations for n u < 2^-20 (asserted). Complex moduli (hypot) are
taken to be within 1 ulp, which the 2u |.| terms cover. The final arithmetic is exact (fractions)
and rounds up; the bound is emitted as a float hex string and as a decimal rounded toward +inf.
The SAFE precondition includes flattened matrix-size reductions in Frobenius norms.

Preconditions, checked before any work and recorded with the result: binary64 round-to-nearest
arithmetic with gradual underflow, in NumPy and in multithreaded BLAS products; finite inputs with
every nonzero real component in [2^-1022, 2^500], so no input is subnormal and no product of two
overflows. Underflow in products is covered by the TINY slack. Overflow gives inf or nan, and any
non-finite intermediate refuses the point.

GPU arithmetic has the same proof, with gamma bounds for each actual inner dimension. CPU
construction, validation, hashing, assembly, eigenvalues, residuals and solves keep their original
arithmetic and summation order: CPU certificates remain bit-identical at a fixed thread count.
GPU assembly checks every off-l-block entry of stored U for exact zero on CPU before transferring
only its diagonal blocks (3 nrad per l, nrad for l=0). L=sum_b kron(O_b,diag(w_b)) is formed one
block column at a time through a cell-diagonal reshaped view. No dense L, |L| or eL is allocated.
For a k-column l block, W=L[:,s:e] U[s:e,s:e] and both magnitude/error products have inner
dimension k: eW uses gamma_{k+2} and gamma_k, including nonzero TINY slack at structural cell
zeros. V=W1-iW2 and its componentwise error are accumulated before tiled Hermitian symmetrization;
the extra addition and symmetrization errors are included. This changes GPU summation order only.

Fraction accumulation and final upward rounding are unchanged. All checked GPU products are
four explicit binary64 cuBLAS DGEMMs per complex product, on a CUBLAS_PEDANTIC_MATH handle;
TF32 and CUDA 13 FP64 emulation are disabled before importing CuPy. Complex GEMM is used only
for untrusted Cholesky witness generation and its arithmetic probe, never for a proof product.
The witness uses panel POTRF, TRSM and ZGEMM in one Fortran-order allocation, with queried panel
workspace capped at 128 MiB. An untrusted inverse subspace iteration supplies the shift estimate;
there is no dense GPU eigensolve. The GPU backoff scale is an untrusted infinity norm, so a given
relative backoff need not denote the same lam as on CPU. Only residual verification accepts Q.
cuSOLVER eigenvalues of the tiny Ritz matrix and triangular solutions are also untrusted.
Ordinary elementwise operations and reductions must use
binary64 round-to-nearest with gradual underflow. CUDA hypot's documented 2-ulp error does not
meet the CPU assumption: GPU bound moduli instead use directed-up double intrinsics in
a * sqrt(1 + (b/a)^2), a = max(|Re|, |Im|). These are upper bounds, so the existing allowances
remain conservative. No fast-math kernels or reduced-precision reductions are used.

The GPU gate checks DGEMM/ZGEMM and elementwise arithmetic, exact identities, underflow of
inputs AND results, reductions and outward moduli. It runs square products at n = 512 and at
the largest and excited production block sizes. Passing probes is necessary, not an exhaustive
proof of the CUDA/library contracts. Versions, math-mode readback and sizes are recorded.
--probe-gpu runs only this gate; --selftest-gpu also runs the analytic/reference tests and a
CPU/GPU lmax=8, nrad=32 comparison. Both are pod jobs, not lightweight local checks.

Only one block is resident on the GPU. Assembly retains V/eV, then overwrites them with Q~/eQ
using pairs of tiles. Verification retains Q~, eQ, and the Cholesky witness L (2.5 complex arrays).
Residual products use two block rows of L: their inner dimension remains n, with gamma_{n+2}
and gamma_n, even though each result is only TILE by TILE. Each shifted H tile is reconstructed;
its diagonal rounding is bounded separately. Squared tile Frobenius bounds are summed exactly
as Fractions and their square root rounded up. quad_upper tiles Qx, |Q| |x| and eQ |x|, retaining
the original n-dependent gammas. Neither phase forms a full |Q|, |L|, L^H, residual or residual
error matrix.

memory_plan includes compact inputs, packing/expression tiles, panel work and an 8 GiB runtime
allowance. The square arithmetic gate is the peak (three complex arrays plus tiles): 38.674 GB
at n=24640, 75.162 GB at n=36864, and 77.003 GB for the latter model's m=0 block, n=37376.
--dry-plan prints every phase without building blocks, probing arithmetic or importing CuPy.
Before any device blocks/probes, free memory must cover the plan; the array pool is capped.
Phase records include its sampled reserved high-water mark. Actual library scratch is version
dependent; CUDA allocation failure refuses the run rather than emitting a certificate.

Near the PSD wall mu is tiny and the residual term ||r - Qx||^2 / mu dominates, so the point is
first moved off the wall along the anchor direction (l2 += t / gamma on the diagonal weights adds
at least t I to every Q_m when Asym G >= 0; validity does not rely on that). --backoff lists the
t values, as multiples of the estimated ||Q_1||; the smallest verified bound is reported.
--screen checks m=1 at every backoff, ranks by its exact Fraction upper bound, then checks all
other m at the best candidate, falling back on refusal. Cached checks are never substituted
across multipliers. Skipped blocks are recorded; a final certificate still requires every m.
Streaming fallback rebuilds/retransfers earlier blocks once per visit and checks their CPU
hashes against the first visit. The canonical instance hash remains in m=0,1,... order.
"""

from __future__ import annotations

import argparse
import decimal
import hashlib
import json
import math
import os
import sys
import time
from contextlib import contextmanager
from fractions import Fraction

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sphere_zones as sz  # noqa: E402

U = 2.0**-53
SAFE = 2.0
TINY = 2.0**-1000          # absolute slack per entry for underflow in products
RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()
TILE = 256
PANEL = 1024
RUNTIME_BYTES = 8 * 1024**3
SMALL_BYTES = 128 * 1024**2


def memory_plan(lmax, nrad, na=12, nr=None):
    """Device bytes, including the arithmetic gate; no block construction or CUDA import.
    Dense units are real binary64 arrays. Certificate phases retain at most Q, eQ, L
    (5 units); the square ZGEMM probe retains A, B, C (6 units). Tile allowances cover
    packing, products, bounds and expression temporaries, including a replacement buffer.
    The runtime allowance is separate from the capped array pool; panel POTRF workspace
    is capped at SMALL_BYTES and included in every phase's small-array allowance.
    """
    nr = nrad if nr is None else nr
    if min(lmax, nrad, na, nr) < 1:
        raise ValueError("positive lmax, nrad, na and nr required")
    plans = []
    for m, n in ((0, (3 * lmax + 1) * nrad), (1, 3 * lmax * nrad)):
        if (n * n + 2) * U * 2.0**20 >= 1:
            raise ValueError("block too large for the SAFE factor")
        k, t = 3 * nrad, min(TILE, n)
        # Compact U blocks, overlaps, PE and vectors. No dense device U.
        inputs = 16 * ((9 * lmax + (m == 0)) * nrad**2 + na * (n // nrad)**2
                       + na * nr * n + 8 * n)
        phases = {
            "assembly": 24 * n*n + 192 * n*k + 64 * k*k + inputs + SMALL_BYTES,
            "symmetrize": 24 * n*n + 256 * t*t + inputs + SMALL_BYTES,
            "cholesky_estimate": 40 * n*n + 64 * n*PANEL + inputs + SMALL_BYTES,
            "residual": 40 * n*n + 128 * n*t + 256 * t*t + inputs + SMALL_BYTES,
            "quad": 40 * n*n + 128 * n*t + inputs + SMALL_BYTES,
            "arithmetic_gate": 48 * n*n + 128 * n*t + SMALL_BYTES,
        }
        budget = max(phases.values())
        plans.append({"m": m, "n": n, "phase_array_bytes": phases,
                      "array_budget_bytes": budget, "planned_peak_bytes": budget + RUNTIME_BYTES})
    budget = max(p["array_budget_bytes"] for p in plans)
    return {"lmax": lmax, "nrad": nrad, "na": na, "nr": nr, "n_max": plans[0]["n"],
            "tile": TILE, "cholesky_panel": PANEL, "blocks": plans,
            "array_budget_bytes": budget, "solver_runtime_allowance_bytes": RUNTIME_BYTES,
            "planned_peak_bytes": budget + RUNTIME_BYTES,
            "planned_peak_GB": (budget + RUNTIME_BYTES) / 1e9,
            "planned_peak_GiB": (budget + RUNTIME_BYTES) / 1024**3}


def check_gpu_memory(ops, plan):
    ops.clear()
    free, total = ops.xp.cuda.runtime.memGetInfo()
    emit({"case": "cert-gpu-memory-plan", **plan, "free_bytes": free, "total_bytes": total})
    if free < plan["planned_peak_bytes"]:
        raise SystemExit("GPU free memory is below the conservative peak plan")
    ops.xp.get_default_memory_pool().set_limit(size=plan["array_budget_bytes"])


def block_slices(blk, nrad):
    """l-block partition, including the scalar analytic test's explicit one-block layout."""
    n = len(blk["U"])
    first = nrad if blk["m"] == 0 else 0
    sizes = blk.get("l_sizes", ([first] if first else []) + [3 * nrad] * ((n - first) // (3 * nrad)))
    if not sizes or min(sizes) <= 0 or sum(sizes) != n or any(k % nrad for k in sizes):
        raise ValueError("U shape does not match the l-block partition")
    edges = np.cumsum([0, *sizes])
    return [(int(s), int(e)) for s, e in zip(edges[:-1], edges[1:])]


def structured_blocks(blk, nrad):
    """Check ALL off-block entries exactly on CPU before discarding them. No dense copy."""
    Um = blk["U"]
    spans = block_slices(blk, nrad)
    for s, e in spans:
        if np.any(Um[s:e, :s]) or np.any(Um[s:e, e:]):
            raise ValueError("U is not block diagonal in l")
    return spans, [Um[s:e, s:e] for s, e in spans]


def check_structure(blk, spans, n):
    """Refuse a block whose stored shapes disagree with the radial grid: the structured
    products must cover every column of the n x n matrix they assemble."""
    O = blk["O"]
    n_blk = blk["n"] if "n" in blk else len(blk["U"])
    if O.ndim != 3 or O.shape[1] != O.shape[2] or n_blk != n:
        raise ValueError(f"block shape {n_blk} disagrees with the radial grid ({n})")
    ends = [0] + [e for _, e in spans]
    if any(s != prev for (s, _), prev in zip(spans, ends[:-1])) or ends[-1] != n:
        raise ValueError("structured spans do not cover the block")


class Arithmetic:
    """Array operations only; all proof formulas below are shared by CPU and GPU."""
    def __init__(self, device="cpu"):
        self.device, self.xp, self.scratch = device, np, {}
        self.pool_peak = 0
        if device == "cpu":
            return
        # Set BEFORE importing/initializing CUDA, including cuSOLVER's private handles.
        settings = {"NVIDIA_TF32_OVERRIDE": "0", "CUBLAS_EMULATE_DOUBLE_PRECISION": "0",
                    "CUBLAS_EMULATE_SINGLE_PRECISION": "0", "CUPY_ACCELERATORS": ""}
        if "cupy" in sys.modules and any(os.environ.get(k) != v for k, v in settings.items()):
            raise RuntimeError("GPU checker needs a fresh process with native FP64 settings")
        os.environ.update(settings)
        import cupy as cp
        import cupyx
        from cupy.cuda import cublas
        from cupyx.scipy.linalg import solve_triangular
        if cp.cuda.runtime.is_hip:
            raise RuntimeError("the GPU proof requires CUDA cuBLAS")
        self.xp, self.cb, self.cx, self.tri = cp, cublas, cupyx, solve_triangular
        self.handle = cp.cuda.device.get_cublas_handle()
        # CuPy 13/14 expose setMathMode but omit this enum. CUDA cublasMath_t ABI:
        # https://docs.nvidia.com/cuda/nvmath-python/latest/bindings/generated/nvmath.bindings.cublas.Math.html
        self.pedantic = getattr(cublas, "CUBLAS_PEDANTIC_MATH", 2)
        cublas.setMathMode(self.handle, self.pedantic)
        cublas.setPointerMode(self.handle, cublas.CUBLAS_POINTER_MODE_HOST)
        self.alpha, self.zero = np.array(1.0), np.array(0.0)
        self.native()
        # CUDA's hypot is only documented to 2 ulp. Monotonic directed operations give a
        # modulus upper bound even for subnormals and extreme exponent differences.
        self.modulus = cp.ElementwiseKernel(
            "float64 x, float64 y", "float64 z", r"""
            double a = fmax(fabs(x), fabs(y)), b = fmin(fabs(x), fabs(y));
            if (!isfinite(x) || !isfinite(y)) z = fabs(x) + fabs(y);
            else if (a == 0.0) z = 0.0;
            else {
                double r = __ddiv_ru(b, a);
                z = __dmul_ru(a, __dsqrt_ru(__dadd_ru(1.0, __dmul_ru(r, r))));
            }
            """, "cert_modulus_up", options=("--ftz=false",))
        # Explicit double reduction, independent of CuPy's optional accelerator dispatch.
        self.squares = cp.ReductionKernel("float64 x", "float64 y", "__dmul_rn(x, x)",
                                          "__dadd_rn(a, b)", "y = a", "0.0", "cert_squares",
                                          reduce_type="double", options=("--ftz=false",))

    def native(self):
        if self.device == "gpu":
            if self.cb.getMathMode(self.handle) != self.pedantic:
                raise ArithmeticError("cuBLAS math mode changed from PEDANTIC")
            if self.cb.getPointerMode(self.handle) != self.cb.CUBLAS_POINTER_MODE_HOST:
                raise ArithmeticError("cuBLAS pointer mode changed")

    def sync(self):
        if self.device == "gpu":
            self.xp.cuda.get_current_stream().synchronize()
            self.pool_peak = max(self.pool_peak, self.xp.get_default_memory_pool().total_bytes())

    def clear(self):
        self.sync()
        self.scratch.clear()
        if self.device == "gpu":
            self.xp.get_default_memory_pool().free_all_blocks()

    def buffer(self, name, shape):
        a = self.scratch.get(name)
        if a is None or a.shape != shape:
            # Do not retain the previous shape while allocating its replacement.
            self.scratch.pop(name, None)
            del a
            a = self.xp.empty(shape, dtype=self.xp.float64)
            self.scratch[name] = a
        return a

    def abs(self, a):
        if self.device == "gpu" and a.dtype.kind == "c":
            return self.modulus(a.real, a.imag)
        return self.xp.abs(a)

    def dot(self, A, B, out=None):
        """Real matrix/vector/dot products. GPU always calls the typed DGEMM API directly."""
        if self.device == "cpu":
            return np.matmul(A, B, out=out)
        self.native()
        if A.dtype != np.float64 or B.dtype != np.float64 or A.ndim not in (1, 2) or B.ndim not in (1, 2):
            raise TypeError("checked DGEMM requires real float64 matrices/vectors")
        avec, bvec = A.ndim == 1, B.ndim == 1
        A = A.reshape(1, -1) if avec else A
        B = B.reshape(-1, 1) if bvec else B
        m, k = A.shape
        kb, n = B.shape
        if k != kb:
            raise ValueError("DGEMM shape mismatch")
        # Strided complex real/imag views and transposes use two reusable packing buffers.
        if not A.flags.c_contiguous:
            a = self.buffer("pack_a", A.shape)
            a[...] = A
            A = a
        if not B.flags.c_contiguous:
            b = self.buffer("pack_b", B.shape)
            b[...] = B
            B = b
        shape = (() if avec and bvec else (n,) if avec else (m,) if bvec else (m, n))
        C = self.xp.empty(shape, dtype=self.xp.float64) if out is None else out
        if C.shape != shape or C.dtype != np.float64 or not C.flags.c_contiguous:
            raise ValueError("DGEMM output must be contiguous float64 with the product shape")
        # Row-major C = A B is column-major C^T = B^T A^T; leading dimensions are n,k,n.
        self.cb.dgemm(self.handle, self.cb.CUBLAS_OP_N, self.cb.CUBLAS_OP_N, n, m, k,
                      self.alpha.ctypes.data, B.data.ptr, n, A.data.ptr, k,
                      self.zero.ctypes.data, C.data.ptr, n)
        return C

    def product(self, A, B):
        """Four real products, with one reusable real result buffer on GPU."""
        if self.device == "cpu":
            return (A.real @ B.real - A.imag @ B.imag) + 1j * (A.real @ B.imag + A.imag @ B.real)
        shape = (A.shape[0], B.shape[1]) if B.ndim == 2 else (A.shape[0],)
        C = self.xp.empty(shape, dtype=self.xp.complex128)
        tmp = self.buffer("product", shape)
        C.real = self.dot(A.real, B.real, out=tmp)
        C.real -= self.dot(A.imag, B.imag, out=tmp)
        C.imag = self.dot(A.real, B.imag, out=tmp)
        C.imag += self.dot(A.imag, B.real, out=tmp)
        return C

    def eigvalsh(self, Q):
        if self.device == "cpu":
            return np.linalg.eigvalsh(Q)
        with self.cx.errstate(linalg="raise"):
            return self.xp.linalg.eigvalsh(Q)

    def cholesky(self, Q, shift=0.0):
        if self.device == "cpu":
            if shift:
                raise ValueError("the CPU witness takes an already shifted matrix")
            return np.linalg.cholesky(Q)
        # Untrusted blocked POTRF/TRSM/ZGEMM witness. Only one full factor allocation,
        # already Fortran ordered for solves. Never ask cuSOLVER for an n-by-n workspace.
        # Typed API signatures: cupy_backends/cuda/libs/{cublas,cusolver}.pxd.
        from cupy_backends.cuda.libs import cusolver
        cp, cb, n = self.xp, self.cb, len(Q)
        self.clear()
        L = cp.array(Q, order="F", copy=True)
        ii = cp.arange(n)
        L[ii, ii] -= shift
        handle = cp.cuda.device.get_cusolver_handle()
        info = cp.empty(1, dtype=cp.int32)
        one = np.array(1.0, dtype=np.complex128)
        minus = np.array(-1.0, dtype=np.complex128)
        for s in range(0, n, PANEL):
            e = min(s + PANEL, n)
            k = e - s
            diag = L[s:e, s:e]
            size = cusolver.zpotrf_bufferSize(handle, cb.CUBLAS_FILL_MODE_LOWER, k, diag.data.ptr, n)
            if size * 16 > SMALL_BYTES:
                raise ArithmeticError("panel POTRF workspace exceeds memory plan")
            work = cp.empty(size, dtype=cp.complex128)
            cusolver.zpotrf(handle, cb.CUBLAS_FILL_MODE_LOWER, k, diag.data.ptr, n,
                           work.data.ptr, size, info.data.ptr)
            self.sync()
            code = int(info[0])
            del work
            if code:
                raise np.linalg.LinAlgError(f"panel POTRF info={code}, offset={s}")
            if e < n:
                panel, tail = L[e:, s:e], L[e:, e:]
                self.native()
                cb.ztrsm(self.handle, cb.CUBLAS_SIDE_RIGHT, cb.CUBLAS_FILL_MODE_LOWER,
                         cb.CUBLAS_OP_C, cb.CUBLAS_DIAG_NON_UNIT, n - e, k,
                         one.ctypes.data, diag.data.ptr, n, panel.data.ptr, n)
                cb.zgemm(self.handle, cb.CUBLAS_OP_N, cb.CUBLAS_OP_C, n - e, n - e, k,
                         minus.ctypes.data, panel.data.ptr, n, panel.data.ptr, n,
                         one.ctypes.data, tail.data.ptr, n)
            # Make the witness literally lower triangular, with only panel-size temporaries.
            L[:s, s:e] = 0
            diag[...] = cp.tril(diag)
        self.sync()
        return L

    def solve(self, L, r):
        if self.device == "cpu":
            return np.linalg.solve(L.conj().T, np.linalg.solve(L, r))
        self.native()
        # Keep a Fortran-order factor across all six triangular solves in quad_upper.
        y = self.tri(L, r, lower=True)
        return self.tri(L, y, lower=True, trans="C")

    def block(self, blk):
        if self.device == "cpu":
            return blk
        n = len(blk["U"])
        nrad, rem = divmod(n, blk["O"].shape[1])
        if rem or not nrad:
            raise ValueError("U and O shapes disagree")
        spans, blocks = structured_blocks(blk, nrad)
        out = {k: self.xp.asarray(v) if isinstance(v, np.ndarray) else v for k, v in blk.items() if k != "U"}
        out.update(n=n, spans=spans, U_blocks=[self.xp.asarray(v) for v in blocks])
        return out


CPU = Arithmetic()


@contextmanager
def phase(ops, times, name):
    ops.sync()
    t = time.perf_counter()
    try:
        yield
    finally:
        ops.sync()
        times[name] += time.perf_counter() - t


def phase_times():
    return dict.fromkeys(("assembly", "eigen_estimate", "cholesky", "residual", "quad"), 0.0)


def _strict(v):
    """Strict-JSON form: non-finite floats become strings."""
    if isinstance(v, float) and not math.isfinite(v):
        return str(v)
    if isinstance(v, dict):
        return {k: _strict(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_strict(x) for x in v]
    return v


def emit(rec):
    line = json.dumps(_strict({"wall_s": round(time.time() - T0, 3), **rec}), allow_nan=False)
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(line + "\n")
    print(line, flush=True)


def gam(n):
    return n * U / (1 - n * U)


def up(x):
    """A float at or above the nonnegative float x, covering one rounding in its computation."""
    return float(x) * (1 + 4 * U) + TINY


def fnorm_up(M, ops=CPU):
    """An upper bound on the Frobenius norm of a nonnegative real array."""
    M = ops.xp.asarray(M, dtype=ops.xp.float64)
    sm = np.sum(M * M) if ops.device == "cpu" else ops.squares(M)
    return up(math.sqrt(up(float(sm) * (1 + gam(M.size + 2))))) * (1 + 4 * U)


def decimal_up(x):
    """A 17-significant-digit decimal string at or above the float x."""
    with decimal.localcontext() as ctx:
        ctx.prec, ctx.rounding = 17, decimal.ROUND_CEILING
        return str(+decimal.Decimal(x))


def check_environment():
    """Probe the arithmetic the proof assumes. Returns a record; raises on a failed probe."""
    one = np.float64(1.0)
    probes = {
        "round_to_nearest": bool(one + U == one and one + U * (1 + 2 * U) > one and -one - U == -one),
        "gradual_underflow_numpy": bool(np.float64(2.0**-1060) * np.float64(2.0**60) == 2.0**-1000),
    }
    n = 512
    S = np.full((n, n), 2.0**-1070)
    P = S @ np.eye(n)
    probes["gradual_underflow_blas"] = bool(np.all(P == S))
    Cx = (S + 1j * S) @ np.eye(n)
    probes["gradual_underflow_blas_complex"] = bool(np.all(Cx.real == S) and np.all(Cx.imag == S))
    R = np.random.default_rng(0).standard_normal((n, n))
    exact = R @ np.eye(n)
    probes["blas_identity_exact"] = bool(np.all(exact == R))
    try:
        cfg = np.show_config(mode="dicts")
        blas = cfg.get("Build Dependencies", {}).get("blas", {})
        blas = {k: blas.get(k) for k in ("name", "version", "openblas configuration")}
    except Exception as e:  # older NumPy
        blas = {"error": repr(e)}
    rec = {"numpy": np.__version__, "blas": blas, "dtype": "float64/complex128", **probes}
    bad = [k for k, v in probes.items() if not v]
    if bad:
        raise SystemExit(f"unsupported arithmetic environment: {bad}")
    return rec


def probe_dgemm_wide(ops, n, samples=48, seed=23):
    """DGEMM against the gamma bound on entries whose exponents spread over 2^+-250 within every row:
    a fixed-point or sliced FP64 emulation that matches identity products fails here. Checks an
    n x n x n product, a matrix-vector product and a dot product at sampled entries, in Fractions."""
    cp = ops.xp
    rng = np.random.default_rng(seed)

    def wide(shape):
        return np.ldexp(rng.uniform(-1, 1, shape), rng.integers(-250, 251, shape))

    def ok(Ah, Bh, Ch, ij):
        g = Fraction(gam(n + 2))
        for i, j in ij:
            a, b = Ah[i], Bh[:, j]
            exact = sum(Fraction(float(x)) * Fraction(float(y)) for x, y in zip(a, b))
            mag = sum(abs(Fraction(float(x)) * Fraction(float(y))) for x, y in zip(a, b))
            if abs(Fraction(float(Ch[i, j])) - exact) > g * mag + Fraction(TINY):
                return False
        return True

    Ah, Bh = wide((n, n)), wide((n, n))
    C = cp.asnumpy(ops.dot(cp.asarray(Ah), cp.asarray(Bh)))
    ij = list(zip(rng.integers(0, n, samples), rng.integers(0, n, samples)))
    out = {"dgemm_wide_gamma": ok(Ah, Bh, C, ij)}
    v = wide((n, 1))
    y = cp.asnumpy(ops.dot(cp.asarray(Ah), cp.asarray(v[:, 0])))[:, None]
    out["dgemv_wide_gamma"] = ok(Ah, v, y, [(i, 0) for i in rng.integers(0, n, samples)])
    s = float(ops.dot(cp.asarray(Ah[0]), cp.asarray(v[:, 0])))
    out["ddot_wide_gamma"] = ok(Ah[:1], v, np.array([[s]]), [(0, 0)])
    return out


def check_environment_gpu(ops, sizes):
    """Pod-only arithmetic gate, using the actual DGEMM wrapper at production square sizes.
    ZGEMM is probed too, although the proof never uses it. A failing probe is fatal."""
    cp, cb = ops.xp, ops.cb
    sizes = sorted(set([512, *map(int, sizes)]))
    if sizes[0] < 1:
        raise ValueError("probe sizes must be positive")
    x = cp.asarray([1.0, 1.0, -1.0, -1.0])
    y = cp.asarray([U, U * (1 + 2 * U), -U, -U * (1 + 2 * U)])
    expected = cp.asarray([1.0, math.nextafter(1.0, math.inf), -1.0, math.nextafter(-1.0, -math.inf)])
    probes = {"elementwise_round_to_nearest": bool(cp.all(x + y == expected)),
              "elementwise_subnormal_input": bool(cp.all(cp.asarray([2.0**-1070]) * 2.0**60 == 2.0**-1010)),
              "elementwise_subnormal_output": bool(cp.all(cp.asarray([2.0**-1022]) * 0.5 == 2.0**-1023))}
    # Exact CPU Fraction comparisons check the outward kernel, including exponent extremes.
    rng = np.random.default_rng(19)
    xy = np.ldexp(rng.uniform(-1, 1, (128, 2)), rng.integers(-1000, 501, (128, 2)))
    xy = np.vstack([xy, [[0, 0], [2.0**-1074, 2.0**-1074], [2.0**-1022, 2.0**-1074],
                         [2.0**500, 2.0**-1022], [3, 4]]])
    ab = cp.asnumpy(ops.modulus(cp.asarray(xy[:, 0]), cp.asarray(xy[:, 1])))
    probes["modulus_outward"] = all(Fraction(float(z))**2 >= Fraction(float(a))**2 + Fraction(float(b))**2
                                    for (a, b), z in zip(xy, ab))
    probes["modulus_tight"] = bool(np.all(ab <= np.hypot(xy[:, 0], xy[:, 1]) * (1 + 8 * U) + 2.0**-1073))
    del x, y, expected
    for n in sizes:
        t = time.perf_counter()
        checks = {}
        for complex_product in (False, True):
            tag = "zgemm" if complex_product else "dgemm"
            dtype = cp.complex128 if complex_product else cp.float64
            A = cp.empty((n, n), dtype=dtype)
            B = cp.eye(n, dtype=dtype)
            C = cp.empty_like(A)
            idx = cp.arange(n, dtype=cp.uint64)
            # Full binary64 mantissas. Tile initialization and comparisons so only the
            # three square probe operands survive, even at n=37376.
            for s in range(0, n, TILE):
                bits = (idx[s:s + TILE, None] * cp.uint64(6364136223846793005)
                        + idx[None, :] * cp.uint64(1442695040888963407))
                A.real[s:s + TILE] = 1.0 + (bits & cp.uint64(2**52 - 1)).astype(cp.float64) * 2.0**-52
            del bits, idx
            A.real[::4] = 2.0**-1070
            A.real[1::4] = 2.0**-1022
            A.real[2::4] *= -1
            if complex_product:
                for s in range(0, n, TILE):
                    A.imag[s:s + TILE] = -A.real[s:s + TILE]
                alpha, zero = np.array(1.0, dtype=np.complex128), np.array(0.0, dtype=np.complex128)

                def gemm():
                    ops.native()
                    cb.zgemm(ops.handle, cb.CUBLAS_OP_N, cb.CUBLAS_OP_N, n, n, n,
                              alpha.ctypes.data, B.data.ptr, n, A.data.ptr, n,
                              zero.ctypes.data, C.data.ptr, n)
            else:
                def gemm():
                    ops.dot(A, B, out=C)

            gemm()
            checks[tag + "_identity_and_subnormal_input"] = all(
                bool(cp.all(C[s:s + TILE] == A[s:s + TILE])) for s in range(0, n, TILE))
            if complex_product:
                packed = ops.dot(A.real[:TILE].T, B.real[:TILE, :TILE])
                checks["dgemm_packed_transpose_identity"] = bool(cp.all(packed == A.real[:TILE].T))
                del packed
                ops.clear()
            A.fill(2.0**-1022 * (1 + 1j) if complex_product else 2.0**-1022)
            B *= 0.5
            gemm()
            checks[tag + "_subnormal_output"] = all(
                bool(cp.all(C[s:s + TILE] == A[s:s + TILE] * 0.5)) for s in range(0, n, TILE))
            A.fill(0)
            B.fill(0)
            vals = cp.asarray([1.0, 1.0, -1.0, -1.0])
            incs = cp.asarray([U, U * (1 + 2 * U), -U, -U * (1 + 2 * U)])
            rows = cp.arange(n) % 4
            A[:, 0], A[:, 1] = vals[rows], incs[rows]
            if complex_product:
                A.imag[:, 0], A.imag[:, 1] = vals[rows], incs[rows]
            B[:2, :] = 1
            gemm()
            expect = cp.asarray([1.0, math.nextafter(1.0, math.inf), -1.0, math.nextafter(-1.0, -math.inf)])[rows, None]
            checks[tag + "_round_to_nearest"] = all(
                bool(cp.all(C.real[s:s + TILE] == expect[s:s + TILE])) for s in range(0, n, TILE))
            if complex_product:
                checks[tag + "_round_to_nearest"] &= all(
                    bool(cp.all(C.imag[s:s + TILE] == expect[s:s + TILE])) for s in range(0, n, TILE))
            del A, B, C, vals, incs, rows, expect
            ops.clear()
        checks.update(probe_dgemm_wide(ops, n))
        ops.clear()
        R = cp.empty((n, n), dtype=cp.float64)
        R.fill(1)
        checks["reduction_exact"] = float(ops.squares(R)) == float(n * n)
        R.fill(2.0**-530)
        checks["reduction_subnormal_products"] = float(ops.squares(R)) == math.ldexp(float(n * n), -1060)
        ops.sync()
        rec = {"case": "cert-gpu-probe", "n": n, **checks, "seconds": time.perf_counter() - t}
        emit(rec)
        probes.update({f"n{n}_{k}": v for k, v in checks.items()})
        del R
        ops.clear()
    ops.native()
    props = cp.cuda.runtime.getDeviceProperties(cp.cuda.Device().id)
    name = props["name"]
    rec = {"device": "gpu", "gpu_name": name.decode() if isinstance(name, bytes) else name,
           "compute_capability": [props["major"], props["minor"]],
           "cupy": cp.__version__, "cuda_runtime": cp.cuda.runtime.runtimeGetVersion(),
           "cuda_driver": cp.cuda.runtime.driverGetVersion(), "cublas": cb.getVersion(ops.handle),
           "math_mode": cb.getMathMode(ops.handle), "math_mode_name": "CUBLAS_PEDANTIC_MATH",
           "checked_product": "cublasDgemm; four real products per complex product",
           "modulus": "directed-up FP64 intrinsics", "probe_sizes": sizes,
           "environment": {k: os.environ[k] for k in ("NVIDIA_TF32_OVERRIDE", "CUBLAS_EMULATE_DOUBLE_PRECISION",
                                                        "CUBLAS_EMULATE_SINGLE_PRECISION", "CUPY_ACCELERATORS")},
           "probes": probes, "ok": all(probes.values())}
    emit({"case": "cert-environment-gpu", **rec})
    if not rec["ok"]:
        raise SystemExit(f"unsupported GPU arithmetic environment: {[k for k, v in probes.items() if not v]}")
    return rec


def _range_ok(a):
    a = np.asarray(a)
    parts = [a.real, a.imag] if np.iscomplexobj(a) else [a]
    for p in parts:
        if not np.all(np.isfinite(p)):
            return False
        nz = np.abs(p[p != 0])
        if nz.size and (nz.min() < 2.0**-1022 or nz.max() > 2.0**500):
            return False
    return True


def validate_instance(inst, lam):
    """Reasons the instance or multipliers fall outside the proof's preconditions (empty if none)."""
    why = []
    Z = inst["na"] * inst["nr"]
    if lam.shape != (2 * Z,) or lam.dtype != np.float64:
        why.append(f"lam must be float64 of length {2 * Z}")
    elif not _range_ok(lam):
        why.append("lam out of range")
    for k in ("beta", "rho0", "gamma"):
        if not _range_ok(np.float64(inst[k])):
            why.append(f"{k} out of range")
    if not inst["rho0"] > 0:
        why.append("rho0 must be positive")
    ms = inst["ms"] if "ms" in inst else [b["m"] for b in inst["blocks"]]
    if ms != list(range(len(ms))):
        why.append("blocks must be m = 0, 1, ..., lmax")
    for b in inst.get("blocks", []):
        why += validate_block(b, Z)
    return why


def validate_block(b, Z):
    why = []
    if b["mult"] not in (0, 2) or (b["mult"] == 2) != (b["m"] == 1):
        why.append(f"m={b['m']}: only m = 1 is excited, with multiplicity 2")
    if b["mult"] and (b["PE"] is None or b["PE"].shape != (Z, len(b["U"]))):
        why.append(f"m={b['m']}: source shape")
    if not b["mult"] and b["PE"] is not None:
        why.append(f"m={b['m']}: unexcited block carries a source")
    for k in ("U", "O", "g", "PE"):
        if b[k] is not None and not _range_ok(b[k]):
            why.append(f"m={b['m']}: {k} out of range")
    if (len(b["U"])**2 + 2) * U * 2.0**20 >= 1:
        why.append(f"m={b['m']}: block too large for the SAFE factor")
    return why


def cmatmul(A, B, ops=CPU):
    """(A B, |A| |B|) with the product from four real products; the second is a nonnegative bound."""
    return ops.product(A, B), ops.dot(ops.abs(A), ops.abs(B))


# ---------------------------------------------------------------------------------------------
# Instance


def build_instance(R, d, chi, lmax, nrad, be, weights, rzones, lsrc, orient="tangential", objective="radiative",
                   stream=False, band_smooth=0.0):
    """The stored data of sphere_zones.main for these settings, as plain arrays. With stream, the
    blocks are left out and inst["block"](m) builds one on demand."""
    edges = np.linspace(0.0, R, nrad + 1)
    bands = list(zip(be[:-1], be[1:]))
    sz.validate_band_smooth(bands, band_smooth)
    nb = len(bands)
    rz = np.arange(nrad) if rzones == "cell" else (np.arange(nrad) * int(rzones)) // nrad

    def block(m):
        Um, E, g, mult = sz.block(m, lmax, edges, R, d, chi, orient)
        O = np.stack(sz.overlaps_tensor(m, lmax, bands, weights, band_smooth=band_smooth)[1])
        PE = None
        if mult:
            PE = sz.zone_sources(sz.overlaps_rect(m, lmax, lsrc, bands, weights, band_smooth=band_smooth),
                                 sz.source_vec(m, lsrc, edges, R, d, orient), rz)
        fl = sz.sb._flush
        return {"m": m, "U": fl(Um), "O": fl(O), "g": fl(g), "mult": mult, "PE": None if PE is None else fl(PE)}

    nr = int(rz.max()) + 1
    chi = complex(chi)
    gm = chi.imag / abs(chi) ** 2
    beta = sz.K * gm / (2 * sz.RHO0) if objective == "radiative" else 0.0
    nw = len(sz.weight_tensors(weights))
    on = np.array([float(np.allclose(A, np.diag(np.diag(A).real))) for A in sz.weight_tensors(weights)])
    inst = {"beta": beta, "rho0": sz.RHO0, "gamma": gm, "rz": rz, "nr": nr, "na": nb * nw,
            "diag_on": np.tile(on, nb), "ms": list(range(lmax + 1))}
    if stream:
        inst["block"] = block
    else:
        inst["blocks"] = [block(m) for m in inst["ms"]]
    return inst


def hash_block(h, b):
    for k in ("U", "O", "g", "PE"):
        if b[k] is not None:
            h.update(np.ascontiguousarray(b[k]).tobytes())
    h.update(str(b["mult"]).encode())


def hash_tail(h, inst):
    for k in ("beta", "rho0"):
        h.update(np.float64(inst[k]).tobytes())
    h.update(np.asarray(inst["rz"]).tobytes())
    return h.hexdigest()


def instance_sha(inst):
    h = hashlib.sha256()
    for b in inst["blocks"]:
        hash_block(h, b)
    return hash_tail(h, inst)


# ---------------------------------------------------------------------------------------------
# Verified pieces


def structured_products(blk, coef, rz, nr, ops=CPU):
    """Yield (s,e,W[:,s:e],eW[:,s:e]); no full L, |L|, eL, W or eW.
    Check the exact l-block zeros before using U. For k=e-s, every real product in
    L[:,s:e] U[s:e,s:e], |L[:,s:e]| |U[s:e,s:e]| and eL |U| has inner dimension k.
    Hence gamma_{k+2}, gamma_k replace gamma_{N+2}, gamma_N of dense assembly.
    eL retains TINY even at structural cell zeros; it is not silently dropped.
    CPU use is for small proof tests; production CPU assemble keeps its old arithmetic.
    """
    xp, O, nrad = ops.xp, blk["O"], len(rz)
    na, A = O.shape[:2]
    n = A * nrad
    if "U_blocks" in blk:
        spans, blocks = blk["spans"], blk["U_blocks"]
    else:
        spans, blocks = structured_blocks(blk, nrad)
    check_structure(blk, spans, n)
    onehot = np.stack([rz == k for k in range(nr)]).astype(float)
    assert np.all(onehot.sum(axis=0) == 1), "radial zones must partition the cells"
    wcell = ops.dot(xp.asarray(coef).reshape(na, nr), xp.asarray(onehot))
    idx = xp.arange(nrad)
    for (s, e), Um in zip(spans, blocks):
        k, C = e - s, (e - s) // nrad
        Lc = xp.zeros((n, k), dtype=xp.complex128)
        aL = xp.zeros((n, k), dtype=xp.float64)
        # Compact cell diagonals, accumulated in the same b order as the dense formula.
        T = xp.zeros((nrad, A, C), dtype=xp.complex128)
        aT = xp.zeros((nrad, A, C), dtype=xp.float64)
        for b in range(na):
            ob = O[b, :, s // nrad:e // nrad]
            T += ob[None, :, :] * wcell[b, :, None, None]
            aT += ops.abs(ob)[None, :, :] * xp.abs(wcell[b, :, None, None])
        Lc.reshape(A, nrad, C, nrad)[:, idx, :, idx] = T
        aL.reshape(A, nrad, C, nrad)[:, idx, :, idx] = aT
        del T, aT
        eL = SAFE * (2 * gam(na + 2) * aL + TINY)
        del aL
        W, aW = cmatmul(Lc, Um, ops)
        del Lc
        eW = SAFE * (2 * gam(k + 2) * aW * (1 + gam(k))
                     + ops.dot(eL, ops.abs(Um)) * (1 + gam(k)) + TINY)
        del eL, aW
        yield s, e, W, eW
        del W, eW


def assemble_structured(blk, l1, l2, beta, rz, nr, ops=CPU):
    """GPU assembly, also callable on tiny CPU fixtures. Store V=W1-iW2 and its bound,
    then overwrite with Q=beta I-(V+V^H)/2 and eQ using disjoint pairs of tiles.
    Each V addition has modulus error <=2u|V~|; the symmetrization/diagonal addition
    has error <=4u ( (|V_ij|+|V_ji|)/2 + |beta| delta_ij ), with SAFE and TINY.
    """
    xp, n = ops.xp, blk["O"].shape[1] * len(rz)
    V = xp.empty((n, n), dtype=xp.complex128)
    E = xp.empty((n, n), dtype=xp.float64)
    for part, coef in enumerate((l1, l2)):
        for s, e, W, eW in structured_products(blk, coef, rz, nr, ops):
            if part == 0:
                V[:, s:e], E[:, s:e] = W, eW
            else:
                V.real[:, s:e] += W.imag
                V.imag[:, s:e] -= W.real
                E[:, s:e] = SAFE * (E[:, s:e] + eW + 2 * U * ops.abs(V[:, s:e]) + TINY)
            del W, eW
        ops.clear()
    for s in range(0, n, TILE):
        i = slice(s, min(s + TILE, n))
        for t in range(0, s + 1, TILE):
            j = slice(t, min(t + TILE, n))
            a, b = V[i, j].copy(), V[j, i].conj().T.copy()
            q = -0.5 * (a + b)
            mag = 0.5 * (ops.abs(a) + ops.abs(b))
            if s == t:
                ii = xp.arange(len(q))
                q[ii, ii] += beta
                mag[ii, ii] += abs(beta)
            eq = SAFE * (0.5 * (E[i, j] + E[j, i].T) + 4 * U * mag + TINY)
            V[i, j], E[i, j] = q, eq
            if s != t:
                V[j, i], E[j, i] = q.conj().T, eq.T
    ops.clear()
    return V, E


def assemble(blk, l1, l2, beta, rz, nr, ops=CPU):
    """(Q~, eQ): Q~ exactly Hermitian, |Q~ - Q| <= eQ entrywise (modulus).
    GPU uses l-block products and gamma for their actual inner dimension; CPU retains
    the original dense expression and summation order for bit-identical regressions.
    """
    if ops.device == "gpu":
        return assemble_structured(blk, l1, l2, beta, rz, nr, ops)
    xp = ops.xp
    O, Um = blk["O"], blk["U"]
    na, A = O.shape[0], O.shape[1]
    nrad = len(rz)
    N = A * nrad
    onehot = np.stack([rz == k for k in range(nr)]).astype(float)
    assert np.all(onehot.sum(axis=0) == 1), "radial zones must partition the cells"
    onehot = xp.asarray(onehot)
    l1, l2 = xp.asarray(l1), xp.asarray(l2)
    absU = ops.abs(Um)
    parts = []
    Lm = xp.zeros((N, N), dtype=xp.complex128)
    aL = xp.zeros((N, N))
    for coef in (l1.reshape(na, nr), l2.reshape(na, nr)):
        # wcell picks one coefficient per cell (onehot is a partition), so it is exact.
        wcell = ops.dot(coef, onehot)                                         # (na, nrad)
        Lm.fill(0)
        aL.fill(0)
        for b in range(na):
            # Same entrywise products/addition order as the dense Kronecker expression,
            # without allocating a full n-by-n Kronecker temporary for each zone.
            ab = ops.abs(O[b])
            for cell in range(nrad):
                Lm[cell::nrad, cell::nrad] += O[b] * wcell[b, cell]
                aL[cell::nrad, cell::nrad] += ab * xp.abs(wcell[b, cell])
        eL = SAFE * (2 * gam(na + 2) * aL + TINY)                              # |Lm~ - Lm|
        W, aW = cmatmul(Lm, Um, ops)
        # |W~ - Lm U| <= sqrt2 gamma_{N+1} |Lm~||U| + eL |U|, and |Lm~| <= aL (1 + 2 gamma).
        eW = SAFE * (2 * gam(N + 2) * aW * (1 + gam(N)) + ops.dot(eL, absU) * (1 + gam(N)) + TINY)
        parts.append((W, eW))
        del eL, aW
    del Lm, aL, absU
    (W1, e1), (W2, e2) = parts
    A1, B1, A2, B2 = W1.real, W1.imag, W2.real, W2.imag
    n = len(Um)
    Qr = beta * xp.eye(n) - 0.5 * (A1 + A1.T) - 0.5 * (B2 + B2.T)
    Qi = -0.5 * (B1 - B1.T) + 0.5 * (A2 - A2.T)
    rnd = 4 * U * (abs(beta) * xp.eye(n) + 0.5 * (xp.abs(A1) + xp.abs(A1.T) + xp.abs(B2) + xp.abs(B2.T))
                   + 0.5 * (xp.abs(B1) + xp.abs(B1.T) + xp.abs(A2) + xp.abs(A2.T)))
    eQ = SAFE * (0.5 * (e1 + e1.T) + 0.5 * (e2 + e2.T) + rnd + TINY)
    Q = xp.empty((n, n), dtype=xp.complex128)
    Q.real, Q.imag = Qr, Qi
    return Q, eQ


def lambda_min_lower(Q, eQ, shift_frac=0.5, witness_noise=0.0, ops=CPU, times=None):
    """(mu, info): a proven lower bound on lambda_min of the exact Q, given |Q~ - Q| <= eQ.
    witness_noise > 0 corrupts the Cholesky witness (self-test only)."""
    if ops.device == "gpu":
        return lambda_min_lower_tiled(Q, eQ, shift_frac, witness_noise, ops, times)
    xp = ops.xp
    times = phase_times() if times is None else times
    n = len(Q)
    with phase(ops, times, "eigen_estimate"):
        ev = ops.eigvalsh(Q)
        est, scale = float(ev[0]), float(xp.abs(ev).max())
    with phase(ops, times, "residual"):
        eq_norm = fnorm_up(eQ, ops)
    if not all(math.isfinite(v) for v in (est, scale, eq_norm)):
        return -math.inf, {"estimate": est, "scale": scale, "status": "non-finite eigen estimate or assembly norm"}
    best, seen, attempts = None, set(), 0
    for frac in (shift_frac, 0.9, 0.99, 0.0, -1.0):
        s = frac * est if est > 0 else est - abs(est) - 1e-14 * scale
        if s in seen:
            continue
        seen.add(s)
        attempts += 1
        with phase(ops, times, "cholesky"):
            H = Q.copy()
            ii = xp.arange(n)
            H[ii, ii] -= s
            try:
                L = ops.cholesky(H)
            except np.linalg.LinAlgError:
                del H
                continue
            if witness_noise:
                L *= 1 + witness_noise * xp.asarray(np.random.default_rng(7).standard_normal(L.shape))
            finite = bool(xp.all(xp.isfinite(L)))
        if not finite:
            del H, L
            continue
        with phase(ops, times, "residual"):
            LL, aLL = cmatmul(L, L.conj().T, ops)
            del L
            # Reuse LL for D, without retaining another complex n-by-n matrix.
            LL -= H
            D = LL
            aD = ops.abs(D)
            # |fl(L L^H) - L L^H| <= sqrt2 gamma_{n+1} |L||L|^T; the subtraction adds u |D~| per part.
            eD = 2 * gam(n + 2) * aLL * (1 + gam(n)) + 2 * U * aD + TINY
            dnorm = fnorm_up(aD + SAFE * eD, ops)
            # H = fl(Q~ - s I) differs from Q~ - s I by at most u |h_ii| on the diagonal.
            shift_err = up(SAFE * U * float(ops.abs(xp.diag(H)).max()))
            del H, LL, D, aD, aLL, eD
        if not all(math.isfinite(v) for v in (s, dnorm, eq_norm, shift_err)):
            continue
        mu = float(Fraction(s) - Fraction(dnorm) - Fraction(eq_norm) - Fraction(shift_err))
        mu = math.nextafter(mu, -math.inf)
        if best is None or mu > best[0]:
            best = (mu, {"estimate": est, "scale": scale, "shift": s, "residual_norm": dnorm,
                         "assembly_norm": eq_norm, "relative_estimate": est / scale if scale else 0.0})
        if mu > 0:
            break
    if best is None:
        return -math.inf, {"estimate": est, "scale": scale, "status": "no Cholesky witness", "attempts": attempts}
    best[1]["attempts"] = attempts
    return best


def tiled_product(A, x, ops=CPU):
    """Checked matrix-vector/thin-matrix product without a full-size packing buffer."""
    xp = ops.xp
    y = xp.empty((len(A), *x.shape[1:]), dtype=xp.complex128)
    for s in range(0, len(A), TILE):
        y[s:s + TILE] = ops.product(A[s:s + TILE], x)
    return y


def matrix_scale(Q, ops=CPU):
    """Untrusted infinity-norm scale, tiled to avoid a dense |Q|."""
    return max(float(ops.abs(Q[s:s + TILE]).sum(axis=1).max()) for s in range(0, len(Q), TILE))


def minimum_estimate(Q, scale, ops=CPU):
    """Untrusted inverse subspace iteration. Neither convergence nor an accurate factor is
    assumed by the certificate; only the subsequently bounded residual can accept a shift.
    A failed unshifted factor gives a negative fallback estimate, never a dense eigensolve.
    """
    xp, n = ops.xp, len(Q)
    try:
        L = ops.cholesky(Q)
    except np.linalg.LinAlgError:
        return -1e-14 * scale
    X = xp.asarray(np.random.default_rng(5).standard_normal((n, min(8, n))) + 0j)

    def orthonormalize(X):
        if ops.device == "cpu":
            return xp.linalg.qr(X)[0]
        # Two Cholesky-QR passes through the k x k Gram on the host: cuSOLVER's QR asks for a
        # workspace far larger than X. The estimate is untrusted, so the method is free.
        for _ in range(2):
            G = (X.conj().T @ X).get()
            R = np.linalg.cholesky((G + G.conj().T) / 2).conj().T
            X = X @ xp.asarray(np.linalg.inv(R))
        return X

    for _ in range(60):
        X = orthonormalize(ops.solve(L, X))
    del L
    ops.clear()
    Y = tiled_product(Q, X, ops)
    T = ops.product(X.conj().T, Y)
    est = float(ops.eigvalsh((T + T.conj().T) * 0.5)[0])
    del X, Y, T
    ops.clear()
    return est


def residual_norm_tiled(Q, L, shift, ops=CPU):
    """||LL^H-fl(Q~-shift I)||_F upper bound, from t-by-t residual tiles.
    Products of block rows of L have inner dimension n, NOT t: retain gamma_{n+2}
    and gamma_n. Reconstruct each shifted diagonal with the same subtraction as POTRF.
    Sum squared tile-norm upper bounds as exact Fractions, then round the root upward.
    No dense conjugate of L, |L|, residual, or componentwise residual bound is formed.
    """
    xp, n = ops.xp, len(Q)
    squared = Fraction(0)
    for s in range(0, n, TILE):
        i = slice(s, min(s + TILE, n))
        for t in range(0, n, TILE):
            j = slice(t, min(t + TILE, n))
            B = L[j].conj().T
            D, aLL = cmatmul(L[i], B, ops)
            del B
            H = Q[i, j].copy()
            if s == t:
                ii = xp.arange(len(H))
                H[ii, ii] -= shift
            D -= H
            aD = ops.abs(D)
            eD = 2 * gam(n + 2) * aLL * (1 + gam(n)) + 2 * U * aD + TINY
            norm = fnorm_up(aD + SAFE * eD, ops)
            if not math.isfinite(norm):
                return math.inf
            squared += Fraction(norm)**2
            del H, D, aLL, aD, eD
    ops.clear()
    return up(math.sqrt(up(float(squared))))


def lambda_min_lower_tiled(Q, eQ, shift_frac=0.5, witness_noise=0.0, ops=CPU, times=None):
    """Same shifted-witness proof as lambda_min_lower, with bounded GPU storage."""
    xp, n = ops.xp, len(Q)
    times = phase_times() if times is None else times
    with phase(ops, times, "eigen_estimate"):
        scale = matrix_scale(Q, ops)
        est = minimum_estimate(Q, scale, ops)
    with phase(ops, times, "residual"):
        eq_norm = fnorm_up(eQ, ops)
    if not all(math.isfinite(v) for v in (est, scale, eq_norm)):
        return -math.inf, {"estimate": est, "scale": scale, "status": "non-finite eigen estimate or assembly norm"}
    best, seen, attempts = None, set(), 0
    # Smaller positive shifts can rescue an overestimated minimum; no heuristic accepts Q.
    for frac in (shift_frac, 0.25, 0.125, 0.9, 0.99, 0.0, -1.0):
        s = frac * est if est > 0 else est - abs(est) - 1e-14 * scale
        if s in seen:
            continue
        seen.add(s)
        attempts += 1
        with phase(ops, times, "cholesky"):
            try:
                L = ops.cholesky(Q, shift=s)
            except np.linalg.LinAlgError:
                continue
            if witness_noise:
                rng = np.random.default_rng(7)
                for i in range(0, n, TILE):
                    L[i:i + TILE] *= 1 + witness_noise * xp.asarray(rng.standard_normal(L[i:i + TILE].shape))
            finite = all(bool(xp.all(xp.isfinite(L[i:i + TILE]))) for i in range(0, n, TILE))
        if not finite:
            del L
            continue
        with phase(ops, times, "residual"):
            dnorm = residual_norm_tiled(Q, L, s, ops)
            shift_err = up(SAFE * U * float(ops.abs(xp.diag(Q) - s).max()))
            del L
            ops.clear()
        if not all(math.isfinite(v) for v in (s, dnorm, eq_norm, shift_err)):
            continue
        mu = math.nextafter(float(Fraction(s) - Fraction(dnorm) - Fraction(eq_norm) - Fraction(shift_err)), -math.inf)
        if best is None or mu > best[0]:
            best = (mu, {"estimate": est, "scale": scale, "shift": s, "residual_norm": dnorm,
                         "assembly_norm": eq_norm, "relative_estimate": est / scale if scale else 0.0,
                         "estimate_method": "inverse subspace iteration", "scale_method": "infinity norm"})
        if mu > 0:
            break
    if best is None:
        return -math.inf, {"estimate": est, "scale": scale, "status": "no Cholesky witness", "attempts": attempts}
    best[1]["attempts"] = attempts
    return best


def rhs(blk, l1, l2, rho0, ops=CPU):
    """(r~, er): |r~ - r| <= er entrywise (modulus)."""
    xp = ops.xp
    l1, l2 = xp.asarray(l1), xp.asarray(l2)
    PE, g = blk["PE"], blk["g"]
    Z = PE.shape[0]
    # Real divisions by 2 rho0 (exact doubling of a validated rho0): one rounding per component.
    a = (-g.real / (2 * rho0)) + 1j * (g.imag / (2 * rho0))
    re = ops.dot(l1, PE.real) + ops.dot(l2, PE.imag)
    im = ops.dot(l1, PE.imag) - ops.dot(l2, PE.real)
    r = a - (re + 1j * im)
    aPE = ops.dot(xp.abs(l1) + xp.abs(l2), ops.abs(PE))
    er = SAFE * (2 * gam(Z + 2) * aPE * (1 + gam(Z)) + 2 * U * ops.abs(a) + 4 * U * ops.abs(r) + TINY)
    return r, er


def quad_upper(Q, eQ, r, er, mu, x=None, ops=CPU):
    """A proven upper bound on r^H Q^-1 r for the exact Q, r, with lambda_min(Q) >= mu > 0. Any x
    gives a valid bound; the default is a refined float solve."""
    n = len(Q)
    if not math.isfinite(mu) or mu <= 0:
        raise ArithmeticError("quadratic bound needs a positive finite mu")
    if x is None:
        L = ops.xp.asfortranarray(ops.cholesky(Q))
        x = ops.solve(L, r)
        for _ in range(2):
            x = x + ops.solve(L, r - (Q @ x if ops.device == "cpu" else tiled_product(Q, x, ops)))
        del L
    ax = ops.abs(x)
    # y~ = fl(Q~ x); |y~ - Q x| <= ey.
    if ops.device == "cpu":
        aQ = ops.abs(Q)
        y = ops.product(Q, x)
        ey = SAFE * (2 * gam(2 * n + 2) * ops.dot(aQ, ax) * (1 + gam(n)) + ops.dot(eQ, ax) * (1 + gam(n)) + TINY)
        del aQ
    else:
        ops.clear()
        y = tiled_product(Q, x, ops)
        ey = ops.xp.empty(n, dtype=ops.xp.float64)
        for s in range(0, n, TILE):
            i = slice(s, min(s + TILE, n))
            ey[i] = SAFE * (2 * gam(2 * n + 2) * ops.dot(ops.abs(Q[i]), ax) * (1 + gam(n))
                            + ops.dot(eQ[i], ax) * (1 + gam(n)) + TINY)
        ops.clear()
    # a = Re(r^H x)
    a = float(ops.dot(r.real, x.real) + ops.dot(r.imag, x.imag))
    ea = SAFE * (gam(2 * n + 2) * float(ops.dot(ops.abs(r), ax)) + float(ops.dot(er, ax)) * (1 + gam(n)) + TINY)
    # b = Re(x^H Q x)
    b = float(ops.dot(x.real, y.real) + ops.dot(x.imag, y.imag))
    eb = SAFE * (gam(2 * n + 2) * float(ops.dot(ax, ops.abs(y))) + float(ops.dot(ax, ey)) * (1 + gam(n)) + TINY)
    s = r - y
    es = er + ey + 2 * U * ops.abs(s) + TINY
    snorm = up(fnorm_up(ops.abs(s), ops) + SAFE * fnorm_up(es, ops))
    F = Fraction
    for v in (a, ea, b, eb, snorm):
        if not math.isfinite(v):
            raise ArithmeticError("non-finite quadratic term")
    ub = 2 * (F(a) + F(ea)) - (F(b) - F(eb)) + F(snorm) ** 2 / F(mu)
    raw = float(np.real(np.vdot(r, x))) if ops.device == "cpu" else a
    return ub, {"raw": raw, "a": a, "ea": ea, "b": b, "eb": eb, "residual_norm_ub": snorm,
                "residual_term": float(F(snorm) ** 2 / F(mu))}


def certify_point(inst, lam, log=None, ops=CPU, witness_noise=0.0):
    """(status, D_ub, D_float, records): a proven upper bound on D(lam) for the stored instance."""
    Z = inst["na"] * inst["nr"]
    total, dflt, recs = Fraction(1), 1.0, []
    why = validate_instance(inst, lam)
    if why:
        return "refused", math.inf, None, [{"status": "precondition", "reasons": why}]
    for blk in inst["blocks"]:
        device_blk = ops.block(blk)
        ok, rec, ub, raw = certify_block(inst, device_blk, lam[:Z], lam[Z:], log, ops, witness_noise)
        del device_blk
        ops.clear()
        recs.append(rec)
        if not ok:
            return "refused", math.inf, None, recs
        total += ub
        dflt += raw
    return "certified", round_total(total), dflt, recs


def certify_block(inst, blk, l1, l2, log=None, ops=CPU, witness_noise=0.0):
    """(ok, record, proven upper bound on mult r^H Q^-1 r / 4 as a Fraction, its float estimate).
    blk must already have passed CPU validation and been transferred, if applicable."""
    t, times = time.perf_counter(), phase_times()
    xp = ops.xp
    if ops.device == "gpu":
        ops.pool_peak = xp.get_default_memory_pool().total_bytes()
    rec = {"m": blk["m"], "n": blk["n"] if ops.device == "gpu" else len(blk["U"]), "device": ops.device}
    ok, ub, raw = False, None, None
    try:
        with phase(ops, times, "assembly"), np.errstate(over="ignore", invalid="ignore"):
            Q, eQ = assemble(blk, l1, l2, inst["beta"], inst["rz"], inst["nr"], ops)
            if not (bool(xp.all(xp.isfinite(Q))) and bool(xp.all(xp.isfinite(eQ)))):
                raise ArithmeticError("non-finite assembly")
        mu, info = lambda_min_lower(Q, eQ, witness_noise=witness_noise, ops=ops, times=times)
        rec.update({"mu": mu, **info})
        if not mu > 0:
            rec["status"] = "not proven positive definite"
        else:
            ub, raw = Fraction(0), 0.0
            if blk["mult"]:
                with phase(ops, times, "quad"):
                    r, er = rhs(blk, l1, l2, inst["rho0"], ops)
                    if not (bool(xp.all(xp.isfinite(r))) and bool(xp.all(xp.isfinite(er)))):
                        raise ArithmeticError("non-finite source term")
                    q, qi = quad_upper(Q, eQ, r, er, mu, ops=ops)
                    ub, raw = blk["mult"] * q / 4, blk["mult"] * qi["raw"] / 4
                    rec.update({"quad_ub": float(q), **qi})
            ok = True
            rec["status"] = "certified"
    except (ArithmeticError, ValueError, np.linalg.LinAlgError) as e:
        rec["status"] = f"check failed: {e!r}"
    rec["seconds"] = round(time.perf_counter() - t, 6)
    rec["phase_seconds"] = {k: round(v, 6) for k, v in times.items()}
    if ops.device == "gpu":
        rec["gpu_pool_peak_sampled_bytes"] = ops.pool_peak
    if log:
        log({"case": "cert-block", **rec})
    return ok, rec, ub if ok else None, raw if ok else None


def round_total(total):
    """The float at or above the exact Fraction total."""
    D = float(total)
    if Fraction(D) < total:
        D = math.nextafter(D, math.inf)
    assert Fraction(D) >= total and Fraction(decimal_up(D)) >= total
    return D


def certify_stream(inst, lams, log=None, ops=CPU):
    """certify_point for every lam in lams, building each m block once. Returns ([(status, D_ub,
    D_float, records)] in lams order, instance sha256). A refused point skips its later blocks."""
    Z = inst["na"] * inst["nr"]
    why = [validate_instance(inst, lam) for lam in lams]
    state = [{"ok": not w, "total": Fraction(1), "dflt": 1.0,
              "recs": [] if not w else [{"status": "precondition", "reasons": w}]} for w in why]
    h = hashlib.sha256()
    for m in inst["ms"]:
        blk = inst["block"](m)
        hash_block(h, blk)
        bad = validate_block(blk, Z)
        for st in state:
            if bad and st["ok"]:
                st["ok"], st["recs"] = False, [{"status": "precondition", "reasons": bad}]
        device_blk = ops.block(blk) if not bad and any(st["ok"] for st in state) else None
        for i, (lam, st) in enumerate(zip(lams, state)):
            if not st["ok"]:
                continue
            ok, rec, ub, raw = certify_block(inst, device_blk, lam[:Z], lam[Z:],
                                             (lambda r, i=i: log({**r, "point": i})) if log else None, ops)
            st["recs"].append(rec)
            if ok:
                st["total"] += ub
                st["dflt"] += raw
            else:
                st["ok"] = False
        del device_blk, blk
        ops.clear()
    out = [("certified", round_total(st["total"]), st["dflt"], st["recs"]) if st["ok"]
           else ("refused", math.inf, None, st["recs"]) for st in state]
    return out, hash_tail(h, inst)


class BlockSource:
    """CPU build/validation/hash; only digests survive a streaming visit."""
    def __init__(self, inst):
        self.inst = inst
        self.ms = inst.get("ms", [b["m"] for b in inst.get("blocks", [])])
        self.h, self.hashes = hashlib.sha256(), {}

    def load(self, m):
        blk = self.inst["block"](m) if "block" in self.inst else self.inst["blocks"][m]
        h = hashlib.sha256()
        hash_block(h, blk)
        sha = h.hexdigest()
        if m in self.hashes:
            if sha != self.hashes[m]:
                raise ArithmeticError(f"CPU stored floats changed on rebuild of m={m}")
        else:
            if m != len(self.hashes):
                raise ArithmeticError("instance hashing must follow canonical m order")
            hash_block(self.h, blk)
            self.hashes[m] = sha
        bad = validate_block(blk, self.inst["na"] * self.inst["nr"])
        return blk, bad

    def finish(self):
        # Even if every candidate refused, hash the entire instance as before. No skipped
        # feasibility checks are implied by this CPU-only construction/hash pass.
        for m in self.ms:
            if m not in self.hashes:
                blk, _ = self.load(m)
                del blk
        return hash_tail(self.h, self.inst)


def certify_backoffs(inst, lam0, backoffs, screen=False, log=None, ops=CPU):
    """Transfer m=1 once for scale and all backoffs; cache verified results by (point,m).
    Screen visits only the current best candidate's other blocks, then falls back on refusal.
    Returns (results in input order, canonical instance hash, lams, qscale)."""
    source = BlockSource(inst)
    Z = inst["na"] * inst["nr"]
    # The hash is deliberately the original concatenation, not a hash of block hashes.
    blk, bad0 = source.load(0)
    del blk
    blk, bad1 = source.load(1)
    if bad0 or bad1:
        raise ValueError(f"instance precondition: {bad0 + bad1}")
    device_blk = ops.block(blk)
    del blk
    times = phase_times()
    with phase(ops, times, "assembly"):
        Q, eQ = assemble(device_blk, lam0[:Z], lam0[Z:], inst["beta"], inst["rz"], inst["nr"], ops)
        if not (bool(ops.xp.all(ops.xp.isfinite(Q))) and bool(ops.xp.all(ops.xp.isfinite(eQ)))):
            raise ArithmeticError("non-finite backoff scale assembly")
    with phase(ops, times, "eigen_estimate"):
        qscale = (float(ops.xp.abs(ops.eigvalsh(Q)).max()) if ops.device == "cpu" else matrix_scale(Q, ops))
    del Q, eQ
    if ops.device == "gpu":
        ops.clear()
    if not math.isfinite(qscale) or qscale <= 0:
        raise ArithmeticError("invalid backoff scale")
    if log:
        log({"case": "cert-backoff-scale", "m": 1, "qscale": qscale,
             "qscale_method": "max |eigenvalue|" if ops.device == "cpu" else "infinity norm",
             "phase_seconds": times})
    lams = [lam0 + tb * qscale * anchor_dir(inst) for tb in backoffs]
    metadata = {k: v for k, v in inst.items() if k != "blocks"}
    metadata["ms"] = source.ms
    why = [validate_instance(metadata, lam) for lam in lams]
    cache = [{} for _ in lams]

    def check(i, m, block, bad):
        if m not in cache[i]:
            logger = (lambda r: log({**r, "point": i, "backoff_rel": backoffs[i]})) if log else None
            if bad:
                rec = {"m": m, "status": "precondition", "reasons": bad, "phase_seconds": phase_times()}
                cache[i][m] = (False, rec, None, None)
                if logger:
                    logger({"case": "cert-block", **rec})
            else:
                cache[i][m] = certify_block(inst, block, lams[i][:Z], lams[i][Z:], logger, ops)
        return cache[i][m][0]

    for i in range(len(lams)):
        if not why[i]:
            check(i, 1, device_blk, [])
    del device_blk
    ops.clear()
    viable = [i for i in range(len(lams)) if not why[i] and cache[i][1][0]]
    ranked = sorted(viable, key=lambda i: (cache[i][1][2], i)) if screen else viable
    if log and screen:
        log({"case": "cert-screen-ranking", "points": ranked,
             "m1_verified_values": [round_total(Fraction(1) + cache[i][1][2]) for i in ranked]})
    remaining = [m for m in source.ms if m != 1]
    if screen:
        for i in ranked:
            for m in remaining:
                if m in cache[i]:
                    if not cache[i][m][0]:
                        break
                    continue
                blk, bad = source.load(m)
                device_blk = ops.block(blk) if not bad else None
                del blk
                ok = check(i, m, device_blk, bad)
                del device_blk
                ops.clear()
                if not ok:
                    if log:
                        log({"case": "cert-screen-fallback", "point": i, "refused_m": m})
                    break
            else:
                break  # Best verified objective whose EVERY block passed.
    else:
        active = set(viable)
        for m in remaining:
            blk, bad = source.load(m)
            device_blk = ops.block(blk) if active and not bad else None
            del blk
            for i in sorted(active):
                if not check(i, m, device_blk, bad):
                    active.remove(i)
            del device_blk
            ops.clear()
    results = []
    for i, checks in enumerate(cache):
        recs = [checks[m][1] for m in sorted(checks)]
        skipped = [m for m in source.ms if m not in checks]
        refused = bool(why[i]) or any(not v[0] for v in checks.values())
        complete = not refused and set(checks) == set(source.ms)
        status = "certified" if complete else "refused" if refused else "screened"
        if why[i]:
            recs.insert(0, {"status": "precondition", "reasons": why[i]})
        total = Fraction(1) + sum((v[2] for v in checks.values() if v[0]), Fraction(0))
        raw = 1.0 + sum(v[3] for v in checks.values() if v[0])
        results.append((status, round_total(total) if complete else math.inf, raw if complete else None, recs))
        if log:
            log({"case": "cert-skipped", "point": i, "status": status, "skipped_m": skipped,
                 "reason": "higher ranked candidate certified" if status == "screened" else
                           "candidate refused" if refused else "all blocks checked"})
    return results, source.finish(), lams, qscale


def anchor_dir(inst):
    Z = inst["na"] * inst["nr"]
    return np.concatenate([np.zeros(Z), np.repeat(inst["diag_on"] / inst["gamma"], inst["nr"])])


# ---------------------------------------------------------------------------------------------
# Self-test against 60-digit arithmetic on the same stored floats


def exact_reference(inst, lam, dps=60):
    """lambda_min of every Q_m and D(lam), from the stored floats in mpmath at dps digits."""
    import mpmath as mp
    mp.mp.dps = dps
    na, nr = inst["na"], inst["nr"]
    Z = na * nr
    l1 = [mp.mpf(float(v)) for v in lam[:Z]]
    l2 = [mp.mpf(float(v)) for v in lam[Z:]]
    rz = inst["rz"]
    nrad = len(rz)
    beta, rho0 = mp.mpf(inst["beta"]), mp.mpf(inst["rho0"])
    D = mp.mpf(1)
    lmins = []
    for blk in inst["blocks"]:
        O, Um = blk["O"], blk["U"]
        A = O.shape[1]
        N = A * nrad
        Uq = mp.matrix([[mp.mpc(complex(Um[i, j])) for j in range(N)] for i in range(N)])

        def lam_mat(c):
            M = mp.matrix(N, N)
            for b in range(na):
                for i in range(A):
                    for j in range(A):
                        o = mp.mpc(complex(O[b, i, j]))
                        if o == 0:
                            continue
                        for cell in range(nrad):
                            M[i * nrad + cell, j * nrad + cell] += o * c[b * nr + int(rz[cell])]
            return M

        L1, L2 = lam_mat(l1), lam_mat(l2)
        W1, W2 = L1 * Uq, L2 * Uq
        Q = mp.matrix(N, N)
        for i in range(N):
            for j in range(N):
                Q[i, j] = (beta if i == j else 0) - (W1[i, j] + mp.conj(W1[j, i])) / 2 \
                    - (W2[i, j] - mp.conj(W2[j, i])) / mp.mpc(0, 2)
        ev = mp.eigh(Q, eigvals_only=True)
        lmins.append(min(ev[i] for i in range(N)))
        if blk["mult"]:
            PE, g = blk["PE"], blk["g"]
            r = mp.matrix(N, 1)
            for i in range(N):
                acc = -mp.conj(mp.mpc(complex(g[i]))) / (2 * rho0)
                for z in range(PE.shape[0]):
                    acc -= (l1[z] - mp.mpc(0, 1) * l2[z]) * mp.mpc(complex(PE[z, i]))
                r[i] = acc
            x = mp.lu_solve(Q, r)
            q = sum(mp.conj(r[i]) * x[i] for i in range(N))
            D += blk["mult"] * mp.re(q) / 4
    return lmins, D


def scalar_instance(beta, g, rho0, PE=0.0):
    """A two-block instance with 1x1 blocks and U = O = 0: Q = beta, r = -conj(g)/(2 rho0) - l PE."""
    z1, z3 = np.zeros((1, 1), dtype=np.complex128), np.zeros((1, 1, 1), dtype=np.complex128)
    blocks = [{"m": 0, "U": z1, "O": z3, "g": np.zeros(1, dtype=np.complex128), "mult": 0, "PE": None, "l_sizes": [1]},
              {"m": 1, "U": z1, "O": z3, "g": np.array([g], dtype=np.complex128), "mult": 2,
               "PE": np.array([[PE]], dtype=np.complex128), "l_sizes": [1]}]
    return {"blocks": blocks, "beta": beta, "rho0": rho0, "gamma": 1e-3, "rz": np.array([0]), "nr": 1,
            "na": 1, "diag_on": np.array([1.0])}


def selftest_exceptional(ops=CPU):
    """Analytic cases from the review: out-of-range inputs must be refused; the emitted decimal must
    bound the exact value."""
    lam = np.zeros(2)
    out = []
    for name, inst in (("overflow_rho0", scalar_instance(1.0, -2.0**1023, 2.0**1023)),
                       ("huge_source", scalar_instance(1.0, 0.0, 1.0, PE=2.0**1023))):
        st, *_ = certify_point(inst, lam, ops=ops)
        out.append({"case": "cert-selftest-exceptional", "point": name, "status": st, "pass": st == "refused"})
    g = -11 * 2.0**-28
    st, Dub, _, _ = certify_point(scalar_instance(1.0, g, 1.0), lam, ops=ops)
    exact = 1 + Fraction(121, 2**59)
    dec = decimal_up(Dub) if st == "certified" else None
    out.append({"case": "cert-selftest-exceptional", "point": "decimal_output", "status": st,
                "D_hex": float.hex(Dub) if dec else None, "D_decimal_up": dec,
                "pass": bool(dec and Fraction(dec) >= exact and Fraction(Dub) >= exact)})
    for r in out:
        emit(r)
    return all(r["pass"] for r in out)


def selftest(ops=CPU):
    import mpmath as mp
    ok_exc = selftest_exceptional(ops)
    be = np.radians([0, 45, 90, 135, 180])
    inst = build_instance(0.3, 0.1, 10 + 0.01j, 3, 3, be, "diag", "cell", 24)
    Z = inst["na"] * inst["nr"]
    rng = np.random.default_rng(3)
    d = anchor_dir(inst)
    results = []
    # A point well inside, and points walked toward the wall along a random direction.
    base = 0.6 * d
    v = rng.standard_normal(2 * Z) * np.abs(d).max() * 0.3
    pts = [("inside", base)]
    lo, hi = 0.0, 1.0

    def feasible(p):
        try:
            for blk in inst["blocks"]:
                Q, _ = assemble(blk, p[:Z], p[Z:], inst["beta"], inst["rz"], inst["nr"])
                np.linalg.cholesky(Q)
            return True
        except np.linalg.LinAlgError:
            return False

    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if feasible(base + mid * 8 * v):
            lo = mid
        else:
            hi = mid
    pts.append(("near_wall_1e-3", base + lo * (1 - 1e-3) * 8 * v))
    pts.append(("near_wall_1e-8", base + lo * (1 - 1e-8) * 8 * v))
    pts.append(("outside", base + min(1.0, hi * 1.01) * 8 * v))
    def mpf(x):
        if isinstance(x, float) and not math.isfinite(x):
            return mp.mpf(str(x))
        x = Fraction(x)
        return mp.mpf(x.numerator) / x.denominator

    must = {"inside": "certified", "near_wall_1e-3": "certified", "outside": "refused"}
    for name, p in pts:
        st, Dub, Df, recs = certify_point(inst, p, ops=ops)
        lmins, Dex = exact_reference(inst, p)
        mus = [r["mu"] for r in recs if "mu" in r]
        # A refused point stops at the first unproven block; compare the blocks it reached.
        lmin_ok = all(mpf(mu) <= lm for mu, lm in zip(mus, lmins))
        exact_feasible = all(lm > 0 for lm in lmins)
        res = {"case": "cert-selftest", "device": ops.device, "point": name, "status": st, "exact_feasible": bool(exact_feasible),
               "blocks_checked": len(mus), "blocks_total": len(lmins),
               "exact_lambda_min_min": float(min(lmins)), "proven_mu_min": float(min(mus, default=-math.inf)),
               "mu_below_exact_on_checked_blocks": bool(lmin_ok)}
        if st == "certified":
            dec = decimal_up(Dub)
            res.update({"D_certified": Dub, "D_decimal_up": dec, "D_exact": float(Dex), "D_float": Df,
                        "certified_minus_exact_rel": float((mpf(Dub) - Dex) / Dex),
                        "bound_holds": bool(mpf(dec) >= Dex and mpf(Dub) >= Dex and len(mus) == len(lmins))})
        res["pass"] = bool(mus and lmin_ok and res.get("bound_holds", True) and st == must.get(name, st)
                           and (exact_feasible or st == "refused"))
        emit(res)
        results.append(res)
    # Corrupted witnesses still give valid, weaker bounds: a scaled solution vector, and a Cholesky
    # factor with relative noise.
    p = pts[0][1]
    lmins, Dex = exact_reference(inst, p)
    blk = next(b for b in inst["blocks"] if b["mult"])
    quad_exact = (Dex - 1) * 4 / blk["mult"]
    device_blk = ops.block(blk)
    Q, eQ = assemble(device_blk, p[:Z], p[Z:], inst["beta"], inst["rz"], inst["nr"], ops)
    mu, _ = lambda_min_lower(Q, eQ, ops=ops)
    r, er = rhs(device_blk, p[:Z], p[Z:], inst["rho0"], ops)
    x0 = ops.solve(ops.cholesky(Q), r)
    scaled = {str(sc): quad_upper(Q, eQ, r, er, mu, x=sc * x0, ops=ops)[0]
              for sc in (0.99, 0.999999, 1.000001, 1.01)}
    noisy = {str(nz): lambda_min_lower(Q, eQ, witness_noise=nz, ops=ops)[0] for nz in (1e-12, 1e-8, 1e-4)}
    corrupt_mu, _ = lambda_min_lower(Q, eQ, witness_noise=10.0, ops=ops)
    del device_blk, Q, eQ, r, er, x0
    ops.clear()
    corrupt_status, *_ = certify_point(inst, p, ops=ops, witness_noise=10.0)
    lm_blk = lmins[blk["m"]]
    ww = {"case": "cert-selftest-wrong-witness", "quad_exact": float(quad_exact),
          "scaled_x_excess_rel": {k: float((mpf(v) - quad_exact) / quad_exact) for k, v in scaled.items()},
          "scaled_x_all_valid": bool(all(mpf(v) >= quad_exact for v in scaled.values())),
          "noisy_L_mu": noisy, "exact_lambda_min": float(lm_blk), "device": ops.device,
          "corrupted_mu": corrupt_mu, "corrupted_witness_refused": corrupt_mu <= 0 and corrupt_status == "refused",
          "noisy_L_all_valid": bool(all(v == -math.inf or mpf(v) <= lm_blk for v in noisy.values()))}
    emit(ww)
    ok = (ok_exc and all(r["pass"] for r in results) and ww["scaled_x_all_valid"]
          and ww["noisy_L_all_valid"] and ww["corrupted_witness_refused"])
    emit({"case": "cert-selftest-summary", "ok": bool(ok)})
    if not ok:
        sys.exit(1)


def selftest_gpu_compare(ops):
    """Same CPU stored floats and lam, both full certificates. Run on the pod only. This lam certifies
    15.488146541871942 on this model on CPU (runs/20261107T175641Z-x3d-check-scaled); push it to the pod."""
    path = os.path.join(HERE, "../../runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy")
    lam = np.load(path)
    inst = build_instance(0.3, 0.1, 10 + 0.01j, 8, 32, np.linspace(0, math.pi, 5), "diag", "16", 64)
    sha = instance_sha(inst)
    cpu = certify_point(inst, lam, log=lambda r: emit({**r, "test": "cpu-gpu-real"}))
    gpu = certify_point(inst, lam, log=lambda r: emit({**r, "test": "cpu-gpu-real"}), ops=ops)
    both = cpu[0] == gpu[0] == "certified"
    mu_cpu = np.array([r.get("mu", math.nan) for r in cpu[3]])
    mu_gpu = np.array([r.get("mu", math.nan) for r in gpu[3]])
    # mu is a proven lower bound at a shift set by each device's untrusted eigenvalue estimate
    # (eigvalsh on CPU, subspace iteration on GPU), so it agrees only to the estimates' accuracy.
    mu_close = both and np.allclose(mu_cpu, mu_gpu, rtol=1e-3, atol=1e-12)
    bound_close = both and math.isclose(cpu[1], gpu[1], rel_tol=1e-7, abs_tol=1e-10)
    rec = {"case": "cert-selftest-gpu-compare", "instance_sha256": sha,
           "lam_sha256": hashlib.sha256(lam.tobytes()).hexdigest(), "cpu_status": cpu[0], "gpu_status": gpu[0],
           "cpu_bound": cpu[1], "gpu_bound": gpu[1], "cpu_mu": mu_cpu.tolist(), "gpu_mu": mu_gpu.tolist(),
           "mu_rtol": 1e-3, "mu_atol": 1e-12, "bound_rtol": 1e-7, "bound_atol": 1e-10,
           "pass": bool(both and mu_close and bound_close and sha == instance_sha(inst))}
    emit(rec)
    if not rec["pass"]:
        raise SystemExit("CPU/GPU real-instance comparison failed")


def selftest_gpu_products(ops):
    """Exact dyadic rectangular products catch packing, transpose and vector layout mistakes."""
    cp = ops.xp
    rng = np.random.default_rng(23)
    A = (rng.integers(-8, 9, (4, 3)) + 1j * rng.integers(-8, 9, (4, 3))) / 8
    B = (rng.integers(-8, 9, (3, 5)) + 1j * rng.integers(-8, 9, (3, 5))) / 8
    checks = []
    for order in ("C", "F"):
        a, b = cp.array(A, order=order), cp.array(B, order=order)
        checks.append(bool(cp.all(ops.product(a, b) == cp.asarray(A @ B))))
        checks.append(bool(cp.all(ops.product(b.T, a.T) == cp.asarray(B.T @ A.T))))
        checks.append(bool(cp.all(ops.product(a, b[:, 0]) == cp.asarray(A @ B[:, 0]))))
        checks.append(float(ops.dot(a.real[0], b.real[:, 0])) == float(A.real[0] @ B.real[:, 0]))
        checks.append(bool(cp.all(ops.dot(a.imag[0], b.real) == cp.asarray(A.imag[0] @ B.real))))
        del a, b
    ops.clear()
    emit({"case": "cert-selftest-gpu-products", "pass": all(checks)})
    if not all(checks):
        raise SystemExit("GPU product/packing test failed")
    # Cross a POTRF panel boundary; test the leading dimensions, conjugate TRSM,
    # trailing update, zeroed upper triangle, and the tiled checked residual together.
    n = PANEL + 5
    X = rng.integers(-4, 5, (n, 3)).astype(np.complex128) / 64
    X.imag = rng.integers(-4, 5, (n, 3)) / 64
    Qh = 2 * np.eye(n) + X @ X.conj().T
    Q = cp.asarray(Qh)
    L = ops.cholesky(Q, shift=0.125)
    bound = residual_norm_tiled(Q, L, 0.125, ops)
    upper_zero = all(bool(cp.all(L[:s, s:min(s + PANEL, n)] == 0)) for s in range(PANEL, n, PANEL))
    good = math.isfinite(bound) and bound < 1e-7 and upper_zero
    emit({"case": "cert-selftest-gpu-panel-witness", "n": n, "residual_norm": bound, "pass": good})
    del Q, L
    ops.clear()
    if not good:
        raise SystemExit("GPU panel witness/residual test failed")


# ---------------------------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--selftest-gpu", action="store_true", help="pod-only GPU gate, reference tests and CPU/GPU comparison")
    ap.add_argument("--probe-gpu", action="store_true", help="pod-only arithmetic gate at requested lmax/nrad sizes")
    ap.add_argument("--dry-plan", action="store_true", help="print GPU memory plan without CUDA, probes or block construction")
    ap.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    ap.add_argument("--screen", action="store_true", help="rank verified m=1 backoffs, then check all m at the best candidate")
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--lmax", type=int, default=24)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--bands", type=int, default=4)
    ap.add_argument("--band-edges-deg", type=float, nargs="*", default=None)
    ap.add_argument("--band-smooth", type=float, default=0.0, metavar="EPS",
                    help="C-infinity ramp half-width in radians (0: original sharp bands)")
    ap.add_argument("--rzones", default="cell")
    # Only diagonal weights: the omitted m < 0 blocks then repeat the m > 0 ones.
    ap.add_argument("--weights", default="diag", choices=["diag"])
    ap.add_argument("--orient", default="tangential", choices=["tangential"])
    ap.add_argument("--objective", default="radiative", choices=["radiative"])
    ap.add_argument("--source-lmax", type=int, default=None, help="default max(lmax + 32, 64), as in sphere_zones")
    ap.add_argument("--lam", default=None)
    ap.add_argument("--save-instance", action="store_true", help="write the instance arrays to instance.npz")
    ap.add_argument("--stream", action="store_true",
                    help="build one m block at a time and check every backoff point on it, for models too large to store")
    ap.add_argument("--backoff", type=float, nargs="*", default=[0, 1e-12, 1e-11, 1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 1e-7, 1e-6])
    a = ap.parse_args()
    if a.lmax < 1 or a.nrad < 1 or a.bands < 1:
        ap.error("lmax, nrad and bands must be positive (m=1 must exist)")
    nb = len(a.band_edges_deg) - 1 if a.band_edges_deg else a.bands
    nr = a.nrad if a.rzones == "cell" else 1 + (a.nrad - 1) * int(a.rzones) // a.nrad
    if a.dry_plan:
        emit({"case": "cert-gpu-memory-plan", **memory_plan(a.lmax, a.nrad, 3 * nb, nr), "dry": True})
        return
    if not a.backoff or not all(math.isfinite(t) for t in a.backoff):
        ap.error("backoff must contain finite values")
    if not (a.selftest or a.selftest_gpu or a.probe_gpu) and a.lam is None:
        ap.error("--lam is required")
    env = check_environment()
    emit({"case": "cert-environment", **env})
    ops = Arithmetic("gpu" if a.selftest_gpu or a.probe_gpu else a.device)
    if ops.device == "gpu":
        check_gpu_memory(ops, memory_plan(a.lmax, a.nrad, 3 * nb, nr))
        check_environment_gpu(ops, [(3 * a.lmax + 1) * a.nrad, 3 * a.lmax * a.nrad])
    if a.selftest_gpu:
        selftest_gpu_products(ops)
        selftest(ops)
        selftest_gpu_compare(ops)
        emit({"case": "cert-selftest-gpu-summary", "ok": True})
        return
    if a.selftest:
        selftest(ops)
        return
    if a.probe_gpu:
        return
    lsrc = a.source_lmax or max(a.lmax + 32, 64)
    be = np.radians(a.band_edges_deg) if a.band_edges_deg else np.linspace(0, math.pi, a.bands + 1)
    if a.stream and a.save_instance:
        raise SystemExit("--save-instance needs the stored blocks; drop --stream")
    t = time.perf_counter()
    inst = build_instance(a.R, a.d, a.chi, a.lmax, a.nrad, be, a.weights, a.rzones, lsrc, a.orient, a.objective,
                          stream=a.stream, band_smooth=a.band_smooth)
    lam0 = np.load(a.lam)
    meta = {"lam": a.lam, "lam_sha256": hashlib.sha256(lam0.tobytes()).hexdigest(), "R": a.R, "d": a.d,
            "chi": str(a.chi), "lmax": a.lmax, "nrad": a.nrad, "rzones": a.rzones,
            "bands_deg": [round(math.degrees(x), 3) for x in be], "weights": a.weights, "orient": a.orient,
            "objective": a.objective, "source_lmax": lsrc, "stream": a.stream, "device": ops.device, "screen": a.screen}
    if a.band_smooth:
        meta["band_smooth"] = a.band_smooth
    if not a.stream:
        sha = instance_sha(inst)
        arrays = {"beta": inst["beta"], "rho0": inst["rho0"], "gamma": inst["gamma"], "rz": inst["rz"]}
        for b in inst["blocks"]:
            for k in ("U", "O", "g", "PE"):
                if b[k] is not None:
                    arrays[f"m{b['m']}_{k}"] = b[k]
            arrays[f"m{b['m']}_mult"] = b["mult"]
        if a.save_instance:
            np.savez_compressed(os.path.join(RUN_DIR, "instance.npz"), **arrays)
        array_sha = {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()[:16] for k, v in arrays.items()}
        emit({"case": "cert-instance", **meta, "instance_sha256": sha, "array_sha256_16": array_sha,
              "instance_file": "instance.npz" if a.save_instance else None,
              "seconds": round(time.perf_counter() - t, 1)})
    why = validate_instance({k: v for k, v in inst.items() if k != "blocks"}, lam0)
    if why:
        emit({"case": "zone-certificate", "status": "refused", "reasons": why})
        return
    t = time.perf_counter()
    results, sweep_sha, lams, qscale = certify_backoffs(inst, lam0, a.backoff, a.screen, emit, ops)
    if not a.stream and sweep_sha != sha:
        raise ArithmeticError("instance hash changed during certification")
    sha = sweep_sha
    emit({"case": "cert-sweep", "seconds": time.perf_counter() - t, "qscale": qscale})
    if a.stream:
        emit({"case": "cert-instance", **meta, "instance_sha256": sha, "seconds": round(time.perf_counter() - t, 1)})
    best = None
    for i, (tb, lam) in enumerate(zip(a.backoff, lams)):
        st, Dub, Df, recs = results[i]
        m1 = next((r for r in recs if r.get("m") == 1), {})
        if recs and recs[0].get("status") == "precondition":
            emit({"case": "cert-precondition", "backoff_rel": tb, "reasons": recs[0]["reasons"][:20]})
        rec = {"case": "cert-point", "backoff_rel": tb, "status": st, "D_certified": Dub, "D_float": Df,
               "mu_min_rel": min((r["mu"] / r["scale"] for r in recs if r.get("scale") and "mu" in r), default=math.nan),
               "m1_mu_rel": m1.get("mu", math.nan) / (m1.get("scale") or 1.0),
               "m1_residual_term": m1.get("residual_term"), "seconds": sum(r.get("seconds", 0) for r in recs),
               "skipped_m": [m for m in inst["ms"] if m not in {r.get("m") for r in recs}]}
        failed = next((r for r in recs if "m" in r and r.get("status") != "certified"), None)
        if st == "refused" and failed:
            rec.update({"refused_m": failed["m"], "refused_estimate_rel": failed.get("relative_estimate"),
                        "refused_mu": failed.get("mu"), "refused_scale": failed.get("scale")})
        emit(rec)
        if st == "certified" and (best is None or Dub < best[1]):
            best = (tb, Dub, Df, lam, recs)
    if best is None:
        emit({"case": "zone-certificate", "status": "refused"})
        return
    tb, Dub, Df, lam, recs = best
    if [r.get("m") for r in recs] != inst["ms"] or not all(r.get("status") == "certified" for r in recs):
        raise ArithmeticError("final certificate does not cover every m")
    np.save(os.path.join(RUN_DIR, "lam-certified.npy"), lam)
    emit({"case": "zone-certificate", "status": "certified", "D_certified": Dub,
          "D_certified_hex": float.hex(Dub), "D_certified_decimal_up": decimal_up(Dub), "D_float_at_point": Df,
          "backoff_rel": tb, "instance_sha256": sha, "device": ops.device, "screen": a.screen,
          "lam_certified_sha256": hashlib.sha256(lam.tobytes()).hexdigest(),
          "blocks": [{k: r.get(k) for k in ("m", "n", "mu", "relative_estimate", "residual_norm", "assembly_norm",
                                            "quad_ub", "raw", "residual_term", "phase_seconds", "attempts")} for r in recs]})


if __name__ == "__main__":
    main()
