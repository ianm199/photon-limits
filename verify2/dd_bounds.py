"""Double-double arithmetic with outward absolute error bounds.

No fastmath, reassociation, or implicit contraction is permitted. See
README.md ("A posteriori residual") for the identities behind the bounds. These routines
are used only to check a witness, never to construct the factorization.
"""

import math
import sys

import numpy as np
from llvmlite import ir
from numba import njit
from numba.core import types
from numba.extending import intrinsic, overload

ETA = 2.0 ** -1074
SPLITTER = 134217729.0
HAS_FMA = hasattr(math, "fma")


def _fma(a, b, c):
    return math.fma(a, b, c)


# Numba does not yet type math.fma on all supported versions. Lower this
# explicit FMA to LLVM's correctly rounded intrinsic (no fast-math flags).
@intrinsic
def _llvm_fma(typingctx, a, b, c):
    if (a, b, c) != (types.float64,) * 3:
        return None

    def codegen(context, builder, signature, args):
        ty = args[0].type
        fn = builder.module.declare_intrinsic("llvm.fma", [ty],
                                              fnty=ir.FunctionType(ty, [ty, ty, ty]))
        return builder.call(fn, args)

    return types.float64(a, b, c), codegen


@overload(_fma)
def _overload_fma(a, b, c):
    def impl(a, b, c):
        return _llvm_fma(a, b, c)
    return impl


@njit(inline="always")
def next_up(x):
    """nextafter(x,+inf) for nonnegative binary64, without a libm call.

    Positive IEEE encodings are ordered unsigned integers. Nonfinite
    sentinels must survive unchanged so the residual wrapper can refuse.
    """
    if not math.isfinite(x):
        return x
    if x == 0.0:
        return ETA
    bits = np.float64(x).view(np.uint64)
    return np.uint64(bits + np.uint64(1)).view(np.float64)


@njit(inline="always")
def add_up(a, b):
    """Upper bound on a+b for nonnegative binary64 a,b, including subnormals."""
    s = a + b
    return next_up(s) if s != 0.0 else s


@njit(inline="always")
def mul_up(a, b):
    """Upper bound on a*b for nonnegative binary64 a,b."""
    if a == 0.0 or b == 0.0:
        return 0.0
    return next_up(a * b)


@njit(inline="always")
def two_sum(a, b):
    s = a + b
    bb = s - a
    e = (a - (s - bb)) + (b - bb)
    return s, e


@njit(inline="always")
def _split_product(a, b):
    # Caller guarantees |a|,|b| <= 2^500 and |a*b| >= 2^-900,
    # or a,b are frexp mantissas. All split products are then exact
    # or normal, and SPLITTER*a cannot overflow.
    p = a * b
    c = SPLITTER * a
    ah = c - (c - a)
    al = a - ah
    c = SPLITTER * b
    bh = c - (c - b)
    bl = b - bh
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl
    return p, e


@njit(inline="always")
def two_product_dekker(a, b):
    """p+e approximates exact a*b with absolute error <= radius.

    Range guards are explicit: split only safe operands, otherwise scale
    both to [1/2,1). Two rounded rescalings lose at most ETA in total.
    Overflow returns a non-finite sentinel that the residual wrapper refuses,
    even when a later cancellation could save it. No worker throws an
    exception: Numba must be able to parallelize the residual loop.
    """
    if not math.isfinite(a) or not math.isfinite(b):
        return math.nan, math.nan, math.inf
    p = a * b
    if not math.isfinite(p):
        return math.nan, math.nan, math.inf
    if a == 0.0 or b == 0.0:
        return p, 0.0, 0.0
    if abs(a) <= 2.0 ** 500 and abs(b) <= 2.0 ** 500 and abs(p) >= 2.0 ** -900:
        p, e = _split_product(a, b)
        return p, e, 0.0
    am, ae = math.frexp(a)
    bm, be = math.frexp(b)
    pm, em = _split_product(am, bm)
    # ldexp itself can overflow when pm rounds up at the maximum exponent.
    # Reject this case before calling ldexp (Python and LLVM differ on it).
    _, pe = math.frexp(pm)
    if ae + be + pe > 1024:
        return math.nan, math.nan, math.inf
    ph = math.ldexp(pm, ae + be)
    pl = math.ldexp(em, ae + be)
    if not math.isfinite(ph) or not math.isfinite(pl):
        return math.nan, math.nan, math.inf
    return ph, pl, ETA


@njit(inline="always")
def two_product(a, b):
    if HAS_FMA:
        p = a * b
        if not math.isfinite(p):
            return math.nan, math.nan, math.inf
        e = _fma(a, b, -p)
        # Exact unless the FMA residual underflows; ETA >= ETA/2.
        return p, e, ETA
    return two_product_dekker(a, b)


@njit(inline="always")
def dd_add(ah, al, bh, bl):
    """Return h,l,r with |(ah+al)+(bh+bl)-(h+l)| <= r."""
    s, e = two_sum(ah, bh)
    t, te = two_sum(al, bl)
    f, fe = two_sum(e, t)
    h, l = two_sum(s, f)
    return h, l, add_up(abs(te), abs(fe))


@njit(inline="always")
def dd_mul(ah, al, bh, bl):
    """Local radius from actual discarded words, including the low*low term."""
    p, e, ep = two_product(ah, bh)
    c, ce, ec = two_product(ah, bl)
    d, de, ed = two_product(al, bh)
    t, te = two_sum(c, d)
    f, fe = two_sum(e, t)
    h, l = two_sum(p, f)
    r = add_up(add_up(abs(ce), abs(de)), add_up(abs(te), abs(fe)))
    r = add_up(r, mul_up(abs(al), abs(bl)))
    r = add_up(r, add_up(ep, add_up(ec, ed)))
    return h, l, r


@njit(inline="always")
def cdd_add(ar, al, ai, ail, br, bl, bi, bil):
    rh, rl, er = dd_add(ar, al, br, bl)
    ih, il, ei = dd_add(ai, ail, bi, bil)
    return rh, rl, ih, il, add_up(er, ei)


@njit(inline="always")
def cdd_mul(ar, al, ai, ail, br, bl, bi, bil):
    a, b, ea = dd_mul(ar, al, br, bl)
    c, d, eb = dd_mul(ai, ail, bi, bil)
    rh, rl, ec = dd_add(a, b, -c, -d)
    er = add_up(add_up(ea, eb), ec)
    a, b, ea = dd_mul(ar, al, bi, bil)
    c, d, eb = dd_mul(ai, ail, br, bl)
    ih, il, ec = dd_add(a, b, c, d)
    return rh, rl, ih, il, add_up(er, add_up(add_up(ea, eb), ec))


@njit(inline="always")
def abs1(A, o):
    return add_up(add_up(abs(A[o]), abs(A[o + 1])),
                  add_up(abs(A[o + 2]), abs(A[o + 3])))


def environment_probes():
    # Inputs, not folded compiler constants: the JIT must execute the probes
    # in each worker's actual FP environment.
    return np.array([1.0, 2.0 ** -53, math.nextafter(1.0, math.inf),
                     1.0 + 2.0 ** -51, 2.0 ** -1022, 0.5,
                     2.0 ** -1023, ETA, 2.0 ** 1022, 2.0 ** -52])


@njit(inline="always")
def environment_ok(p):
    one, half_ulp, odd, even = p[0], p[1], p[2], p[3]
    return (one + half_ulp == one and -one - half_ulp == -one
            and odd + half_ulp == even
            and p[4] * p[5] == p[6] and p[7] * p[8] == p[9])


def check_fp_environment():
    if (sys.float_info.radix, sys.float_info.mant_dig,
            sys.float_info.min_exp, sys.float_info.max_exp) != (2, 53, -1021, 1024):
        raise ValueError("requires IEEE binary64")
    p = environment_probes()
    # Check both Python's and Numba's execution paths. The caller must not
    # subsequently change the mode; the residual also probes every chunk.
    if not environment_ok.py_func(p) or not environment_ok(p):
        raise ValueError("requires binary64 round-to-nearest-even with subnormals (no FTZ/DAZ)")
