"""Exact-rational planted tests: python -m unittest discover -s verify2 -p test_dd_residual.py."""

import ctypes
from fractions import Fraction as F
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

import dd_bounds as db
from dd_residual import residual_rowsums, _rowsums
from sparse_kernels import residual_rowsums as legacy_rowsums


ZERO = (F(0), F(0))


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def conj(a):
    return a[0], -a[1]


def entry(a, r, c):
    o = 4 * (2 * r + c)
    return F(float(a[o])) + F(float(a[o + 1])), F(float(a[o + 2])) + F(float(a[o + 3]))


def store(a, r, c, value):
    o = 4 * (2 * r + c)
    for t, f in zip((0, 2), value):
        h = float(f)
        a[o + t], a[o + t + 1] = h, float(f - F(h))


def fixture(nn=4, seed=19, growth=1.0, tiny=False, perturb=False):
    """Arbitrary witness; form H from its exact product, then round to DD.

    H and X deliberately have different patterns. No numerical
    factorization or floating-point matrix product is used by the oracle.
    """
    rng = random.Random(seed)
    D = np.zeros((nn, 16))
    Lp, Li, Lx = [0], [], []
    for j in range(nn):
        for i in range(j + 1, nn):
            if (i + j) % 3 != 1 or nn == 2:
                b = np.zeros(16)
                for r in range(2):
                    for c in range(2):
                        val = tuple(F(rng.uniform(-1, 1) * growth) + F(rng.uniform(-1, 1) * growth) / 2**55 for _ in range(2))
                        store(b, r, c, val)
                Li.append(i)
                Lx.append(b)
        Lp.append(len(Li))
        scale = 2.0 ** -1000 if tiny else 1.0
        for r in range(2):
            store(D[j], r, r, (F(scale) * (F(rng.uniform(-2, 2)) + F(1, 2**54)), F(0)))
        val = (F(scale) * F(rng.uniform(-1, 1)), F(scale) * F(rng.uniform(-1, 1)))
        store(D[j], 1, 0, val)
        store(D[j], 0, 1, conj(entry(D[j], 1, 0)))
    Lp, Li = np.array(Lp, dtype=np.int64), np.array(Li, dtype=np.int64)
    Lx = np.array(Lx).reshape(-1, 16)
    n = 2 * nn
    X = [[ZERO for _ in range(n)] for _ in range(n)]
    for i in range(n):
        X[i][i] = (F(1), F(0))
    for j in range(nn):
        for p in range(Lp[j], Lp[j + 1]):
            for r in range(2):
                for c in range(2):
                    X[2 * Li[p] + r][2 * j + c] = entry(Lx[p], r, c)
    product = [[ZERO for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            v = ZERO
            for k in range(nn):
                for r in range(2):
                    for c in range(2):
                        v = plus(v, times(times(X[i][2*k+r], entry(D[k], r, c)), conj(X[j][2*k+c])))
            product[i][j] = v
    sigma = 2.0 ** -30 if not tiny else 0.0
    Hd, Hv, Hri, Hcp = np.zeros((nn, 16)), [], [], [0]
    H = [[ZERO for _ in range(n)] for _ in range(n)]
    for j in range(nn):
        for i in range(j, nn):
            b = np.zeros(16)
            for r in range(2):
                for c in range(2):
                    value = product[2*i+r][2*j+c]
                    if i == j and r == c:
                        value = plus(value, (F(sigma), F(0)))
                    if perturb and i == nn - 1 and j == 0:
                        value = plus(value, (F(1, 2**20), F(-1, 2**21)))
                    store(b, r, c, value)
                    H[2*i+r][2*j+c] = entry(b, r, c)
                    H[2*j+c][2*i+r] = conj(entry(b, r, c))
            if i == j:
                Hd[j] = b
            elif np.any(b):
                Hv.append(b)
                Hri.append(i)
        Hcp.append(len(Hv))
    cols = np.repeat(np.arange(nn), np.diff(Lp))
    pos = np.lexsort((cols, Li))
    Xrp = np.concatenate(([0], np.cumsum(np.bincount(Li, minlength=nn))))
    args = (nn, Lp, Li, Lx, np.diff(Lp), Xrp, cols[pos], pos, D,
            np.array(Hcp, np.int64), np.array(Hri, np.int64), np.array(Hv).reshape(-1, 16), Hd, sigma)
    exact = []
    for i in range(n):
        row = F(0)
        for j in range(n):
            r = plus(product[i][j], (-H[i][j][0], -H[i][j][1]))
            if i == j:
                r = plus(r, (F(sigma), F(0)))
            row += abs(r[0]) + abs(r[1])
        exact.append(row)
    return args, exact


class ArithmeticTests(unittest.TestCase):
    def test_successor_matches_nextafter(self):
        rng = random.Random(117)
        cases = [0.0, -0.0, db.ETA, 2.0**-1022, float.fromhex('0x1.fffffffffffffp1023'), math.inf]
        cases += [math.ldexp(rng.random(), rng.randint(-1073, 1023)) for _ in range(2000)]
        for x in cases:
            self.assertEqual(db.next_up(x), math.nextafter(x, math.inf))
        self.assertTrue(math.isnan(db.next_up(math.nan)))

    def test_two_sum_exact_even_at_underflow(self):
        rng = random.Random(100)
        cases = [(db.ETA, db.ETA), (2.0**-1022, -db.ETA), (1.0, -1.0), (1.0, 2.0**-53)]
        cases += [(math.ldexp(rng.uniform(-1, 1), rng.randint(-1073, 500)),
                   math.ldexp(rng.uniform(-1, 1), rng.randint(-1073, 500))) for _ in range(2000)]
        for a, b in cases:
            h, l = db.two_sum(a, b)
            self.assertEqual(F(h) + F(l), F(a) + F(b))

    def test_products_fma_and_guarded_dekker(self):
        rng = random.Random(110)
        cases = [(2.0**-1000, 2.0**-100), (db.ETA, 0.5), (db.ETA, 2.0**500),
                 (2.0**1000, 2.0**-1000), (float.fromhex('0x1.fffffffffffffp1023'), 0.5)]
        cases += [(math.ldexp(rng.uniform(-1, 1), rng.randint(-1050, 500)),
                   math.ldexp(rng.uniform(-1, 1), rng.randint(-1050, 500))) for _ in range(3000)]
        for fun in (db.two_product, db.two_product_dekker):
            for a, b in cases:
                h, l, er = fun(a, b)
                self.assertLessEqual(abs(F(a) * F(b) - F(h) - F(l)), F(er))

    def test_real_dd_against_fractions(self):
        rng = random.Random(111)
        for _ in range(3000):
            a = math.ldexp(rng.uniform(-1, 1), rng.randint(-1000, 480))
            b = math.ldexp(rng.uniform(-1, 1), rng.randint(-1000, 480))
            al, bl = a * rng.uniform(-1, 1) * 2.0**-54, b * rng.uniform(-1, 1) * 2.0**-54
            for fun, exact in ((db.dd_add, (F(a)+F(al))+(F(b)+F(bl))),
                               (db.dd_mul, (F(a)+F(al))*(F(b)+F(bl)))):
                h, l, er = fun(a, al, b, bl)
                self.assertLessEqual(abs(exact - F(h) - F(l)), F(er))

    def test_outward_bounds_do_not_underflow_to_zero(self):
        self.assertGreaterEqual(F(db.mul_up(db.ETA, 0.5)), F(db.ETA) / 2)
        self.assertGreaterEqual(F(db.add_up(1.0, db.ETA)), F(1) + F(db.ETA))
        self.assertEqual(db.mul_up(0.0, 1.0), 0.0)

    def test_product_overflow_invalidates_bound(self):
        for fun in (db.two_product, db.two_product_dekker):
            h, l, er = fun(2.0**1000, 2.0**1000)
            self.assertTrue(math.isnan(h) and math.isnan(l) and math.isinf(er))


class ResidualTests(unittest.TestCase):
    def test_dekker_residual_path(self):
        # Exercise the entire no-math.fma branch, not merely its primitive.
        # A fresh cache prevents a previously compiled FMA specialization
        # from being reused after hiding math.fma in this child process.
        code = """import math
if hasattr(math, 'fma'):
    del math.fma
from fractions import Fraction
from test_dd_residual import fixture
from dd_residual import residual_rowsums
import dd_bounds
assert not dd_bounds.HAS_FMA
for tiny in (False, True):
    args, exact = fixture(nn=3, tiny=tiny, growth=2.0**-70 if tiny else 2.0**30)
    bounds, _, _ = residual_rowsums(*args, 1)
    assert all(want <= Fraction(float(got)) for want, got in zip(exact, bounds))
"""
        with tempfile.TemporaryDirectory() as cache:
            env = dict(os.environ, NUMBA_CACHE_DIR=cache, OPENBLAS_NUM_THREADS="1",
                       OMP_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
            proc = subprocess.run([sys.executable, "-c", code], cwd=Path(__file__).parent,
                                  env=env, capture_output=True, text=True, timeout=90)
        self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_exact_rows_random_complex_and_different_patterns(self):
        for seed in range(5):
            args, exact = fixture(seed=seed, perturb=True)
            for chunks in (1, 3):
                bound, _, _ = residual_rowsums(*args, chunks)
                for got, want in zip(bound, exact):
                    self.assertLessEqual(want, F(float(got)))

    def test_underflow_and_amplification(self):
        # The inner D X^H can lose bits far below the subnormal boundary;
        # an outer factor of 2^400 must amplify the corresponding radius.
        for exponent in (-100, -70, -30, 0, 400):
            args, exact = fixture(nn=2, tiny=True, growth=2.0**exponent)
            bound, _, _ = residual_rowsums(*args, 1)
            for got, want in zip(bound, exact):
                self.assertLessEqual(want, F(float(got)))

    def test_inner_underflow_radius_is_multiplied_by_outer_factor(self):
        from dd_residual import block_acc
        D, X, v, ve = np.zeros(16), np.zeros(16), np.zeros(16), np.zeros(4)
        D[0], X[0] = 2.0**-1000, 2.0**-100
        block_acc(v, ve, D, X, np.zeros(4))
        outer, acc, err = np.zeros(16), np.zeros(16), np.zeros(4)
        outer[0] = 2.0**500
        block_acc(acc, err, outer, v, ve)
        exact = F(2)**-600
        self.assertLessEqual(abs(exact-F(acc[0])-F(acc[1])), F(err[0]))
        # Without propagation the local rounding radius alone misses it.
        lost_err = np.zeros(4)
        block_acc(np.zeros(16), lost_err, outer, v, np.zeros(4))
        self.assertLess(F(lost_err[0]), exact)

    def test_sharper_than_legacy_on_growth_fixture(self):
        args, exact = fixture(growth=2.0**30)
        new, _, _ = residual_rowsums(*args, 1)
        old, _, _, _ = legacy_rowsums(*args, 1)
        for got, want in zip(new, exact):
            self.assertLessEqual(want, F(float(got)))
        ratio = float(old.max() / new.max())
        self.assertGreater(ratio, 5.0)
        print(f"planted growth: legacy/new bound = {ratio:.1f}")

    def test_nonfinite_bound_refuses(self):
        args, _ = fixture(nn=2)
        args[3][0, 0] = math.inf
        with self.assertRaises(ValueError):
            residual_rowsums(*args, 1)

    def test_worker_environment_probe(self):
        args, _ = fixture(nn=2)
        probes = db.environment_probes()
        probes[3] = 7.0
        rows, _, _ = _rowsums(*args, 3, probes)
        self.assertTrue(np.all(np.isinf(rows)))


class EnvironmentTests(unittest.TestCase):
    def test_current_environment(self):
        db.check_fp_environment()

    def test_rounding_modes_and_ftz_daz(self):
        # A small native helper changes the actual hardware mode. Restore
        # it in finally, even when a refusal assertion fails.
        cc = os.environ.get("CC") or shutil.which("cc")
        if not cc or os.uname().machine != "x86_64":
            self.skipTest("x86_64 C compiler required for MXCSR mutation test")
        db.check_fp_environment()  # compile before changing the environment
        src = """#include <xmmintrin.h>
unsigned get_mode(void) { return _mm_getcsr(); }
void set_mode(unsigned x) { _mm_setcsr(x); }
"""
        with tempfile.TemporaryDirectory() as tmp:
            c, so = Path(tmp)/"mode.c", Path(tmp)/"mode.so"
            c.write_text(src)
            subprocess.run([cc, "-shared", "-fPIC", str(c), "-o", str(so)], check=True, capture_output=True)
            lib = ctypes.CDLL(str(so))
            lib.get_mode.restype = ctypes.c_uint
            lib.set_mode.argtypes = [ctypes.c_uint]
            original = lib.get_mode()
            base = original & ~((3 << 13) | (1 << 15) | (1 << 6))
            try:
                for bits in (1 << 13, 2 << 13, 3 << 13, 1 << 15, 1 << 6, (1 << 15) | (1 << 6)):
                    lib.set_mode(base | bits)
                    with self.assertRaisesRegex(ValueError, "round-to-nearest-even"):
                        db.check_fp_environment()
            finally:
                lib.set_mode(original)
        db.check_fp_environment()


if __name__ == "__main__":
    unittest.main()
