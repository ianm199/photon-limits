"""Pod regression tests; run with python -I research/3d/test_zone_certify.py.

No physical instance is built here. GPU arithmetic/reference tests live in --selftest-gpu.
The mock tests deliberately control verified values and refusals independently of feasibility
heuristics, including a refusal after earlier blocks passed and a changed streaming rebuild.
"""

from fractions import Fraction
import os
import select  # Load the stdlib extension before adding this directory's select.py to sys.path.
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import zone_certify as zc


def exact_complex(z):
    return Fraction(float(z.real)), Fraction(float(z.imag))


def exact_product(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


class StructuredTests(unittest.TestCase):
    def fixture(self, m=0, seed=7):
        rng = np.random.default_rng(seed)
        nrad, na, nr = 2, 4, 2
        sizes = ([nrad] if m == 0 else []) + [3 * nrad] * 2
        n = sum(sizes)
        Um = np.zeros((n, n), dtype=np.complex128)
        pos = 0
        for k in sizes:
            Um[pos:pos + k, pos:pos + k] = rng.standard_normal((k, k)) + 1j * rng.standard_normal((k, k))
            pos += k
        O = rng.standard_normal((na, n // nrad, n // nrad)) + 1j * rng.standard_normal((na, n // nrad, n // nrad))
        return {"m": m, "U": Um, "O": O}, rng.standard_normal(na * nr), np.arange(nrad), nr

    def dense(self, blk, coef, rz, nr):
        O, Um = blk["O"], blk["U"]
        na, nrad, n = len(O), len(rz), len(Um)
        L = np.zeros((n, n), dtype=np.complex128)
        aL = np.zeros((n, n))
        w = coef.reshape(na, nr)[:, rz]
        for b in range(na):
            L += np.kron(O[b], np.diag(w[b]))
            aL += np.kron(np.abs(O[b]), np.diag(np.abs(w[b])))
        eL = zc.SAFE * (2 * zc.gam(na + 2) * aL + zc.TINY)
        W, aW = zc.cmatmul(L, Um)
        eW = zc.SAFE * (2 * zc.gam(n + 2) * aW * (1 + zc.gam(n))
                        + (eL @ np.abs(Um)) * (1 + zc.gam(n)) + zc.TINY)
        return W, eW

    def exact_W(self, blk, coef, rz, nr):
        O, Um = blk["O"], blk["U"]
        na, nrad, n = len(O), len(rz), len(Um)
        out = {}
        for i in range(n):
            cell = i % nrad
            for j in range(n):
                re, im = Fraction(0), Fraction(0)
                for a in range(O.shape[1]):
                    u = exact_complex(Um[a * nrad + cell, j])
                    for b in range(na):
                        p, q = exact_product(exact_complex(O[b, i // nrad, a]), u)
                        c = Fraction(float(coef[b * nr + rz[cell]]))
                        re, im = re + c * p, im + c * q
                out[i, j] = re, im
        return out

    def test_structured_error_encloses_exact_and_improves_dense(self):
        for m, seed in ((0, 7), (1, 11), (0, 29)):
            with self.subTest(m=m, seed=seed):
                blk, coef, rz, nr = self.fixture(m, seed)
                exact = self.exact_W(blk, coef, rz, nr)
                _, dense_bound = self.dense(blk, coef, rz, nr)
                for s, e, W, eW in zc.structured_products(blk, coef, rz, nr):
                    self.assertTrue(np.all(eW <= dense_bound[:, s:e]))
                    for i, j in np.ndindex(W.shape):
                        a, b = exact_complex(W[i, j])
                        re, im = exact[i, s + j]
                        self.assertLessEqual((a - re)**2 + (b - im)**2, Fraction(float(eW[i, j]))**2)

    def test_structural_cell_zeros_keep_underflow_slack(self):
        blk, coef, rz, nr = self.fixture()
        blk["O"].fill(0)
        blk["U"] *= 2.0**490
        _, dense_bound = self.dense(blk, coef, rz, nr)
        for s, e, W, eW in zc.structured_products(blk, coef, rz, nr):
            self.assertTrue(np.all(W == 0))
            self.assertTrue(np.all(eW > zc.TINY * 2.0**480))
            self.assertTrue(np.all(eW <= dense_bound[:, s:e]))

    def test_off_block_entry_refused_exactly(self):
        for ij in ((0, 3), (3, 0)):
            blk, coef, rz, nr = self.fixture()
            blk["U"][ij] = np.nextafter(0.0, 1.0) * 1j
            with self.assertRaisesRegex(ValueError, "not block diagonal"):
                list(zc.structured_products(blk, coef, rz, nr))

    def test_assembled_Q_is_hermitian_and_encloses_exact(self):
        blk, l1, rz, nr = self.fixture()
        l2, beta = l1[::-1].copy(), 0.7
        exact1, exact2 = self.exact_W(blk, l1, rz, nr), self.exact_W(blk, l2, rz, nr)
        # Force multiple tile pairs, including a short final tile.
        with patch.object(zc, "TILE", 5):
            Q, eQ = zc.assemble_structured(blk, l1, l2, beta, rz, nr)
        np.testing.assert_array_equal(Q, Q.conj().T)
        for i, j in np.ndindex(Q.shape):
            a, b = exact1[i, j], exact1[j, i]
            c, d = exact2[i, j], exact2[j, i]
            re = (Fraction(beta) if i == j else 0) - (a[0] + b[0] + c[1] + d[1]) / 2
            im = (-a[1] + b[1] + c[0] - d[0]) / 2
            x, y = exact_complex(Q[i, j])
            self.assertLessEqual((x - re)**2 + (y - im)**2, Fraction(float(eQ[i, j]))**2)

    def test_tiled_residual_bounds_true_residual_with_wrong_witness(self):
        rng = np.random.default_rng(12)
        L = np.tril(rng.standard_normal((9, 9)) + 1j * rng.standard_normal((9, 9)))
        Q = L @ L.conj().T
        L[2, 0] += 0.01j
        shift = 0.125
        with patch.object(zc, "TILE", 4):
            bound = zc.residual_norm_tiled(Q, L, shift)
        squared = Fraction(0)
        for i, j in np.ndindex(Q.shape):
            re, im = Fraction(0), Fraction(0)
            for k in range(len(Q)):
                a, b = exact_product(exact_complex(L[i, k]), exact_complex(L[j, k].conjugate()))
                re, im = re + a, im + b
            a, b = exact_complex(Q[i, j] - (shift if i == j else 0))
            squared += (re - a)**2 + (im - b)**2
        self.assertLessEqual(squared, Fraction(bound)**2)

    def test_target_memory_plans_include_larger_unexcited_block(self):
        for lmax, nrad, n in ((128, 64, 24640), (24, 512, 37376)):
            plan = zc.memory_plan(lmax, nrad)
            self.assertEqual(plan["n_max"], n)
            self.assertLess(plan["planned_peak_bytes"], 80 * 10**9)
            self.assertGreaterEqual(plan["array_budget_bytes"], max(
                v for b in plan["blocks"] for v in b["phase_array_bytes"].values()))

    def test_dry_plan_needs_neither_blocks_nor_cuda_nor_lambda(self):
        with patch.object(sys, "argv", ["zone_certify.py", "--dry-plan", "--lmax", "128", "--nrad", "64"]), \
                patch.object(zc, "build_instance", side_effect=AssertionError("built blocks")), \
                patch.object(zc, "check_environment", side_effect=AssertionError("ran probes")), \
                patch.object(zc, "Arithmetic", side_effect=AssertionError("initialized backend")), \
                patch.object(zc, "emit") as emit:
            zc.main()
        self.assertEqual(emit.call_args.args[0]["n_max"], 24640)

    def test_insufficient_device_memory_refused_before_pool_setup(self):
        plan = zc.memory_plan(24, 512)
        runtime = SimpleNamespace(memGetInfo=lambda: (plan["planned_peak_bytes"] - 1, 80 * 10**9))
        ops = SimpleNamespace(clear=lambda: None, xp=SimpleNamespace(cuda=SimpleNamespace(runtime=runtime)))
        with patch.object(zc, "emit"), self.assertRaisesRegex(SystemExit, "below the conservative peak"):
            zc.check_gpu_memory(ops, plan)


def instance():
    inst = zc.scalar_instance(1.0, 2.0, 1.0)
    for m in (2, 3):
        inst["blocks"].append({**inst["blocks"][0], "m": m})
    inst["ms"] = list(range(4))
    inst["gamma"] = 1.0
    return inst


class ScreeningTests(unittest.TestCase):
    def sweep(self, values=(3, 1, 2), failures=(), stream=False, screen=True):
        inst = instance()
        sha = zc.instance_sha(inst)
        if stream:
            blocks = inst.pop("blocks")
            inst["block"] = lambda m: blocks[m]
        calls, records = [], []

        def check(inst, blk, l1, l2, log=None, ops=zc.CPU):
            i, m = int(l2[0]), blk["m"]
            calls.append((i, m))
            ok = (i, m) not in failures
            q = Fraction(values[i]) if m == 1 else Fraction(0)
            rec = {"m": m, "mu": 1.0 if ok else -1.0, "scale": 1.0,
                   "status": "certified" if ok else "not proven positive definite",
                   "phase_seconds": zc.phase_times()}
            if log:
                log({"case": "cert-block", **rec})
            return ok, rec, q if ok else None, float(q) if ok else None

        with patch.object(zc, "certify_block", side_effect=check):
            results, actual_sha, lams, scale = zc.certify_backoffs(
                inst, np.zeros(2), [0, 1, 2], screen, records.append)
        self.assertEqual(actual_sha, sha)
        self.assertEqual(scale, 1.0)
        self.assertEqual(len(calls), len(set(calls)), "a cached (point,m) check ran twice")
        self.assertEqual(calls[:3], [(0, 1), (1, 1), (2, 1)])
        return results, calls, records

    def test_only_best_candidate_gets_other_blocks(self):
        for stream in (False, True):
            with self.subTest(stream=stream):
                results, calls, records = self.sweep(stream=stream)
                self.assertEqual([r[0] for r in results], ["screened", "certified", "screened"])
                self.assertEqual(calls[3:], [(1, 0), (1, 2), (1, 3)])
                self.assertEqual([r["m"] for r in results[1][3]], [0, 1, 2, 3])
                self.assertEqual(results[1][1], 2.0)
                skipped = [r for r in records if r["case"] == "cert-skipped"]
                self.assertEqual(skipped[0]["skipped_m"], [0, 2, 3])
                self.assertEqual(skipped[1]["skipped_m"], [])

    def test_late_refusal_rechecks_prior_blocks_at_next_multiplier(self):
        for stream in (False, True):
            with self.subTest(stream=stream):
                results, calls, records = self.sweep(failures={(1, 2)}, stream=stream)
                self.assertEqual([r[0] for r in results], ["screened", "refused", "certified"])
                self.assertEqual(calls[3:], [(1, 0), (1, 2), (2, 0), (2, 2), (2, 3)])
                self.assertEqual(results[2][1], 3.0)
                self.assertTrue(any(r["case"] == "cert-screen-fallback" and r["refused_m"] == 2 for r in records))

    def test_all_excited_blocks_refuse(self):
        results, calls, _ = self.sweep(failures={(i, 1) for i in range(3)}, stream=True)
        self.assertEqual([r[0] for r in results], ["refused"] * 3)
        self.assertEqual(len(calls), 3)

    def test_no_partial_certificate_when_every_candidate_fails_later(self):
        results, _, _ = self.sweep(failures={(i, 3) for i in range(3)}, stream=True)
        self.assertEqual([r[0] for r in results], ["refused"] * 3)

    def test_screen_winner_matches_full_sweep(self):
        screened, _, _ = self.sweep(failures={(1, 2)})
        full, _, _ = self.sweep(failures={(1, 2)}, screen=False)
        self.assertEqual(min(r[1] for r in screened), min(r[1] for r in full))

    def test_ties_are_stable(self):
        results, calls, _ = self.sweep(values=(1, 1, 1))
        self.assertEqual([r[0] for r in results], ["certified", "screened", "screened"])
        self.assertEqual(calls[3:], [(0, 0), (0, 2), (0, 3)])

    def test_rebuilt_float_change_refused(self):
        inst = instance()
        blocks = inst.pop("blocks")
        inst["block"] = lambda m: blocks[m]
        source = zc.BlockSource(inst)
        source.load(0)
        blocks[0] = {**blocks[0], "U": np.ones((1, 1), dtype=np.complex128)}
        with self.assertRaisesRegex(ArithmeticError, "stored floats changed"):
            source.load(0)


if __name__ == "__main__":
    unittest.main()
