"""Pod regression tests; run with python -I research/3d/test_zone_certify.py.

No physical instance is built here. GPU arithmetic/reference tests live in --selftest-gpu.
The mock tests deliberately control verified values and refusals independently of feasibility
heuristics, including a refusal after earlier blocks passed and a changed streaming rebuild.
"""

from fractions import Fraction
import os
import select  # Load the stdlib extension before adding this directory's select.py to sys.path.
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import zone_certify as zc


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
