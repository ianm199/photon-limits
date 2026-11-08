"""Small safety checks for exact cut retention and loop acceptance semantics."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path = [p for p in sys.path if Path(p).resolve() != HERE]
import unittest
from unittest.mock import patch
import copy
import contextlib
import io
import json
import tempfile
sys.path.insert(0, str(HERE))
import interface_cut_loop as loop
import interface_cuts as ic
from band_edge_args import decimal_band_edges


def sample():
    geom = dict(bands=1, rzones=2, weights="diag", band_edges_over_pi=["0", "1"],
                band_smooth_exact="0", chi_decimals=["10", "0.01"])
    witness = dict(band=0, radial_interface=1, tangent_component=2, p="1/20", h_plus="1", h_minus="-1/2",
                   polarization_real=[.3, -.2, .1, .7], polarization_imag=[.1, .4, -.6, 0.])
    constant, entries = ic.coefficients(geom, witness)
    return dict(schema=ic.SCHEMA, geometry=geom,
                cuts=[dict(witness=witness, constant_exact=constant, entries=entries)])


class LoopChecks(unittest.TestCase):
    def test_decimal_edges(self):
        edges = [str(7.5*j) for j in range(25)]
        self.assertEqual(decimal_band_edges(edges), decimal_band_edges([" ".join(edges)]))
        self.assertEqual(decimal_band_edges(edges), decimal_band_edges(["["+",".join(edges)+"]"]))
        for bad in (["0", "NaN", "180"], ["0 7.5 ... 180"], ["0 15 7.5 180"], ["0 7.5 inf"]):
            with self.assertRaises(ValueError):
                decimal_band_edges(bad)

    def test_exact_dedup_and_reconstruction(self):
        b = sample()
        empty = dict(schema=b["schema"], geometry=b["geometry"], cuts=[])
        self.assertEqual(loop.merge_cuts(empty, b), 1)
        self.assertEqual(loop.merge_cuts(empty, b), 0)
        changed = copy.deepcopy(b)
        changed["cuts"][0]["witness"]["polarization_real"][0] += 1e-14
        c, entries = ic.coefficients(changed["geometry"], changed["cuts"][0]["witness"])
        changed["cuts"][0].update(constant_exact=c, entries=entries)
        self.assertEqual(loop.merge_cuts(empty, changed), 1)  # no approximate dedup
        changed["cuts"][0]["entries"][0]["coefficient_exact"] = "0"
        with self.assertRaises(ValueError):
            loop.merge_cuts(empty, changed)
        wrong = sample()
        wrong["geometry"]["band_smooth_exact"] = "1/100"
        with self.assertRaises(ValueError):
            loop.merge_cuts(empty, wrong)

    def test_no_export_cap(self):
        b = sample()
        b["geometry"]["rzones"] = 36
        b["cuts"] = []
        point = loop.np.r_[loop.np.full(108, -.1), loop.np.full(108, 2.5)]
        report = dict(exported_cut_count=70, negative_site_plane_witnesses=70)
        with patch.object(ic, "scan", return_value=(report, b)) as scan:
            audit, _ = loop.probe_point(point, None, b, "1e-6", "1e-6")
            self.assertEqual(scan.call_args.kwargs["max_cuts"], 70)
            self.assertFalse(audit["E34_exact_verified"])
        report["exported_cut_count"] = 64
        with patch.object(ic, "scan", return_value=(report, b)):
            with self.assertRaises(ArithmeticError):
                loop.probe_point(point, None, b, "1e-6", "1e-6")

    def test_exact_lift_and_negative_cut(self):
        b = sample()
        point = loop.np.r_[loop.np.full(6, -.1), loop.np.full(6, 2.5)]
        aux = loop.np.tile([.1, 2.5], (2, 1))
        self.assertTrue(ic.verify_site_lift(point, aux, b["geometry"], "1e-6"))
        self.assertGreater(ic.validate_bundle(b, point)[0], 0)
        point[6:] -= 10000.
        self.assertLess(ic.validate_bundle(b, point)[0], 0)
        self.assertFalse(ic.verify_site_lift(point, aux, b["geometry"], "1e-6"))

    def test_fail_closed_summary(self):
        good = dict(E34_exact_verified=True, enforced_cuts_exact_verified=True,
                    interface=dict(negative_site_plane_witnesses=0))
        self.assertTrue(loop.final_success("no_negative_witness_found", good, True, True))
        for status in ("round_limit", "optimizer_incomplete", "exact_constraint_check_failed"):
            self.assertFalse(loop.final_success(status, good, True, True))
        for key in ("E34_exact_verified", "enforced_cuts_exact_verified"):
            bad = copy.deepcopy(good)
            bad[key] = False
            self.assertFalse(loop.final_success("no_negative_witness_found", bad, True, True))
        bad = copy.deepcopy(good)
        bad["interface"]["negative_site_plane_witnesses"] = 1
        self.assertFalse(loop.final_success("no_negative_witness_found", bad, True, True))
        self.assertFalse(loop.final_success("no_negative_witness_found", good, False, True))
        self.assertFalse(loop.final_success("no_negative_witness_found", good, True, False))

    def test_exclusive_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"record.json"
            loop.write_json(path, dict(retain=True))
            with self.assertRaises(FileExistsError):
                loop.write_json(path, dict(retain=False))
            self.assertEqual(loop.read_events(path), [])  # pretty JSON isn't JSONL
            self.assertIn("true", path.read_text())

    def test_two_round_controller_replay(self):
        """Replay real points; mock ONLY the expensive optimizer subprocess.

        This is a controller test, not evidence of optimizer convergence.
        E34, all new/old cuts, the separation scans, and final zone_certify
        actually run. Missing optional research fixtures cause a skip.
        """
        root = HERE.parent.parent
        initial = root/"runs/20261108T011845Z-x3d-e34-caps/caps/lam.npy"
        points = [root/"runs/20261108T052532Z-x3d-interface-repair/caps16",
                  root/"runs/20261108-interface-cut-loop-smoke-v3"]
        if not initial.exists() or any(not (point/"lam.npy").exists() for point in points):
            self.skipTest("optional capped-layout controller replay fixtures absent")
        real_run, seen_warms = loop.subprocess.run, []
        with tempfile.TemporaryDirectory() as temp:
            run = Path(temp)/"loop"

            def replay_optimizer(command, **kwargs):
                script = next(Path(s).name for s in command if str(s).endswith(".py"))
                if script == "zone_certify.py":
                    return real_run(command, **kwargs)
                index = len(seen_warms)
                self.assertLess(index, 2)
                warm = Path(command[command.index("--warm-from")+1])
                seen_warms.append(warm)
                expected = initial if index == 0 else run/"round-000/opt/lam.npy"
                self.assertEqual(warm, expected)
                target = Path(command[command.index("--run-dir")+1])
                target.mkdir()
                for name in ("lam.npy", "symbol-aux.npy"):
                    loop.save_array(target/name, loop.np.load(points[index]/name, allow_pickle=False))
                # Convergence status is simulated ONLY to exercise the driver;
                # no optimizer-optimality assertion follows from this test.
                loop.write_json(target/"result.json", dict(status="converged", D=12.7))
                return loop.subprocess.CompletedProcess(command, 0)

            with patch.object(loop.subprocess, "run", side_effect=replay_optimizer), contextlib.redirect_stdout(io.StringIO()):
                status = loop.main(["--lam", str(initial), "--run-dir", str(run), "--max-rounds", "3",
                                    "--band-edges-deg", "0 10 30 50 70 90 110 130 150 170 180",
                                    "--band-smooth", ".04", "--pole-iso"])
            summary = json.loads((run/"summary.json").read_text())
            rounds = [r for r in loop.read_events(run/"trace.jsonl") if r["case"] == "cut_round"]
            self.assertEqual(status, 0, summary)
            self.assertEqual(len(rounds), 2)
            self.assertGreater(rounds[0]["cuts_added"], 0)
            self.assertEqual(rounds[1]["cut_count_before"], rounds[0]["cut_count_after"])
            self.assertTrue(summary["finite_stored_model_certified"])
            self.assertTrue(summary["final_all_saved_cuts_above_margin"])
            self.assertFalse(summary["continuum_certified"])


if __name__ == "__main__":
    unittest.main()
