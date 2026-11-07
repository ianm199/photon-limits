"""Small one-thread builder checks: python -B -I research/3d/test_band_smooth.py."""
from __future__ import annotations

import os
from pathlib import Path
import sys
import unittest

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
HERE = Path(__file__).resolve().parent
sys.path[:] = [p for p in sys.path if Path(p).resolve() != HERE]
import numpy as np
import scipy.linalg  # Avoid the local select.py when SciPy imports subprocess.
sys.path.insert(0, str(HERE))
import sphere_zones as sz
import zone_certify as zc
import band_tail_probe as probe


class SmoothBands(unittest.TestCase):
    be = np.linspace(0, np.pi, 5)
    bands = list(zip(be[:-1], be[1:]))

    def test_partition_and_poles(self):
        # Include overlapping ramps as well as exact edge/end points and plateaus.
        for eps in (0, 1e-6, .02, .05, .1, .5):
            th = np.unique(np.r_[np.linspace(0, np.pi, 1001), self.be])
            p = sz.band_partition(th, self.bands, eps)
            self.assertGreaterEqual(p.min(), 0)
            np.testing.assert_allclose(p.sum(axis=0), 1, rtol=0, atol=3e-16)
            np.testing.assert_array_equal(p[:, 0], [1, 0, 0, 0])
            np.testing.assert_array_equal(p[:, -1], [0, 0, 0, 1])
            away = np.min(abs(th[:, None] - self.be[None, 1:-1]), axis=1) > eps
            self.assertTrue(np.all((p[:, away] == 0) | (p[:, away] == 1)))
        for eps in (-.1, np.nan, np.inf, np.pi/4):
            with self.assertRaises(ValueError):
                sz.band_partition(np.array([.5]), self.bands, eps)
        with self.assertRaises(ValueError):
            sz.band_partition(np.array([.5]), [(0, 1), (1.1, np.pi)], .1)

    def test_overlap_identity_and_quadrature(self):
        for m in (-1, 0, 1, 3, 8):
            for eps in (1e-6, .02, .05, .1, .5):
                idx, oo = sz.overlaps_tensor(m, 8, self.bands, "diag", band_smooth=eps)
                o = np.asarray(oo)
                np.testing.assert_allclose(o.sum(axis=0), np.eye(len(idx)), rtol=0, atol=1e-13)
                np.testing.assert_allclose(o, o.conj().transpose(0, 2, 1), rtol=0, atol=1e-14)
                ref = sz.overlaps_tensor(m, 8, self.bands, "diag", q=128, band_smooth=eps)[1]
                np.testing.assert_allclose(o, ref, rtol=0, atol=1e-13)
                self.assertGreaterEqual(np.linalg.eigvalsh(o).min(), -1e-14)
        # Nonuniform bands, including a narrow cap and overlapping transitions.
        bands = [(0, .03), (.03, .05), (.05, 2.7), (2.7, np.pi)]
        o = sz.overlaps(1, 8, bands, band_smooth=.02)[1]
        np.testing.assert_allclose(sum(o), np.eye(24), rtol=0, atol=1e-13)

    def test_rectangular_and_frame_weights(self):
        for m in (-1, 0, 1):
            for kind in ("iso", "pol", "diag", "sym"):
                oo = sz.overlaps_rect(m, 4, 8, self.bands, kind, band_smooth=.05)
                nw = len(sz.weight_tensors(kind))
                count = 3 if kind == "sym" else nw
                summed = sum(oo[b*nw+c] for b in range(4) for c in range(count))
                np.testing.assert_allclose(summed, np.eye(*summed.shape), rtol=0, atol=1e-13)
                square = sz.overlaps_tensor(m, 4, self.bands, kind, band_smooth=.05)[1]
                np.testing.assert_allclose(np.asarray(oo)[:, :, :len(square[0])], square, rtol=0, atol=1e-13)
                whole = sz.overlaps_rect(m, 4, 8, [(0, np.pi)], kind, q=128)
                for c in range(nw):
                    np.testing.assert_allclose(sum(oo[c::nw]), whole[c], rtol=0, atol=1e-13)

    def test_sharp_limit(self):
        sharp = np.array(sz.overlaps_tensor(1, 8, self.bands, "diag")[1])
        errors = []
        for eps in (.04, .02, .01, .005, 1e-5):
            smooth = sz.overlaps_tensor(1, 8, self.bands, "diag", band_smooth=eps)[1]
            errors.append(np.max(np.abs(smooth - sharp)))
        self.assertTrue(np.all(np.array(errors[1:4]) < .3 * np.array(errors[:3])))
        self.assertLess(errors[-1], 1e-8)

    def test_builder_and_zero_hash(self):
        args = (.3, .1, 10+.01j, 3, 3, self.be, "diag", "cell", 12)
        sharp = zc.build_instance(*args)
        zero = zc.build_instance(*args, band_smooth=0)
        self.assertEqual(zc.instance_sha(sharp), zc.instance_sha(zero))
        smooth = zc.build_instance(*args, band_smooth=.05)
        self.assertNotEqual(zc.instance_sha(sharp), zc.instance_sha(smooth))
        stream = zc.build_instance(*args, stream=True, band_smooth=.05)
        for old, new in zip(sharp["blocks"], smooth["blocks"]):
            for k in ("U", "g"):
                np.testing.assert_array_equal(new[k], old[k])
            again = stream["block"](new["m"])
            for k in ("U", "g", "O", "PE"):
                if new[k] is not None:
                    np.testing.assert_array_equal(new[k], again[k])
            np.testing.assert_allclose(new["O"].sum(axis=0), np.eye(len(new["O"][0])), rtol=0, atol=1e-13)
            if new["PE"] is not None:
                E = sz.source_vec(new["m"], 3, np.linspace(0, .3, 4), .3, .1, "tangential")
                self.assertLess(np.max(abs(new["PE"].sum(axis=0) - E)) / np.max(abs(E)), 1e-13)

    def test_probe_basis_and_parseval(self):
        th = np.linspace(1e-5, np.pi-1e-5, 101)
        for m in (-1, 0, 1, 3):
            C = np.concatenate([C for _, C in probe.frames_by_degree(m, 16, th)])
            ref = sz.frame_components(m, 16, th)[1]
            np.testing.assert_allclose(C, ref, rtol=1e-12, atol=5e-14)
        rng = np.random.default_rng(23)
        field = rng.normal(size=(12, 2)) + 1j*rng.normal(size=(12, 2))
        rz = np.array([0, 1])
        # Constant scalar multiplication must not introduce new angular orders.
        co = np.full((4, 3, 2), 1+2j)
        result = probe.spectrum(field, co, rz, self.bands, .05, 4, [8, 16])
        self.assertLess(result["tails"][8]/result["total"], 1e-25)
        np.testing.assert_allclose(result["total"], 5*np.sum(abs(field)**2), rtol=1e-13)
        # Compare the independent recurrence/projection to the original sharp overlap rule.
        co = rng.normal(size=(4, 3, 2)) + 1j*rng.normal(size=(4, 3, 2))
        result = probe.spectrum(field, co, rz, self.bands, 0, 4, [8, 16])
        o = np.asarray(sz.overlaps_rect(1, 16, 4, self.bands, "diag"))
        projected = np.einsum("zab,bn,zn->an", o, field, co.reshape(12, 2))
        by_degree = np.sum(abs(projected.reshape(16, 3, 2))**2, axis=(1, 2))
        np.testing.assert_allclose(result["energies"][1:], by_degree, rtol=1e-12, atol=1e-13)
        np.testing.assert_allclose(result["tails"][16], result["total"]-sum(by_degree), rtol=1e-12)


if __name__ == "__main__":
    unittest.main()
