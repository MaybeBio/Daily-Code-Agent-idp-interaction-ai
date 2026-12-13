"""Check pairing, ties, and comparison symmetry in camera-ready summaries."""
import importlib.util
from pathlib import Path

import numpy as np
import tempfile
import unittest

SPEC = importlib.util.spec_from_file_location(
    "camera_ready", Path(__file__).resolve().parents[1] / "scripts/22_camera_ready_evidence.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def dump(path, hit, tp, fp, order=None):
    order = np.arange(len(hit)) if order is None else np.asarray(order)
    np.savez(path, uid=np.array([f"p{i}" for i in range(len(hit))])[order],
             start=np.zeros(len(hit), dtype=int), end=np.ones(len(hit), dtype=int),
             hit=np.asarray(hit)[order], tp=np.asarray(tp)[order], fp=np.array([fp]))


class CameraReadyStatisticsTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.path = Path(self.directory.name)

    def test_pairing_order_and_comparison_symmetry(self):
        a, b, permuted = [self.path / name for name in ["a.npz", "b.npz", "permuted.npz"]]
        dump(a, [0, 1, 1, 0], [0, 3, 2, 0], 8)
        dump(b, [1, 1, 1, 0], [2, 4, 3, 0], 4)
        dump(permuted, [1, 1, 1, 0], [2, 4, 3, 0], 4, [3, 1, 0, 2])
        forward = MODULE.paired(a, b, n_boot=1000)
        reordered = MODULE.paired(a, permuted, n_boot=1000)
        reverse = MODULE.paired(b, a, n_boot=1000)
        self.assertEqual(forward, reordered)
        self.assertAlmostEqual(forward["gap"], -reverse["gap"])
        np.testing.assert_allclose(forward["ci95"], [-reverse["ci95"][1], -reverse["ci95"][0]])
        self.assertEqual(forward["p_boot_two_sided"], reverse["p_boot_two_sided"])
        self.assertGreater(forward["p_boot_two_sided"], 0)
        self.assertLessEqual(forward["p_boot_two_sided"], 1)

    def test_identical_results_have_unit_tail_fraction(self):
        a = self.path / "a.npz"
        dump(a, [1, 0, 1], [3, 0, 2], 6)
        result = MODULE.paired(a, a, n_boot=100)
        self.assertEqual(result["gap"], 0)
        self.assertEqual(result["ci95"], [0, 0])
        self.assertEqual(result["p_boot_two_sided"], 1)

    def test_mismatched_region_sets_fail(self):
        a, b = self.path / "a.npz", self.path / "b.npz"
        dump(a, [1, 0, 1], [3, 0, 2], 6)
        dump(b, [1, 0], [3, 0], 6)
        with self.assertRaisesRegex(ValueError, "same biological regions"):
            MODULE.paired(a, b, n_boot=100)


if __name__ == "__main__":
    unittest.main()
