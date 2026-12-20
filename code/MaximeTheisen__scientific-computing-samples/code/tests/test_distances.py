"""Small numerical checks with hand-computable inputs and no trajectory files."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from ensemble.features import FeatureResult
from ensemble.distances import (
    build_distance_matrix, concat_features,
    load_distance_matrix, save_distance_matrix,
)


class DistanceTests(unittest.TestCase):
    def setUp(self):
        self.frames = FeatureResult(
            np.array([[0., 0.], [3., 0.], [3., 4.]]), False, "triangle"
        )
        self.expected = np.array([[0, 3, 5], [3, 0, 4], [5, 4, 0]])

    def test_three_four_five_triangle(self):
        distances = build_distance_matrix(self.frames)
        self.assertEqual(distances.dtype, np.float32)
        np.testing.assert_array_equal(distances, self.expected)

    def test_rms_scale_depends_on_feature_count(self):
        distances = build_distance_matrix(self.frames, metric="rmsd_of_features")
        np.testing.assert_allclose(distances, self.expected / np.sqrt(2))

    def test_precomputed_matrix_is_symmetrised_without_mutation(self):
        raw = np.array([[1., 2.], [4., 1.]], dtype=np.float32)
        original = raw.copy()
        result = FeatureResult(raw, True, "precomputed")
        np.testing.assert_array_equal(build_distance_matrix(result), [[0, 3], [3, 0]])
        np.testing.assert_array_equal(raw, original)

    def test_mixed_representations_are_rejected(self):
        pairwise = FeatureResult(self.expected, True, "distances")
        with self.assertRaises(ValueError):
            concat_features([self.frames, pairwise])

    def test_invalid_precomputed_distances(self):
        for data in (np.zeros((1, 3)), [[0, -1], [-1, 0]], [[0, np.nan], [1, 0]]):
            with self.subTest(data=data), self.assertRaises(ValueError):
                build_distance_matrix(FeatureResult(data, True, "invalid"))

    def test_binary_round_trip(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "distances.bin"
            save_distance_matrix(self.expected, path)
            restored = load_distance_matrix(path)
            np.testing.assert_array_equal(restored, self.expected)
            self.assertEqual(restored.dtype, np.float32)


if __name__ == "__main__":
    unittest.main()
