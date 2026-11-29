"""Synthetic alignment/cache/contract checks; no pretrained model is loaded."""

import importlib.metadata
import importlib.util
import sys
import types
import unittest
from unittest.mock import patch

import numpy as np

from stability_gfn.activation.tada_scorer import (
    TadaScorer,
    UpstreamFeatureCache,
    native_windows,
)


class TadaScorerTests(unittest.TestCase):
    def test_windows_preserve_peptide_order_duplicates_and_every_start(self):
        sequence = "D" * 13 + "A" * 40
        calls = []

        def predict(windows):
            calls.append(len(windows))
            return [window.count("D") / 40 for window in windows]

        scorer = TadaScorer(predict, batch_size=9)
        actual = scorer.score_windows([sequence, "A" * 53, sequence])
        expected = np.arange(13, -1, -1) / 40
        np.testing.assert_allclose(actual[0], expected)
        np.testing.assert_array_equal(actual[1], np.zeros(14))
        np.testing.assert_array_equal(actual[0], actual[2])
        self.assertEqual(calls, [9, 9, 9, 9, 6])
        self.assertEqual(scorer.score_windows([]).shape, (0, 14))

    def test_rejects_unsupported_input_and_invalid_predictions(self):
        for sequence in ["A" * 52, "A" * 54, "X" * 53, "a" * 53]:
            with self.subTest(sequence=sequence):
                with self.assertRaises(ValueError):
                    native_windows([sequence])
        with self.assertRaises(TypeError):
            native_windows("A" * 53)
        for value in [np.nan, np.inf, -0.01, 1.01]:
            scorer = TadaScorer(lambda windows: [value] * len(windows))
            with self.subTest(value=value), self.assertRaises(ValueError):
                scorer.score_windows(["A" * 53])
        scorer = TadaScorer(lambda windows: np.zeros((len(windows), 2)))
        with self.assertRaises(ValueError):
            scorer.score_windows(["A" * 53])

    def test_parity_gate_fails_before_biological_report(self):
        scorer = TadaScorer(lambda windows: np.full(len(windows), 0.2))
        scorer.upstream_predict = lambda windows: np.full(len(windows), 0.2)
        self.assertTrue(scorer.verify_upstream_parity(["A" * 53])["passed"])
        scorer.upstream_predict = lambda windows: np.full(len(windows), 0.21)
        with self.assertRaisesRegex(RuntimeError, "parity failed"):
            scorer.verify_upstream_parity(["A" * 53])

    def test_caches_restored_on_feature_exception(self):
        def original_alpha(sequence):
            return [0] * len(sequence)

        def original_parameters(sequence):
            return sequence

        def broken_features(windows):
            raise RuntimeError("synthetic failure")

        module = types.SimpleNamespace(
            alpha=types.SimpleNamespace(predict=original_alpha),
            SequenceParameters=original_parameters,
            create_features=broken_features,
        )
        cache = UpstreamFeatureCache(module)
        with self.assertRaisesRegex(RuntimeError, "synthetic failure"):
            cache.create_features(["A" * 40])
        self.assertIs(module.alpha.predict, original_alpha)
        self.assertIs(module.SequenceParameters, original_parameters)


class UpstreamSyntheticFeatureTests(unittest.TestCase):
    def test_real_feature_code_cached_vs_uncached_with_fake_alpha(self):
        try:
            distribution = importlib.metadata.distribution("TADA_T2")
            importlib.metadata.distribution("localcider")
        except importlib.metadata.PackageNotFoundError:
            self.skipTest(
                "Requires .venv-tada; no real models are loaded by this test."
            )
        alpha_calls = []

        def fake_alpha(sequence):
            alpha_calls.append(sequence)
            return [float(ord(residue) % 17) for residue in sequence]

        fake_module = types.ModuleType("alphaPredict")
        fake_module.predict = fake_alpha
        feature_path = distribution.locate_file("TADA_T2/backend/features.py")
        spec = importlib.util.spec_from_file_location(
            "synthetic_tada_features", feature_path
        )
        module = importlib.util.module_from_spec(spec)
        # Executing just this source file with a stub alphaPredict import avoids
        # TADA's package initializer and alphaPredict's pretrained model loader.
        with patch.dict(sys.modules, {"alphaPredict": fake_module}):
            spec.loader.exec_module(module)
        module.get_scaler_path = lambda: str(
            distribution.locate_file("TADA_T2/data/scaler_metric.npy")
        )
        sequences = [("ACDEFGHIKLMNPQRSTVWY" * 3)[:53], "DESKL" * 10 + "DES"]
        windows = native_windows(sequences)
        expected = module.create_features(windows)
        alpha_calls.clear()
        cache = UpstreamFeatureCache(module, cache_size=1000)
        observed = cache.create_features(windows)
        np.testing.assert_array_equal(observed, expected)
        np.testing.assert_array_equal(
            module.scale_features_predict(observed),
            module.scale_features_predict(expected),
        )
        unique_five_mers = {window[i : i + 5] for window in windows for i in range(36)}
        self.assertEqual(len(alpha_calls), len(unique_five_mers))
        self.assertGreater(cache.statistics()["alpha_five_mer"]["hits"], 0)


if __name__ == "__main__":
    unittest.main()
