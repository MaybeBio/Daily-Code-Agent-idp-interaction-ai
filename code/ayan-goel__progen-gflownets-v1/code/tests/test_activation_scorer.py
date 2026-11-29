"""Synthetic tests of PADDLE encoding and aggregation; no real model execution."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from stability_gfn.activation.scorer import (
    ALPHABET,
    SCORE_OFFSET,
    PaddleNoSS,
    encode_sequences,
)


class FakeModel:
    """Use an amino-acid channel to make sequence-order mistakes observable."""

    def __init__(self, offset):
        self.offset = offset
        self.batch_lengths = []

    def __call__(self, encoded, training):
        if training:
            raise AssertionError("The biological scorer must run in inference mode.")
        self.batch_lengths.append(len(encoded))
        return (
            encoded[:, :, ALPHABET.index("D")].sum(axis=1, keepdims=True) + self.offset
        )


class ActivationScorerTests(unittest.TestCase):
    def test_native_encoding_order_and_validation(self):
        sequence = ALPHABET + ALPHABET + ALPHABET[:13]
        encoded = encode_sequences([sequence])
        self.assertEqual(encoded.shape, (1, 53, 20))
        self.assertEqual(encoded.dtype, np.float32)
        np.testing.assert_array_equal(encoded[0, :20], np.eye(20, dtype=np.float32))
        np.testing.assert_array_equal(encoded.sum(axis=2), np.ones((1, 53)))
        for invalid in ["A" * 52, "A" * 54, "X" + "A" * 52, "a" * 53]:
            with self.subTest(invalid=invalid):
                with self.assertRaises(ValueError):
                    encode_sequences([invalid])
        with self.assertRaises(TypeError):
            encode_sequences(sequence)

    def test_ten_member_mean_offset_batching_and_empty_input(self):
        models = [FakeModel(index) for index in range(10)]
        scorer = PaddleNoSS(models, batch_size=2)
        sequences = ["A" * 53, "D" * 53, "D" * 10 + "A" * 43]
        np.testing.assert_allclose(
            scorer.predict(sequences),
            np.array([0, 53, 10]) + 4.5 + SCORE_OFFSET,
            rtol=1e-6,
        )
        self.assertTrue(all(model.batch_lengths == [2, 1] for model in models))
        self.assertEqual(scorer.predict([]).shape, (0,))
        with self.assertRaises(TypeError):
            scorer.predict(sequences[0])

    def test_partial_ensemble_and_invalid_predictions_are_rejected(self):
        with self.assertRaises(ValueError):
            PaddleNoSS([FakeModel(0)])
        with self.assertRaises(ValueError):
            PaddleNoSS([FakeModel(0)] * 10, batch_size=0)
        for output in (np.zeros((1, 2)), np.full((1, 1), np.nan)):
            with self.subTest(shape=output.shape):
                scorer = PaddleNoSS([lambda *args, **kwargs: output] * 10)
                with self.assertRaises(ValueError):
                    scorer.predict(["A" * 53])

    def test_missing_model_files_fail_before_tensorflow_import(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(FileNotFoundError):
                PaddleNoSS.from_directory(Path(directory))


if __name__ == "__main__":
    unittest.main()
