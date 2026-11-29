"""Optional CPU SavedModel compatibility check using synthetic weights only.

Run in .venv-activation. To also compare against pinned upstream prediction code,
set PADDLE_AUDIT_UPSTREAM to its downloaded paddle.py; the upstream loader is
replaced by the synthetic ensemble, so no pretrained model can be loaded.
"""

import importlib.util
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

from stability_gfn.activation.scorer import ALPHABET, SCORE_OFFSET, PaddleNoSS


@unittest.skipUnless(
    importlib.util.find_spec("tensorflow") is not None,
    "Requires the separate activation-audit TensorFlow environment",
)
class SyntheticTensorFlowTests(unittest.TestCase):
    def test_synthetic_savedmodel_ensemble_and_upstream_equivalence(self):
        # Set visibility before TensorFlow is imported, including direct unittest
        # invocation outside the CPU-only experiment wrapper.
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
        os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"
        os.environ["TF_ENABLE_ONEDNN_OPTS"] = "0"
        import tensorflow as tf

        from stability_gfn.activation.audit import check_upstream_equivalence

        tf.config.set_visible_devices([], "GPU")
        tf.config.threading.set_inter_op_parallelism_threads(2)
        tf.config.threading.set_intra_op_parallelism_threads(2)
        kernel = np.zeros((53, 20), dtype=np.float32)
        kernel[:, ALPHABET.index("D")] = np.arange(1, 54, dtype=np.float32) / 53
        kernel = kernel.reshape(53 * 20, 1)
        sequences = ["D" + "A" * 52, "A" * 52 + "D", "A" * 53]
        expected = np.array([1 / 53, 1, 0]) + 4.5 + SCORE_OFFSET

        with tempfile.TemporaryDirectory() as directory, tf.device("/CPU:0"):
            root = Path(directory)
            for index in range(10):
                model = tf.keras.Sequential(
                    [
                        tf.keras.layers.Input(shape=(53, 20)),
                        tf.keras.layers.Flatten(),
                        tf.keras.layers.Dense(
                            1,
                            kernel_initializer=tf.keras.initializers.Constant(kernel),
                            bias_initializer=tf.keras.initializers.Constant(index),
                        ),
                    ]
                )
                model.save(
                    root / f"PADDLE_noSS_split{index}.model",
                    include_optimizer=False,
                )
            scorer = PaddleNoSS.from_directory(root, batch_size=2, cpu_threads=2)
            np.testing.assert_allclose(scorer.predict(sequences), expected, rtol=1e-6)
            np.testing.assert_allclose(
                scorer.predict(sequences[::-1]), expected[::-1], rtol=1e-6
            )
            upstream_path = os.environ.get("PADDLE_AUDIT_UPSTREAM")
            if upstream_path:
                result = check_upstream_equivalence(
                    scorer, sequences, Path(upstream_path)
                )
                self.assertTrue(result["passed"])
                self.assertLessEqual(result["maximum_absolute_difference"], 1e-5)
            self.assertEqual(tf.config.get_visible_devices("GPU"), [])


if __name__ == "__main__":
    unittest.main()
