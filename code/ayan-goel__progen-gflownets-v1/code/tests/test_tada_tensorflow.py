"""CPU runtime compatibility using the upstream architecture and random weights."""

import importlib.metadata
import importlib.util
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("tensorflow") is not None,
    "Requires the separate .venv-tada environment",
)
class SyntheticTadaTensorFlowTests(unittest.TestCase):
    def test_native_architecture_random_checkpoint_round_trip(self):
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
        os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"
        os.environ["TF_ENABLE_ONEDNN_OPTS"] = "0"
        import tensorflow as tf

        tf.config.set_visible_devices([], "GPU")
        tf.config.threading.set_inter_op_parallelism_threads(2)
        tf.config.threading.set_intra_op_parallelism_threads(2)
        try:
            distribution = importlib.metadata.distribution("TADA_T2")
        except importlib.metadata.PackageNotFoundError:
            self.skipTest(
                "Requires installed TADA_T2 source; no real weights are used."
            )
        model_path = distribution.locate_file("TADA_T2/backend/model.py")
        spec = importlib.util.spec_from_file_location(
            "synthetic_tada_model", model_path
        )
        module = importlib.util.module_from_spec(spec)
        # Load only architecture source. Importing the public package would load
        # alphaPredict's real weights, which this synthetic check must not do.
        spec.loader.exec_module(module)
        values = np.random.default_rng(7).normal(size=(3, 36, 42))
        with tf.device("/CPU:0"), tempfile.TemporaryDirectory() as directory:
            model = module.TadaModel().model
            expected = model(values, training=False).numpy()
            checkpoint = Path(directory) / "synthetic.hdf5"
            model.save_weights(checkpoint)
            restored = module.TadaModel().model
            restored.load_weights(checkpoint)
            actual = restored(values, training=False).numpy()
        self.assertEqual(actual.shape, (3, 2))
        np.testing.assert_array_equal(actual, expected)
        np.testing.assert_allclose(actual.sum(axis=1), 1, atol=1e-6)
        self.assertEqual(tf.config.get_visible_devices("GPU"), [])


if __name__ == "__main__":
    unittest.main()
