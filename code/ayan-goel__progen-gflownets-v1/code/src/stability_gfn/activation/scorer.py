"""Native 53-residue PADDLE-noSS predictions for the biological scorer audit.

The upstream models predict assay-specific activation Z scores, not probabilities
or experimentally established function. This adapter preserves the ten-model mean
and offset in asanborn/PADDLE at the pinned commit below. It does not crop, pad,
scan, smooth, or choose a maximum over windows.
"""

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

PADDLE_COMMIT = "17aa36985e474d8593b99d593f7cc5e7c3e205a0"
ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
WINDOW_LENGTH = 53
SCORE_OFFSET = 2.4845441766212284
ENSEMBLE_SIZE = 10


def encode_sequences(sequences: Sequence[str]) -> np.ndarray:
    """One-hot encode canonical 53-mers in the upstream amino-acid order.

    Upstream silently zero-encodes unknown residues. Rejecting them here prevents
    an unsupported input from appearing to be an ordinary biological prediction.
    """
    if isinstance(sequences, str):
        raise TypeError("Supply a sequence collection, such as [sequence].")
    encoded = np.zeros((len(sequences), WINDOW_LENGTH, len(ALPHABET)), dtype=np.float32)
    channels = {residue: index for index, residue in enumerate(ALPHABET)}
    positions = np.arange(WINDOW_LENGTH)
    for index, sequence in enumerate(sequences):
        if not isinstance(sequence, str) or len(sequence) != WINDOW_LENGTH:
            raise ValueError(f"Sequence {index} must contain exactly 53 residues.")
        invalid = set(sequence) - set(ALPHABET)
        if invalid:
            raise ValueError(
                f"Sequence {index} has noncanonical residues: {sorted(invalid)}."
            )
        encoded[index, positions, [channels[residue] for residue in sequence]] = 1
    return encoded


class PaddleNoSS:
    """A fixed ten-member ensemble with bounded CPU prediction batches.

    Constructing with model callables is useful for synthetic tests. Real weights
    are loaded explicitly by ``from_directory`` in the isolated audit environment.
    """

    def __init__(self, models: Sequence[Any], batch_size: int = 256):
        if len(models) != ENSEMBLE_SIZE:
            raise ValueError("PADDLE-noSS requires all ten upstream ensemble models.")
        if not isinstance(batch_size, int) or batch_size < 1:
            raise ValueError("batch_size must be a positive integer.")
        self.models = list(models)
        self.batch_size = batch_size

    @classmethod
    def from_directory(
        cls, model_directory: Path, batch_size: int = 256, cpu_threads: int = 2
    ) -> "PaddleNoSS":
        """Load legacy SavedModels on CPU using the isolated TensorFlow runtime.

        TensorFlow is imported only here so that file-only setup and synthetic
        adapter tests do not load a model runtime or touch an accelerator.
        """
        if not isinstance(cpu_threads, int) or cpu_threads < 1:
            raise ValueError("cpu_threads must be a positive integer.")
        model_directory = Path(model_directory)
        model_paths = [
            model_directory / f"PADDLE_noSS_split{index}.model"
            for index in range(ENSEMBLE_SIZE)
        ]
        for model_path in model_paths:
            for relative_path in (
                "saved_model.pb",
                "variables/variables.index",
                "variables/variables.data-00000-of-00001",
            ):
                if not (model_path / relative_path).is_file():
                    raise FileNotFoundError(model_path / relative_path)

        import tensorflow as tf

        if tf.__version__ != "2.15.1":
            raise RuntimeError(
                "This adapter is pinned to tensorflow-cpu==2.15.1; use the "
                "separate activation-audit environment."
            )
        tf.config.set_visible_devices([], "GPU")
        tf.config.threading.set_inter_op_parallelism_threads(cpu_threads)
        tf.config.threading.set_intra_op_parallelism_threads(cpu_threads)
        with tf.device("/CPU:0"):
            models = [
                tf.keras.models.load_model(str(model_path), compile=False)
                for model_path in model_paths
            ]
        return cls(models, batch_size=batch_size)

    def predict(self, sequences: Sequence[str]) -> np.ndarray:
        """Return one predicted activation Z score per complete 53-mer.

        Direct inference calls avoid Keras' per-call dataset worker pools. Their
        ``training=False`` argument disables dropout. Averaging float32 ensemble
        outputs and then adding the upstream offset matches upstream conventions.
        """
        if isinstance(sequences, str):
            raise TypeError("Supply a sequence collection, such as [sequence].")
        predictions = np.empty(len(sequences), dtype=np.float32)
        for start in range(0, len(sequences), self.batch_size):
            batch = sequences[start : start + self.batch_size]
            encoded = encode_sequences(batch)
            ensemble_outputs = []
            for model in self.models:
                outputs = np.asarray(model(encoded, training=False), dtype=np.float32)
                if outputs.shape != (len(batch), 1):
                    raise ValueError(
                        "PADDLE model must return one scalar per sequence; "
                        f"received shape {outputs.shape}."
                    )
                if not np.isfinite(outputs).all():
                    raise ValueError("PADDLE model returned nonfinite predictions.")
                ensemble_outputs.append(outputs[:, 0])
            predictions[start : start + len(batch)] = (
                np.stack(ensemble_outputs, axis=1).mean(axis=1) + SCORE_OFFSET
            )
        return predictions
