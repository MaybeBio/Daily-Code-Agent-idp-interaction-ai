"""Released TADA scores on all fourteen native windows of a 53-residue peptide.

The adapter preserves upstream features, weights and fixed published scaling.
It caches repeated five-residue calculations and batches the final network, but
does not fit preprocessing, repair the published scaler or use PADDLE outputs.
Real models are loaded only by ``from_assets`` during the user-run audit.
"""

import ast
import importlib.metadata
from collections.abc import Callable, Sequence
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np

from .tada_assets import verify_installed_tada, verify_tada_assets

ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
NATIVE_LENGTH = 40
PEPTIDE_LENGTH = 53
WINDOW_COUNT = PEPTIDE_LENGTH - NATIVE_LENGTH + 1
FEATURE_CACHE_SIZE = 100_000
PARITY_ATOL = 1e-6
LOCAL_PROPERTIES = (
    "get_mean_hydropathy",
    "get_WW_hydropathy",
    "get_NCPR",
    "get_fraction_disorder_promoting",
    "get_FCR",
    "get_mean_net_charge",
    "get_fraction_negative",
    "get_fraction_positive",
)


def native_windows(sequences: Sequence[str]) -> list[str]:
    """Flatten fourteen consecutive 40-mers per validated canonical 53-mer."""
    if isinstance(sequences, str):
        raise TypeError("Supply a sequence collection, such as [sequence].")
    windows = []
    for index, sequence in enumerate(sequences):
        if not isinstance(sequence, str) or len(sequence) != PEPTIDE_LENGTH:
            raise ValueError(f"Sequence {index} must contain exactly 53 residues.")
        invalid = set(sequence) - ALPHABET
        if invalid:
            raise ValueError(f"Sequence {index} has noncanonical residues: {invalid}.")
        windows.extend(
            sequence[start : start + NATIVE_LENGTH] for start in range(WINDOW_COUNT)
        )
    return windows


class _CachedLocalProperties:
    """Return cached values of the eight unparameterized upstream 5-mer getters."""

    def __init__(self, values):
        self.values = values

    def get_mean_hydropathy(self):
        return self.values[0]

    def get_WW_hydropathy(self):
        return self.values[1]

    def get_NCPR(self):
        return self.values[2]

    def get_fraction_disorder_promoting(self):
        return self.values[3]

    def get_FCR(self):
        return self.values[4]

    def get_mean_net_charge(self):
        return self.values[5]

    def get_fraction_negative(self):
        return self.values[6]

    def get_fraction_positive(self):
        return self.values[7]


class UpstreamFeatureCache:
    """Memoize pure local calculations while calling upstream feature code.

    TADA scans a 40-mer into thirty-six 5-mers. Neighboring 40-mer windows share
    most of those inputs. We cache by exact sequence, not by composition, and
    retain all whole-40-mer kappa/Omega calculations unchanged. This adapter is
    single-threaded: temporary module substitutions are restored even on failure.
    """

    def __init__(self, features_module, cache_size=FEATURE_CACHE_SIZE):
        self.features = features_module
        self.original_alpha = features_module.alpha.predict
        self.original_parameters = features_module.SequenceParameters
        self.cached_alpha = lru_cache(maxsize=cache_size)(self.original_alpha)
        self.cached_properties = lru_cache(maxsize=cache_size)(self._local_properties)

    def _local_properties(self, sequence):
        original = self.original_parameters(sequence)
        values = tuple(getattr(original, name)() for name in LOCAL_PROPERTIES)
        return _CachedLocalProperties(values)

    def _parameters(self, sequence):
        if len(sequence) == 5:
            return self.cached_properties(sequence)
        return self.original_parameters(sequence)

    @contextmanager
    def enabled(self):
        previous_alpha = self.features.alpha.predict
        previous_parameters = self.features.SequenceParameters
        self.features.alpha.predict = self.cached_alpha
        self.features.SequenceParameters = self._parameters
        try:
            yield
        finally:
            self.features.alpha.predict = previous_alpha
            self.features.SequenceParameters = previous_parameters

    def create_features(self, windows):
        with self.enabled():
            return self.features.create_features(windows)

    def statistics(self):
        return {
            "alpha_five_mer": self.cached_alpha.cache_info()._asdict(),
            "localcider_five_mer": self.cached_properties.cache_info()._asdict(),
        }


def _validate_predictions(values, count):
    predictions = np.asarray(values, dtype=np.float32)
    if predictions.shape != (count,):
        raise ValueError(f"Expected {count} TADA scores; got {predictions.shape}.")
    if not np.isfinite(predictions).all():
        raise ValueError("TADA returned nonfinite scores.")
    if np.any((predictions < 0) | (predictions > 1)):
        raise ValueError("TADA classifier scores must lie in [0, 1].")
    return predictions


class TadaScorer:
    """Batch a fixed native-40 scorer while retaining row and window alignment."""

    def __init__(self, native_predict: Callable, batch_size: int = 256):
        if not isinstance(batch_size, int) or batch_size < 1:
            raise ValueError("batch_size must be a positive integer.")
        self.native_predict = native_predict
        self.batch_size = batch_size
        self.upstream_predict = None
        self.feature_cache = None
        self.asset_provenance = None

    @classmethod
    def from_assets(
        cls,
        data_root,
        batch_size=256,
        cpu_threads=2,
        assets="configs/tada-audit-assets.json",
    ):
        """Load fixed public weights on CPU; this is real, user-run inference setup."""
        if not isinstance(cpu_threads, int) or cpu_threads < 1:
            raise ValueError("cpu_threads must be a positive integer.")
        asset_record = verify_tada_assets({"data_root": data_root, "assets": assets})
        installed = verify_installed_tada(assets)

        import tensorflow as tf
        import torch

        tf.config.set_visible_devices([], "GPU")
        tf.config.threading.set_inter_op_parallelism_threads(cpu_threads)
        tf.config.threading.set_intra_op_parallelism_threads(cpu_threads)
        torch.set_num_threads(cpu_threads)
        torch.set_num_interop_threads(cpu_threads)

        # These imports load alphaPredict's bundled CPU weights. Keep them after
        # the explicit execution boundary and the installed-file hash checks.
        from alphaPredict.backend.parrot_alpha import brnn_network
        from TADA_T2.backend import features, predictor
        from TADA_T2.backend.model import TadaModel

        brnn_network.eval()
        with tf.device("/CPU:0"):
            model = TadaModel().model
            model.load_weights(predictor.get_model_path())
        feature_cache = UpstreamFeatureCache(features)

        def predict_native(windows):
            with torch.inference_mode():
                raw = feature_cache.create_features(windows)
            # Preserve the published scaler, including its provenance limitation.
            scaled = features.scale_features_predict(raw)
            if not np.isfinite(scaled).all():
                raise ValueError("Published TADA scaling produced nonfinite features.")
            with tf.device("/CPU:0"):
                outputs = np.asarray(model(scaled, training=False))
            if outputs.shape != (len(windows), 2):
                raise ValueError("TADA must return its two-class softmax.")
            return outputs[:, 0]

        scorer = cls(predict_native, batch_size=batch_size)
        scorer.upstream_predict = predictor.predict_tada
        scorer.feature_cache = feature_cache
        scorer.asset_provenance = {"assets": asset_record, "environment": installed}
        return scorer

    def score_native(self, windows: Sequence[str]) -> np.ndarray:
        """Score canonical native 40-mers in bounded inference batches."""
        if isinstance(windows, str):
            raise TypeError("Supply a collection of native 40-mers.")
        for sequence in windows:
            if len(sequence) != NATIVE_LENGTH or set(sequence) - ALPHABET:
                raise ValueError("TADA native input must be a canonical 40-mer.")
        scores = np.empty(len(windows), dtype=np.float32)
        for start in range(0, len(windows), self.batch_size):
            batch = list(windows[start : start + self.batch_size])
            scores[start : start + len(batch)] = _validate_predictions(
                self.native_predict(batch), len(batch)
            )
        return scores

    def score_windows(self, sequences: Sequence[str]) -> np.ndarray:
        """Return all fourteen scores per 53-mer; aggregation belongs to the protocol."""
        windows = native_windows(sequences)
        return self.score_native(windows).reshape(len(sequences), WINDOW_COUNT)

    def verify_upstream_parity(self, sequences: Sequence[str], atol=PARITY_ATOL):
        """Fail closed if cached/batched inference differs from the uncached wrapper.

        This executes real pretrained scorers only inside the user-run audit.
        The protocol supplies identity-selected examples without selecting outcomes.
        """
        if self.upstream_predict is None:
            raise RuntimeError("Upstream parity requires from_assets().")
        windows = native_windows(sequences)
        if not windows:
            raise ValueError("Upstream parity requires at least one peptide.")
        reference = _validate_predictions(self.upstream_predict(windows), len(windows))
        adapted = self.score_native(windows)
        maximum_error = float(np.max(np.abs(reference - adapted)))
        if maximum_error > atol:
            raise RuntimeError(
                f"TADA upstream parity failed: max error {maximum_error} > {atol}."
            )
        return {
            "passed": True,
            "peptides": len(sequences),
            "native_windows": len(windows),
            "maximum_absolute_error": maximum_error,
            "absolute_tolerance": atol,
        }

    def verify_published_fixtures(self, atol=PARITY_ATOL):
        """Check all 100 numeric examples published by the TADA_T2 authors.

        Parse the literal fixture with AST; importing the test file would import
        its predictor and obscures which model execution this adapter performs.
        """
        distribution = importlib.metadata.distribution("TADA_T2")
        source = Path(
            distribution.locate_file("TADA_T2/tests/test_predictor_is_correct.py")
        ).read_text()
        fixtures = None
        for node in ast.walk(ast.parse(source)):
            if isinstance(node, ast.Assign) and any(
                isinstance(target, ast.Name) and target.id == "original_TADA_scores"
                for target in node.targets
            ):
                fixtures = ast.literal_eval(node.value)
                break
        if not isinstance(fixtures, dict) or len(fixtures) != 100:
            raise ValueError("The pinned upstream 100-sequence fixture is missing.")
        observed = self.score_native(list(fixtures))
        expected = np.asarray(list(fixtures.values()), dtype=np.float64)
        maximum_error = float(np.max(np.abs(observed - expected)))
        if maximum_error > atol:
            raise RuntimeError(
                "TADA published-score check failed: "
                f"max error {maximum_error} > {atol}. Do not change the scorer "
                "or tolerance after inspecting biological outcomes."
            )
        return {
            "passed": True,
            "native_windows": len(fixtures),
            "maximum_absolute_error": maximum_error,
            "absolute_tolerance": atol,
        }

    def provenance(self) -> dict[str, Any]:
        """Return asset identities and computational cache statistics."""
        return {
            **(self.asset_provenance or {}),
            "native_length": NATIVE_LENGTH,
            "peptide_length": PEPTIDE_LENGTH,
            "windows_per_peptide": WINDOW_COUNT,
            "batch_size": self.batch_size,
            "cache": None
            if self.feature_cache is None
            else self.feature_cache.statistics(),
            "scaler": "Unchanged published fixed scaler; no audit-data fit.",
        }
