from __future__ import annotations

"""
Frozen ESM-2 t30 150M residue embedding for ResObj2 Phase 3.

Checkpoint
----------
esm2_t30_150M_UR50D

Canonical residue representation
--------------------------------
Final transformer representation layer 30.

Output
------
One float32 array of shape (L, 640) per biological sequence.

Pooling derivative
------------------
Arithmetic mean over biological residue rows only.
BOS, EOS and padding are excluded before pooling.

Governance
----------
- Frozen inference only.
- Twenty canonical uppercase amino acids only.
- No silent unknown-token substitution.
- No silent sequence truncation.
"""

from collections.abc import Sequence
from pathlib import Path
import hashlib
import importlib.metadata
import threading

import esm
import numpy as np
import torch

from ._common import UnsupportedResidueError


ENCODER_ID = "ESM2_T30_150M_UR50D"
MEAN_ENCODER_ID = "ESM2_T30_150M_MEAN"

CHECKPOINT_NAME = "esm2_t30_150M_UR50D"
REPRESENTATION_LAYER = 30
HIDDEN_DIMENSION = 640

FAIR_ESM_VERSION = "2.0.0"

OFFICIAL_REPOSITORY_TAG = "v2.0.0"
OFFICIAL_REPOSITORY_COMMIT = "0b59d87ebef95948c735b1f7aad463dc6dfa991b"

MAIN_CHECKPOINT_SHA256 = "881c7176cf198ef8dec26a3c375d40eb58d0c33df95c22562ca6cc6d3f812c62"
REGRESSION_CHECKPOINT_SHA256 = "6a604b96722ed052eef8a094ad90b275ba2e987d406315dbed0bdc6b3c4238a7"
TOKENIZER_SNAPSHOT_SHA256 = "b50e7eeaeae7dd85b8abb1c05f5877dce3212a32b6a74e33169d9e0b5c0ba2bd"

CANONICAL_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
CANONICAL_AA_SET = frozenset(CANONICAL_AA_ORDER)

_MODEL = None
_ALPHABET = None
_BATCH_CONVERTER = None
_MODEL_DEVICE = None

_RUNTIME_LOCK = threading.Lock()


def _sha256_file(
    path: Path,
    chunk_size: int = 8 * 1024 * 1024,
) -> str:
    path = Path(path).resolve(strict=True)

    digest = hashlib.sha256()

    with path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)

            if not chunk:
                break

            digest.update(chunk)

    return digest.hexdigest()


def _assert_external_environment() -> None:
    observed = importlib.metadata.version("fair-esm")

    if observed != FAIR_ESM_VERSION:
        raise RuntimeError(
            "fair-esm version mismatch: "
            f"observed={observed!r}, "
            f"expected={FAIR_ESM_VERSION!r}"
        )


def _validate_sequence(
    sequence: str,
) -> None:

    if not isinstance(sequence, str):
        raise TypeError(
            "ESM sequence must be Python str, got "
            f"{type(sequence).__name__}."
        )

    if len(sequence) == 0:
        raise ValueError(
            "ESM sequence must contain at least one residue."
        )

    invalid = sorted(
        set(sequence)
        -
        CANONICAL_AA_SET
    )

    if invalid:
        raise UnsupportedResidueError(
            "Unsupported residue(s) for "
            "ESM2_T30_150M_UR50D: "
            +
            ", ".join(
                repr(symbol)
                for symbol in invalid
            )
        )


def _validate_model_and_alphabet(
    model,
    alphabet,
) -> None:

    if model.__class__.__module__ != "esm.model.esm2":
        raise RuntimeError(
            "Unexpected ESM model module: "
            f"{model.__class__.__module__}"
        )

    if model.__class__.__name__ != "ESM2":
        raise RuntimeError(
            "Unexpected ESM model class: "
            f"{model.__class__.__name__}"
        )

    if int(model.num_layers) != REPRESENTATION_LAYER:
        raise RuntimeError(
            "ESM layer-count mismatch: "
            f"observed={model.num_layers}, "
            f"expected={REPRESENTATION_LAYER}"
        )

    if int(model.embed_dim) != HIDDEN_DIMENSION:
        raise RuntimeError(
            "ESM hidden-dimension mismatch: "
            f"observed={model.embed_dim}, "
            f"expected={HIDDEN_DIMENSION}"
        )

    if bool(alphabet.prepend_bos) is not True:
        raise RuntimeError(
            "Frozen ESM alphabet must prepend BOS."
        )

    if bool(alphabet.append_eos) is not True:
        raise RuntimeError(
            "Frozen ESM alphabet must append EOS."
        )

    canonical_ids = [
        int(
            alphabet.get_idx(residue)
        )
        for residue
        in CANONICAL_AA_ORDER
    ]

    if len(
        set(canonical_ids)
    ) != 20:
        raise RuntimeError(
            "Canonical amino acids do not map to "
            "20 unique ESM token IDs."
        )

    special_ids = {
        int(alphabet.padding_idx),
        int(alphabet.cls_idx),
        int(alphabet.eos_idx),
        int(alphabet.mask_idx),
    }

    if hasattr(
        alphabet,
        "unk_idx",
    ):
        special_ids.add(
            int(alphabet.unk_idx)
        )

    overlap = (
        set(canonical_ids)
        &
        special_ids
    )

    if overlap:
        raise RuntimeError(
            "Canonical ESM residue token IDs overlap "
            f"special tokens: {sorted(overlap)}"
        )

    parameter_dtypes = {
        parameter.dtype
        for parameter
        in model.parameters()
    }

    if parameter_dtypes != {
        torch.float32
    }:
        raise RuntimeError(
            "Frozen ESM inference requires float32 "
            "model parameters; observed="
            f"{sorted(str(dtype) for dtype in parameter_dtypes)}"
        )


def _build_batch_converter(
    alphabet,
):
    converter = alphabet.get_batch_converter(
        truncation_seq_length=None
    )

    if getattr(
        converter,
        "truncation_seq_length",
        None,
    ) is not None:
        raise RuntimeError(
            "ESM batch converter unexpectedly "
            "has active truncation."
        )

    return converter


OFFICIAL_EXTRACTION_MAX_RESIDUE_LENGTH = 1022

OFFICIAL_EXTRACTION_LONG_SEQUENCE_POLICY = (
    "fail_loud_above_1022_no_truncation"
)


def max_supported_residue_length(
    model=None,
    alphabet=None,
) -> int:
    """
    Frozen ResObj2 operational sequence-length ceiling.

    fair-esm v2.0.0 scripts/extract.py uses 1022 residues as its
    default extraction truncation length.

    ResObj2 does NOT truncate. Any biological sequence longer than
    1022 residues is rejected explicitly before model inference.
    """

    del model
    del alphabet

    return OFFICIAL_EXTRACTION_MAX_RESIDUE_LENGTH


def configure_esm2_runtime(
    model,
    alphabet,
    *,
    checkpoint_sha256: str,
    regression_checkpoint_sha256: str,
    device,
) -> None:

    global _MODEL
    global _ALPHABET
    global _BATCH_CONVERTER
    global _MODEL_DEVICE

    if checkpoint_sha256 != MAIN_CHECKPOINT_SHA256:
        raise RuntimeError(
            "Main ESM checkpoint SHA-256 does not "
            "match frozen module identity."
        )

    if (
        regression_checkpoint_sha256
        != REGRESSION_CHECKPOINT_SHA256
    ):
        raise RuntimeError(
            "ESM contact-regression SHA-256 does not "
            "match frozen module identity."
        )

    _assert_external_environment()

    _validate_model_and_alphabet(
        model,
        alphabet,
    )

    resolved_device = torch.device(
        device
    )

    model.eval()

    model.requires_grad_(
        False
    )

    model.to(
        resolved_device
    )

    if model.training:
        raise RuntimeError(
            "ESM model remained in training mode."
        )

    if any(
        parameter.requires_grad
        for parameter
        in model.parameters()
    ):
        raise RuntimeError(
            "ESM model contains trainable parameters "
            "after freeze."
        )

    devices = {
        parameter.device
        for parameter
        in model.parameters()
    }

    if devices != {
        resolved_device
    }:
        raise RuntimeError(
            "ESM model parameters are not all "
            "on the requested device."
        )

    converter = _build_batch_converter(
        alphabet
    )

    with _RUNTIME_LOCK:
        _MODEL = model
        _ALPHABET = alphabet
        _BATCH_CONVERTER = converter
        _MODEL_DEVICE = resolved_device


def _verify_cached_checkpoint_files() -> None:

    checkpoint_dir = (
        Path(
            torch.hub.get_dir()
        )
        /
        "checkpoints"
    )

    main_path = (
        checkpoint_dir
        /
        f"{CHECKPOINT_NAME}.pt"
    )

    regression_path = (
        checkpoint_dir
        /
        f"{CHECKPOINT_NAME}-contact-regression.pt"
    )

    if not main_path.is_file():
        raise RuntimeError(
            "Expected cached ESM checkpoint is missing: "
            f"{main_path}"
        )

    if not regression_path.is_file():
        raise RuntimeError(
            "Expected cached ESM contact-regression "
            f"checkpoint is missing: {regression_path}"
        )

    if (
        _sha256_file(main_path)
        != MAIN_CHECKPOINT_SHA256
    ):
        raise RuntimeError(
            "Cached ESM main checkpoint SHA-256 "
            "differs from frozen identity."
        )

    if (
        _sha256_file(regression_path)
        != REGRESSION_CHECKPOINT_SHA256
    ):
        raise RuntimeError(
            "Cached ESM regression checkpoint SHA-256 "
            "differs from frozen identity."
        )


def _get_runtime(
    device,
):

    global _MODEL
    global _ALPHABET
    global _BATCH_CONVERTER
    global _MODEL_DEVICE

    resolved_device = torch.device(
        device
    )

    with _RUNTIME_LOCK:

        if (
            _MODEL is not None
            and
            _ALPHABET is not None
            and
            _BATCH_CONVERTER is not None
            and
            _MODEL_DEVICE == resolved_device
        ):
            return (
                _MODEL,
                _ALPHABET,
                _BATCH_CONVERTER,
            )

        _assert_external_environment()

        _verify_cached_checkpoint_files()

        loader = getattr(
            esm.pretrained,
            CHECKPOINT_NAME,
            None,
        )

        if loader is None or not callable(
            loader
        ):
            raise RuntimeError(
                "Official fair-esm loader unavailable: "
                f"{CHECKPOINT_NAME}"
            )

        model, alphabet = loader()

        _validate_model_and_alphabet(
            model,
            alphabet,
        )

        model.eval()

        model.requires_grad_(
            False
        )

        model.to(
            resolved_device
        )

        if model.training:
            raise RuntimeError(
                "Loaded ESM model is not in eval mode."
            )

        if any(
            parameter.requires_grad
            for parameter
            in model.parameters()
        ):
            raise RuntimeError(
                "Loaded ESM model contains "
                "trainable parameters."
            )

        converter = _build_batch_converter(
            alphabet
        )

        _MODEL = model
        _ALPHABET = alphabet
        _BATCH_CONVERTER = converter
        _MODEL_DEVICE = resolved_device

        return (
            _MODEL,
            _ALPHABET,
            _BATCH_CONVERTER,
        )


def encode_esm2_t30_150m(
    sequence_batch,
    device,
    repr_layer=30,
):
    """
    Encode a non-empty batch of canonical protein sequences.

    Returns
    -------
    list[np.ndarray]
        One float32 array per sequence, shape (L, 640).

    BOS, EOS and padding representations are not returned.
    """

    if isinstance(
        sequence_batch,
        str,
    ):
        raise TypeError(
            "sequence_batch must be a non-empty "
            "sequence of strings, not a single str."
        )

    if not isinstance(
        sequence_batch,
        Sequence,
    ):
        raise TypeError(
            "sequence_batch must implement "
            "collections.abc.Sequence."
        )

    sequences = list(
        sequence_batch
    )

    if len(sequences) == 0:
        raise ValueError(
            "sequence_batch must contain "
            "at least one sequence."
        )

    if not isinstance(
        repr_layer,
        (int, np.integer),
    ):
        raise TypeError(
            "repr_layer must be an integer."
        )

    repr_layer = int(
        repr_layer
    )

    if (
        repr_layer < 0
        or
        repr_layer > REPRESENTATION_LAYER
    ):
        raise ValueError(
            "Requested ESM representation layer "
            "is outside checkpoint range: "
            f"{repr_layer}; allowed range "
            f"is 0..{REPRESENTATION_LAYER}."
        )

    if repr_layer != REPRESENTATION_LAYER:
        raise ValueError(
            "ResObj2 ENC-10 is frozen to "
            f"representation layer {REPRESENTATION_LAYER}; "
            f"requested {repr_layer}."
        )

    for sequence in sequences:
        _validate_sequence(
            sequence
        )

    resolved_device = torch.device(
        device
    )

    model, alphabet, batch_converter = (
        _get_runtime(
            resolved_device
        )
    )

    residue_capacity = (
        max_supported_residue_length(
            model=model,
            alphabet=alphabet,
        )
    )

    too_long = [
        (
            index,
            len(sequence),
        )
        for index, sequence
        in enumerate(sequences)
        if len(sequence) > residue_capacity
    ]

    if too_long:
        raise ValueError(
            "Sequence length exceeds frozen ESM "
            "positional capacity; silent truncation "
            "is prohibited. "
            f"Maximum residue length={residue_capacity}; "
            f"violations={too_long[:10]}"
        )

    labelled_batch = [
        (
            f"sequence_{index}",
            sequence,
        )
        for index, sequence
        in enumerate(sequences)
    ]

    _, converted_strings, tokens = (
        batch_converter(
            labelled_batch
        )
    )

    if list(
        converted_strings
    ) != sequences:
        raise RuntimeError(
            "ESM batch converter altered "
            "input sequence text."
        )

    special_count = (
        int(
            bool(
                alphabet.prepend_bos
            )
        )
        +
        int(
            bool(
                alphabet.append_eos
            )
        )
    )

    residue_start = int(
        bool(
            alphabet.prepend_bos
        )
    )

    padding_idx = int(
        alphabet.padding_idx
    )

    for index, sequence in enumerate(
        sequences
    ):

        non_padding_count = int(
            (
                tokens[index]
                != padding_idx
            )
            .sum()
            .item()
        )

        expected_count = (
            len(sequence)
            +
            special_count
        )

        if (
            non_padding_count
            != expected_count
        ):
            raise RuntimeError(
                "ESM special-token accounting failed "
                f"for batch element {index}: "
                f"observed={non_padding_count}, "
                f"expected={expected_count}."
            )

        expected_residue_ids = torch.tensor(
            [
                int(
                    alphabet.get_idx(residue)
                )
                for residue
                in sequence
            ],
            dtype=tokens.dtype,
        )

        observed_residue_ids = tokens[
            index,
            residue_start:
            (
                residue_start
                +
                len(sequence)
            ),
        ]

        if not torch.equal(
            observed_residue_ids.cpu(),
            expected_residue_ids,
        ):
            raise RuntimeError(
                "ESM token-to-residue alignment failed "
                f"for batch element {index}."
            )

    tokens = tokens.to(
        resolved_device,
        non_blocking=True,
    )

    if model.training:
        raise RuntimeError(
            "ESM model entered training mode "
            "before inference."
        )

    if any(
        parameter.requires_grad
        for parameter
        in model.parameters()
    ):
        raise RuntimeError(
            "ESM model contains trainable parameters "
            "before inference."
        )

    with torch.inference_mode():

        result = model(
            tokens,
            repr_layers=[
                repr_layer
            ],
            return_contacts=False,
        )

    if "representations" not in result:
        raise RuntimeError(
            "ESM forward result does not contain "
            "representations."
        )

    if repr_layer not in result[
        "representations"
    ]:
        raise RuntimeError(
            "ESM forward result does not contain "
            f"layer {repr_layer}."
        )

    representation = result[
        "representations"
    ][
        repr_layer
    ]

    if representation.dtype != torch.float32:
        raise RuntimeError(
            "ESM output dtype differs from "
            f"float32 contract: {representation.dtype}"
        )

    if representation.ndim != 3:
        raise RuntimeError(
            "ESM representation must be rank-3 "
            "before residue slicing."
        )

    if int(
        representation.shape[2]
    ) != HIDDEN_DIMENSION:
        raise RuntimeError(
            "ESM representation hidden dimension changed."
        )

    outputs = []

    for index, sequence in enumerate(
        sequences
    ):

        residue_tensor = representation[
            index,
            residue_start:
            (
                residue_start
                +
                len(sequence)
            ),
            :,
        ]

        expected_shape = (
            len(sequence),
            HIDDEN_DIMENSION,
        )

        if tuple(
            residue_tensor.shape
        ) != expected_shape:
            raise RuntimeError(
                "ESM residue output shape mismatch: "
                f"observed={tuple(residue_tensor.shape)}, "
                f"expected={expected_shape}."
            )

        if not torch.isfinite(
            residue_tensor
        ).all():
            raise RuntimeError(
                "Non-finite ESM residue values for "
                f"batch element {index}."
            )

        array = (
            residue_tensor
            .detach()
            .cpu()
            .numpy()
            .astype(
                np.float32,
                copy=True,
            )
        )

        outputs.append(
            array
        )

    return outputs


def mean_pool_esm2(
    per_residue,
    mask,
):
    """
    Arithmetic mean over biological residue rows only.

    Rank-2 input:
        (L, 640) -> (640,)

    Rank-3 padded input:
        (B, L, 640) + Boolean mask -> (B, 640)

    List/tuple input:
        variable-length list[(Li,640)] -> (B,640)

    BOS/EOS rows must never be supplied.
    """

    def _pool_one(
        array,
        one_mask,
    ):

        array = np.asarray(
            array,
            dtype=np.float32,
        )

        if array.ndim != 2:
            raise ValueError(
                "Per-residue array must be rank-2."
            )

        if (
            array.shape[1]
            != HIDDEN_DIMENSION
        ):
            raise ValueError(
                "Per-residue array hidden dimension "
                "must be 640."
            )

        if array.shape[0] == 0:
            raise ValueError(
                "Cannot mean-pool an empty residue matrix."
            )

        if not np.isfinite(
            array
        ).all():
            raise ValueError(
                "Cannot mean-pool non-finite residue values."
            )

        if one_mask is None:
            selected = array

        else:
            one_mask = np.asarray(
                one_mask,
                dtype=bool,
            )

            if one_mask.shape != (
                array.shape[0],
            ):
                raise ValueError(
                    "Pooling mask shape must equal "
                    "residue-row count."
                )

            if not one_mask.any():
                raise ValueError(
                    "Pooling mask selects zero residues."
                )

            selected = array[
                one_mask
            ]

        mean = selected.mean(
            axis=0,
            dtype=np.float64,
        ).astype(
            np.float32
        )

        if mean.shape != (
            HIDDEN_DIMENSION,
        ):
            raise RuntimeError(
                "Mean-pooled ESM output "
                "has invalid shape."
            )

        if not np.isfinite(
            mean
        ).all():
            raise RuntimeError(
                "Mean-pooled ESM output "
                "contains non-finite values."
            )

        return mean


    if isinstance(
        per_residue,
        (list, tuple),
    ):

        arrays = list(
            per_residue
        )

        if len(arrays) == 0:
            raise ValueError(
                "per_residue list must not be empty."
            )

        if mask is None:
            masks = [
                None
                for _ in arrays
            ]

        else:
            if not isinstance(
                mask,
                (list, tuple),
            ):
                raise TypeError(
                    "For list-based residue arrays, "
                    "mask must be None or a list/tuple."
                )

            masks = list(
                mask
            )

            if len(masks) != len(arrays):
                raise ValueError(
                    "Number of masks must equal "
                    "number of residue arrays."
                )

        pooled = [
            _pool_one(
                array,
                one_mask,
            )
            for array, one_mask
            in zip(
                arrays,
                masks,
            )
        ]

        return np.stack(
            pooled,
            axis=0,
        ).astype(
            np.float32,
            copy=False,
        )


    array = np.asarray(
        per_residue,
        dtype=np.float32,
    )

    if array.ndim == 2:
        return _pool_one(
            array,
            mask,
        )


    if array.ndim == 3:

        if (
            array.shape[2]
            != HIDDEN_DIMENSION
        ):
            raise ValueError(
                "Batched residue array hidden "
                "dimension must be 640."
            )

        if mask is None:
            masks = np.ones(
                array.shape[:2],
                dtype=bool,
            )

        else:
            masks = np.asarray(
                mask,
                dtype=bool,
            )

            if (
                masks.shape
                != array.shape[:2]
            ):
                raise ValueError(
                    "Batched pooling mask must "
                    "have shape (B,L)."
                )

        pooled = [
            _pool_one(
                array[index],
                masks[index],
            )
            for index
            in range(
                array.shape[0]
            )
        ]

        return np.stack(
            pooled,
            axis=0,
        ).astype(
            np.float32,
            copy=False,
        )


    raise ValueError(
        "per_residue must be a rank-2 array, "
        "rank-3 array, or list/tuple "
        "of rank-2 arrays."
    )
