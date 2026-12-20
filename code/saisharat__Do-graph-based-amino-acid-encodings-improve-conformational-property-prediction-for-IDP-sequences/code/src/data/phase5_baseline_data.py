from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Iterable, Tuple

import hashlib
import json

import numpy as np
import pandas as pd
import yaml


NSEQ = 10_260
NOBS = 71_820
GLOBAL_SEED = 20260709

CLASS_ORDER = [
    "Collapsed",
    "Intermediate",
    "Expanded",
]


def _require(condition: bool, message: str) -> None:
    if not bool(condition):
        raise RuntimeError(message)


def _load_yaml(path: Path) -> Any:
    with Path(path).open(
        "r",
        encoding="utf-8",
    ) as f:
        return yaml.safe_load(f)


def _sha256_file(
    path: Path,
    chunk: int = 8 * 1024 * 1024,
) -> str:
    h = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(
            lambda: f.read(chunk),
            b"",
        ):
            h.update(block)

    return h.hexdigest()


def _resolve_under_root(
    root: Path,
    value: str,
) -> Path:

    p = Path(str(value))

    p = (
        p.resolve()
        if p.is_absolute()
        else (root / p).resolve()
    )

    try:
        p.relative_to(root)

    except ValueError as exc:
        raise RuntimeError(
            f"Path escapes project root: {value!r}"
        ) from exc

    return p


def _population_stats(
    values: np.ndarray,
    epsilon: float,
) -> Dict[str, Any]:

    x = np.asarray(
        values,
        dtype=np.float64,
    )

    _require(
        x.ndim >= 1,
        "Statistics require at least 1 dimension.",
    )

    n = int(x.shape[0])

    _require(
        n > 0,
        "Cannot fit statistics on zero rows.",
    )

    mean = np.mean(
        x,
        axis=0,
        dtype=np.float64,
    )

    var = np.var(
        x,
        axis=0,
        ddof=0,
        dtype=np.float64,
    )

    var = np.maximum(
        var,
        0.0,
    )

    std = np.sqrt(
        var
    )

    constant = std <= float(epsilon)

    scale = np.where(
        constant,
        1.0,
        std,
    )

    return {
        "n": n,
        "mean":
            np.asarray(mean)
            .reshape(-1)
            .astype(float)
            .tolist(),

        "std":
            np.asarray(std)
            .reshape(-1)
            .astype(float)
            .tolist(),

        "scale":
            np.asarray(scale)
            .reshape(-1)
            .astype(float)
            .tolist(),

        "constant_channels":
            np.flatnonzero(
                np.asarray(constant).reshape(-1)
            )
            .astype(int)
            .tolist(),
    }


def _population_stats_residue_store(
    values: np.ndarray,
    offsets: np.ndarray,
    sequence_indices: np.ndarray,
    epsilon: float,
) -> Dict[str, Any]:

    _require(
        values.ndim == 2,
        "Continuous residue store must be 2-D.",
    )

    _require(
        offsets.shape == (NSEQ + 1,),
        "Residue offsets shape mismatch.",
    )

    dim = int(
        values.shape[1]
    )

    total_n = 0

    sum_x = np.zeros(
        dim,
        dtype=np.float64,
    )

    sum_x2 = np.zeros(
        dim,
        dtype=np.float64,
    )

    for sequence_index in sequence_indices:

        i = int(
            sequence_index
        )

        a = int(
            offsets[i]
        )

        b = int(
            offsets[i + 1]
        )

        _require(
            0 <= a <= b <= values.shape[0],
            (
                "Invalid residue slice for "
                f"sequence_index={i}: {a}:{b}"
            ),
        )

        block = np.asarray(
            values[a:b],
            dtype=np.float64,
        )

        total_n += int(
            block.shape[0]
        )

        sum_x += block.sum(
            axis=0,
            dtype=np.float64,
        )

        sum_x2 += np.square(
            block,
            dtype=np.float64,
        ).sum(
            axis=0,
            dtype=np.float64,
        )

    _require(
        total_n > 0,
        "No training residues were selected.",
    )

    mean = (
        sum_x
        /
        float(total_n)
    )

    var = (
        sum_x2
        /
        float(total_n)
        -
        np.square(mean)
    )

    var = np.maximum(
        var,
        0.0,
    )

    std = np.sqrt(
        var
    )

    constant = (
        std
        <= float(epsilon)
    )

    scale = np.where(
        constant,
        1.0,
        std,
    )

    return {
        "n": int(total_n),

        "mean":
            mean.astype(float).tolist(),

        "std":
            std.astype(float).tolist(),

        "scale":
            scale.astype(float).tolist(),

        "constant_channels":
            np.flatnonzero(
                constant
            )
            .astype(int)
            .tolist(),
    }


def fit_preprocessing_state(
    project_root: str | Path,
    preprocessing_contract_path: str | Path,
    decisions_path: str | Path,
) -> Dict[str, Any]:

    root = Path(
        project_root
    ).resolve()

    contract_path = Path(
        preprocessing_contract_path
    ).resolve()

    decisions_path = Path(
        decisions_path
    ).resolve()

    contract = _load_yaml(
        contract_path
    )

    decisions = _load_yaml(
        decisions_path
    )

    epsilon = float(
        contract[
            "statistics"
        ][
            "epsilon"
        ]
    )

    master_path = (
        root
        / "data/processed/idp_master.csv"
    )

    seqidx_path = (
        root
        / "data/encodings/sequence_index/"
          "unique_canonical_sequences.csv"
    )

    registry_path = (
        root
        / "configs/phase3_encoder_registry.yaml"
    )

    master = pd.read_csv(
        master_path
    )

    seqidx = pd.read_csv(
        seqidx_path
    )

    registry = _load_yaml(
        registry_path
    )

    _require(
        len(master) == NOBS,
        (
            "Unexpected master row count: "
            f"{len(master)}"
        ),
    )

    _require(
        len(seqidx) == NSEQ,
        (
            "Unexpected sequence-index count: "
            f"{len(seqidx)}"
        ),
    )

    required_master = {
        "observation_id",
        "sequence_sha256",
        "temperature",
        "rg",
        "nu",
        "folding_regime",
        "folding_regime_encoded",
        "split",
    }

    _require(
        required_master.issubset(
            master.columns
        ),
        (
            "Missing master columns: "
            f"{sorted(required_master - set(master.columns))}"
        ),
    )

    train = master.loc[
        master["split"]
        .astype(str)
        .eq("train")
    ].copy()

    _require(
        len(train) == 50_274,
        (
            "Unexpected number of training "
            f"observations: {len(train)}"
        ),
    )

    train_sha = (
        train[
            "sequence_sha256"
        ]
        .astype(str)
        .drop_duplicates()
        .tolist()
    )

    _require(
        len(train_sha) == 7_182,
        (
            "Unexpected number of unique "
            f"training sequences: {len(train_sha)}"
        ),
    )

    sequence_map = {
        sha: int(idx)

        for idx, sha in enumerate(
            seqidx[
                "sequence_sha256"
            ].astype(str)
        )
    }

    missing = sorted(
        set(train_sha)
        -
        set(sequence_map)
    )

    _require(
        not missing,
        (
            "Training sequence SHA not present "
            f"in canonical sequence index: {missing[:5]}"
        ),
    )

    train_sequence_indices = np.asarray(
        sorted(
            sequence_map[sha]
            for sha in train_sha
        ),
        dtype=np.int64,
    )

    # ----------------------------------------------------------------------
    # Observation-level temperature.
    # ----------------------------------------------------------------------

    temperature = _population_stats(
        train[
            "temperature"
        ].to_numpy(
            dtype=np.float64
        ).reshape(-1, 1),
        epsilon,
    )

    # ----------------------------------------------------------------------
    # Regression targets.
    # ----------------------------------------------------------------------

    target_rg = _population_stats(
        train[
            "rg"
        ].to_numpy(
            dtype=np.float64
        ).reshape(-1, 1),
        epsilon,
    )

    target_nu = _population_stats(
        train[
            "nu"
        ].to_numpy(
            dtype=np.float64
        ).reshape(-1, 1),
        epsilon,
    )

    # ----------------------------------------------------------------------
    # Regime class weights from training observations only.
    # ----------------------------------------------------------------------

    expected_encoding = {
        "Collapsed": 0,
        "Intermediate": 1,
        "Expanded": 2,
    }

    for label, code in expected_encoding.items():

        subset = train.loc[
            train[
                "folding_regime"
            ].astype(str).eq(
                label
            )
        ]

        _require(
            not subset.empty,
            f"Missing training regime class: {label}",
        )

        _require(
            (
                pd.to_numeric(
                    subset[
                        "folding_regime_encoded"
                    ],
                    errors="raise",
                )
                ==
                code
            ).all(),
            (
                "Regime encoding mismatch for "
                f"{label}."
            ),
        )

    class_counts = {
        label:
            int(
                (
                    train[
                        "folding_regime"
                    ]
                    .astype(str)
                    ==
                    label
                ).sum()
            )

        for label in CLASS_ORDER
    }

    K = len(
        CLASS_ORDER
    )

    N_train = int(
        len(train)
    )

    class_weights = {
        label:
            float(
                N_train
                /
                (
                    K
                    *
                    class_counts[label]
                )
            )

        for label in CLASS_ORDER
    }

    # ----------------------------------------------------------------------
    # Encoder registry.
    # ----------------------------------------------------------------------

    encoder_rows = registry.get(
        "encoders"
    )

    _require(
        isinstance(
            encoder_rows,
            list,
        )
        and
        len(
            encoder_rows
        )
        == 13,
        "Expected 13 Phase-3 encoder rows.",
    )

    encoder_by_id = {
        str(
            row[
                "encoder_id"
            ]
        ):
            row

        for row in encoder_rows
    }

    seq_specs = contract[
        "continuous_sequence_encoders"
    ]

    residue_specs = contract[
        "continuous_residue_encoders"
    ]

    feature_stats: Dict[str, Any] = {}

    # ----------------------------------------------------------------------
    # Sequence-level continuous encoders.
    # ----------------------------------------------------------------------

    for encoder_id, member in seq_specs.items():

        row = encoder_by_id[
            encoder_id
        ]

        path = _resolve_under_root(
            root,
            row[
                "feature_artifact_path"
            ],
        )

        with np.load(
            path,
            allow_pickle=False,
        ) as npz:

            _require(
                member in npz.files,
                (
                    f"{encoder_id}: missing "
                    f"member {member!r}"
                ),
            )

            values = np.asarray(
                npz[
                    member
                ]
            )

            _require(
                values.shape[0] == NSEQ,
                (
                    f"{encoder_id}: unexpected "
                    f"sequence dimension {values.shape}"
                ),
            )

            selected = np.asarray(
                values[
                    train_sequence_indices
                ],
                dtype=np.float64,
            )

            stats = _population_stats(
                selected,
                epsilon,
            )

        stats[
            "fit_scope"
        ] = "unique_training_sequences_only"

        stats[
            "artifact_sha256"
        ] = str(
            row[
                "feature_artifact_sha256"
            ]
        )

        feature_stats[
            encoder_id
        ] = stats

    # ----------------------------------------------------------------------
    # Residue-level continuous encoders.
    # ----------------------------------------------------------------------

    for encoder_id, member in residue_specs.items():

        row = encoder_by_id[
            encoder_id
        ]

        path = _resolve_under_root(
            root,
            row[
                "feature_artifact_path"
            ],
        )

        with np.load(
            path,
            allow_pickle=False,
        ) as npz:

            _require(
                member in npz.files,
                (
                    f"{encoder_id}: missing "
                    f"member {member!r}"
                ),
            )

            _require(
                "offsets" in npz.files,
                (
                    f"{encoder_id}: missing offsets."
                ),
            )

            values = np.asarray(
                npz[
                    member
                ]
            )

            offsets = np.asarray(
                npz[
                    "offsets"
                ],
                dtype=np.int64,
            )

            stats = _population_stats_residue_store(
                values,
                offsets,
                train_sequence_indices,
                epsilon,
            )

        stats[
            "fit_scope"
        ] = (
            "all_residues_of_unique_training_"
            "sequences_only"
        )

        stats[
            "artifact_sha256"
        ] = str(
            row[
                "feature_artifact_sha256"
            ]
        )

        feature_stats[
            encoder_id
        ] = stats

    state = {
        "state_id":
            "RESOBJ2-P5-BASELINE-PREPROCESSING-STATE-v1.0.0",

        "version":
            "1.0.0",

        "project_seed_authority":
            GLOBAL_SEED,

        "fit_partition":
            "train",

        "training_observations":
            int(len(train)),

        "training_unique_sequences":
            int(
                len(
                    train_sequence_indices
                )
            ),

        "validation_observations_used_for_fit":
            0,

        "test_observations_used_for_fit":
            0,

        "temperature":
            temperature,

        "targets": {
            "rg":
                target_rg,

            "nu":
                target_nu,
        },

        "regime": {
            "class_order":
                CLASS_ORDER,

            "encoding":
                expected_encoding,

            "counts":
                class_counts,

            "weights":
                class_weights,

            "weight_formula":
                "N_train / (K * n_class_train)",
        },

        "feature_stats":
            feature_stats,

        "unscaled_encoders": {
            "OHE20":
                "identity_binary_no_scaling",

            "ORDINAL20":
                "categorical_ids_no_scaling",
        },

        "lineage": {
            "preprocessing_contract_sha256":
                _sha256_file(
                    contract_path
                ),

            "implementation_decisions_sha256":
                _sha256_file(
                    decisions_path
                ),

            "phase3_encoder_registry_sha256":
                _sha256_file(
                    registry_path
                ),

            "sequence_index_sha256":
                _sha256_file(
                    seqidx_path
                ),

            "idp_master_sha256":
                _sha256_file(
                    master_path
                ),
        },
    }

    return state
