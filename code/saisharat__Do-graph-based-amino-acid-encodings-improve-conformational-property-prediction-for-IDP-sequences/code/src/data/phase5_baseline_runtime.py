from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Mapping
import hashlib

import numpy as np
import pandas as pd
import torch
from torch import Tensor
from torch.utils.data import Dataset, DataLoader
import yaml


NSEQ = 10_260
NOBS = 71_820

EXPECTED_SPLIT_OBSERVATIONS = {
    "train": 50_274,
    "validation": 10_773,
    "test": 10_773,
}

EXPECTED_SPLIT_SEQUENCES = {
    "train": 7_182,
    "validation": 1_539,
    "test": 1_539,
}


ENCODER_SCHEMA = {

    "COUNT20": {
        "kind": "fixed",
        "member": "features",
        "dimension": 20,
        "scaled": True,
    },

    "COMP20": {
        "kind": "fixed",
        "member": "features",
        "dimension": 20,
        "scaled": True,
    },

    "BAAI_DIR400_BM05": {
        "kind": "fixed",
        "member": "features",
        "dimension": 400,
        "scaled": True,
    },

    "ESM2_T30_150M_MEAN": {
        "kind": "fixed",
        "member": "mean_embeddings",
        "dimension": 640,
        "scaled": True,
    },

    "OHE20": {
        "kind": "residue",
        "member": "values",
        "dimension": 20,
        "scaled": False,
    },

    "ORDINAL20": {
        "kind": "ordinal",
        "member": "values",
        "dimension": None,
        "scaled": False,
    },

    "BLOSUM62_RAW20": {
        "kind": "residue",
        "member": "values",
        "dimension": 20,
        "scaled": True,
    },

    "ATCHLEY5": {
        "kind": "residue",
        "member": "values",
        "dimension": 5,
        "scaled": True,
    },

    "VHSE8": {
        "kind": "residue",
        "member": "values",
        "dimension": 8,
        "scaled": True,
    },

    "RFE5": {
        "kind": "residue",
        "member": "values",
        "dimension": 5,
        "scaled": True,
    },

    "RFE8": {
        "kind": "residue",
        "member": "values",
        "dimension": 8,
        "scaled": True,
    },

    "RFE20": {
        "kind": "residue",
        "member": "values",
        "dimension": 20,
        "scaled": True,
    },
}


def _require(condition: bool, message: str) -> None:
    if not bool(condition):
        raise RuntimeError(message)


def sha256_file(
    path: str | Path,
    chunk: int = 8 * 1024 * 1024,
) -> str:

    path = Path(path)

    _require(
        path.is_file(),
        f"Missing file: {path}",
    )

    h = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(chunk),
            b"",
        ):
            h.update(block)

    return h.hexdigest()


def load_yaml(path: str | Path) -> Any:

    with Path(path).open(
        "r",
        encoding="utf-8",
    ) as f:

        return yaml.safe_load(f)


def load_json(path: str | Path) -> Any:

    import json

    with Path(path).open(
        "r",
        encoding="utf-8",
    ) as f:

        return json.load(f)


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
            f"Artifact path escapes project root: {value!r}"
        ) from exc

    return p


class BaselineCorpus:

    def __init__(
        self,
        project_root: str | Path,
    ) -> None:

        self.root = Path(
            project_root
        ).resolve()

        self.master_path = (
            self.root
            / "data/processed/idp_master.csv"
        )

        self.sequence_index_path = (
            self.root
            / "data/encodings/sequence_index/"
              "unique_canonical_sequences.csv"
        )

        self.registry_path = (
            self.root
            / "configs/phase3_encoder_registry.yaml"
        )

        self.state_path = (
            self.root
            / "outputs/manifests/"
              "phase5_baseline_preprocessing_state.json"
        )

        self.master = pd.read_csv(
            self.master_path
        )

        self.sequence_index = pd.read_csv(
            self.sequence_index_path
        )

        self.registry = load_yaml(
            self.registry_path
        )

        self.state = load_json(
            self.state_path
        )

        self._validate()

        self.sha_to_index = {
            str(sha): int(i)

            for i, sha in enumerate(
                self.sequence_index[
                    "sequence_sha256"
                ].astype(str)
            )
        }

        missing = (
            set(
                self.master[
                    "sequence_sha256"
                ].astype(str)
            )
            -
            set(
                self.sha_to_index
            )
        )

        _require(
            not missing,
            (
                "Master contains sequence SHA values "
                f"absent from canonical index: "
                f"{sorted(missing)[:5]}"
            ),
        )


    def _validate(self) -> None:

        _require(
            len(self.master) == NOBS,
            (
                "Unexpected idp_master row count: "
                f"{len(self.master)}"
            ),
        )

        _require(
            len(self.sequence_index) == NSEQ,
            (
                "Unexpected canonical sequence count: "
                f"{len(self.sequence_index)}"
            ),
        )

        required = {
            "observation_id",
            "sequence_sha256",
            "length",
            "temperature",
            "rg",
            "nu",
            "folding_regime_encoded",
            "split",
        }

        _require(
            required.issubset(
                self.master.columns
            ),
            (
                "Missing master columns: "
                f"{sorted(required - set(self.master.columns))}"
            ),
        )

        _require(
            self.sequence_index[
                "sequence_sha256"
            ].astype(str).is_unique,
            "Canonical sequence SHA values are not unique.",
        )

        for split_name in (
            "train",
            "validation",
            "test",
        ):

            sub = self.master.loc[
                self.master[
                    "split"
                ].astype(str)
                ==
                split_name
            ]

            _require(
                len(sub)
                ==
                EXPECTED_SPLIT_OBSERVATIONS[
                    split_name
                ],
                (
                    f"{split_name}: observation count mismatch."
                ),
            )

            _require(
                sub[
                    "sequence_sha256"
                ].nunique()
                ==
                EXPECTED_SPLIT_SEQUENCES[
                    split_name
                ],
                (
                    f"{split_name}: unique-sequence "
                    "count mismatch."
                ),
            )

        sha_cross = (
            self.master
            .groupby(
                "sequence_sha256"
            )[
                "split"
            ]
            .nunique()
        )

        _require(
            (sha_cross == 1).all(),
            (
                "Canonical sequence crosses "
                "split boundaries."
            ),
        )

        _require(
            self.state[
                "fit_partition"
            ]
            ==
            "train",
            "Preprocessing state is not train-fitted.",
        )

        _require(
            int(
                self.state[
                    "validation_observations_used_for_fit"
                ]
            )
            ==
            0,
            (
                "Validation entered preprocessing fit."
            ),
        )

        _require(
            int(
                self.state[
                    "test_observations_used_for_fit"
                ]
            )
            ==
            0,
            "Test entered preprocessing fit.",
        )


    def encoder_row(
        self,
        encoder_id: str,
    ) -> Mapping[str, Any]:

        rows = self.registry.get(
            "encoders"
        )

        _require(
            isinstance(rows, list),
            "Phase-3 encoder list unavailable.",
        )

        matches = [
            row
            for row
            in rows
            if str(
                row.get(
                    "encoder_id"
                )
            )
            ==
            str(
                encoder_id
            )
        ]

        _require(
            len(matches) == 1,
            (
                f"Expected exactly one registry row "
                f"for {encoder_id}; observed "
                f"{len(matches)}."
            ),
        )

        return matches[0]


    def split_frame(
        self,
        split: str,
    ) -> pd.DataFrame:

        _require(
            split in {
                "train",
                "validation",
                "test",
            },
            f"Invalid split: {split}",
        )

        frame = self.master.loc[
            self.master[
                "split"
            ].astype(str)
            ==
            split
        ].copy()

        frame.reset_index(
            drop=True,
            inplace=True,
        )

        return frame


class FeatureStore:

    def __init__(
        self,
        corpus: BaselineCorpus,
        encoder_id: str,
        *,
        verify_sha: bool = True,
    ) -> None:

        _require(
            encoder_id in ENCODER_SCHEMA,
            (
                f"Unsupported Notebook-40 encoder: "
                f"{encoder_id}"
            ),
        )

        self.corpus = corpus
        self.encoder_id = str(
            encoder_id
        )

        self.schema = ENCODER_SCHEMA[
            self.encoder_id
        ]

        row = corpus.encoder_row(
            self.encoder_id
        )

        self.path = _resolve_under_root(
            corpus.root,
            row[
                "feature_artifact_path"
            ],
        )

        if verify_sha:

            observed = sha256_file(
                self.path
            )

            expected = str(
                row[
                    "feature_artifact_sha256"
                ]
            )

            _require(
                observed == expected,
                (
                    f"{self.encoder_id}: artifact SHA mismatch.\n"
                    f"expected={expected}\n"
                    f"observed={observed}"
                ),
            )

        with np.load(
            self.path,
            allow_pickle=False,
        ) as npz:

            member = self.schema[
                "member"
            ]

            _require(
                member in npz.files,
                (
                    f"{self.encoder_id}: missing "
                    f"NPZ member {member!r}."
                ),
            )

            self.values = np.asarray(
                npz[
                    member
                ]
            )

            if self.schema[
                "kind"
            ] in {
                "residue",
                "ordinal",
            }:

                _require(
                    "offsets" in npz.files,
                    (
                        f"{self.encoder_id}: "
                        "missing offsets."
                    ),
                )

                self.offsets = np.asarray(
                    npz[
                        "offsets"
                    ],
                    dtype=np.int64,
                )

            else:

                self.offsets = None

        self._validate_shape()

        self.mean = None
        self.scale = None

        if bool(
            self.schema[
                "scaled"
            ]
        ):

            stats = corpus.state[
                "feature_stats"
            ][
                self.encoder_id
            ]

            self.mean = np.asarray(
                stats[
                    "mean"
                ],
                dtype=np.float32,
            )

            self.scale = np.asarray(
                stats[
                    "scale"
                ],
                dtype=np.float32,
            )

            expected_dim = int(
                self.schema[
                    "dimension"
                ]
            )

            _require(
                self.mean.shape
                ==
                (expected_dim,),
                (
                    f"{self.encoder_id}: "
                    "normalization mean shape mismatch."
                ),
            )

            _require(
                self.scale.shape
                ==
                (expected_dim,),
                (
                    f"{self.encoder_id}: "
                    "normalization scale shape mismatch."
                ),
            )

            _require(
                np.isfinite(
                    self.scale
                ).all()
                and
                (
                    self.scale > 0
                ).all(),
                (
                    f"{self.encoder_id}: "
                    "invalid normalization scale."
                ),
            )


    @property
    def kind(self) -> str:

        return str(
            self.schema[
                "kind"
            ]
        )


    @property
    def feature_dim(self) -> int | None:

        dim = self.schema[
            "dimension"
        ]

        return (
            None
            if dim is None
            else int(dim)
        )


    def _validate_shape(self) -> None:

        kind = self.kind

        if kind == "fixed":

            expected_dim = int(
                self.schema[
                    "dimension"
                ]
            )

            _require(
                self.values.ndim == 2
                and
                self.values.shape
                ==
                (
                    NSEQ,
                    expected_dim,
                ),
                (
                    f"{self.encoder_id}: "
                    f"fixed-store shape mismatch: "
                    f"{self.values.shape}"
                ),
            )

        elif kind == "residue":

            expected_dim = int(
                self.schema[
                    "dimension"
                ]
            )

            _require(
                self.values.ndim == 2
                and
                self.values.shape[1]
                ==
                expected_dim,
                (
                    f"{self.encoder_id}: "
                    "residue-store dimension mismatch."
                ),
            )

            _require(
                self.offsets is not None
                and
                self.offsets.shape
                ==
                (NSEQ + 1,),
                (
                    f"{self.encoder_id}: "
                    "offset shape mismatch."
                ),
            )

            _require(
                int(
                    self.offsets[
                        -1
                    ]
                )
                ==
                int(
                    self.values.shape[0]
                ),
                (
                    f"{self.encoder_id}: "
                    "final offset mismatch."
                ),
            )

        elif kind == "ordinal":

            _require(
                self.values.ndim == 1,
                (
                    "ORDINAL20 values must be 1-D."
                ),
            )

            _require(
                self.offsets is not None
                and
                self.offsets.shape
                ==
                (NSEQ + 1,),
                "ORDINAL20 offset shape mismatch.",
            )

            _require(
                int(
                    self.offsets[-1]
                )
                ==
                int(
                    self.values.shape[0]
                ),
                "ORDINAL20 final offset mismatch.",
            )

        else:

            raise RuntimeError(
                f"Unknown store kind: {kind}"
            )


    def get(
        self,
        sequence_index: int,
    ) -> Tensor:

        i = int(
            sequence_index
        )

        _require(
            0 <= i < NSEQ,
            (
                f"sequence_index outside range: {i}"
            ),
        )

        if self.kind == "fixed":

            x = np.asarray(
                self.values[
                    i
                ],
                dtype=np.float32,
            )

            if self.mean is not None:

                x = (
                    x
                    -
                    self.mean
                ) / self.scale

            _require(
                np.isfinite(x).all(),
                (
                    f"{self.encoder_id}: "
                    "non-finite fixed feature."
                ),
            )

            return torch.from_numpy(
                np.ascontiguousarray(
                    x
                )
            )


        a = int(
            self.offsets[
                i
            ]
        )

        b = int(
            self.offsets[
                i + 1
            ]
        )

        _require(
            0 <= a < b <= len(
                self.values
            ),
            (
                f"{self.encoder_id}: invalid "
                f"residue slice {a}:{b}."
            ),
        )


        if self.kind == "ordinal":

            x = np.asarray(
                self.values[
                    a:b
                ],
                dtype=np.int64,
            )

            _require(
                (
                    (x >= 1)
                    &
                    (x <= 20)
                ).all(),
                (
                    "ORDINAL20 contains values "
                    "outside 1..20."
                ),
            )

            return torch.from_numpy(
                np.ascontiguousarray(
                    x
                )
            )


        x = np.asarray(
            self.values[
                a:b
            ],
            dtype=np.float32,
        )

        if self.mean is not None:

            x = (
                x
                -
                self.mean
            ) / self.scale

        _require(
            np.isfinite(x).all(),
            (
                f"{self.encoder_id}: "
                "non-finite residue feature."
            ),
        )

        return torch.from_numpy(
            np.ascontiguousarray(
                x
            )
        )


    def release(self) -> None:

        self.values = None
        self.offsets = None
        self.mean = None
        self.scale = None


class ObservationDataset(Dataset):

    def __init__(
        self,
        corpus: BaselineCorpus,
        store: FeatureStore,
        split: str,
    ) -> None:

        super().__init__()

        self.corpus = corpus
        self.store = store
        self.split = str(
            split
        )

        self.frame = corpus.split_frame(
            self.split
        )

        t_state = corpus.state[
            "temperature"
        ]

        self.temperature_mean = float(
            t_state[
                "mean"
            ][
                0
            ]
        )

        self.temperature_scale = float(
            t_state[
                "scale"
            ][
                0
            ]
        )

        _require(
            self.temperature_scale > 0.0,
            "Temperature scale is non-positive.",
        )


    def __len__(self) -> int:

        return int(
            len(
                self.frame
            )
        )


    def __getitem__(
        self,
        index: int,
    ) -> Dict[str, Any]:

        row = self.frame.iloc[
            int(index)
        ]

        sha = str(
            row[
                "sequence_sha256"
            ]
        )

        seq_index = self.corpus.sha_to_index[
            sha
        ]

        feature = self.store.get(
            seq_index
        )

        if self.store.kind in {
            "residue",
            "ordinal",
        }:

            expected_length = int(
                row[
                    "length"
                ]
            )

            _require(
                int(
                    feature.shape[0]
                )
                ==
                expected_length,
                (
                    f"{self.store.encoder_id}: "
                    "feature length != master length "
                    f"for observation "
                    f"{row['observation_id']!r}."
                ),
            )

        temperature = float(
            row[
                "temperature"
            ]
        )

        temperature_z = (
            temperature
            -
            self.temperature_mean
        ) / self.temperature_scale

        return {

            "feature":
                feature,

            "observation_id":
                str(
                    row[
                        "observation_id"
                    ]
                ),

            "sequence_sha256":
                sha,

            "split":
                self.split,

            "temperature":
                temperature,

            "temperature_z":
                float(
                    temperature_z
                ),

            "rg":
                float(
                    row[
                        "rg"
                    ]
                ),

            "nu":
                float(
                    row[
                        "nu"
                    ]
                ),

            "regime":
                int(
                    row[
                        "folding_regime_encoded"
                    ]
                ),

            "length":
                int(
                    row[
                        "length"
                    ]
                ),
        }


def make_collate_fn(
    kind: str,
):

    _require(
        kind in {
            "fixed",
            "residue",
            "ordinal",
        },
        f"Unsupported collate kind: {kind}",
    )


    def collate(
        samples: list[
            Dict[str, Any]
        ],
    ) -> Dict[str, Any]:

        _require(
            len(samples) > 0,
            "Cannot collate zero samples.",
        )

        batch_size = len(
            samples
        )

        batch = {

            "observation_id":
                [
                    x[
                        "observation_id"
                    ]
                    for x
                    in samples
                ],

            "sequence_sha256":
                [
                    x[
                        "sequence_sha256"
                    ]
                    for x
                    in samples
                ],

            "split":
                [
                    x[
                        "split"
                    ]
                    for x
                    in samples
                ],

            "temperature":
                torch.tensor(
                    [
                        x[
                            "temperature"
                        ]
                        for x
                        in samples
                    ],
                    dtype=torch.float32,
                ),

            "temperature_z":
                torch.tensor(
                    [
                        x[
                            "temperature_z"
                        ]
                        for x
                        in samples
                    ],
                    dtype=torch.float32,
                ).reshape(
                    batch_size,
                    1,
                ),

            "rg":
                torch.tensor(
                    [
                        x[
                            "rg"
                        ]
                        for x
                        in samples
                    ],
                    dtype=torch.float32,
                ),

            "nu":
                torch.tensor(
                    [
                        x[
                            "nu"
                        ]
                        for x
                        in samples
                    ],
                    dtype=torch.float32,
                ),

            "regime":
                torch.tensor(
                    [
                        x[
                            "regime"
                        ]
                        for x
                        in samples
                    ],
                    dtype=torch.long,
                ),

            "length":
                torch.tensor(
                    [
                        x[
                            "length"
                        ]
                        for x
                        in samples
                    ],
                    dtype=torch.long,
                ),
        }


        if kind == "fixed":

            features = torch.stack(
                [
                    x[
                        "feature"
                    ].float()
                    for x
                    in samples
                ],
                dim=0,
            )

            batch[
                "features"
            ] = features

            batch[
                "representation_kind"
            ] = "fixed"

            return batch


        max_length = max(
            int(
                x[
                    "feature"
                ].shape[0]
            )
            for x
            in samples
        )

        mask = torch.zeros(
            batch_size,
            max_length,
            dtype=torch.bool,
        )


        if kind == "ordinal":

            padded = torch.zeros(
                batch_size,
                max_length,
                dtype=torch.long,
            )

            for i, sample in enumerate(
                samples
            ):

                values = sample[
                    "feature"
                ].long()

                length = int(
                    values.shape[0]
                )

                padded[
                    i,
                    :length,
                ] = values

                mask[
                    i,
                    :length,
                ] = True

            batch[
                "ordinal_ids"
            ] = padded

            batch[
                "mask"
            ] = mask

            batch[
                "representation_kind"
            ] = "ordinal"

            return batch


        dim = int(
            samples[
                0
            ][
                "feature"
            ].shape[1]
        )

        padded = torch.zeros(
            batch_size,
            max_length,
            dim,
            dtype=torch.float32,
        )

        for i, sample in enumerate(
            samples
        ):

            values = sample[
                "feature"
            ].float()

            _require(
                int(
                    values.shape[1]
                )
                ==
                dim,
                "Residue feature dimension changed within batch.",
            )

            length = int(
                values.shape[0]
            )

            padded[
                i,
                :length,
                :,
            ] = values

            mask[
                i,
                :length,
            ] = True

        batch[
            "x"
        ] = padded

        batch[
            "mask"
        ] = mask

        batch[
            "representation_kind"
        ] = "residue"

        return batch


    return collate


def build_dataloader(
    dataset: ObservationDataset,
    *,
    batch_size: int,
    shuffle: bool,
    seed: int,
    epoch: int = 0,
    num_workers: int = 0,
) -> DataLoader:

    _require(
        int(batch_size) > 0,
        "batch_size must be positive.",
    )

    _require(
        int(num_workers) >= 0,
        "num_workers cannot be negative.",
    )

    generator = torch.Generator()

    effective_seed = (
        int(seed)
        +
        int(epoch)
    ) % (
        2**63 - 1
    )

    generator.manual_seed(
        effective_seed
    )

    return DataLoader(
        dataset,
        batch_size=int(
            batch_size
        ),
        shuffle=bool(
            shuffle
        ),
        num_workers=int(
            num_workers
        ),
        drop_last=False,
        collate_fn=make_collate_fn(
            dataset.store.kind
        ),
        generator=generator,
        persistent_workers=(
            int(
                num_workers
            )
            >
            0
        ),
    )
