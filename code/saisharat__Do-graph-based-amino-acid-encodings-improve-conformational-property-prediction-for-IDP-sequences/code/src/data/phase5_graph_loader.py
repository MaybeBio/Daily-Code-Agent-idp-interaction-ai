from __future__ import annotations

import copy
import random
from pathlib import Path
from typing import Mapping

import numpy as np
import pandas as pd
import torch

from torch.utils.data import Dataset
from torch_geometric.data import Data
from torch_geometric.loader import DataLoader as PyGDataLoader


_REQUIRED_COLUMNS = (
    "observation_id",
    "sequence_sha256",
    "split",
    "temperature_K",
    "temperature_z",
    "n_residues",
    "rg",
    "nu",
    "folding_regime",
    "regime_index",
)


class GraphObservationViewDataset(Dataset):
    """
    Efficient observation-level view over one immutable
    sequence-level graph cache.

    Scientific semantics are identical to the Cell-7
    GraphObservationDataset, but immutable graph tensors are
    shallow-referenced rather than cloned on every observation.

    PyG collation subsequently creates the batch tensors.
    """

    def __init__(
        self,
        observation_table: pd.DataFrame | str | Path,
        graph_by_sequence_sha256: Mapping[str, Data],
        *,
        split: str | None = None,
    ) -> None:

        if isinstance(
            observation_table,
            (str, Path),
        ):

            frame = pd.read_csv(
                observation_table
            )

        else:

            frame = observation_table.copy()


        missing = [
            column
            for column
            in _REQUIRED_COLUMNS
            if column not in frame.columns
        ]

        if missing:

            raise RuntimeError(
                f"Observation table missing columns: {missing}"
            )


        if split is not None:

            split = str(
                split
            ).upper()

            if split not in {
                "TRAIN",
                "VAL",
                "TEST",
            }:

                raise ValueError(
                    f"Unsupported split: {split}"
                )

            frame = frame.loc[
                frame["split"] == split
            ].copy()


        frame = frame.reset_index(
            drop=True
        )


        if frame.empty:

            raise RuntimeError(
                "Observation dataset is empty."
            )


        required_graph_keys = set(
            frame[
                "sequence_sha256"
            ].astype(str)
        )


        missing_graphs = (
            required_graph_keys
            - set(
                graph_by_sequence_sha256.keys()
            )
        )


        if missing_graphs:

            raise RuntimeError(
                "Graph cache is missing required sequence(s): "
                f"{sorted(missing_graphs)[:10]}"
            )


        self.graph_by_sequence_sha256 = (
            graph_by_sequence_sha256
        )

        self.split = split


        # Pre-extract compact arrays/lists once.
        # This avoids pandas.iloc work inside every training sample.
        self.sequence_sha256 = (
            frame[
                "sequence_sha256"
            ]
            .astype(str)
            .tolist()
        )

        self.observation_id = (
            frame[
                "observation_id"
            ]
            .astype(str)
            .tolist()
        )

        self.split_label = (
            frame[
                "split"
            ]
            .astype(str)
            .tolist()
        )

        self.folding_regime = (
            frame[
                "folding_regime"
            ]
            .astype(str)
            .tolist()
        )

        self.temperature_K = np.asarray(
            frame[
                "temperature_K"
            ],
            dtype=np.float32,
        )

        self.temperature_z = np.asarray(
            frame[
                "temperature_z"
            ],
            dtype=np.float32,
        )

        self.n_residues = np.asarray(
            frame[
                "n_residues"
            ],
            dtype=np.int64,
        )

        self.rg = np.asarray(
            frame[
                "rg"
            ],
            dtype=np.float32,
        )

        self.nu = np.asarray(
            frame[
                "nu"
            ],
            dtype=np.float32,
        )

        self.regime_index = np.asarray(
            frame[
                "regime_index"
            ],
            dtype=np.int64,
        )


    def __len__(
        self,
    ) -> int:

        return len(
            self.sequence_sha256
        )


    def __getitem__(
        self,
        index: int,
    ) -> Data:

        index = int(
            index
        )

        sequence_sha = (
            self.sequence_sha256[
                index
            ]
        )

        base = (
            self.graph_by_sequence_sha256[
                sequence_sha
            ]
        )


        if (
            base.x is None
            or base.x.ndim != 2
            or base.x.shape[1] != 25
        ):

            raise RuntimeError(
                "Base graph does not contain valid 25D node features."
            )


        if (
            base.edge_attr is None
            or base.edge_attr.ndim != 2
            or base.edge_attr.shape[1] != 3
        ):

            raise RuntimeError(
                "Base graph does not contain valid 3D edge attributes."
            )


        if int(
            base.num_nodes
        ) != int(
            self.n_residues[
                index
            ]
        ):

            raise RuntimeError(
                "Observation / graph residue-count mismatch."
            )


        # New PyG container/store; immutable graph tensors are shared.
        graph = copy.copy(
            base
        )


        graph.temperature = torch.tensor(
            [
                float(
                    self.temperature_z[
                        index
                    ]
                )
            ],
            dtype=torch.float32,
        )

        graph.temperature_K = torch.tensor(
            [
                float(
                    self.temperature_K[
                        index
                    ]
                )
            ],
            dtype=torch.float32,
        )

        graph.y_rg = torch.tensor(
            [
                float(
                    self.rg[
                        index
                    ]
                )
            ],
            dtype=torch.float32,
        )

        graph.y_nu = torch.tensor(
            [
                float(
                    self.nu[
                        index
                    ]
                )
            ],
            dtype=torch.float32,
        )

        graph.y_regime = torch.tensor(
            [
                int(
                    self.regime_index[
                        index
                    ]
                )
            ],
            dtype=torch.long,
        )

        graph.n_residues = torch.tensor(
            [
                float(
                    self.n_residues[
                        index
                    ]
                )
            ],
            dtype=torch.float32,
        )


        # Non-model metadata.
        graph.sequence_sha256 = sequence_sha

        graph.observation_id = (
            self.observation_id[
                index
            ]
        )

        graph.split = (
            self.split_label[
                index
            ]
        )

        graph.folding_regime = (
            self.folding_regime[
                index
            ]
        )


        return graph


def seed_worker(
    worker_id: int,
) -> None:

    # torch DataLoader deterministically derives this seed
    # from the supplied generator and worker id.
    worker_seed = int(
        torch.initial_seed()
        % (2 ** 32)
    )

    random.seed(
        worker_seed
    )

    np.random.seed(
        worker_seed
    )

    torch.manual_seed(
        worker_seed
    )


def make_graph_loader(
    dataset: Dataset,
    *,
    split: str,
    batch_size: int,
    seed: int,
    num_workers: int = 0,
    pin_memory: bool = True,
    persistent_workers: bool | None = None,
    prefetch_factor: int = 2,
) -> PyGDataLoader:

    split = str(
        split
    ).upper()


    if split not in {
        "TRAIN",
        "VAL",
        "TEST",
    }:

        raise ValueError(
            f"Unsupported split: {split}"
        )


    dataset_split = getattr(
        dataset,
        "split",
        None,
    )

    if (
        dataset_split is not None
        and str(
            dataset_split
        ).upper()
        != split
    ):

        raise RuntimeError(
            "Dataset split and loader split disagree."
        )


    batch_size = int(
        batch_size
    )

    num_workers = int(
        num_workers
    )


    if batch_size < 1:

        raise ValueError(
            "batch_size must be >= 1"
        )


    if num_workers < 0:

        raise ValueError(
            "num_workers must be >= 0"
        )


    if prefetch_factor < 1:

        raise ValueError(
            "prefetch_factor must be >= 1"
        )


    if persistent_workers is None:

        persistent_workers = (
            num_workers > 0
        )


    persistent_workers = bool(
        persistent_workers
    )


    if (
        num_workers == 0
        and persistent_workers
    ):

        raise ValueError(
            "persistent_workers requires num_workers > 0"
        )


    # TRAIN uses ordinary uniform random permutation WITHOUT replacement.
    # VAL/TEST remain sequential.
    shuffle = (
        split == "TRAIN"
    )


    generator = torch.Generator()

    generator.manual_seed(
        int(seed)
    )


    kwargs = {
        "dataset":
            dataset,

        "batch_size":
            batch_size,

        "shuffle":
            shuffle,

        "drop_last":
            False,

        "num_workers":
            num_workers,

        "pin_memory":
            bool(
                pin_memory
            ),

        "persistent_workers":
            persistent_workers,

        "worker_init_fn":
            seed_worker,

        "generator":
            generator,
    }


    if num_workers > 0:

        kwargs[
            "prefetch_factor"
        ] = int(
            prefetch_factor
        )


    # Intentionally NO sampler= and NO batch_sampler=.
    # PyTorch therefore constructs:
    #   RandomSampler(replacement=False) for TRAIN
    #   SequentialSampler for VAL/TEST.
    return PyGDataLoader(
        **kwargs
    )
