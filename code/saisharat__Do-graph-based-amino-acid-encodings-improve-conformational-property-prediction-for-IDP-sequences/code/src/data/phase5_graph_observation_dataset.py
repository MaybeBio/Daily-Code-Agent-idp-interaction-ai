from __future__ import annotations

from pathlib import Path
from typing import Mapping

import pandas as pd
import torch
from torch.utils.data import Dataset
from torch_geometric.data import Data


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


class GraphObservationDataset(Dataset):
    """
    Observation-level view over a sequence-level graph cache.

    One immutable base graph is held per sequence.
    Repeated temperature observations reuse that same graph topology/x
    and receive observation-specific temperature + target metadata.

    No sampling policy is implemented here.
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
            ].astype(
                str
            )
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

        self.frame = frame
        self.graph_by_sequence_sha256 = (
            graph_by_sequence_sha256
        )
        self.split = split

    def __len__(
        self,
    ) -> int:

        return len(
            self.frame
        )

    def __getitem__(
        self,
        index: int,
    ) -> Data:

        row = self.frame.iloc[
            int(index)
        ]

        sequence_sha = str(
            row[
                "sequence_sha256"
            ]
        )

        base = self.graph_by_sequence_sha256[
            sequence_sha
        ]

        graph = base.clone()

        if (
            graph.x is None
            or graph.x.ndim != 2
            or graph.x.shape[1] != 25
        ):
            raise RuntimeError(
                "Base graph does not contain valid 25D node features."
            )

        if int(
            graph.num_nodes
        ) != int(
            row[
                "n_residues"
            ]
        ):
            raise RuntimeError(
                "Observation / graph residue-count mismatch."
            )

        # Direct standardized model conditioning.
        graph.temperature = torch.tensor(
            [
                float(
                    row[
                        "temperature_z"
                    ]
                )
            ],
            dtype=torch.float32,
        )

        # Raw Kelvin value retained as metadata / audit authority.
        graph.temperature_K = torch.tensor(
            [
                float(
                    row[
                        "temperature_K"
                    ]
                )
            ],
            dtype=torch.float32,
        )

        # Required three supervised targets.
        graph.y_rg = torch.tensor(
            [
                float(
                    row[
                        "rg"
                    ]
                )
            ],
            dtype=torch.float32,
        )

        graph.y_nu = torch.tensor(
            [
                float(
                    row[
                        "nu"
                    ]
                )
            ],
            dtype=torch.float32,
        )

        graph.y_regime = torch.tensor(
            [
                int(
                    row[
                        "regime_index"
                    ]
                )
            ],
            dtype=torch.long,
        )

        # O1 requires chain length N.
        graph.n_residues = torch.tensor(
            [
                float(
                    row[
                        "n_residues"
                    ]
                )
            ],
            dtype=torch.float32,
        )

        # Non-model metadata.
        graph.sequence_sha256 = sequence_sha
        graph.observation_id = str(
            row[
                "observation_id"
            ]
        )
        graph.split = str(
            row[
                "split"
            ]
        )
        graph.folding_regime = str(
            row[
                "folding_regime"
            ]
        )

        return graph
