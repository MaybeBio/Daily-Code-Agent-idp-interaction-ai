from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re
from typing import Dict

import numpy as np
import torch
from torch_geometric.data import Data


_HEX64 = re.compile(r"^[0-9a-fA-F]{64}$")


def _select_feature_key(
    archive: np.lib.npyio.NpzFile,
    expected_dim: int,
) -> str:

    candidates = []

    preferred_tokens = (
        "feature",
        "features",
        "values",
        "embedding",
        "embeddings",
        "encoded",
        "array",
        "data",
    )

    for key in archive.files:

        arr = archive[key]

        if (
            isinstance(arr, np.ndarray)
            and arr.ndim == 2
            and arr.shape[1] == expected_dim
            and np.issubdtype(arr.dtype, np.number)
        ):
            preference = 0

            key_lower = key.lower()

            if any(
                token in key_lower
                for token in preferred_tokens
            ):
                preference = 1

            candidates.append(
                (
                    preference,
                    key,
                )
            )

    if not candidates:
        raise RuntimeError(
            f"No numeric 2D feature array with dimension "
            f"{expected_dim} was found."
        )

    candidates.sort(
        key=lambda item: (
            -item[0],
            item[1],
        )
    )

    top_preference = candidates[0][0]

    top = [
        key
        for preference, key in candidates
        if preference == top_preference
    ]

    if len(top) != 1:
        raise RuntimeError(
            f"Ambiguous feature arrays for dimension "
            f"{expected_dim}: {top}"
        )

    return top[0]


def _select_offsets_key(
    archive: np.lib.npyio.NpzFile,
    n_rows: int,
) -> str:

    exact_names = (
        "offsets",
        "sequence_offsets",
        "residue_offsets",
    )

    for key in exact_names:

        if key not in archive.files:
            continue

        arr = archive[key]

        if (
            arr.ndim == 1
            and len(arr) >= 2
            and np.issubdtype(
                arr.dtype,
                np.integer,
            )
            and int(arr[0]) == 0
            and int(arr[-1]) == n_rows
            and np.all(
                arr[1:] >= arr[:-1]
            )
        ):
            return key

    candidates = []

    for key in archive.files:

        arr = archive[key]

        if not (
            isinstance(arr, np.ndarray)
            and arr.ndim == 1
            and len(arr) >= 2
            and np.issubdtype(
                arr.dtype,
                np.integer,
            )
        ):
            continue

        if (
            int(arr[0]) == 0
            and int(arr[-1]) == n_rows
            and np.all(
                arr[1:] >= arr[:-1]
            )
        ):
            candidates.append(key)

    if len(candidates) != 1:
        raise RuntimeError(
            f"Could not uniquely resolve offsets array: "
            f"{candidates}"
        )

    return candidates[0]


def _select_sequence_key(
    archive: np.lib.npyio.NpzFile,
    n_sequences: int,
) -> str:

    preferred_names = (
        "sequence_sha256",
        "sequence_sha256s",
        "sequence_hashes",
        "sequence_ids",
        "index",
    )

    def valid(arr: np.ndarray) -> bool:

        if (
            not isinstance(arr, np.ndarray)
            or arr.ndim != 1
            or len(arr) != n_sequences
        ):
            return False

        try:
            values = [
                str(value)
                for value in arr.tolist()
            ]
        except Exception:
            return False

        return all(
            _HEX64.fullmatch(value) is not None
            for value in values
        )

    for key in preferred_names:

        if (
            key in archive.files
            and valid(archive[key])
        ):
            return key

    candidates = [
        key
        for key in archive.files
        if valid(archive[key])
    ]

    if len(candidates) != 1:
        raise RuntimeError(
            f"Could not uniquely resolve sequence_sha256 "
            f"index array: {candidates}"
        )

    return candidates[0]


@dataclass(frozen=True)
class StoreSchema:
    feature_key: str
    offsets_key: str
    sequence_key: str
    expected_dim: int


class ResidueFeatureStore:
    """
    Read-only view of one frozen Phase-3 residue-level NPZ store.
    """

    def __init__(
        self,
        path: Path | str,
        expected_dim: int,
    ) -> None:

        self.path = Path(path).resolve()
        self.expected_dim = int(
            expected_dim
        )

        if not self.path.is_file():
            raise FileNotFoundError(
                self.path
            )

        self._archive = np.load(
            self.path,
            allow_pickle=False,
            mmap_mode="r",
        )

        feature_key = _select_feature_key(
            self._archive,
            self.expected_dim,
        )

        feature_array = self._archive[
            feature_key
        ]

        offsets_key = _select_offsets_key(
            self._archive,
            int(feature_array.shape[0]),
        )

        offsets = self._archive[
            offsets_key
        ]

        n_sequences = len(offsets) - 1

        sequence_key = _select_sequence_key(
            self._archive,
            n_sequences,
        )

        sequence_values = [
            str(value)
            for value in self._archive[
                sequence_key
            ].tolist()
        ]

        if len(
            set(sequence_values)
        ) != len(sequence_values):

            raise RuntimeError(
                "Duplicate sequence_sha256 values "
                f"in {self.path}"
            )

        self.schema = StoreSchema(
            feature_key=feature_key,
            offsets_key=offsets_key,
            sequence_key=sequence_key,
            expected_dim=self.expected_dim,
        )

        self._feature_array = (
            feature_array
        )

        self._offsets = offsets

        self.sequence_sha256s = tuple(
            sequence_values
        )

        self._index: Dict[
            str,
            int,
        ] = {
            sequence_sha256: idx
            for idx, sequence_sha256
            in enumerate(
                self.sequence_sha256s
            )
        }

    @property
    def n_sequences(self) -> int:
        return len(
            self.sequence_sha256s
        )

    @property
    def total_residues(self) -> int:
        return int(
            self._feature_array.shape[0]
        )

    @property
    def dtype(self):
        return self._feature_array.dtype

    def sequence_length(
        self,
        sequence_sha256: str,
    ) -> int:

        idx = self._index[
            sequence_sha256
        ]

        return int(
            self._offsets[
                idx + 1
            ]
            - self._offsets[
                idx
            ]
        )

    def get_numpy(
        self,
        sequence_sha256: str,
    ) -> np.ndarray:

        idx = self._index.get(
            sequence_sha256
        )

        if idx is None:
            raise KeyError(
                f"Unknown sequence_sha256: "
                f"{sequence_sha256}"
            )

        start = int(
            self._offsets[idx]
        )

        stop = int(
            self._offsets[
                idx + 1
            ]
        )

        block = self._feature_array[
            start:stop
        ]

        if (
            block.ndim != 2
            or block.shape[1]
            != self.expected_dim
        ):
            raise RuntimeError(
                "Residue-feature block shape violation."
            )

        return block


class CompositeNodeFeatureStore:
    """
    Runtime-only OHE20 + ATCHLEY5 composite.

    No Phase-3 artifact is regenerated or rewritten.
    """

    def __init__(
        self,
        ohe20_path: Path | str,
        atchley5_path: Path | str,
    ) -> None:

        self.ohe = ResidueFeatureStore(
            ohe20_path,
            expected_dim=20,
        )

        self.atchley = ResidueFeatureStore(
            atchley5_path,
            expected_dim=5,
        )

        if (
            self.ohe.n_sequences
            != self.atchley.n_sequences
        ):
            raise RuntimeError(
                "OHE20/ATCHLEY5 sequence-count mismatch."
            )

        if (
            set(self.ohe.sequence_sha256s)
            != set(
                self.atchley.sequence_sha256s
            )
        ):
            raise RuntimeError(
                "OHE20/ATCHLEY5 sequence-key sets differ."
            )

        # Same canonical sequence order is expected and checked.
        if (
            self.ohe.sequence_sha256s
            != self.atchley.sequence_sha256s
        ):
            raise RuntimeError(
                "OHE20/ATCHLEY5 canonical sequence order differs."
            )

        for sequence_sha256 in (
            self.ohe.sequence_sha256s
        ):

            if (
                self.ohe.sequence_length(
                    sequence_sha256
                )
                !=
                self.atchley.sequence_length(
                    sequence_sha256
                )
            ):
                raise RuntimeError(
                    "OHE20/ATCHLEY5 residue-offset "
                    "alignment mismatch."
                )

        self.sequence_sha256s = (
            self.ohe.sequence_sha256s
        )

    @property
    def n_sequences(self) -> int:
        return self.ohe.n_sequences

    @property
    def total_residues(self) -> int:
        return self.ohe.total_residues

    def get_tensor(
        self,
        sequence_sha256: str,
    ) -> torch.Tensor:

        ohe = self.ohe.get_numpy(
            sequence_sha256
        )

        atchley = self.atchley.get_numpy(
            sequence_sha256
        )

        if ohe.shape[0] != atchley.shape[0]:
            raise RuntimeError(
                "Component residue counts differ."
            )

        # Runtime dtype harmonization only.
        # No fitted scaling or representation mutation.
        ohe_tensor = torch.as_tensor(
            np.asarray(ohe),
            dtype=torch.float32,
        )

        atchley_tensor = torch.as_tensor(
            np.asarray(atchley),
            dtype=torch.float32,
        )

        x = torch.cat(
            (
                ohe_tensor,
                atchley_tensor,
            ),
            dim=1,
        ).contiguous()

        if (
            x.ndim != 2
            or x.shape[1] != 25
        ):
            raise RuntimeError(
                "Composite node feature must have "
                "shape (L, 25)."
            )

        if not torch.isfinite(x).all():
            raise RuntimeError(
                "Composite node feature contains "
                "non-finite values."
            )

        return x

    def attach_to_graph(
        self,
        graph: Data,
        sequence_sha256: str,
        *,
        clone: bool = True,
    ) -> Data:

        if not isinstance(
            graph,
            Data,
        ):
            raise TypeError(
                "graph must be torch_geometric.data.Data"
            )

        if (
            hasattr(graph, "x")
            and graph.x is not None
        ):
            raise RuntimeError(
                "Frozen Phase-4 topology unexpectedly "
                "already carries x."
            )

        x = self.get_tensor(
            sequence_sha256
        )

        inferred_nodes = int(
            graph.num_nodes
        )

        if inferred_nodes != x.shape[0]:
            raise RuntimeError(
                "Topology/feature residue-count mismatch: "
                f"graph={inferred_nodes}, "
                f"features={x.shape[0]}"
            )

        output = (
            graph.clone()
            if clone
            else graph
        )

        output.x = x

        # Strong guards: attachment must not alter topology.
        if not torch.equal(
            output.edge_index,
            graph.edge_index,
        ):
            raise RuntimeError(
                "Feature attachment mutated edge_index."
            )

        if torch.any(
            output.edge_index[0]
            == output.edge_index[1]
        ):
            raise RuntimeError(
                "Feature attachment encountered "
                "self-loop edges."
            )

        return output
