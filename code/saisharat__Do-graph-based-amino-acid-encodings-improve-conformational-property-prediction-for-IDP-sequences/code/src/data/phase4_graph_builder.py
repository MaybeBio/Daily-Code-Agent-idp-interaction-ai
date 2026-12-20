from __future__ import annotations

import math
from typing import Mapping, Sequence

import numpy as np


CANONICAL_AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"


EDGE_TYPE_ORDER = (
    "backbone",
    "k_hop",
    "polymer",
    "charge",
    "hydropathy",
    "random_control",
)


EDGE_TYPE_INDEX = {
    name: idx
    for idx, name
    in enumerate(EDGE_TYPE_ORDER)
}


PRIMARY_VARIANTS = (
    "G0_BACKBONE",
    "G1_LOCAL_POLYMER",
    "G2_PHYSICAL",
)


TOPOLOGY_ID_BY_VARIANT = {
    "G0_BACKBONE":
        "TOPO_G0_BACKBONE",

    "G1_LOCAL_POLYMER":
        "TOPO_G1_K2_POLYDYADIC4",

    "G2_PHYSICAL":
        "TOPO_G2_K2_POLYDYADIC4_CHARGE_SHDTOP1",
}


def validate_sequence(sequence: str) -> str:

    if not isinstance(sequence, str):
        raise TypeError(
            "sequence must be a Python str"
        )

    if not sequence:
        raise ValueError(
            "sequence must be non-empty"
        )

    if sequence != sequence.upper():
        raise ValueError(
            "sequence must be uppercase "
            "canonical amino-acid text"
        )

    unsupported = sorted(
        set(sequence)
        - set(CANONICAL_AA_ORDER)
    )

    if unsupported:
        raise ValueError(
            f"unsupported residue(s): {unsupported}"
        )

    return sequence


def validate_charge_table(
    charge_table: Mapping[str, float],
) -> None:

    keys = set(charge_table)
    expected_keys = set(
        CANONICAL_AA_ORDER
    )

    if keys != expected_keys:

        missing = sorted(
            expected_keys - keys
        )

        extra = sorted(
            keys - expected_keys
        )

        raise ValueError(
            "charge_table residue set mismatch: "
            f"missing={missing}, extra={extra}"
        )

    expected = {
        aa: 0.0
        for aa in CANONICAL_AA_ORDER
    }

    expected.update(
        {
            "K": 1.0,
            "R": 1.0,
            "D": -1.0,
            "E": -1.0,
        }
    )

    for aa in CANONICAL_AA_ORDER:

        value = float(
            charge_table[aa]
        )

        if not math.isfinite(value):

            raise ValueError(
                f"non-finite charge value "
                f"for residue {aa!r}"
            )

        if value != expected[aa]:

            raise ValueError(
                f"charge convention mismatch "
                f"for {aa}: "
                f"observed={value}, "
                f"expected={expected[aa]}"
            )


def validate_hydropathy_table(
    lambda_table: Mapping[str, float],
) -> None:

    keys = set(lambda_table)

    expected_keys = set(
        CANONICAL_AA_ORDER
    )

    if keys != expected_keys:

        missing = sorted(
            expected_keys - keys
        )

        extra = sorted(
            keys - expected_keys
        )

        raise ValueError(
            "lambda_table residue set mismatch: "
            f"missing={missing}, extra={extra}"
        )

    for aa in CANONICAL_AA_ORDER:

        value = float(
            lambda_table[aa]
        )

        if not math.isfinite(value):

            raise ValueError(
                f"non-finite hydropathy value "
                f"for residue {aa!r}"
            )

        if not (
            0.0 <= value <= 1.0
        ):

            raise ValueError(
                "HPS-KR normalized hydropathy "
                "must lie in [0,1]: "
                f"{aa}={value}"
            )


def canonical_pair(
    i: int,
    j: int,
) -> tuple[int, int]:

    i = int(i)
    j = int(j)

    if i == j:
        raise ValueError(
            "self-pairs are prohibited"
        )

    return (
        (i, j)
        if i < j
        else (j, i)
    )


def backbone_pairs(
    length: int,
) -> set[tuple[int, int]]:

    length = int(length)

    if length < 1:
        raise ValueError(
            "length must be >= 1"
        )

    return {
        (i, i + 1)
        for i in range(
            length - 1
        )
    }


def khop_pairs(
    length: int,
    k: int = 2,
) -> set[tuple[int, int]]:

    length = int(length)
    k = int(k)

    if length < 1:
        raise ValueError(
            "length must be >= 1"
        )

    if k < 1:
        raise ValueError(
            "k must be >= 1"
        )

    return {
        (i, i + k)
        for i in range(
            max(
                0,
                length - k,
            )
        )
    }


def polymer_dyadic_pairs(
    length: int,
    start: int = 4,
) -> set[tuple[int, int]]:

    length = int(length)
    start = int(start)

    if length < 1:
        raise ValueError(
            "length must be >= 1"
        )

    if start < 1:
        raise ValueError(
            "start must be >= 1"
        )

    pairs: set[
        tuple[int, int]
    ] = set()

    distance = start

    while distance < length:

        pairs.update(
            (i, i + distance)
            for i in range(
                length - distance
            )
        )

        distance *= 2

    return pairs


def charge_pairs(
    sequence: str,
    charge_table: Mapping[str, float],
) -> set[tuple[int, int]]:

    sequence = validate_sequence(
        sequence
    )

    validate_charge_table(
        charge_table
    )

    charged = [
        i
        for i, aa
        in enumerate(sequence)
        if float(
            charge_table[aa]
        ) != 0.0
    ]

    return {
        (
            charged[a],
            charged[b],
        )
        for a in range(
            len(charged)
        )
        for b in range(
            a + 1,
            len(charged),
        )
    }


def hydropathy_top_r_pairs(
    sequence: str,
    lambda_table: Mapping[str, float],
    r: int = 1,
    minimum_distance: int = 3,
) -> set[tuple[int, int]]:

    sequence = validate_sequence(
        sequence
    )

    validate_hydropathy_table(
        lambda_table
    )

    r = int(r)

    minimum_distance = int(
        minimum_distance
    )

    if r < 1:
        raise ValueError(
            "r must be >= 1"
        )

    if minimum_distance < 1:
        raise ValueError(
            "minimum_distance must be >= 1"
        )

    logical_pairs: set[
        tuple[int, int]
    ] = set()

    for i, aa_i in enumerate(
        sequence
    ):

        lambda_i = float(
            lambda_table[aa_i]
        )

        candidates = []

        for j, aa_j in enumerate(
            sequence
        ):

            if i == j:
                continue

            d = abs(i - j)

            if d < minimum_distance:
                continue

            lambda_j = float(
                lambda_table[aa_j]
            )

            score = (
                lambda_i
                + lambda_j
            ) / float(d)

            # Required deterministic ranking:
            # score descending,
            # distance ascending,
            # partner index ascending.
            candidates.append(
                (
                    -score,
                    d,
                    j,
                )
            )

        candidates.sort()

        for _, _, j in candidates[:r]:

            logical_pairs.add(
                canonical_pair(
                    i,
                    j,
                )
            )

    return logical_pairs


def relation_sets_for_primary_variant(
    sequence: str,
    variant_id: str,
    charge_table: Mapping[str, float],
    lambda_table: Mapping[str, float],
) -> dict[
    str,
    set[tuple[int, int]],
]:

    sequence = validate_sequence(
        sequence
    )

    if variant_id not in PRIMARY_VARIANTS:

        raise ValueError(
            "unsupported primary variant "
            f"{variant_id!r}; "
            f"allowed={PRIMARY_VARIANTS}"
        )

    length = len(sequence)

    relations = {
        name: set()
        for name in EDGE_TYPE_ORDER
    }

    relations["backbone"] = (
        backbone_pairs(
            length
        )
    )

    if variant_id in {
        "G1_LOCAL_POLYMER",
        "G2_PHYSICAL",
    }:

        relations["k_hop"] = (
            khop_pairs(
                length,
                k=2,
            )
        )

        relations["polymer"] = (
            polymer_dyadic_pairs(
                length,
                start=4,
            )
        )

    if variant_id == "G2_PHYSICAL":

        relations["charge"] = (
            charge_pairs(
                sequence,
                charge_table,
            )
        )

        relations["hydropathy"] = (
            hydropathy_top_r_pairs(
                sequence,
                lambda_table,
                r=1,
                minimum_distance=3,
            )
        )

    return relations


def merge_relation_sets(
    relation_sets: Mapping[
        str,
        set[tuple[int, int]],
    ],
) -> dict[
    tuple[int, int],
    tuple[int, ...],
]:

    unknown = (
        set(relation_sets)
        - set(EDGE_TYPE_ORDER)
    )

    if unknown:

        raise ValueError(
            "unknown relation name(s): "
            f"{sorted(unknown)}"
        )

    merged: dict[
        tuple[int, int],
        list[int],
    ] = {}

    for relation_name in EDGE_TYPE_ORDER:

        for raw_pair in relation_sets.get(
            relation_name,
            set(),
        ):

            pair = canonical_pair(
                *raw_pair
            )

            bits = merged.setdefault(
                pair,
                [0] * len(
                    EDGE_TYPE_ORDER
                ),
            )

            bits[
                EDGE_TYPE_INDEX[
                    relation_name
                ]
            ] = 1

    return {
        pair: tuple(bits)
        for pair, bits
        in sorted(
            merged.items()
        )
    }


def _edge_attributes_unchecked(
    sequence: str,
    i: int,
    j: int,
    bits: Sequence[int],
    charge_table: Mapping[str, float],
    lambda_table: Mapping[str, float],
) -> tuple[
    float,
    float,
    float,
]:

    d = abs(
        i - j
    )

    charge_term = 0.0

    if bits[
        EDGE_TYPE_INDEX["charge"]
    ]:

        charge_term = (
            float(
                charge_table[
                    sequence[i]
                ]
            )
            *
            float(
                charge_table[
                    sequence[j]
                ]
            )
            *
            math.sqrt(
                float(d)
            )
        )

    hydropathy_term = 0.0

    if bits[
        EDGE_TYPE_INDEX[
            "hydropathy"
        ]
    ]:

        hydropathy_term = (
            float(
                lambda_table[
                    sequence[i]
                ]
            )
            +
            float(
                lambda_table[
                    sequence[j]
                ]
            )
        ) / float(d)

    return (
        float(d),
        float(charge_term),
        float(hydropathy_term),
    )


def edge_attributes(
    sequence: str,
    i: int,
    j: int,
    bits: Sequence[int],
    charge_table: Mapping[str, float],
    lambda_table: Mapping[str, float],
) -> tuple[
    float,
    float,
    float,
]:

    sequence = validate_sequence(
        sequence
    )

    validate_charge_table(
        charge_table
    )

    validate_hydropathy_table(
        lambda_table
    )

    i = int(i)
    j = int(j)

    if not (
        0 <= i < len(sequence)
        and
        0 <= j < len(sequence)
    ):

        raise IndexError(
            "edge endpoint outside sequence"
        )

    if i == j:

        raise ValueError(
            "self-edges are prohibited"
        )

    bits = tuple(
        int(x)
        for x in bits
    )

    if len(bits) != len(
        EDGE_TYPE_ORDER
    ):

        raise ValueError(
            "edge-type bit vector "
            "must have length 6"
        )

    if any(
        x not in (0, 1)
        for x in bits
    ):

        raise ValueError(
            "edge-type bit vector "
            "must be binary"
        )

    if not any(bits):

        raise ValueError(
            "edge-type bit vector must contain "
            "at least one active relation"
        )

    return _edge_attributes_unchecked(
        sequence,
        i,
        j,
        bits,
        charge_table,
        lambda_table,
    )


def serialize_relation_map(
    sequence: str,
    merged_relations: Mapping[
        tuple[int, int],
        Sequence[int],
    ],
    charge_table: Mapping[str, float],
    lambda_table: Mapping[str, float],
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:

    sequence = validate_sequence(
        sequence
    )

    validate_charge_table(
        charge_table
    )

    validate_hydropathy_table(
        lambda_table
    )

    rows = []

    for (
        raw_pair,
        raw_bits,
    ) in merged_relations.items():

        i, j = canonical_pair(
            *raw_pair
        )

        bits = tuple(
            int(x)
            for x in raw_bits
        )

        if len(bits) != len(
            EDGE_TYPE_ORDER
        ):

            raise ValueError(
                "edge-type bit vector "
                "must have length 6"
            )

        if any(
            x not in (0, 1)
            for x in bits
        ):

            raise ValueError(
                "edge-type bit vector "
                "must be binary"
            )

        if not any(bits):

            raise ValueError(
                "edge-type bit vector must contain "
                "at least one active relation"
            )

        attrs = (
            _edge_attributes_unchecked(
                sequence,
                i,
                j,
                bits,
                charge_table,
                lambda_table,
            )
        )

        rows.append(
            (
                i,
                j,
                bits,
                attrs,
            )
        )

        rows.append(
            (
                j,
                i,
                bits,
                attrs,
            )
        )

    rows.sort(
        key=lambda row: (
            row[0],
            row[1],
        )
    )

    if not rows:

        return (
            np.empty(
                (2, 0),
                dtype=np.int64,
            ),
            np.empty(
                (0, 6),
                dtype=np.uint8,
            ),
            np.empty(
                (0, 3),
                dtype=np.float32,
            ),
        )

    edge_index = np.asarray(
        [
            (src, dst)
            for src, dst, _, _
            in rows
        ],
        dtype=np.int64,
    ).T

    edge_type = np.asarray(
        [
            bits
            for _, _, bits, _
            in rows
        ],
        dtype=np.uint8,
    )

    edge_attr = np.asarray(
        [
            attrs
            for _, _, _, attrs
            in rows
        ],
        dtype=np.float32,
    )

    return (
        edge_index,
        edge_type,
        edge_attr,
    )


def serialize_primary_variant(
    sequence: str,
    variant_id: str,
    charge_table: Mapping[str, float],
    lambda_table: Mapping[str, float],
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:

    relation_sets = (
        relation_sets_for_primary_variant(
            sequence,
            variant_id,
            charge_table,
            lambda_table,
        )
    )

    merged = merge_relation_sets(
        relation_sets
    )

    return serialize_relation_map(
        sequence,
        merged,
        charge_table,
        lambda_table,
    )
