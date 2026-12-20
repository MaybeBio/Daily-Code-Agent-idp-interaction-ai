from __future__ import annotations

from typing import Iterable
import numpy as np


EDGE_TYPE_ORDER = (
    "backbone",
    "k_hop",
    "polymer",
    "charge",
    "hydropathy",
    "random_control",
)

EDGE_TYPE_INDEX = {
    name: i
    for i, name in enumerate(
        EDGE_TYPE_ORDER
    )
}

ALGORITHM_FAMILY = (
    "CONSTRAINED_UNDIRECTED_DEGREE_PRESERVING_DOUBLE_EDGE_SWAP"
)

RNG_FAMILY = (
    "numpy.random.Generator(PCG64)"
)

DEFAULT_MAX_ATTEMPT_FACTOR = 100
DEFAULT_MINIMUM_ATTEMPT_BUDGET = 10000


def canonical_pair(
    i: int,
    j: int,
):
    i = int(i)
    j = int(j)

    if i == j:
        raise ValueError(
            "Self-pairs are prohibited."
        )

    return (
        (i, j)
        if i < j
        else
        (j, i)
    )


def backbone_pairs(
    num_nodes: int,
):
    num_nodes = int(
        num_nodes
    )

    if num_nodes < 1:
        raise ValueError(
            "num_nodes must be >= 1."
        )

    return {
        (
            i,
            i + 1,
        )
        for i in range(
            num_nodes - 1
        )
    }


def validate_simple_undirected_pairs(
    pairs: Iterable,
    num_nodes: int,
    label: str = "pairs",
):
    num_nodes = int(
        num_nodes
    )

    if num_nodes < 1:
        raise ValueError(
            "num_nodes must be >= 1."
        )

    out = set()

    for raw in pairs:

        if len(
            raw
        ) != 2:
            raise ValueError(
                f"{label}: every pair must have length 2."
            )

        i, j = canonical_pair(
            raw[0],
            raw[1],
        )

        if (
            i < 0
            or
            j >= num_nodes
        ):
            raise ValueError(
                f"{label}: pair {(i, j)} outside node range."
            )

        if (
            i,
            j,
        ) in out:
            raise ValueError(
                f"{label}: duplicate logical pair {(i, j)}."
            )

        out.add(
            (
                i,
                j,
            )
        )

    return out


def nonbackbone_degree_vector(
    num_nodes: int,
    pairs: Iterable,
):
    clean = (
        validate_simple_undirected_pairs(
            pairs,
            num_nodes,
            "nonbackbone_pairs",
        )
    )

    degree = np.zeros(
        int(
            num_nodes
        ),
        dtype=np.int64,
    )

    for (
        i,
        j,
    ) in clean:

        degree[
            i
        ] += 1

        degree[
            j
        ] += 1

    return degree


def extract_g2_nonbackbone_union(
    edge_index,
    edge_type,
    num_nodes: int,
):
    """
    Source for randomization:

        G2_PHYSICAL nonbackbone logical-pair union.

    Any pair carrying the backbone relation is retained as
    fixed backbone and is NOT randomizable, even when that
    logical pair also carries another G2 relation bit.
    """

    edge_index = np.asarray(
        edge_index
    )

    edge_type = np.asarray(
        edge_type
    )

    num_nodes = int(
        num_nodes
    )

    if (
        edge_index.ndim != 2
        or
        edge_index.shape[
            0
        ] != 2
    ):
        raise ValueError(
            "edge_index must have shape [2,E]."
        )

    E = edge_index.shape[
        1
    ]

    if (
        edge_type.shape
        !=
        (
            E,
            6,
        )
    ):
        raise ValueError(
            "edge_type must have shape [E,6]."
        )

    if not np.issubdtype(
        edge_index.dtype,
        np.integer,
    ):
        raise ValueError(
            "edge_index must be integer-valued."
        )

    if not np.all(
        np.isin(
            edge_type,
            [
                0,
                1,
            ],
        )
    ):
        raise ValueError(
            "edge_type must be binary."
        )

    rows = {}
    ordered = []

    for k in range(
        E
    ):

        i = int(
            edge_index[
                0,
                k,
            ]
        )

        j = int(
            edge_index[
                1,
                k,
            ]
        )

        if not (
            0
            <=
            i
            <
            num_nodes
            and
            0
            <=
            j
            <
            num_nodes
        ):
            raise ValueError(
                "edge endpoint outside node range."
            )

        if i == j:
            raise ValueError(
                "self-loop in source G2 payload."
            )

        key = (
            i,
            j,
        )

        if key in rows:
            raise ValueError(
                f"duplicate ordered edge {key}."
            )

        rows[
            key
        ] = np.asarray(
            edge_type[
                k
            ],
            dtype=np.uint8,
        )

        ordered.append(
            key
        )

    if ordered != sorted(
        ordered
    ):
        raise ValueError(
            "source G2 edge_index is not deterministically sorted."
        )

    logical_bits = {}

    for (
        i,
        j,
    ), bits in rows.items():

        reverse = (
            j,
            i,
        )

        if reverse not in rows:
            raise ValueError(
                f"missing reverse edge for {(i, j)}."
            )

        if not np.array_equal(
            bits,
            rows[
                reverse
            ],
        ):
            raise ValueError(
                f"reverse edge_type mismatch for {(i, j)}."
            )

        pair = canonical_pair(
            i,
            j,
        )

        if pair in logical_bits:

            if not np.array_equal(
                logical_bits[
                    pair
                ],
                bits,
            ):
                raise ValueError(
                    f"inconsistent logical edge bits for {pair}."
                )

        else:

            logical_bits[
                pair
            ] = bits.copy()

    fixed = set()
    source = set()

    for (
        pair,
        bits,
    ) in logical_bits.items():

        if int(
            bits[
                EDGE_TYPE_INDEX[
                    "backbone"
                ]
            ]
        ) == 1:

            fixed.add(
                pair
            )

        else:

            source.add(
                pair
            )

    expected = backbone_pairs(
        num_nodes
    )

    if fixed != expected:
        raise ValueError(
            "G2 backbone set differs from exact sequence backbone."
        )

    if fixed & source:
        raise ValueError(
            "randomizable source collides with backbone."
        )

    return (
        fixed,
        source,
    )


def constrained_degree_preserving_double_edge_swap(
    source_pairs,
    forbidden_pairs,
    num_nodes: int,
    successful_swaps: int,
    seed: int,
    *,
    max_attempt_factor: int = DEFAULT_MAX_ATTEMPT_FACTOR,
    minimum_attempt_budget: int = DEFAULT_MINIMUM_ATTEMPT_BUDGET,
):
    """
    Perform exactly `successful_swaps` accepted swaps.

    Choose two current undirected edges with four distinct
    endpoints. Select one of the two cross-pairings with
    equal probability. Reject a proposal if it would create:

        - a self edge,
        - a duplicate logical pair,
        - a forbidden/fixed-backbone pair.

    Every accepted switch preserves:
        - every node's nonbackbone degree,
        - the number of nonbackbone logical edges.

    The attempt budget is only a failure guard. It never
    silently reduces the requested accepted-swap count.
    """

    num_nodes = int(
        num_nodes
    )

    requested = int(
        successful_swaps
    )

    seed = int(
        seed
    )

    max_attempt_factor = int(
        max_attempt_factor
    )

    minimum_attempt_budget = int(
        minimum_attempt_budget
    )

    if requested < 0:
        raise ValueError(
            "successful_swaps must be >= 0."
        )

    if (
        max_attempt_factor < 1
        or
        minimum_attempt_budget < 1
    ):
        raise ValueError(
            "attempt-budget guards must be >= 1."
        )

    source = (
        validate_simple_undirected_pairs(
            source_pairs,
            num_nodes,
            "source_pairs",
        )
    )

    forbidden = (
        validate_simple_undirected_pairs(
            forbidden_pairs,
            num_nodes,
            "forbidden_pairs",
        )
    )

    if source & forbidden:
        raise ValueError(
            "source_pairs collide with forbidden_pairs."
        )

    degree0 = (
        nonbackbone_degree_vector(
            num_nodes,
            source,
        )
    )

    m = len(
        source
    )

    if requested == 0:

        return {
            "pairs":
                tuple(
                    sorted(
                        source
                    )
                ),

            "successful_swaps":
                0,

            "attempts":
                0,

            "rejections_same_edge":
                0,

            "rejections_incident_edges":
                0,

            "rejections_duplicate_or_forbidden":
                0,

            "seed":
                seed,

            "source_edge_count":
                m,

            "max_attempts":
                0,
        }

    if m < 2:
        raise RuntimeError(
            "At least two source edges are required for positive swaps."
        )

    rng = np.random.Generator(
        np.random.PCG64(
            seed
        )
    )

    edges = list(
        sorted(
            source
        )
    )

    edge_set = set(
        edges
    )

    max_attempts = max(
        minimum_attempt_budget,
        requested
        *
        max_attempt_factor,
    )

    successes = 0
    attempts = 0

    reject_same = 0
    reject_incident = 0
    reject_constraint = 0

    while (
        successes
        <
        requested
        and
        attempts
        <
        max_attempts
    ):

        attempts += 1

        idx1 = int(
            rng.integers(
                0,
                m,
            )
        )

        idx2 = int(
            rng.integers(
                0,
                m,
            )
        )

        if idx1 == idx2:

            reject_same += 1
            continue

        e1 = edges[
            idx1
        ]

        e2 = edges[
            idx2
        ]

        a, b = e1
        c, d = e2

        if len(
            {
                a,
                b,
                c,
                d,
            }
        ) != 4:

            reject_incident += 1
            continue

        if int(
            rng.integers(
                0,
                2,
            )
        ) == 0:

            p1 = canonical_pair(
                a,
                c,
            )

            p2 = canonical_pair(
                b,
                d,
            )

        else:

            p1 = canonical_pair(
                a,
                d,
            )

            p2 = canonical_pair(
                b,
                c,
            )

        remaining = (
            edge_set
            -
            {
                e1,
                e2,
            }
        )

        if (
            p1 == p2
            or
            p1 in remaining
            or
            p2 in remaining
            or
            p1 in forbidden
            or
            p2 in forbidden
        ):

            reject_constraint += 1
            continue

        edge_set.remove(
            e1
        )

        edge_set.remove(
            e2
        )

        edge_set.add(
            p1
        )

        edge_set.add(
            p2
        )

        edges[
            idx1
        ] = p1

        edges[
            idx2
        ] = p2

        successes += 1

    if successes != requested:
        raise RuntimeError(
            "Requested successful-swap count not reached "
            "without violating constraints: "
            f"requested={requested}, "
            f"successful={successes}, "
            f"attempts={attempts}, "
            f"max_attempts={max_attempts}."
        )

    if len(
        edge_set
    ) != m:
        raise RuntimeError(
            "Internal edge-count preservation failure."
        )

    if not np.array_equal(
        nonbackbone_degree_vector(
            num_nodes,
            edge_set,
        ),
        degree0,
    ):
        raise RuntimeError(
            "Internal degree-sequence preservation failure."
        )

    if edge_set & forbidden:
        raise RuntimeError(
            "Internal forbidden-edge collision failure."
        )

    return {
        "pairs":
            tuple(
                sorted(
                    edge_set
                )
            ),

        "successful_swaps":
            successes,

        "attempts":
            attempts,

        "rejections_same_edge":
            reject_same,

        "rejections_incident_edges":
            reject_incident,

        "rejections_duplicate_or_forbidden":
            reject_constraint,

        "seed":
            seed,

        "source_edge_count":
            m,

        "max_attempts":
            max_attempts,
    }


def jaccard_overlap(
    a,
    b,
):
    a = {
        canonical_pair(
            *p
        )
        for p in a
    }

    b = {
        canonical_pair(
            *p
        )
        for p in b
    }

    union = (
        a
        |
        b
    )

    if not union:
        return 1.0

    return float(
        len(
            a
            &
            b
        )
        /
        len(
            union
        )
    )


def serialize_random_control(
    num_nodes: int,
    backbone,
    randomized_nonbackbone,
):
    """
    Fixed backbone:
        backbone bit only.

    Randomized nonbackbone:
        random_control bit only.

    Physical G2 relation bits are NOT re-inferred or retained
    after randomization.

    edge_attr:
        [sequence separation, 0, 0]
    """

    num_nodes = int(
        num_nodes
    )

    backbone = (
        validate_simple_undirected_pairs(
            backbone,
            num_nodes,
            "backbone",
        )
    )

    randomized = (
        validate_simple_undirected_pairs(
            randomized_nonbackbone,
            num_nodes,
            "randomized_nonbackbone",
        )
    )

    if backbone != backbone_pairs(
        num_nodes
    ):
        raise ValueError(
            "backbone must equal exact d=1 sequence backbone."
        )

    if backbone & randomized:
        raise ValueError(
            "randomized_nonbackbone collides with backbone."
        )

    records = []

    for (
        i,
        j,
    ) in backbone:

        bits = np.zeros(
            6,
            dtype=np.uint8,
        )

        bits[
            EDGE_TYPE_INDEX[
                "backbone"
            ]
        ] = 1

        attrs = np.asarray(
            [
                float(
                    abs(
                        i
                        -
                        j
                    )
                ),
                0.0,
                0.0,
            ],
            dtype=np.float32,
        )

        records.extend(
            [
                (
                    i,
                    j,
                    bits.copy(),
                    attrs.copy(),
                ),
                (
                    j,
                    i,
                    bits.copy(),
                    attrs.copy(),
                ),
            ]
        )

    for (
        i,
        j,
    ) in randomized:

        bits = np.zeros(
            6,
            dtype=np.uint8,
        )

        bits[
            EDGE_TYPE_INDEX[
                "random_control"
            ]
        ] = 1

        attrs = np.asarray(
            [
                float(
                    abs(
                        i
                        -
                        j
                    )
                ),
                0.0,
                0.0,
            ],
            dtype=np.float32,
        )

        records.extend(
            [
                (
                    i,
                    j,
                    bits.copy(),
                    attrs.copy(),
                ),
                (
                    j,
                    i,
                    bits.copy(),
                    attrs.copy(),
                ),
            ]
        )

    records.sort(
        key=lambda x:
            (
                x[
                    0
                ],
                x[
                    1
                ],
            )
    )

    E = len(
        records
    )

    edge_index = np.empty(
        (
            2,
            E,
        ),
        dtype=np.int64,
    )

    edge_type = np.empty(
        (
            E,
            6,
        ),
        dtype=np.uint8,
    )

    edge_attr = np.empty(
        (
            E,
            3,
        ),
        dtype=np.float32,
    )

    for (
        k,
        (
            src,
            dst,
            bits,
            attrs,
        ),
    ) in enumerate(
        records
    ):

        edge_index[
            :,
            k,
        ] = (
            src,
            dst,
        )

        edge_type[
            k
        ] = bits

        edge_attr[
            k
        ] = attrs

    return (
        edge_index,
        edge_type,
        edge_attr,
    )


def validate_random_control_payload(
    num_nodes: int,
    edge_index,
    edge_type,
    edge_attr,
    expected_backbone,
    expected_randomized_nonbackbone,
):
    num_nodes = int(
        num_nodes
    )

    edge_index = np.asarray(
        edge_index
    )

    edge_type = np.asarray(
        edge_type
    )

    edge_attr = np.asarray(
        edge_attr
    )

    E = (
        edge_index.shape[
            1
        ]
        if edge_index.ndim == 2
        else
        -1
    )

    if (
        edge_index.dtype != np.int64
        or
        edge_index.shape
        !=
        (
            2,
            E,
        )
    ):
        raise ValueError(
            "edge_index contract failure."
        )

    if (
        edge_type.dtype != np.uint8
        or
        edge_type.shape
        !=
        (
            E,
            6,
        )
    ):
        raise ValueError(
            "edge_type contract failure."
        )

    if (
        edge_attr.dtype != np.float32
        or
        edge_attr.shape
        !=
        (
            E,
            3,
        )
    ):
        raise ValueError(
            "edge_attr contract failure."
        )

    if not np.all(
        np.isin(
            edge_type,
            [
                0,
                1,
            ],
        )
    ):
        raise ValueError(
            "edge_type must be binary."
        )

    if (
        E
        and
        np.any(
            edge_index[
                0
            ]
            ==
            edge_index[
                1
            ]
        )
    ):
        raise ValueError(
            "self-loop detected."
        )

    if (
        E
        and
        (
            np.any(
                edge_index
                <
                0
            )
            or
            np.any(
                edge_index
                >=
                num_nodes
            )
        )
    ):
        raise ValueError(
            "edge endpoint outside node range."
        )

    ordered = [
        (
            int(
                edge_index[
                    0,
                    k,
                ]
            ),
            int(
                edge_index[
                    1,
                    k,
                ]
            ),
        )
        for k in range(
            E
        )
    ]

    if ordered != sorted(
        ordered
    ):
        raise ValueError(
            "edge_index not sorted."
        )

    if len(
        ordered
    ) != len(
        set(
            ordered
        )
    ):
        raise ValueError(
            "duplicate ordered edge detected."
        )

    lookup = {
        ordered[
            k
        ]:
            (
                edge_type[
                    k
                ],
                edge_attr[
                    k
                ],
            )
        for k in range(
            E
        )
    }

    observed_backbone = set()
    observed_random = set()

    for (
        i,
        j,
    ), (
        bits,
        attrs,
    ) in lookup.items():

        reverse = (
            j,
            i,
        )

        if reverse not in lookup:
            raise ValueError(
                f"missing reverse edge {(i, j)}."
            )

        (
            reverse_bits,
            reverse_attrs,
        ) = lookup[
            reverse
        ]

        if (
            not np.array_equal(
                bits,
                reverse_bits,
            )
            or
            not np.array_equal(
                attrs,
                reverse_attrs,
            )
        ):
            raise ValueError(
                f"reverse payload mismatch {(i, j)}."
            )

        if int(
            bits.sum()
        ) != 1:
            raise ValueError(
                "random-control edges must have exactly one active relation bit."
            )

        if (
            float(
                attrs[
                    0
                ]
            )
            !=
            float(
                abs(
                    i
                    -
                    j
                )
            )
            or
            float(
                attrs[
                    1
                ]
            )
            !=
            0.0
            or
            float(
                attrs[
                    2
                ]
            )
            !=
            0.0
        ):
            raise ValueError(
                "random-control edge_attr contract failure."
            )

        pair = canonical_pair(
            i,
            j,
        )

        if int(
            bits[
                EDGE_TYPE_INDEX[
                    "backbone"
                ]
            ]
        ) == 1:

            observed_backbone.add(
                pair
            )

        elif int(
            bits[
                EDGE_TYPE_INDEX[
                    "random_control"
                ]
            ]
        ) == 1:

            observed_random.add(
                pair
            )

        else:

            raise ValueError(
                "random-control payload contains a physical relation bit."
            )

    expected_backbone = (
        validate_simple_undirected_pairs(
            expected_backbone,
            num_nodes,
            "expected_backbone",
        )
    )

    expected_random = (
        validate_simple_undirected_pairs(
            expected_randomized_nonbackbone,
            num_nodes,
            "expected_randomized_nonbackbone",
        )
    )

    if observed_backbone != expected_backbone:
        raise ValueError(
            "serialized backbone differs from expected."
        )

    if observed_random != expected_random:
        raise ValueError(
            "serialized random relation differs from expected."
        )

    if observed_backbone & observed_random:
        raise ValueError(
            "serialized random relation collides with backbone."
        )

    return True
