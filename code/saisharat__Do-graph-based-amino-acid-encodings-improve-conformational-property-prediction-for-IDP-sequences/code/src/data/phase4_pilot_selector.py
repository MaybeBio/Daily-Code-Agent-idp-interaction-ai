from __future__ import annotations

ALLOWED_INPUT_FIELDS = (
    "sequence_index",
    "sequence_sha256",
    "sequence",
    "length",
)

LENGTH_REGIONS = (
    ("30_to_49", 30, 49),
    ("50_to_79", 50, 79),
    ("80_to_119", 80, 119),
    ("120_to_159", 120, 159),
    ("160_to_200", 160, 200),
)

DEFAULT_MINIMUM_UNIQUE_SEQUENCES = 12


def length_region(length: int) -> str:

    length = int(
        length
    )

    for name, lo, hi in LENGTH_REGIONS:

        if (
            lo
            <=
            length
            <=
            hi
        ):
            return name

    raise ValueError(
        f"Length {length} is outside the frozen 30..200 pilot regions."
    )


def select_pilot(
    rows,
    minimum_unique_sequences: int = DEFAULT_MINIMUM_UNIQUE_SEQUENCES,
):

    # Exact persisted form of the already-executed Cell-9 rule.

    minimum_unique_sequences = int(
        minimum_unique_sequences
    )

    if minimum_unique_sequences < 1:
        raise ValueError(
            "minimum_unique_sequences must be >= 1."
        )

    normalized = []

    for raw in rows:

        if (
            set(
                raw.keys()
            )
            !=
            set(
                ALLOWED_INPUT_FIELDS
            )
        ):
            raise ValueError(
                "Pilot selector received fields outside the frozen "
                "identity/sequence/length input surface."
            )

        sequence_index = int(
            raw[
                "sequence_index"
            ]
        )

        sequence_sha256 = str(
            raw[
                "sequence_sha256"
            ]
        )

        sequence = str(
            raw[
                "sequence"
            ]
        )

        length = int(
            raw[
                "length"
            ]
        )

        if (
            len(
                sequence
            )
            !=
            length
        ):
            raise ValueError(
                f"Stored length differs from sequence length at index "
                f"{sequence_index}."
            )

        normalized.append(
            {
                "sequence_index":
                    sequence_index,

                "sequence_sha256":
                    sequence_sha256,

                "sequence":
                    sequence,

                "length":
                    length,

                "length_region":
                    length_region(
                        length
                    ),
            }
        )

    if not normalized:
        raise ValueError(
            "No candidate sequences supplied."
        )

    if (
        len(
            {
                row[
                    "sequence_index"
                ]
                for row in normalized
            }
        )
        !=
        len(
            normalized
        )
    ):
        raise ValueError(
            "sequence_index is not unique."
        )

    if (
        len(
            {
                row[
                    "sequence_sha256"
                ]
                for row in normalized
            }
        )
        !=
        len(
            normalized
        )
    ):
        raise ValueError(
            "sequence_sha256 is not unique."
        )

    queues = {}

    for region_name, _, _ in LENGTH_REGIONS:

        queue = [
            row
            for row in normalized
            if row[
                "length_region"
            ]
            ==
            region_name
        ]

        queue.sort(
            key=lambda row:
                (
                    row[
                        "sequence_sha256"
                    ],
                    row[
                        "sequence_index"
                    ],
                )
        )

        if not queue:
            raise ValueError(
                f"No sequence available in frozen region {region_name}."
            )

        queues[
            region_name
        ] = queue

    positions = {
        region_name:
            0
        for region_name, _, _
        in LENGTH_REGIONS
    }

    selected = []

    while (
        len(
            selected
        )
        <
        minimum_unique_sequences
    ):

        progress = False

        for region_name, _, _ in LENGTH_REGIONS:

            if (
                len(
                    selected
                )
                >=
                minimum_unique_sequences
            ):
                break

            position = positions[
                region_name
            ]

            queue = queues[
                region_name
            ]

            if (
                position
                <
                len(
                    queue
                )
            ):

                selected.append(
                    queue[
                        position
                    ]
                )

                positions[
                    region_name
                ] += 1

                progress = True

        if not progress:
            raise RuntimeError(
                "Frozen pilot minimum cannot be satisfied."
            )

    output = []

    for rank, row in enumerate(
        selected,
        start=1,
    ):

        output.append(
            {
                "pilot_rank":
                    int(
                        rank
                    ),

                "length_region":
                    str(
                        row[
                            "length_region"
                        ]
                    ),

                "sequence_index":
                    int(
                        row[
                            "sequence_index"
                        ]
                    ),

                "sequence_sha256":
                    str(
                        row[
                            "sequence_sha256"
                        ]
                    ),

                "sequence":
                    str(
                        row[
                            "sequence"
                        ]
                    ),

                "length":
                    int(
                        row[
                            "length"
                        ]
                    ),
            }
        )

    return output
