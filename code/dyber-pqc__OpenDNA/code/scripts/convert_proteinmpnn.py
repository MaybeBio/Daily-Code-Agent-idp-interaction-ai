"""Convert a ProteinMPNN checkpoint to safetensors, with its provenance.

The reference ships its weights as a PyTorch pickle, which this project will
not load at run time: unpickling executes code in the file, so a `.pt` is a
program and not a document. Converting once, here, keeps that cost in a script
somebody runs deliberately rather than in the binary everyone runs.

The weights are not redistributed by OpenDNA. Fetch them from
https://github.com/dauparas/ProteinMPNN (MIT) and point this at one:

    python scripts/convert_proteinmpnn.py \
        --weights /path/to/v_48_020.pt \
        --out ~/.opendna/design

It writes three things beside each other: the tensors as safetensors, a
`provenance.json` recording what they came from, and a `tensors.json` listing
every tensor's name and shape. The last is the architecture with the numbers
taken out, which is why a copy of it is committed to
`crates/opendna-design/tests/data` -- it lets the Rust loader's idea of the
checkpoint be checked against the real one without shipping anybody's weights.

The source digest is checked rather than recorded. A converter that accepts
whatever it is given produces a file whose provenance is a guess.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import torch
from safetensors.torch import save_file

# The checkpoints this script knows, by SHA-256. The trailing number of each
# name is the backbone noise it was trained with, in angstrom.
KNOWN = {
    "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd": "v_48_020.pt",
}

# What a `.pt` from the reference repository holds at its top level.
EXPECTED_KEYS = {"num_edges", "noise_level", "model_state_dict"}


def digest(path: Path) -> str:
    reader = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            reader.update(block)
    return reader.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weights", type=Path, required=True, help="a vanilla_model_weights/*.pt")
    parser.add_argument("--out", type=Path, required=True, help="directory to write into")
    parser.add_argument(
        "--allow-unknown",
        action="store_true",
        help="convert a checkpoint whose digest is not in this script's table. The output's "
        "provenance then records a file nobody else can identify, so it is off by default.",
    )
    args = parser.parse_args()

    if not args.weights.is_file():
        sys.exit(f"no such file: {args.weights}")

    found = digest(args.weights)
    name = KNOWN.get(found)
    if name is None:
        if not args.allow_unknown:
            sys.exit(
                f"{args.weights} has SHA-256 {found}, which is not a checkpoint this script "
                f"knows. Known: {', '.join(sorted(KNOWN.values()))}. Pass --allow-unknown to "
                f"convert it anyway, but then nothing downstream can say what the weights are."
            )
        name = args.weights.name
        print(f"warning: {name} is not a known checkpoint; converting on request", file=sys.stderr)

    # weights_only=True so reading the file cannot execute what is in it. The
    # whole point of converting is to stop doing this more than once.
    checkpoint = torch.load(args.weights, map_location="cpu", weights_only=True)

    missing = EXPECTED_KEYS - set(checkpoint)
    if missing:
        sys.exit(
            f"{args.weights} is missing {', '.join(sorted(missing))}, so it is not shaped like a "
            f"ProteinMPNN checkpoint from the reference repository"
        )

    state = checkpoint["model_state_dict"]
    # Contiguous and detached: safetensors stores a flat buffer, and a view
    # into a larger tensor would either fail to save or save the wrong bytes.
    tensors = {key: value.detach().contiguous() for key, value in state.items()}
    parameters = sum(tensor.numel() for tensor in tensors.values())

    args.out.mkdir(parents=True, exist_ok=True)
    stem = Path(name).stem
    weights_path = args.out / f"{stem}.safetensors"
    save_file(tensors, weights_path, metadata={"format": "pt", "source": name})

    manifest = {
        "source": name,
        "k_neighbors": int(checkpoint["num_edges"]),
        "noise_level": float(checkpoint["noise_level"]),
        "parameters": parameters,
        "tensors": {key: list(value.shape) for key, value in sorted(tensors.items())},
    }
    (args.out / "tensors.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    (args.out / "provenance.json").write_text(
        json.dumps(
            {
                "source": name,
                "source_sha256": found,
                "converted_sha256": digest(weights_path),
                "upstream": "https://github.com/dauparas/ProteinMPNN",
                "licence": "MIT",
                "k_neighbors": manifest["k_neighbors"],
                "noise_level": manifest["noise_level"],
                "parameters": parameters,
                "note": (
                    "Converted from a PyTorch pickle by scripts/convert_proteinmpnn.py. The "
                    "weights are not redistributed by OpenDNA; this records which published "
                    "file they came from."
                ),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )

    print(f"Wrote {weights_path}")
    print(f"  {len(tensors)} tensors, {parameters:,} parameters")
    print(f"  k = {manifest['k_neighbors']}, trained with {manifest['noise_level']} A noise")


if __name__ == "__main__":
    main()
