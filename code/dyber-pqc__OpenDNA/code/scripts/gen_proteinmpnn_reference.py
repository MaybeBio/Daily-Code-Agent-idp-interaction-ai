"""Generate ProteinMPNN reference activations for validating the Rust port.

The Rust implementation in `crates/opendna-design` is checked against the
reference PyTorch implementation, the same way `opendna-ml`'s ESM-2 port is
checked by `gen_esm2_reference.py`. This script is run once and its output is
committed to `crates/opendna-design/tests/data`, so the tests need no Python
and run anywhere the repository is checked out, CI included.

It needs three things it will not download for you, because each one is
somebody else's file and its provenance is the point:

  1. `protein_mpnn_utils.py` from https://github.com/dauparas/ProteinMPNN
     (MIT). Pinned below by SHA-256.
  2. A weight file from that repository's `vanilla_model_weights/`, also
     pinned below.
  3. `pip install torch numpy`.

    python scripts/gen_proteinmpnn_reference.py \
        --reference /path/to/protein_mpnn_utils.py \
        --weights /path/to/v_48_020.pt \
        --out crates/opendna-design/tests/data

Re-run it only when the fixtures or the reference model change. A different
weight file is a different model: the digests below are checked, not advisory,
because a reference generated from weights nobody can identify would pin the
Rust port to a number with no provenance.

**Determinism.** `augment_eps` is forced to zero. The published default adds
Gaussian noise to the input coordinates on every forward pass, which is right
for training robustness and useless for a fixture. The decoding order is fixed
to the identity permutation and passed in explicitly, so `forward` is fully
teacher-forced and the log-probabilities are a function of the inputs alone.
Everything here is therefore reproducible to floating-point tolerance, and the
test asserts exactly that rather than a sampled sequence.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import torch

# The reference implementation and weights this fixture was generated from.
# Checked, not advisory: see the module docstring.
REFERENCE_SHA = "74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b"
WEIGHTS_SHA = "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd"
WEIGHTS_NAME = "v_48_020.pt"

# ProteinMPNN's alphabet, in the order its output layer uses. Index 20 is the
# unknown residue 'X'.
ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"

# The backbone atoms the model reads, in the order it expects them.
BACKBONE = ("N", "CA", "C", "O")

# The 25 ordered atom pairs whose distances become edge features, in the
# reference's own order. Mirrors ATOM_PAIRS in crates/opendna-design/src/lib.rs;
# both directions of every mixed pair are present, because a pair's distance is
# gathered against the FIRST atom's neighbour list and neighbours are not
# symmetric. Read as an unordered set this halves to 15.
PAIRS = (
    ("Ca", "Ca"), ("N", "N"), ("C", "C"), ("O", "O"), ("Cb", "Cb"),
    ("Ca", "N"), ("Ca", "C"), ("Ca", "O"), ("Ca", "Cb"),
    ("N", "C"), ("N", "O"), ("N", "Cb"), ("Cb", "C"), ("Cb", "O"), ("O", "C"),
    ("N", "Ca"), ("C", "Ca"), ("O", "Ca"), ("Cb", "Ca"),
    ("C", "N"), ("O", "N"), ("Cb", "N"), ("C", "Cb"), ("O", "Cb"), ("C", "O"),
)

# How far apart two residues can be in sequence before the model stops counting.
MAX_RELATIVE_OFFSET = 32


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_reference(path: Path):
    """Import `protein_mpnn_utils.py` from an explicit path."""
    spec = importlib.util.spec_from_file_location("protein_mpnn_utils", path)
    if spec is None or spec.loader is None:
        sys.exit(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["protein_mpnn_utils"] = module
    spec.loader.exec_module(module)
    return module


def read_backbone(pdb: Path) -> tuple[str, np.ndarray]:
    """Read one chain's sequence and backbone coordinates from a PDB file.

    Written here rather than taken from the reference's own parser so that the
    fixture's inputs are read the same way whatever that parser does next, and
    so the Rust side has one unambiguous thing to reproduce. Only the first
    chain is read, only ATOM records, and only the first altloc.

    A residue missing any backbone atom is dropped rather than filled in: the
    model takes four coordinates per residue, and inventing one would put a
    made-up number into a reference other code is checked against.
    """
    three_to_one = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }
    residues: dict[tuple[int, str], dict[str, tuple[float, float, float]]] = {}
    order: list[tuple[int, str]] = []
    chain_wanted = None
    for line in pdb.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM"):
            continue
        altloc = line[16]
        if altloc not in (" ", "A"):
            continue
        chain = line[21]
        if chain_wanted is None:
            chain_wanted = chain
        if chain != chain_wanted:
            continue
        name = line[12:16].strip()
        if name not in BACKBONE:
            continue
        key = (int(line[22:26]), line[26])
        if key not in residues:
            residues[key] = {}
            order.append(key)
            residues[key]["_name"] = line[17:20].strip()  # type: ignore[assignment]
        residues[key][name] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))

    sequence, coords = [], []
    for key in order:
        found = residues[key]
        if not all(atom in found for atom in BACKBONE):
            continue
        name = found["_name"]
        if name not in three_to_one:
            continue
        sequence.append(three_to_one[name])
        coords.append([found[atom] for atom in BACKBONE])
    return "".join(sequence), np.asarray(coords, dtype=np.float32)


def probe_edges(length: int, neighbours: int) -> list[tuple[int, int]]:
    """Which edges to dump in full.

    The first residue's self-edge and nearest other, something from the middle,
    and the last residue, so the set spans the chain rather than clustering at
    the start where an indexing error is least likely to show.
    """
    return [
        (0, 0),
        (0, 1),
        (length // 2, min(3, neighbours - 1)),
        (length - 1, 0),
        (length - 1, min(neighbours - 1, length - 1)),
    ]


def summarise(name: str, tensor: torch.Tensor) -> dict:
    """A tensor's shape and enough of its contents to pin it.

    The intermediates are far too large to commit -- the edge features alone
    are 46 x 48 x 416 floats -- so each one is recorded as its shape, its mean
    and standard deviation, and the first few values along its last axis. That
    is enough to catch a transposed tensor, a wrong RBF width or an off-by-one
    in the neighbour list, which are the ways this port can go wrong and still
    produce plausible numbers. The output log-probabilities are committed in
    full, because they are what the model is for.
    """
    flat = tensor.detach().reshape(-1).to(torch.float64)
    first = tensor.detach().reshape(-1)[:8].to(torch.float32)
    return {
        "shape": list(tensor.shape),
        "mean": float(flat.mean()),
        "std": float(flat.std(unbiased=False)),
        "first8": [round(float(v), 6) for v in first],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True, help="protein_mpnn_utils.py")
    parser.add_argument("--weights", type=Path, required=True, help=f"{WEIGHTS_NAME}")
    parser.add_argument("--out", type=Path, required=True, help="output directory")
    parser.add_argument(
        "--structures",
        type=Path,
        nargs="+",
        required=True,
        help="PDB files to use as fixtures",
    )
    args = parser.parse_args()

    for path, expected, what in (
        (args.reference, REFERENCE_SHA, "reference implementation"),
        (args.weights, WEIGHTS_SHA, "weight file"),
    ):
        actual = digest(path)
        if actual != expected:
            sys.exit(
                f"the {what} at {path} has SHA-256 {actual}, but this script was written "
                f"against {expected}. Either point it at the pinned file, or update the digest "
                f"here and regenerate -- but then the Rust port is being checked against a "
                f"different model, which is a decision to make deliberately."
            )

    reference = load_reference(args.reference)
    checkpoint = torch.load(args.weights, map_location="cpu", weights_only=True)
    k_neighbors = int(checkpoint["num_edges"])

    model = reference.ProteinMPNN(
        num_letters=21,
        node_features=128,
        edge_features=128,
        hidden_dim=128,
        num_encoder_layers=3,
        num_decoder_layers=3,
        vocab=21,
        k_neighbors=k_neighbors,
        # Zero, not the published 0.05: see the module docstring.
        augment_eps=0.0,
    )
    model.load_state_dict(checkpoint["model_state_dict"])
    model.eval()

    fixtures = []
    encoder_nodes = []
    for pdb in args.structures:
        sequence, backbone = read_backbone(pdb)
        length = len(sequence)
        if length == 0:
            sys.exit(f"{pdb} yielded no complete backbone residues")

        coords = torch.from_numpy(backbone).unsqueeze(0)
        indices = torch.tensor(
            [[ALPHABET.index(c) if c in ALPHABET else 20 for c in sequence]], dtype=torch.long
        )
        mask = torch.ones(1, length)
        chain_mask = torch.ones(1, length)
        residue_idx = torch.arange(length, dtype=torch.long).unsqueeze(0)
        chain_encoding = torch.ones(1, length, dtype=torch.long)
        # Identity order, passed explicitly, so nothing is sampled.
        decoding_order = torch.arange(length, dtype=torch.long).unsqueeze(0)

        captured: dict[str, torch.Tensor] = {}
        with torch.no_grad():
            edges, edge_index = model.features(coords, mask, residue_idx, chain_encoding)
            captured["features.E"] = edges
            captured["features.E_idx"] = edge_index.to(torch.float32)
            captured["W_e"] = model.W_e(edges)

            # The raw edge block, before the embedding layer touches it.
            #
            # `features.E` above is post-embedding and post-normalisation, so
            # reproducing it needs the weights, which are not redistributed.
            # The radial basis and the relative offsets use no parameters at
            # all, so dumping them here is what lets the Rust featurisation be
            # checked by someone who has only this repository.
            features = model.features
            atoms = {
                "N": coords[:, :, 0, :],
                "Ca": coords[:, :, 1, :],
                "C": coords[:, :, 2, :],
                "O": coords[:, :, 3, :],
            }
            span = atoms["Ca"] - atoms["N"]
            onward = atoms["C"] - atoms["Ca"]
            atoms["Cb"] = (
                -0.58273431 * torch.cross(span, onward, dim=-1)
                + 0.56802827 * span
                - 0.54067466 * onward
                + atoms["Ca"]
            )

            # The first block comes from _dist rather than _get_rbf, which is
            # how the reference writes it; the two agree, and using its own
            # call keeps this a reading of the reference and not a reading of
            # my understanding of it.
            ca_neighbours, _ = features._dist(atoms["Ca"], mask)
            blocks = [features._rbf(ca_neighbours)]
            for first, second in PAIRS[1:]:
                blocks.append(features._get_rbf(atoms[first], atoms[second], edge_index))
            rbf_all = torch.cat(tuple(blocks), dim=-1)
            captured["features.RBF_all"] = rbf_all

            # The clamped relative sequence offset per edge, which is the index
            # the positional embedding looks up. Integers, so they are dumped
            # whole: this is where an off-by-one in the clamp would hide.
            raw_offset = residue_idx[:, :, None] - residue_idx[:, None, :]
            gathered = reference.gather_edges(raw_offset[:, :, :, None], edge_index)[:, :, :, 0]
            clamped = torch.clip(gathered + MAX_RELATIVE_OFFSET, 0, 2 * MAX_RELATIVE_OFFSET)

            # The encoder's output, re-running its loop so the intermediate is
            # in hand. `forward` returns only log-probabilities, and a port
            # debugged against nothing but the final number is a port debugged
            # by bisection over six layers.
            #
            # Note where the node features start: zeros. Every node begins
            # knowing nothing, and all of it arrives over edges. A port that
            # seeds them from anything else -- a sequence embedding, say --
            # produces plausible output and the wrong model.
            node = torch.zeros(
                (edges.shape[0], edges.shape[1], edges.shape[-1]), device=edges.device
            )
            edge = model.W_e(edges)
            attend = reference.gather_nodes(mask.unsqueeze(-1), edge_index).squeeze(-1)
            attend = mask.unsqueeze(-1) * attend
            for encoder in model.encoder_layers:
                node, edge = encoder(node, edge, edge_index, mask, attend)
            captured["encoder.h_V"] = node
            captured["encoder.h_E"] = edge

            log_probs = model(
                coords,
                indices,
                mask,
                chain_mask,
                residue_idx,
                chain_encoding,
                None,
                use_input_decoding_order=True,
                decoding_order=decoding_order,
            )

        probs = log_probs[0].numpy().astype(np.float32)
        encoder_nodes.append(captured["encoder.h_V"][0])
        fixtures.append(
            {
                "name": pdb.stem,
                "length": length,
                "sequence": sequence,
                # Committed so the Rust side reads the same coordinates rather
                # than reimplementing this parser and diverging silently.
                "backbone": [[[round(float(v), 4) for v in atom] for atom in res] for res in backbone],
                "neighbours": edge_index[0].numpy().astype(np.int32).tolist(),
                "offsets": clamped[0].numpy().astype(np.int32).tolist(),
                "rbf": {
                    "mean": float(rbf_all.to(torch.float64).mean()),
                    "std": float(rbf_all.to(torch.float64).std(unbiased=False)),
                    # Whole 400-wide vectors at a few edges, which pin every
                    # one of the 25 pair blocks and all 16 channels at those
                    # positions; the mean and standard deviation above catch a
                    # systematic error anywhere else.
                    "probes": [
                        {
                            "residue": i,
                            "neighbour_slot": k,
                            "values": [round(float(v), 6) for v in rbf_all[0, i, k]],
                        }
                        for i, k in probe_edges(length, int(edge_index.shape[-1]))
                    ],
                },
                "intermediates": {k: summarise(k, v) for k, v in captured.items()},
                "log_probs": [[round(float(v), 6) for v in row] for row in probs],
                "argmax": "".join(ALPHABET[int(i)] for i in probs.argmax(axis=1)),
                "encoder_h_V_file": f"{pdb.stem}_encoder_h_V.f32",
            }
        )

    args.out.mkdir(parents=True, exist_ok=True)
    for fixture, node in zip(fixtures, encoder_nodes):
        # Raw little-endian f32, as the ESM-2 fixtures do it: 128 floats per
        # residue is 39 KB for these two structures, where the same numbers as
        # rounded JSON would be five times that and less exact.
        (args.out / f"{fixture['name']}_encoder_h_V.f32").write_bytes(
            node.numpy().astype("<f4").tobytes()
        )
    document = {
        "generated_by": "scripts/gen_proteinmpnn_reference.py",
        "reference_sha256": REFERENCE_SHA,
        "weights": WEIGHTS_NAME,
        "weights_sha256": WEIGHTS_SHA,
        "licence": "MIT (dauparas/ProteinMPNN)",
        "alphabet": ALPHABET,
        "backbone_atoms": list(BACKBONE),
        "k_neighbors": k_neighbors,
        "augment_eps": 0.0,
        "decoding_order": "identity",
        "note": (
            "Teacher-forced forward with a fixed decoding order and no coordinate noise, so "
            "log_probs is a function of the backbone and sequence alone. Intermediates are "
            "summarised rather than stored whole; log_probs is complete."
        ),
        "fixtures": fixtures,
    }
    path = args.out / "proteinmpnn_reference.json"
    path.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {path}")
    for fixture in fixtures:
        print(f"  {fixture['name']:8} {fixture['length']:>4} residues  argmax={fixture['argmax'][:40]}")


if __name__ == "__main__":
    main()
