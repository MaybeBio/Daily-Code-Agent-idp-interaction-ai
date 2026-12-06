#!/usr/bin/env python3
"""
Prediction Block — Sequence Extraction
=======================================
Splits a multi-FASTA into individual sequence files for per-protein
prediction tool execution. Generates a manifest mapping sequence IDs
to file paths, species names, and taxonomic metadata (parsed from headers).
"""

import logging
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def parse_taxon_from_header(description: str) -> dict:
    """Extract taxonomic information from EggNOG-style FASTA headers.

    Handles common formats:
    - >ENSP00000001234.Homo_sapiens ...
    - >sp|Q92841|FXR1_HUMAN Fragile X ...
    - >tr|A0A1234|A0A1234_DANRE ...
    - >ENSMUSP00000001234 [Mus musculus]
    """
    info = {"species": "unknown", "taxon_group": "unknown"}

    # Try bracketed species: [Genus species]
    bracket_match = re.search(r"\[([A-Z][a-z]+ [a-z]+)", description)
    if bracket_match:
        info["species"] = bracket_match.group(1)
        return info

    # Try UniProt-style: _HUMAN, _MOUSE, _DANRE, etc.
    uniprot_match = re.search(r"_([A-Z]{3,5})\b", description)
    if uniprot_match:
        info["species"] = uniprot_match.group(1)
        return info

    # Try EggNOG-style: dotted species name
    dot_match = re.search(r"\.([A-Z][a-z]+_[a-z]+)", description)
    if dot_match:
        info["species"] = dot_match.group(1).replace("_", " ")
        return info

    return info


def sanitize_filename(seq_id: str) -> str:
    """Create filesystem-safe filename from sequence ID."""
    safe = re.sub(r"[^\w\-.]", "_", seq_id)
    return safe[:100]  # truncate very long IDs


def main():
    input_fasta = snakemake.input.fasta
    output_dir = Path(snakemake.output.seq_dir)
    output_manifest = snakemake.output.manifest

    output_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []

    for record in SeqIO.parse(input_fasta, "fasta"):
        seq_str = str(record.seq).replace("-", "").replace(".", "")
        safe_name = sanitize_filename(record.id)
        out_path = output_dir / f"{safe_name}.fasta"

        # Write individual FASTA
        with open(out_path, "w") as f:
            f.write(f">{record.id} {record.description}\n")
            # Wrap at 80 characters
            for i in range(0, len(seq_str), 80):
                f.write(seq_str[i : i + 80] + "\n")

        # Parse taxonomy
        taxon_info = parse_taxon_from_header(record.description)

        manifest_rows.append(
            {
                "seq_id": record.id,
                "description": record.description,
                "file_path": str(out_path),
                "length": len(seq_str),
                "species": taxon_info["species"],
            }
        )

    df = pd.DataFrame(manifest_rows)
    df.to_csv(output_manifest, sep="\t", index=False)
    logger.info(f"Extracted {len(manifest_rows)} sequences to {output_dir}")


if __name__ == "__main__":
    main()
