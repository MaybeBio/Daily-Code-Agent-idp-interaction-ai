#!/usr/bin/env python3
"""Annotation Block — Fetch AlphaFold2 pLDDT scores as structural confidence proxy.

Low pLDDT (<50) → predicted disorder, high (>70) → confident structure.
Mapping onto APRs distinguishes structured aggregation cores from
disordered aggregation-prone regions (LLPS vs amyloid boundary)."""

import logging
import re
import time
import pandas as pd
import requests

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

AF_API = "https://alphafold.ebi.ac.uk/api/prediction"


def extract_accession(seq_id: str, description: str) -> str | None:
    match = re.search(r"[st][pr]\|([A-Z0-9]+)\|", f"{seq_id} {description}")
    if match:
        return match.group(1)
    match = re.match(r"^([A-Z][0-9][A-Z0-9]{3}[0-9](?:[A-Z0-9]{4})?)$", seq_id)
    return match.group(1) if match else None


def fetch_plddt(accession: str) -> list[dict]:
    """Fetch per-residue pLDDT from AlphaFold DB via CIF/PDB endpoint."""
    try:
        # Get prediction metadata
        resp = requests.get(f"{AF_API}/{accession}", timeout=30)
        if resp.status_code != 200:
            return []
        data = resp.json()
        if not data:
            return []

        entry = data[0] if isinstance(data, list) else data
        cif_url = entry.get("cifUrl", "")
        if not cif_url:
            return []

        # Fetch CIF and extract pLDDT from B-factor column
        cif_resp = requests.get(cif_url, timeout=60)
        if cif_resp.status_code != 200:
            return []

        rows = []
        for line in cif_resp.text.split("\n"):
            if line.startswith("ATOM") or (line.startswith("HETATM")):
                parts = line.split()
                if len(parts) >= 15 and parts[2] == "CA":
                    try:
                        pos = int(parts[8])
                        residue = parts[5]
                        plddt = float(parts[14])
                        rows.append({
                            "position": pos,
                            "residue": residue,
                            "plddt": plddt,
                        })
                    except (ValueError, IndexError):
                        continue
        return rows
    except Exception as e:
        logger.warning(f"AlphaFold fetch failed for {accession}: {e}")
        return []


def main():
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")
    all_rows = []

    for _, seq_info in manifest.iterrows():
        seq_id = seq_info["seq_id"]
        acc = extract_accession(seq_id, seq_info.get("description", ""))
        if acc is None:
            continue

        plddt_data = fetch_plddt(acc)
        for r in plddt_data:
            r["seq_id"] = seq_id
            r["accession"] = acc
            all_rows.append(r)
        time.sleep(0.5)

    df = pd.DataFrame(all_rows) if all_rows else pd.DataFrame(
        columns=["seq_id", "accession", "position", "residue", "plddt"]
    )
    df.to_csv(snakemake.output.plddt, sep="\t", index=False)
    logger.info(f"AlphaFold pLDDT: {len(all_rows)} residues from {manifest['seq_id'].nunique()} sequences")


if __name__ == "__main__":
    main()
