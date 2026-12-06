#!/usr/bin/env python3
"""Annotation Block — Fetch curated disorder annotations from MobiDB and DisProt APIs."""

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

MOBIDB_API = "https://mobidb.bio.unipd.it/api/download"
DISPROT_API = "https://disprot.org/api"


def extract_accession(seq_id: str, description: str) -> str | None:
    match = re.search(r"[st][pr]\|([A-Z0-9]+)\|", f"{seq_id} {description}")
    if match:
        return match.group(1)
    match = re.match(r"^([A-Z][0-9][A-Z0-9]{3}[0-9](?:[A-Z0-9]{4})?)$", seq_id)
    return match.group(1) if match else None


def fetch_mobidb(accession: str) -> list[dict]:
    """Fetch disorder regions from MobiDB."""
    try:
        resp = requests.get(f"{MOBIDB_API}?acc={accession}&format=json", timeout=30)
        if resp.status_code != 200:
            return []
        data = resp.json()
        regions = []
        for entry in data if isinstance(data, list) else [data]:
            for region in entry.get("mobidb_consensus", {}).get("disorder", {}).get("regions", []):
                if len(region) >= 2:
                    regions.append({"start": region[0], "end": region[1], "source": "mobidb"})
        return regions
    except Exception as e:
        logger.warning(f"MobiDB failed for {accession}: {e}")
        return []


def fetch_disprot(accession: str) -> list[dict]:
    """Fetch disorder regions from DisProt."""
    try:
        resp = requests.get(f"{DISPROT_API}/{accession}", timeout=30)
        if resp.status_code != 200:
            return []
        data = resp.json()
        regions = []
        for region in data.get("disprot_consensus", {}).get("structural_state", []):
            if region.get("type") == "disorder":
                regions.append({
                    "start": region.get("start", 0),
                    "end": region.get("end", 0),
                    "source": "disprot",
                })
        return regions
    except Exception as e:
        logger.warning(f"DisProt failed for {accession}: {e}")
        return []


def main():
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")
    rows = []

    for _, seq_info in manifest.iterrows():
        seq_id = seq_info["seq_id"]
        acc = extract_accession(seq_id, seq_info.get("description", ""))
        if acc is None:
            continue

        for fetcher in [fetch_mobidb, fetch_disprot]:
            regions = fetcher(acc)
            for r in regions:
                rows.append({"seq_id": seq_id, "accession": acc, **r})
            time.sleep(0.3)

    df = pd.DataFrame(rows) if rows else pd.DataFrame(
        columns=["seq_id", "accession", "start", "end", "source"]
    )
    df.to_csv(snakemake.output.disorder_db, sep="\t", index=False)
    logger.info(f"Disorder DB: {len(rows)} regions from {len(manifest)} sequences")


if __name__ == "__main__":
    main()
