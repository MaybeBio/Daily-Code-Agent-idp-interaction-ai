#!/usr/bin/env python3
"""
Annotation Block — UniProt Feature Retrieval
=============================================
Fetches functional annotations from UniProt for sequences with UniProt
accessions. Retrieves: domains, active sites, binding sites, modified
residues, signal peptides, transmembrane regions, and compositional bias.

Uses the UniProt REST API (https://rest.uniprot.org/).
"""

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

UNIPROT_API = "https://rest.uniprot.org/uniprotkb"


def extract_uniprot_accession(seq_id: str, description: str) -> str | None:
    """Extract UniProt accession from various header formats."""
    # sp|Q92841|... or tr|A0A1234|...
    match = re.search(r"[st][pr]\|([A-Z0-9]+)\|", f"{seq_id} {description}")
    if match:
        return match.group(1)
    # Bare accession pattern (6 or 10 chars)
    match = re.match(r"^([A-Z][0-9][A-Z0-9]{3}[0-9](?:[A-Z0-9]{4})?)$", seq_id)
    if match:
        return match.group(1)
    return None


def fetch_features(accession: str) -> list[dict]:
    """Fetch features from UniProt API for a single accession."""
    url = f"{UNIPROT_API}/{accession}.json"
    try:
        resp = requests.get(url, timeout=30)
        if resp.status_code == 200:
            data = resp.json()
            features = []
            for feat in data.get("features", []):
                loc = feat.get("location", {})
                start = loc.get("start", {}).get("value")
                end = loc.get("end", {}).get("value")
                if start and end:
                    features.append({
                        "type": feat.get("type", ""),
                        "description": feat.get("description", ""),
                        "start": int(start),
                        "end": int(end),
                    })
            return features
        elif resp.status_code == 404:
            return []
        else:
            logger.warning(f"UniProt API {resp.status_code} for {accession}")
            return []
    except Exception as e:
        logger.warning(f"UniProt fetch failed for {accession}: {e}")
        return []


def main():
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")
    rows = []

    for _, seq_info in manifest.iterrows():
        seq_id = seq_info["seq_id"]
        desc = seq_info.get("description", "")
        accession = extract_uniprot_accession(seq_id, desc)

        if accession is None:
            continue

        features = fetch_features(accession)
        time.sleep(0.2)  # rate limiting

        for feat in features:
            rows.append({
                "seq_id": seq_id,
                "uniprot_accession": accession,
                "feature_type": feat["type"],
                "feature_description": feat["description"],
                "start": feat["start"],
                "end": feat["end"],
            })

    df = pd.DataFrame(rows)
    if df.empty:
        df = pd.DataFrame(columns=[
            "seq_id", "uniprot_accession", "feature_type",
            "feature_description", "start", "end",
        ])
    df.to_csv(snakemake.output.features, sep="\t", index=False)
    logger.info(f"UniProt: fetched {len(rows)} features from {manifest['seq_id'].nunique()} sequences")


if __name__ == "__main__":
    main()
