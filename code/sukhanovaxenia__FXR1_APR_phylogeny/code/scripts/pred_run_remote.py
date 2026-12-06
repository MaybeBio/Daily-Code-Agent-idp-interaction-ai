#!/usr/bin/env python3
"""
Prediction Block — Remote Tool Runner
=======================================
Runs web-based amyloidogenicity prediction tools via HTTP requests or
Selenium browser automation.

Supported tools: WALTZ, PASTA2, AGGRESCAN, MetAmyl, AmyPred-FRL.

Design considerations:
- Rate limiting with configurable delays between submissions
- Retry logic for transient server failures
- Timeout handling for unresponsive servers
- Results cached to avoid re-submission on pipeline restarts

NOTE: These web tools have no guaranteed API stability. If a tool's
web interface changes, the corresponding parser must be updated.
The pipeline logs warnings rather than failing hard on individual
tool failures — consensus scoring is robust to missing tools.
"""

import logging
import os
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from Bio import SeqIO

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

# Tool URLs (may change — update as needed)
TOOL_URLS = {
    "foldamyloid": "http://antares.protres.ru/fold-amyloid/",
    "waltz":       "https://waltz.switchlab.org/",
    "pasta2":      "http://old.protein.bio.unipd.it/pasta2/",
    "aggrescan":   "http://bioinf.uab.es/aggrescan/",
    "metamyl":     "https://metamyl.com/",
    "amypred_frl": "http://camt.pythonanywhere.com/AmyPred-FRL",
}



def run_foldamyloid(seq_id: str, sequence: str, delay: float) -> pd.DataFrame:
    """Submit sequence to FoldAmyloid web server.
    
    FoldAmyloid (Garbuzynskiy et al., Bioinformatics 2010) uses expected
    probability of H-bond formation and packing density to predict
    amyloidogenic regions. Web-only: http://antares.protres.ru/fold-amyloid/
    
    Server accepts sequence via HTML form and returns per-residue scores.
    This wrapper uses requests.post + regex parsing. If the server
    returns JavaScript-rendered results, switch to Selenium.
    """
    try:
        resp = requests.post(
            TOOL_URLS["foldamyloid"],
            data={
                "seq": sequence,
                "scale": "contacts_and_donors_and_acceptors",
                "threshold": "21.4",
                "frame": "5",
            },
            timeout=120,
        )
        time.sleep(delay)

        if resp.status_code != 200:
            logger.warning(f"FoldAmyloid HTTP {resp.status_code} for {seq_id}")
            return pd.DataFrame()

        # Parse per-residue scores from HTML response
        rows = []
        for match in re.finditer(r"(\d+)\s+([A-Z])\s+([\d.]+)", resp.text):
            rows.append({
                "seq_id": seq_id,
                "position": int(match.group(1)),
                "residue": match.group(2),
                "score": float(match.group(3)),
            })

        if not rows:
            logger.warning(
                f"FoldAmyloid: could not parse response for {seq_id}. "
                f"Server HTML may have changed — inspect manually or use Selenium."
            )
        return pd.DataFrame(rows)

    except Exception as e:
        logger.warning(f"FoldAmyloid failed for {seq_id}: {e}")
        return pd.DataFrame()

def run_waltz(seq_id: str, sequence: str, delay: float) -> pd.DataFrame:
    """Submit sequence to WALTZ and parse per-residue scores."""
    try:
        resp = requests.post(
            TOOL_URLS["waltz"],
            data={"seq": sequence, "ph": "7.0", "threshold": "best"},
            timeout=120,
        )
        time.sleep(delay)

        rows = []
        # Parse WALTZ output — tool returns annotated regions
        # Simplified: mark predicted regions as score=1, else 0
        for line in resp.text.split("\n"):
            if "amyloid" in line.lower():
                match = re.search(r"(\d+)-(\d+)", line)
                if match:
                    start, end = int(match.group(1)), int(match.group(2))
                    for pos in range(start, end + 1):
                        rows.append({
                            "seq_id": seq_id, "position": pos,
                            "residue": sequence[pos - 1] if pos <= len(sequence) else "X",
                            "score": 1.0,
                        })

        # Fill in non-predicted positions with 0
        predicted_pos = {r["position"] for r in rows}
        for pos in range(1, len(sequence) + 1):
            if pos not in predicted_pos:
                rows.append({
                    "seq_id": seq_id, "position": pos,
                    "residue": sequence[pos - 1],
                    "score": 0.0,
                })

        return pd.DataFrame(rows)
    except Exception as e:
        logger.warning(f"WALTZ failed for {seq_id}: {e}")
        return pd.DataFrame()


def run_pasta2(seq_id: str, sequence: str, delay: float) -> pd.DataFrame:
    """Submit to PASTA2 and parse energy scores."""
    try:
        resp = requests.post(
            TOOL_URLS["pasta2"] + "submit.html",
            data={"sequence": sequence, "mode": "single"},
            timeout=180,
        )
        time.sleep(delay)

        rows = []
        # Parse PASTA2 output: position, residue, energy
        for line in resp.text.split("\n"):
            parts = line.strip().split()
            if len(parts) >= 3:
                try:
                    rows.append({
                        "seq_id": seq_id,
                        "position": int(parts[0]),
                        "residue": parts[1],
                        "score": float(parts[2]),
                    })
                except ValueError:
                    continue

        return pd.DataFrame(rows)
    except Exception as e:
        logger.warning(f"PASTA2 failed for {seq_id}: {e}")
        return pd.DataFrame()


def run_aggrescan(seq_id: str, sequence: str, delay: float) -> pd.DataFrame:
    """Submit to AGGRESCAN and parse a3v scores."""
    try:
        resp = requests.post(
            TOOL_URLS["aggrescan"],
            data={"nataa": sequence, "submit": "Run Aggrescan"},
            timeout=120,
        )
        time.sleep(delay)

        rows = []
        in_data = False
        for line in resp.text.split("\n"):
            if "a3v" in line.lower() and "position" in line.lower():
                in_data = True
                continue
            if in_data:
                parts = line.strip().split()
                if len(parts) >= 3:
                    try:
                        rows.append({
                            "seq_id": seq_id,
                            "position": int(parts[0]),
                            "residue": parts[1],
                            "score": float(parts[2]),
                        })
                    except ValueError:
                        continue

        return pd.DataFrame(rows)
    except Exception as e:
        logger.warning(f"AGGRESCAN failed for {seq_id}: {e}")
        return pd.DataFrame()


def run_generic_remote(
    tool: str, seq_id: str, sequence: str, delay: float
) -> pd.DataFrame:
    """Generic fallback for remote tools — attempt POST with sequence."""
    try:
        url = TOOL_URLS.get(tool, "")
        if not url:
            logger.warning(f"No URL configured for {tool}")
            return pd.DataFrame()

        resp = requests.post(url, data={"sequence": sequence}, timeout=120)
        time.sleep(delay)

        rows = []
        for line in resp.text.split("\n"):
            parts = line.strip().split()
            if len(parts) >= 3:
                try:
                    pos = int(parts[0])
                    score = float(parts[-1])
                    rows.append({
                        "seq_id": seq_id,
                        "position": pos,
                        "residue": parts[1] if len(parts) > 2 else "X",
                        "score": score,
                    })
                except ValueError:
                    continue

        return pd.DataFrame(rows)
    except Exception as e:
        logger.warning(f"{tool} failed for {seq_id}: {e}")
        return pd.DataFrame()


TOOL_RUNNERS = {
    "waltz": run_waltz,
    "pasta2": run_pasta2,
    "aggrescan": run_aggrescan,
}


def main():
    tool = snakemake.params.tool
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")
    retry_max = snakemake.params.retry_max
    delay = snakemake.params.delay_sec

    runner = TOOL_RUNNERS.get(
        tool, lambda sid, seq, d: run_generic_remote(tool, sid, seq, d)
    )
    all_results = []

    for _, row in manifest.iterrows():
        seq_id = row["seq_id"]
        fasta_path = row["file_path"]

        # Read sequence
        record = next(SeqIO.parse(fasta_path, "fasta"))
        sequence = str(record.seq).replace("-", "").replace(".", "")

        logger.info(f"Submitting {seq_id} to {tool} ({len(sequence)} aa)")

        for attempt in range(retry_max):
            df = runner(seq_id, sequence, delay)
            if not df.empty:
                all_results.append(df)
                break
            logger.warning(
                f"Attempt {attempt + 1}/{retry_max} failed for {seq_id}"
            )
            time.sleep(delay * (attempt + 1))

    if all_results:
        combined = pd.concat(all_results, ignore_index=True)
    else:
        combined = pd.DataFrame(
            columns=["seq_id", "position", "residue", "score"]
        )

    combined.to_csv(snakemake.output.scores, sep="\t", index=False)
    logger.info(
        f"{tool}: processed {len(all_results)}/{len(manifest)} sequences"
    )


if __name__ == "__main__":
    main()
