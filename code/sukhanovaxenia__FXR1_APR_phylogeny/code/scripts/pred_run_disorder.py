#!/usr/bin/env python3
"""
Prediction Block — Disorder Prediction Runner
===============================================
Runs IUPred3 or flDPnn for intrinsic disorder prediction.

Critical context for FXR1: the RGG box and low-complexity regions
participate in LLPS, and the boundary between LLPS condensates and
amyloid-like aggregates is mediated by the interplay between disorder
propensity and aggregation-prone sequence features. Co-mapping disorder
and amyloidogenicity reveals positions where this transition may occur.
"""

import logging
import os
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
from Bio import SeqIO

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def run_iupred3(fasta_path: str, seq_id: str) -> pd.DataFrame:
    """Run IUPred3 (requires local installation with academic license)."""
    try:
        result = subprocess.run(
            ["python3", "iupred3.py", fasta_path, "long"],
            capture_output=True, text=True, timeout=120,
            cwd=os.environ.get("IUPRED3_PATH", "."),
        )
        rows = []
        for line in result.stdout.strip().split("\n"):
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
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
        logger.warning(f"IUPred3 failed for {seq_id}: {e}")
        return pd.DataFrame()


def run_fldpnn(fasta_path: str, seq_id: str) -> pd.DataFrame:
    """Run flDPnn (deep-learning disorder predictor)."""
    try:
        result = subprocess.run(
            ["fldpnn", "-i", fasta_path],
            capture_output=True, text=True, timeout=300,
        )
        rows = []
        for line in result.stdout.strip().split("\n"):
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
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
        logger.warning(f"flDPnn failed for {seq_id}: {e}")
        return pd.DataFrame()


TOOL_RUNNERS = {
    "iupred3": run_iupred3,
    "fldpnn": run_fldpnn,
}


def main():
    tool = snakemake.params.tool
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")

    runner = TOOL_RUNNERS.get(tool)
    if runner is None:
        logger.error(f"Unknown disorder tool: {tool}")
        pd.DataFrame(columns=["seq_id", "position", "residue", "score"]).to_csv(
            snakemake.output.scores, sep="\t", index=False
        )
        return

    all_results = []
    for _, row in manifest.iterrows():
        seq_id = row["seq_id"]
        logger.info(f"Running {tool} on {seq_id}")
        df = runner(row["file_path"], seq_id)
        if not df.empty:
            all_results.append(df)

    combined = pd.concat(all_results, ignore_index=True) if all_results else pd.DataFrame(
        columns=["seq_id", "position", "residue", "score"]
    )
    combined.to_csv(snakemake.output.scores, sep="\t", index=False)
    logger.info(f"{tool}: {len(all_results)}/{len(manifest)} sequences processed")


if __name__ == "__main__":
    main()
