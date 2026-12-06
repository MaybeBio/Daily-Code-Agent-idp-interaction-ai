#!/usr/bin/env python3
"""Prediction Block — Merge per-residue scores from multiple disorder tools
into a single unified table."""

import logging
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def main():
    score_files = snakemake.input.scores
    tools = snakemake.params.tools

    merged = None
    for path, tool in zip(score_files, tools):
        try:
            df = pd.read_csv(path, sep="\t")
            df = df.rename(columns={"score": f"score_{tool}"})
            if merged is None:
                merged = df
            else:
                merge_cols = ["seq_id", "position"]
                if "residue" in df.columns and "residue" in merged.columns:
                    merge_cols.append("residue")
                merged = merged.merge(df, on=merge_cols, how="outer")
        except Exception as e:
            logger.warning(f"Could not load {tool}: {e}")

    if merged is None or merged.empty:
        pd.DataFrame(columns=["seq_id", "position", "score"]).to_csv(
            snakemake.output.merged, sep="\t", index=False
        )
        return

    # Compute mean disorder score across tools
    score_cols = [c for c in merged.columns if c.startswith("score_")]
    merged["score"] = merged[score_cols].mean(axis=1)
    merged.to_csv(snakemake.output.merged, sep="\t", index=False)
    logger.info(f"Merged {len(score_cols)} disorder tools, {len(merged)} rows")


if __name__ == "__main__":
    main()
