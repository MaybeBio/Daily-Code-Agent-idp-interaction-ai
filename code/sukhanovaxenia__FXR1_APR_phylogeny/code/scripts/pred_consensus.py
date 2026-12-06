#!/usr/bin/env python3
"""
Prediction Block — Consensus Amyloidogenicity Scoring
======================================================
Integrates per-residue scores from all amyloidogenicity prediction tools
into a unified consensus framework.

Algorithm:
1. Load per-residue scores from each tool (continuous + binary)
2. Apply tool-specific binarization thresholds
3. Optionally z-score normalize continuous scores per protein
   (critical for cross-species comparability: proteins of different
    lengths and compositions have different baseline scores)
4. Weighted voting: fraction of tools calling each residue amyloidogenic
5. Sliding-window smoothing to reduce single-residue noise
6. APR boundary calling: contiguous stretches above threshold,
   filtered by minimum length

Output:
- consensus_scores.tsv: per-residue consensus and tool-wise scores
- apr_regions.tsv: called APR boundaries with confidence metrics
- per_tool_summary.tsv: per-tool statistics for QC
"""

import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


# ===========================================================================
# Tool-specific binarization thresholds
# These are empirical defaults from the literature; adjust as needed.
# ===========================================================================
TOOL_THRESHOLDS = {
    # Local tools
    "crossbeta_predictor": 0.54,   # Gonay et al. default; per-residue score
    "path_tool":           0.5,    # Binary classification from RF
    "archcandy":           0.5,    # Probability of cross-beta arc
    "appnn":               0.5,    # APPNN aggregation probability
    # Remote tools
    "foldamyloid":         21.4,   # Hybrid scale score (Garbuzynskiy et al.)
    "waltz":               0.0,    # Binary: above 0 = predicted amyloidogenic
    "pasta2":             -5.0,    # Energy: more negative = more amyloidogenic
    "aggrescan":           0.0,    # a3v: positive = aggregation-prone
    "metamyl":             0.5,    # Probability
    "amypred_frl":         0.5,    # Probability
}

# Direction: some tools use "lower = more amyloidogenic"
LOWER_IS_AMYLOID = {"pasta2"}


def load_tool_scores(score_files: list[str], tool_names: list[str]) -> dict:
    """Load per-residue scores from each tool.

    Expected format: TSV with columns [seq_id, position, residue, score]
    """
    tool_data = {}
    for path, tool in zip(score_files, tool_names):
        try:
            df = pd.read_csv(path, sep="\t")
            required_cols = {"seq_id", "position", "score"}
            if not required_cols.issubset(df.columns):
                logger.warning(
                    f"Tool {tool}: missing columns {required_cols - set(df.columns)}. "
                    f"Found: {list(df.columns)}"
                )
                continue
            tool_data[tool] = df
            logger.info(f"Loaded {tool}: {len(df)} residue scores")
        except Exception as e:
            logger.warning(f"Failed to load {tool} from {path}: {e}")
    return tool_data


def binarize_scores(
    scores: pd.Series, tool: str, threshold: float | None = None
) -> pd.Series:
    """Convert continuous scores to binary predictions using tool-specific thresholds."""
    thresh = threshold or TOOL_THRESHOLDS.get(tool, 0.5)
    if tool in LOWER_IS_AMYLOID:
        return (scores <= thresh).astype(int)
    return (scores >= thresh).astype(int)


def zscore_normalize(scores: pd.Series) -> pd.Series:
    """Z-score normalize scores (per-protein normalization).

    This is essential for cross-species comparison: a score of 0.7
    in a highly hydrophobic protein means something different than
    0.7 in a polar protein. Z-scoring against the protein's own
    distribution makes scores comparable.
    """
    mean = scores.mean()
    std = scores.std()
    if std < 1e-10:
        return pd.Series(0.0, index=scores.index)
    return (scores - mean) / std


def smooth_scores(scores: np.ndarray, window: int) -> np.ndarray:
    """Apply sliding-window mean smoothing."""
    if window <= 1 or len(scores) < window:
        return scores
    return uniform_filter1d(scores.astype(float), size=window, mode="nearest")


def call_apr_regions(
    consensus: np.ndarray,
    binary_fraction: np.ndarray,
    min_tools_agree: int,
    n_tools: int,
    min_length: int,
) -> list[dict]:
    """Identify APR boundaries from consensus binary calls.

    An APR is a contiguous stretch where ≥ min_tools_agree tools
    predict amyloidogenicity, with length ≥ min_length residues.
    """
    threshold_frac = min_tools_agree / n_tools
    above = binary_fraction >= threshold_frac

    regions = []
    in_region = False
    start = 0

    for i, val in enumerate(above):
        if val and not in_region:
            start = i
            in_region = True
        elif not val and in_region:
            if i - start >= min_length:
                region_scores = consensus[start:i]
                regions.append({
                    "start": start + 1,  # 1-indexed
                    "end": i,            # inclusive
                    "length": i - start,
                    "mean_consensus": float(np.mean(region_scores)),
                    "max_consensus": float(np.max(region_scores)),
                    "tool_agreement": float(np.mean(binary_fraction[start:i])),
                })
            in_region = False

    # Handle region extending to sequence end
    if in_region and len(above) - start >= min_length:
        region_scores = consensus[start:]
        regions.append({
            "start": start + 1,
            "end": len(above),
            "length": len(above) - start,
            "mean_consensus": float(np.mean(region_scores)),
            "max_consensus": float(np.max(region_scores)),
            "tool_agreement": float(np.mean(binary_fraction[start:])),
        })

    return regions


def main():
    # Collect all score files and tool names
    all_score_files = list(snakemake.input.local_scores) + list(
        snakemake.input.remote_scores
    )
    all_tools = snakemake.params.all_tools
    min_agree = snakemake.params.min_agree
    window = snakemake.params.window
    do_normalize = snakemake.params.normalize
    min_apr_len = snakemake.params.min_apr_len

    # Load manifest for sequence metadata
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")

    # Load all tool scores
    tool_data = load_tool_scores(all_score_files, all_tools)
    active_tools = list(tool_data.keys())
    n_tools = len(active_tools)

    if n_tools == 0:
        logger.error("No tool scores loaded — cannot compute consensus.")
        # Write empty outputs
        pd.DataFrame().to_csv(snakemake.output.consensus, sep="\t", index=False)
        pd.DataFrame().to_csv(snakemake.output.apr_regions, sep="\t", index=False)
        pd.DataFrame().to_csv(snakemake.output.per_tool_summary, sep="\t", index=False)
        return

    logger.info(f"Computing consensus across {n_tools} tools: {active_tools}")

    # Get unique sequence IDs
    all_seq_ids = set()
    for df in tool_data.values():
        all_seq_ids.update(df["seq_id"].unique())

    consensus_rows = []
    apr_rows = []
    tool_summary_rows = []

    for seq_id in sorted(all_seq_ids):
        # Collect per-residue data for this sequence across all tools
        seq_scores = {}
        seq_binary = {}
        seq_length = 0

        for tool in active_tools:
            df = tool_data[tool]
            seq_df = df[df["seq_id"] == seq_id].sort_values("position")
            if seq_df.empty:
                continue

            scores = seq_df["score"].values
            positions = seq_df["position"].values
            seq_length = max(seq_length, len(scores))

            # Z-score normalize if requested
            score_series = pd.Series(scores)
            if do_normalize:
                normalized = zscore_normalize(score_series).values
            else:
                normalized = scores

            # Binarize
            binary = binarize_scores(score_series, tool).values

            seq_scores[tool] = normalized
            seq_binary[tool] = binary

        if seq_length == 0:
            continue

        # Build consensus arrays
        consensus_continuous = np.zeros(seq_length)
        consensus_binary_frac = np.zeros(seq_length)
        tool_count = np.zeros(seq_length)

        for tool in active_tools:
            if tool not in seq_scores:
                continue
            s = seq_scores[tool]
            b = seq_binary[tool]
            n = min(len(s), seq_length)
            consensus_continuous[:n] += s[:n]
            consensus_binary_frac[:n] += b[:n]
            tool_count[:n] += 1

        # Average
        valid = tool_count > 0
        consensus_continuous[valid] /= tool_count[valid]
        consensus_binary_frac[valid] /= tool_count[valid]

        # Smooth
        consensus_smoothed = smooth_scores(consensus_continuous, window)

        # Store per-residue data
        for pos in range(seq_length):
            row = {
                "seq_id": seq_id,
                "position": pos + 1,
                "consensus_score": round(float(consensus_smoothed[pos]), 4),
                "binary_fraction": round(float(consensus_binary_frac[pos]), 4),
                "n_tools": int(tool_count[pos]),
            }
            # Add per-tool scores
            for tool in active_tools:
                if tool in seq_scores and pos < len(seq_scores[tool]):
                    row[f"{tool}_score"] = round(float(seq_scores[tool][pos]), 4)
                    row[f"{tool}_binary"] = int(seq_binary[tool][pos])
                else:
                    row[f"{tool}_score"] = np.nan
                    row[f"{tool}_binary"] = np.nan
            consensus_rows.append(row)

        # Call APR regions for this sequence
        regions = call_apr_regions(
            consensus_smoothed,
            consensus_binary_frac,
            min_agree,
            n_tools,
            min_apr_len,
        )
        for region in regions:
            region["seq_id"] = seq_id
            apr_rows.append(region)

        # Per-tool summary for this sequence
        for tool in active_tools:
            if tool not in seq_binary:
                continue
            b = seq_binary[tool]
            tool_summary_rows.append({
                "seq_id": seq_id,
                "tool": tool,
                "n_positive": int(np.sum(b)),
                "frac_positive": round(float(np.mean(b)), 4),
                "seq_length": seq_length,
            })

    # Write outputs
    consensus_df = pd.DataFrame(consensus_rows)
    consensus_df.to_csv(snakemake.output.consensus, sep="\t", index=False)

    apr_df = pd.DataFrame(apr_rows)
    if not apr_df.empty:
        apr_df = apr_df[
            ["seq_id", "start", "end", "length", "mean_consensus",
             "max_consensus", "tool_agreement"]
        ]
    apr_df.to_csv(snakemake.output.apr_regions, sep="\t", index=False)

    summary_df = pd.DataFrame(tool_summary_rows)
    summary_df.to_csv(snakemake.output.per_tool_summary, sep="\t", index=False)

    logger.info(
        f"Consensus scoring complete: {len(all_seq_ids)} sequences, "
        f"{len(apr_rows)} APR regions identified"
    )


if __name__ == "__main__":
    main()
