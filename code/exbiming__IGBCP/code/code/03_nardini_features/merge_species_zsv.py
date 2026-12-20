#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from nardini90_core import ALL_FEATURES, COMPOSITIONAL_FEATURES, PATTERNING_FEATURES, STAGE2_META_COLUMNS


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Merge compositional and patterning tables into a 90D ZSV table.")
    parser.add_argument("--species-dir", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    species_dir = Path(args.species_dir)
    tables_dir = species_dir / "tables"
    chunk_dir = species_dir / "patterning" / "patterning_chunks"

    comp_df = pd.read_csv(tables_dir / "compositional_z.tsv.gz", sep="\t")
    chunk_files = sorted(chunk_dir.glob("chunk_*.tsv.gz"))
    if not chunk_files:
        raise ValueError(f"No patterning chunks found in {chunk_dir}")
    patt_df = pd.concat((pd.read_csv(path, sep="\t") for path in chunk_files), ignore_index=True)

    patt_keep = STAGE2_META_COLUMNS + ["status", "error", "runtime_sec"] + PATTERNING_FEATURES
    patt_df = patt_df[patt_keep]
    merged = comp_df.merge(
        patt_df[["idr_id", "status", "error", "runtime_sec"] + PATTERNING_FEATURES],
        on="idr_id",
        how="left",
        validate="one_to_one",
    )

    ordered = merged[STAGE2_META_COLUMNS + ["status", "error", "runtime_sec"] + ALL_FEATURES]
    ordered.to_csv(tables_dir / "all_idrs_w_zscores.tsv.gz", sep="\t", index=False, compression="gzip")

    feature_manifest = pd.DataFrame(
        {
            "feature": ALL_FEATURES,
            "feature_type": ["patterning"] * len(PATTERNING_FEATURES) + ["compositional"] * len(COMPOSITIONAL_FEATURES),
            "feature_order": list(range(1, len(ALL_FEATURES) + 1)),
        }
    )
    feature_manifest.to_csv(tables_dir / "feature_manifest.tsv", sep="\t", index=False)

    qc_df = pd.DataFrame(
        [
            {"metric": "row_count", "value": int(len(ordered))},
            {"metric": "failed_patterning_rows", "value": int((ordered["status"] != "ok").sum())},
            {"metric": "feature_count", "value": int(len(ALL_FEATURES))},
            {"metric": "patterning_feature_count", "value": int(len(PATTERNING_FEATURES))},
            {"metric": "compositional_feature_count", "value": int(len(COMPOSITIONAL_FEATURES))},
            {"metric": "missing_feature_cells", "value": int(ordered[ALL_FEATURES].isna().sum().sum())},
        ]
    )
    qc_df.to_csv(tables_dir / "zsv_qc_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
