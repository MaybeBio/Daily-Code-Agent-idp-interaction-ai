#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species-plan", required=True)
    parser.add_argument("--stage3-root", required=True)
    parser.add_argument("--stage5-root", required=True)
    parser.add_argument("--output-root", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--branch-name", default="relaxed_70_300")
    args = parser.parse_args()

    plan = pd.read_csv(args.species_plan, sep="\t", dtype=str).fillna("")
    stage3_root = Path(args.stage3_root).resolve()
    stage5_root = Path(args.stage5_root).resolve()
    output_root = Path(args.output_root).resolve()
    out_tsv = Path(args.out_tsv).resolve()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    for row in plan.to_dict(orient="records"):
        panel_id = row["panel_id"]
        candidate_path = stage5_root / panel_id / args.branch_name / "candidate_k_list.tsv"
        candidate_df = pd.read_csv(candidate_path, sep="\t")
        for cand in candidate_df["candidate_k"].tolist():
            k = int(cand)
            rows.append(
                {
                    "panel_id": panel_id,
                    "branch_name": args.branch_name,
                    "k": k,
                    "input_zsv": str(stage3_root / panel_id / "tables" / "all_idrs_w_zscores.tsv.gz"),
                    "feature_manifest": str(stage3_root / panel_id / "tables" / "feature_manifest.tsv"),
                    "centroids": str(stage5_root / panel_id / args.branch_name / f"k{k}" / "centroids.tsv"),
                    "output_dir": str(output_root / panel_id / f"{args.branch_name}_k{k}"),
                }
            )

    pd.DataFrame(rows).sort_values(["panel_id", "k"]).to_csv(out_tsv, sep="\t", index=False)


if __name__ == "__main__":
    main()
