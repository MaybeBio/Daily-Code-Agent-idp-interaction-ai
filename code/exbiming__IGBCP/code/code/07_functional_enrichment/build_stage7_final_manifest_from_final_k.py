#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage6-root", required=True)
    parser.add_argument("--annotation-plan", required=True)
    parser.add_argument("--annotation-root", required=True)
    parser.add_argument("--final-k-tsv", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--branch-name", default="relaxed_70_300")
    parser.add_argument("--nonlinker-threshold", type=int, required=True)
    parser.add_argument("--linker-threshold", type=int, required=True)
    args = parser.parse_args()

    stage6_root = Path(args.stage6_root).resolve()
    annotation_root = Path(args.annotation_root).resolve()
    out_tsv = Path(args.out_tsv).resolve()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    ann = pd.read_csv(args.annotation_plan, sep="\t", dtype=str).fillna("")
    ann = ann.set_index("panel_id", drop=False)
    final_k = pd.read_csv(args.final_k_tsv, sep="\t", dtype=str).fillna("")

    final_k_col = f"final_k_{args.branch_name}"
    if final_k_col not in final_k.columns:
        raise SystemExit(f"Expected column missing in final-k TSV: {final_k_col}")

    rows = []
    gate_id = f"nl{args.nonlinker_threshold}_lk{args.linker_threshold}_dmin15"
    gate_label = f"nonlinker{args.nonlinker_threshold}_linker{args.linker_threshold}"

    for row in final_k.to_dict(orient="records"):
        panel_id = row["species"]
        if panel_id not in ann.index:
            raise SystemExit(f"panel_id not found in annotation plan: {panel_id}")
        k = int(row[final_k_col])
        assign_path = stage6_root / panel_id / f"{args.branch_name}_k{k}" / "all_idr_cluster_assignment.tsv"
        if not assign_path.exists():
            raise SystemExit(f"Missing stage6 assignment for {panel_id} K={k}: {assign_path}")
        rows.append(
            {
                "branch_label": f"{panel_id}/{args.branch_name}_k{k}",
                "gate_id": gate_id,
                "gate_label": gate_label,
                "nonlinker_threshold": int(args.nonlinker_threshold),
                "linker_threshold": int(args.linker_threshold),
                "assignment_tsv": str(assign_path),
                "go_dir": str(annotation_root / panel_id / "go_slim"),
                "kegg_dir": str(annotation_root / panel_id / "kegg"),
                "kegg_id_map": str(annotation_root / panel_id / "kegg_id_map.tsv")
                if (annotation_root / panel_id / "kegg_id_map.tsv").exists()
                else "NA",
                "loc_term2gene": "NA",
                "loc_term2name": "NA",
                "loc_label": "NA",
            }
        )

    pd.DataFrame(rows).sort_values(["branch_label"]).to_csv(out_tsv, sep="\t", index=False)


if __name__ == "__main__":
    main()
