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

    rows = []
    pattern = f"*/{args.branch_name}_k*/all_idr_cluster_assignment.tsv"
    for assign_path in sorted(stage6_root.glob(pattern)):
        panel_id = assign_path.parts[-3]
        if panel_id not in ann.index:
            raise SystemExit(f"panel_id not found in annotation plan: {panel_id}")
        ann_row = ann.loc[panel_id]
        gate_id = f"nl{args.nonlinker_threshold}_lk{args.linker_threshold}_dmin15"
        rows.append(
            {
                "branch_label": f"{panel_id}/{assign_path.parts[-2]}",
                "gate_id": gate_id,
                "gate_label": f"nonlinker{args.nonlinker_threshold}_linker{args.linker_threshold}",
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
