#!/usr/bin/env python3

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import pandas as pd


def run_cmd(cmd: list[str]) -> None:
    proc = subprocess.run(cmd, check=False, text=True, capture_output=True)
    if proc.returncode != 0:
        raise SystemExit(
            "\n".join(
                [
                    "Command failed:",
                    " ".join(cmd),
                    "--- stdout ---",
                    proc.stdout,
                    "--- stderr ---",
                    proc.stderr,
                ]
            )
        )


def write_identity_kegg_map(go_tsv: Path, out_tsv: Path, key_column: str) -> None:
    df = pd.read_csv(go_tsv, sep="\t", dtype=str).fillna("")
    rename_map = {
        "TAIR ID": "tair_locus",
        "tair_locus": "tair_locus",
        "Gene stable ID": "ensembl_gene_id",
        "ensembl_gene_id": "ensembl_gene_id",
        "Protein stable ID": "ensembl_peptide_id",
        "ensembl_peptide_id": "ensembl_peptide_id",
        "INSDC protein ID": "protein_id",
        "protein_id": "protein_id",
    }
    df = df.rename(columns=rename_map)
    if key_column not in df.columns:
        raise SystemExit(f"Key column not found for identity KEGG map: {key_column}")
    vals = (
        df[key_column]
        .astype(str)
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
        .replace("", pd.NA)
        .dropna()
        .drop_duplicates()
        .sort_values(kind="stable")
    )
    out = pd.DataFrame({"gene_id": vals, "kegg_key": vals})
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_tsv, sep="\t", index=False)


def write_empty_kegg(outdir: Path, status_note: str) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(columns=["term", "gene"]).to_csv(outdir / "kegg_term2gene.tsv", sep="\t", index=False)
    pd.DataFrame(columns=["term", "name"]).to_csv(outdir / "kegg_term2name.tsv", sep="\t", index=False)
    pd.DataFrame(
        [{"organism": "", "pathway_count": 0, "gene_count": 0, "gene_pathway_pairs": 0}]
    ).to_csv(outdir / "kegg_snapshot_summary.tsv", sep="\t", index=False)
    (outdir / "README.txt").write_text(
        "\n".join(
            [
                "# KEGG snapshot",
                "",
                "- source: none",
                f"- status_note: {status_note}",
                "- direct KEGG organism code unavailable for this analysis unit",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan-tsv", required=True)
    parser.add_argument("--out-root", required=True)
    parser.add_argument("--go-basic-obo", required=True)
    parser.add_argument("--goslim-plant-obo", required=True)
    parser.add_argument("--python-exe", default="python")
    args = parser.parse_args()

    plan = pd.read_csv(args.plan_tsv, sep="\t", dtype=str).fillna("")
    out_root = Path(args.out_root).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    go_basic = str(Path(args.go_basic_obo).resolve())
    goslim = str(Path(args.goslim_plant_obo).resolve())
    py = args.python_exe

    this_dir = Path(__file__).resolve().parent
    fetch_go = str((this_dir / "fetch_ensembl_plants_go_martservice.py").resolve())
    build_go = str((this_dir / "build_plant_go_slim_term2gene.py").resolve())
    fetch_kegg = str((this_dir / "fetch_kegg_snapshot.py").resolve())
    build_kegg_map = str((this_dir / "build_kegg_id_map_from_go_fetch.py").resolve())

    summary_rows = []
    for row in plan.to_dict(orient="records"):
        panel_id = row["panel_id"]
        panel_root = out_root / panel_id
        go_fetch_dir = panel_root / "go_fetch"
        go_slim_dir = panel_root / "go_slim"
        kegg_dir = panel_root / "kegg"
        go_fetch_tsv = go_fetch_dir / "go_annotations.tsv"
        go_fetch_meta = go_fetch_dir / f"ensembl_plants_{panel_id}_go_fetch.md"
        go_fetch_dir.mkdir(parents=True, exist_ok=True)

        run_cmd(
            [
                py,
                fetch_go,
                "--dataset",
                row["go_dataset"],
                "--out-tsv",
                str(go_fetch_tsv),
                "--out-meta",
                str(go_fetch_meta),
                "--host",
                row["go_fetch_host"],
                "--attributes",
                row["go_attributes"],
            ]
        )
        run_cmd(
            [
                py,
                build_go,
                "--go-tsv",
                str(go_fetch_tsv),
                "--go-basic-obo",
                go_basic,
                "--goslim-plant-obo",
                goslim,
                "--outdir",
                str(go_slim_dir),
                "--key-column",
                row["go_candidate_key"],
            ]
        )

        kegg_map_path = panel_root / "kegg_id_map.tsv"
        if row["kegg_code"]:
            run_cmd(
                [
                    py,
                    fetch_kegg,
                    "--organism",
                    row["kegg_code"],
                    "--outdir",
                    str(kegg_dir),
                ]
            )
            if row["kegg_key_strategy"] == "direct_tair":
                write_identity_kegg_map(go_fetch_tsv, kegg_map_path, row["go_candidate_key"])
            elif row["kegg_key_strategy"] == "entrezgene_via_biomart":
                run_cmd(
                    [
                        py,
                        build_kegg_map,
                        "--go-tsv",
                        str(go_fetch_tsv),
                        "--key-column",
                        row["go_candidate_key"],
                        "--out-tsv",
                        str(kegg_map_path),
                    ]
                )
            else:
                raise SystemExit(f"Unsupported kegg_key_strategy for {panel_id}: {row['kegg_key_strategy']}")
        else:
            write_empty_kegg(kegg_dir, row["status_note"])

        summary_rows.append(
            {
                "panel_id": panel_id,
                "go_dataset": row["go_dataset"],
                "go_candidate_key": row["go_candidate_key"],
                "kegg_code": row["kegg_code"],
                "kegg_key_strategy": row["kegg_key_strategy"],
                "status_note": row["status_note"],
                "go_fetch_tsv": str(go_fetch_tsv),
                "go_slim_dir": str(go_slim_dir),
                "kegg_dir": str(kegg_dir),
                "kegg_id_map": str(kegg_map_path) if kegg_map_path.exists() else "NA",
            }
        )

    pd.DataFrame(summary_rows).to_csv(out_root / "annotation_snapshot_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
