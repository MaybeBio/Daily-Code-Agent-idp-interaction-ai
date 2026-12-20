#!/usr/bin/env python3
"""Build a stage7 KEGG ID bridge from Ensembl Plants GO fetch rows."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--go-tsv", required=True)
    parser.add_argument(
        "--key-column",
        required=True,
        help="Normalized key column that matches stage6 gene_id after normalization, e.g. tair_locus or ensembl_peptide_id.",
    )
    parser.add_argument("--out-tsv", required=True)
    return parser.parse_args()


def normalize_key(series: pd.Series) -> pd.Series:
    return (
        series.fillna("")
        .astype(str)
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
        .str.replace(r"^cds-", "", regex=True)
        .str.replace(r"^ath:", "", regex=True)
    )


def main() -> None:
    args = parse_args()
    go_tsv = Path(args.go_tsv).resolve()
    out_tsv = Path(args.out_tsv).resolve()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(go_tsv, sep="\t", dtype=str).fillna("")
    df = df.rename(
        columns={
            "TAIR ID": "tair_locus",
            "tair_locus": "tair_locus",
            "Gene stable ID": "ensembl_gene_id",
            "ensembl_gene_id": "ensembl_gene_id",
            "Protein stable ID": "ensembl_peptide_id",
            "ensembl_peptide_id": "ensembl_peptide_id",
            "INSDC protein ID": "protein_id",
            "protein_id": "protein_id",
            "NCBI gene (formerly Entrezgene) ID": "entrezgene_id",
            "entrezgene_id": "entrezgene_id",
        }
    )
    if args.key_column not in df.columns:
        raise SystemExit(f"Requested key column not found: {args.key_column}")

    out = pd.DataFrame(
        {
            "gene_id": normalize_key(df[args.key_column]),
            "kegg_key": normalize_key(df["entrezgene_id"]),
            "source_key_column": args.key_column,
        }
    )
    out = out[(out["gene_id"] != "") & (out["kegg_key"] != "")]
    out = out.drop_duplicates().sort_values(["gene_id", "kegg_key"], kind="stable")
    out.to_csv(out_tsv, sep="\t", index=False)


if __name__ == "__main__":
    main()
