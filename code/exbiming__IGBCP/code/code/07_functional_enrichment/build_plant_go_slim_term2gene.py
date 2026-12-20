#!/usr/bin/env python3
"""Build Plant GO slim TERM2GENE/TERM2NAME from Ensembl Plants GO rows."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import pandas as pd
from goatools.mapslim import mapslim
from goatools.obo_parser import GODag


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--go-tsv", required=True)
    parser.add_argument("--go-basic-obo", required=True)
    parser.add_argument("--goslim-plant-obo", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--key-column",
        required=True,
        help="Normalized annotation key column to use for TERM2GENE, e.g. tair_locus, protein_id, ensembl_peptide_id, ensembl_gene_id.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    go_tsv = Path(args.go_tsv).resolve()
    go_basic = Path(args.go_basic_obo).resolve()
    goslim = Path(args.goslim_plant_obo).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(go_tsv, sep="\t", dtype=str).fillna("")
    df = df.rename(
        columns={
            "tair_locus": "tair_locus",
            "TAIR ID": "tair_locus",
            "Gene stable ID": "ensembl_gene_id",
            "ensembl_gene_id": "ensembl_gene_id",
            "Protein stable ID": "ensembl_peptide_id",
            "ensembl_peptide_id": "ensembl_peptide_id",
            "INSDC protein ID": "protein_id",
            "protein_id": "protein_id",
            "GO term accession": "go_id",
            "GO term name": "go_name",
            "GO domain": "go_namespace",
            "GO term evidence code": "evidence_code",
            "go_id": "go_id",
            "name_1006": "go_name",
            "namespace_1003": "go_namespace",
            "go_linkage_type": "evidence_code",
        }
    )
    if "gene_id" not in df.columns:
        if "tair_locus" in df.columns:
            df["gene_id"] = df["tair_locus"]
        elif "ensembl_gene_id" in df.columns:
            df["gene_id"] = df["ensembl_gene_id"]
    key_column = args.key_column
    if key_column not in df.columns:
        raise SystemExit(f"Requested key column not found in GO TSV after normalization: {key_column}")

    df = df[(df[key_column] != "") & (df["go_id"] != "")]
    df[key_column] = df[key_column].str.replace(r"\.\d+$", "", regex=True)
    df = df.drop_duplicates(subset=[key_column, "go_id", "evidence_code"])

    go_dag = GODag(str(go_basic), optional_attrs={"relationship"})
    slim_dag = GODag(str(goslim), optional_attrs={"relationship"})
    slim_terms = set(slim_dag.keys())

    mapped_rows = []
    missing_terms = Counter()
    for row in df.itertuples(index=False):
        go_id = row.go_id
        if go_id not in go_dag:
            missing_terms[go_id] += 1
            continue
        direct_ancestors, _ = mapslim(go_id, go_dag, slim_dag)
        if not direct_ancestors and go_id in slim_terms:
            direct_ancestors = {go_id}
        for slim_id in sorted(direct_ancestors):
            term = slim_dag[slim_id]
            mapped_rows.append(
                {
                    "annotation_key": getattr(row, key_column),
                    "source_go_id": go_id,
                    "source_go_name": row.go_name,
                    "source_namespace": row.go_namespace,
                    "evidence_code": row.evidence_code,
                    "slim_go_id": slim_id,
                    "slim_name": term.name,
                    "slim_namespace": term.namespace,
                }
            )

    mapped = pd.DataFrame(mapped_rows).drop_duplicates()
    mapped.to_csv(outdir / "plant_go_slim_gene_to_term.tsv", sep="\t", index=False)

    ns_map = {
        "biological_process": "bp",
        "molecular_function": "mf",
        "cellular_component": "cc",
    }

    summary_rows = []
    for namespace, short in ns_map.items():
        sub = mapped[mapped["slim_namespace"] == namespace].copy()
        term2gene = (
            sub[["slim_go_id", "annotation_key"]]
            .drop_duplicates()
            .sort_values(["slim_go_id", "annotation_key"], kind="stable")
            .rename(columns={"slim_go_id": "term", "annotation_key": "gene"})
        )
        term2name = (
            sub[["slim_go_id", "slim_name"]]
            .drop_duplicates()
            .sort_values(["slim_go_id"], kind="stable")
            .rename(columns={"slim_go_id": "term", "slim_name": "name"})
        )
        term2gene.to_csv(outdir / f"goslim_plant_{short}_term2gene.tsv", sep="\t", index=False)
        term2name.to_csv(outdir / f"goslim_plant_{short}_term2name.tsv", sep="\t", index=False)
        summary_rows.append(
            {
                "namespace": namespace,
                "gene_count": int(term2gene["gene"].nunique()) if not term2gene.empty else 0,
                "term_count": int(term2gene["term"].nunique()) if not term2gene.empty else 0,
                "gene_term_pairs": int(len(term2gene)),
            }
        )

    pd.DataFrame(summary_rows).to_csv(outdir / "goslim_plant_summary.tsv", sep="\t", index=False)

    missing_df = pd.DataFrame(
        [{"go_id": go_id, "count": count} for go_id, count in sorted(missing_terms.items())]
    )
    missing_df.to_csv(outdir / "goslim_plant_missing_go_terms.tsv", sep="\t", index=False)

    readme_lines = [
        "# Plant GO slim annotation build",
        "",
        f"- input_go_tsv: {go_tsv}",
        f"- go_basic_obo: {go_basic}",
        f"- goslim_plant_obo: {goslim}",
        "- mapping method: goatools.mapslim direct_ancestors",
        f"- key type: {key_column}",
    ]
    (outdir / "README.txt").write_text("\n".join(readme_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
