#!/usr/bin/env python3
"""Fetch KEGG pathway snapshot from official REST and freeze locally."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import requests


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--organism", required=True, help="KEGG organism code, e.g. ath")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--base-url", default="http://rest.kegg.jp")
    return parser.parse_args()


def get_text(url: str) -> str:
    session = requests.Session()
    session.trust_env = False
    resp = session.get(url, timeout=120)
    resp.raise_for_status()
    return resp.text


def main() -> None:
    args = parse_args()
    organism = args.organism
    base_url = args.base_url.rstrip("/")
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    pathway_text = get_text(f"{base_url}/list/pathway/{organism}")
    link_text = get_text(f"{base_url}/link/pathway/{organism}")

    (outdir / "raw_kegg_list_pathway.txt").write_text(pathway_text, encoding="utf-8")
    (outdir / "raw_kegg_link_pathway.txt").write_text(link_text, encoding="utf-8")

    term2name_rows = []
    for line in pathway_text.splitlines():
        if not line.strip():
            continue
        term, desc = line.split("\t", 1)
        term2name_rows.append(
            {
                "term": term.replace("path:", ""),
                "name": desc,
            }
        )
    term2name = pd.DataFrame(term2name_rows).drop_duplicates()
    term2name.to_csv(outdir / "kegg_term2name.tsv", sep="\t", index=False)

    term2gene_rows = []
    for line in link_text.splitlines():
        if not line.strip():
            continue
        gene, term = line.split("\t", 1)
        gene = gene.replace(f"{organism}:", "")
        term = term.replace("path:", "")
        term2gene_rows.append({"term": term, "gene": gene})
    term2gene = pd.DataFrame(term2gene_rows).drop_duplicates().sort_values(["term", "gene"], kind="stable")
    term2gene.to_csv(outdir / "kegg_term2gene.tsv", sep="\t", index=False)

    summary = pd.DataFrame(
        [
            {
                "organism": organism,
                "pathway_count": int(term2name["term"].nunique()),
                "gene_count": int(term2gene["gene"].nunique()),
                "gene_pathway_pairs": int(len(term2gene)),
            }
        ]
    )
    summary.to_csv(outdir / "kegg_snapshot_summary.tsv", sep="\t", index=False)

    readme = [
        "# KEGG snapshot",
        "",
        "- source: official KEGG REST",
        f"- base_url: {base_url}",
        f"- organism: {organism}",
        "- files: kegg_term2gene.tsv, kegg_term2name.tsv, raw rest outputs",
    ]
    (outdir / "README.txt").write_text("\n".join(readme) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
