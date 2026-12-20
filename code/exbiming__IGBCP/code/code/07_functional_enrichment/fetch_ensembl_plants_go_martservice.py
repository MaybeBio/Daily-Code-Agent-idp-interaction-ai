#!/usr/bin/env python3
"""Fetch Ensembl Plants GO annotations through official martservice.

This script exists because local biomaRt access can fail on some machines due to
TLS/library issues. The formal source remains the official Ensembl Plants
BioMart martservice endpoint.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from urllib.parse import urlencode

import requests


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-meta", required=True)
    parser.add_argument("--host", default="https://plants.ensembl.org")
    parser.add_argument(
        "--attributes",
        default="ensembl_gene_id,ensembl_peptide_id,protein_id,go_id,name_1006,namespace_1003,go_linkage_type",
        help="Comma-separated BioMart attribute names in fetch order.",
    )
    return parser.parse_args()


def build_query_xml(dataset: str, attrs: list[str]) -> str:
    attr_xml = "\n".join(f'    <Attribute name="{a}" />' for a in attrs)
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="plants_mart" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">
  <Dataset name="{dataset}" interface="default">
{attr_xml}
  </Dataset>
</Query>
"""


def main() -> None:
    args = parse_args()
    out_tsv = Path(args.out_tsv).resolve()
    out_meta = Path(args.out_meta).resolve()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_meta.parent.mkdir(parents=True, exist_ok=True)

    attrs = [x.strip() for x in args.attributes.split(",") if x.strip()]
    if not attrs:
        raise SystemExit("No BioMart attributes were provided.")

    query_xml = build_query_xml(args.dataset, attrs)
    endpoint = f"{args.host.rstrip('/')}/biomart/martservice"
    session = requests.Session()
    session.trust_env = False
    response = session.get(endpoint, params={"query": query_xml}, timeout=120)
    response.raise_for_status()
    text = response.text
    if "Query ERROR" in text:
        raise SystemExit(text[:1000])

    out_tsv.write_text(text, encoding="utf-8")
    meta_lines = [
        "# Ensembl Plants GO martservice fetch",
        f"- host: {args.host}",
        f"- dataset: {args.dataset}",
        f"- endpoint: {endpoint}",
        f"- rows_including_header: {len(text.splitlines())}",
        f"- attributes: {', '.join(attrs)}",
        "",
        "## query_xml",
        query_xml.strip(),
        "",
        "## encoded_query_preview",
        f"{endpoint}?{urlencode({'query': query_xml})[:500]}...",
    ]
    out_meta.write_text("\n".join(meta_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
