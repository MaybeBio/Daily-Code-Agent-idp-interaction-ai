#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


GO_DATASET_MAP = {
    "arath": "athaliana_eg_gene",
    "osat_jap": "osativa_eg_gene",
    "zmays": "zmays_eg_gene",
    "bdist": "bdistachyon_eg_gene",
    "mtrunc": "mtruncatula_eg_gene",
    "mpoly": "mpolymorpha_eg_gene",
    "ppatens": "ppatens_eg_gene",
    "smoell": "smoellendorffii_eg_gene",
    "atrich": "atrichopoda_eg_gene",
    "bnapus": "bnapus_eg_gene",
    "sbicol": "sbicolor_eg_gene",
    "hvulg": "hvulgare_eg_gene",
    "oind_asm465": "oindica_eg_gene",
    "osat_mh63": "osmh63_eg_gene",
    "osat_ir64": "osir64_eg_gene",
    "osat_zs97": "oszs97_eg_gene",
    "gmax": "gmax_eg_gene",
    "slyc": "slycopersicum_eg_gene",
    "stub": "stuberosum_eg_gene",
    "taes": "taestivum_eg_gene",
}

KEGG_CODE_MAP = {
    "arath": "ath",
    "osat_jap": "osa",
    "zmays": "zma",
    "bdist": "bdi",
    "mtrunc": "mtr",
    "ppatens": "ppp",
    "smoell": "smo",
    "atrich": "atr",
    "bnapus": "bna",
    "sbicol": "sbi",
    "hvulg": "hvg",
    "gmax": "gmx",
    "slyc": "sly",
    "stub": "sot",
    "taes": "taes",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species-manifest", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--go-fetch-host", default="https://plants.ensembl.org")
    args = parser.parse_args()

    species_manifest = Path(args.species_manifest).resolve()
    out_tsv = Path(args.out_tsv).resolve()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    species_df = pd.read_csv(species_manifest, sep="\t")
    rows = []
    for row in species_df.to_dict(orient="records"):
        panel_id = row["panel_id"]
        go_dataset = GO_DATASET_MAP.get(panel_id)
        if go_dataset is None:
            raise SystemExit(f"Missing GO dataset mapping for panel_id={panel_id}")
        if panel_id == "arath":
            go_candidate_key = "tair_locus"
        else:
            go_candidate_key = "ensembl_peptide_id"

        kegg_code = KEGG_CODE_MAP.get(panel_id, "")
        if kegg_code:
            if panel_id == "arath":
                kegg_key_strategy = "direct_tair"
            else:
                kegg_key_strategy = "entrezgene_via_biomart"
            status_note = "direct_kegg_confirmed"
            if panel_id == "arath":
                go_attributes = (
                    "tair_locus,ensembl_gene_id,ensembl_peptide_id,protein_id,entrezgene_id,go_id,name_1006,namespace_1003,go_linkage_type"
                )
            else:
                go_attributes = (
                    "ensembl_gene_id,ensembl_peptide_id,protein_id,entrezgene_id,go_id,name_1006,namespace_1003,go_linkage_type"
                )
        else:
            kegg_key_strategy = "no_direct_kegg"
            status_note = "go_only_mainline_kegg_deferred"
            if panel_id == "arath":
                go_attributes = (
                    "tair_locus,ensembl_gene_id,ensembl_peptide_id,protein_id,go_id,name_1006,namespace_1003,go_linkage_type"
                )
            else:
                go_attributes = (
                    "ensembl_gene_id,ensembl_peptide_id,protein_id,go_id,name_1006,namespace_1003,go_linkage_type"
                )

        rows.append(
            {
                "panel_id": panel_id,
                "scientific_label": row["scientific_label"],
                "go_dataset": go_dataset,
                "go_fetch_host": args.go_fetch_host,
                "go_attributes": go_attributes,
                "go_candidate_key": go_candidate_key,
                "kegg_code": kegg_code,
                "kegg_key_strategy": kegg_key_strategy,
                "status_note": status_note,
            }
        )

    out_df = pd.DataFrame(rows).sort_values("panel_id").reset_index(drop=True)
    out_df.to_csv(out_tsv, sep="\t", index=False)


if __name__ == "__main__":
    main()
