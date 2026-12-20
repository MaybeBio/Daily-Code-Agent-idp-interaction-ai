#!/usr/bin/env python3
"""
Supplementary manifests S1-S5 (written to supplementary/manifests/).

  S1_uniprot_accession_manifest.tsv  accessions, region/window counts, protein length, accession split,
                                     25% and 30% homology cluster and split
  S2_region_window_manifest.tsv      windows with their region, DisProt IDs, boundaries and mask counts
  S3_homology_clusters_{25,30}pct.tsv  one row per protein: cluster, size, representative (longest member), split
  S4_pdb_chain_mapping.tsv           region -> PDB entry, chain and match tier
  S5_region_coverage_masks.tsv       coordinate coverage and struct/angle mask counts per region

Needs the dataset, its index, the accession split and, for the cluster columns and S3,
the output of preprocessing/homology_split.py.
"""
import argparse
import json
import os
import sys
from collections import defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import REPO_ROOT, load_config, resolve  # noqa: E402
from disprot_spmnet.data.dataset import IDRData  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--all", action="store_true",
                    help="also rewrite S2, S4 and S5 (the released ones carry extra columns from the matching step)")
    ap.add_argument("--out", default=os.path.join(REPO_ROOT, "supplementary", "manifests"))
    a = ap.parse_args()
    cfg = load_config(a.config)
    os.makedirs(a.out, exist_ok=True)
    split_dir = resolve(cfg["data"]["splits_dir"])

    data = IDRData(resolve(cfg["data"]["dataset"]), resolve(cfg["data"]["index"]))
    idx = data.index.copy()
    acc_split = json.load(open(os.path.join(split_dir, "accession_split.json")))
    set_of_sample = {sid: s for s in ("train", "val", "test") for sid in acc_split[s]}
    assigns = {}
    for T, tag in ((25, ""), (30, "_30pct")):
        p = os.path.join(split_dir, f"cluster_assignment{tag}.json")
        if os.path.exists(p):
            assigns[T] = json.load(open(p))
    if not assigns:
        print("no homology split yet: S1 cluster columns stay empty and S3 is skipped")
    length = {}
    fasta = os.path.join(split_dir, "idr_seqs.fasta")
    if os.path.exists(fasta):
        name = None
        for line in open(fasta):
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                length[name] = 0
            elif name:
                length[name] += len(line)

    idx["accession_split"] = idx["sample_id"].map(set_of_sample)
    idx["n_residues"] = data.lengths
    idx["n_struct"] = data.struct.sum(1)
    idx["n_angle"] = data.angle.sum(1)

    # S1
    s1 = idx.groupby("uniprot_acc").agg(n_regions=("primary_id", "nunique"), n_windows=("sample_id", "size"),
                                        n_residues=("n_residues", "sum"),
                                        region_ids=("primary_id", lambda x: ";".join(sorted(set(x)))),
                                        accession_split=("accession_split", "first")).reset_index()
    for T, assign in assigns.items():
        s1[f"cluster{T}"] = s1["uniprot_acc"].map(lambda x: assign[x]["cluster"] if x in assign else "")
        s1[f"cluster{T}_split"] = s1["uniprot_acc"].map(lambda x: assign[x]["set"] if x in assign else "")
    s1["protein_length"] = s1["uniprot_acc"].map(lambda x: length.get(x, ""))
    s1.to_csv(os.path.join(a.out, "S1_uniprot_accession_manifest.tsv"), sep="\t", index=False)

    # S2: one row per window, with its region and mask counts
    s2 = idx[["sample_id", "primary_id", "region_id", "disprot_id", "uniprot_acc", "region_start", "region_end",
              "positions_in_region", "n_residues", "n_struct", "n_angle", "accession_split"]].rename(
        columns={"sample_id": "window_id", "n_residues": "mask", "n_struct": "struct_mask", "n_angle": "angle_mask"})
    if a.all:
        s2.to_csv(os.path.join(a.out, "S2_region_window_manifest.tsv"), sep="\t", index=False)

    # S3: one row per protein, grouped by cluster; the longest member represents the cluster
    n_clusters = {}
    for T, assign in assigns.items():
        members = defaultdict(list)
        for acc, v in assign.items():
            members[v["cluster"]].append(acc)
        rows = []
        for c in sorted(members):
            m = sorted(members[c], key=lambda x: (-length.get(x, 0), x))
            for acc in m:
                rows.append(dict(cluster=c, cluster_size=len(m), representative=m[0], uniprot_acc=acc,
                                 is_representative="yes" if acc == m[0] else "no",
                                 protein_length=length.get(acc, ""), split=assign[acc]["set"]))
        pd.DataFrame(rows).to_csv(os.path.join(a.out, f"S3_homology_clusters_{T}pct.tsv"), sep="\t", index=False)
        n_clusters[T] = len(members)

    # S4
    s4 = idx.groupby("primary_id", sort=False).agg(region_id=("region_id", "first"),
                                                   uniprot_acc=("uniprot_acc", "first"),
                                                   pdb_chain=("pdb_chain", "first"),
                                                   match_tier=("match_type", "first")).reset_index()
    s4[["pdb_id", "chain"]] = s4["pdb_chain"].str.split("_", n=1, expand=True)
    if a.all:
        s4.drop(columns="pdb_chain").to_csv(os.path.join(a.out, "S4_pdb_chain_mapping.tsv"), sep="\t", index=False)

    # S5
    s5 = idx.groupby("primary_id", sort=False).agg(n_residues=("n_residues", "sum"), struct_mask=("n_struct", "sum"),
                                                   angle_mask=("n_angle", "sum")).reset_index()
    s5["coordinate_coverage"] = (s5["struct_mask"] / s5["n_residues"]).round(4)
    if a.all:
        s5.to_csv(os.path.join(a.out, "S5_region_coverage_masks.tsv"), sep="\t", index=False)

    print(f"S1 {len(s1)} accessions | S2 {s2['primary_id'].nunique()} regions, {len(s2)} windows | "
          f"S3 {n_clusters or 'not written'} | S4 {s4['pdb_id'].nunique()} PDB entries | "
          f"S5 struct {int(s5['struct_mask'].sum())}, angle {int(s5['angle_mask'].sum())}")
    print("tiers:", s4["match_tier"].value_counts().to_dict())
    print("written to", a.out)


if __name__ == "__main__":
    main()
