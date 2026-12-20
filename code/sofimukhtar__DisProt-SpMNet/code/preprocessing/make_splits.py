#!/usr/bin/env python3
"""
Train/validation/test splits.

  1. Accession-grouped split (70:15:15, whole UniProt accessions per set):
       python preprocessing/make_splits.py accession
     The first run draws the grouped split with the configured seed (42) and saves it to
     data/splits/accession_split_assignment.tsv; later runs reuse that file (--regenerate draws again).

  2. Sequence-clustered split at 30% identity:
       python preprocessing/make_splits.py fasta            # writes data/splits/idr_seqs.fasta
       python preprocessing/all_pairs_alignment.py 3600     # rerun until all chunks exist
       python preprocessing/homology_split.py               # 25% and 30% homology-separated splits
     Clusters are split 70:15:15 by count; all members of a cluster, and so all regions and
     windows of each protein, stay in one set.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import load_config, resolve  # noqa: E402
from disprot_spmnet.data.dataset import IDRData  # noqa: E402
from disprot_spmnet.data.splits import cluster_split, grouped_split, read_cdhit_clusters, save_split  # noqa: E402
from disprot_spmnet.embeddings import fetch_uniprot  # noqa: E402


def describe(data, name, tr, va, te):
    acc = data.accessions
    for set_name, ix in (("train", tr), ("val", va), ("test", te)):
        print(f"  {name:9s} {set_name:5s}: {len(ix):5d} windows, {len(set(acc[ix])):5d} proteins, "
              f"{len(set(data.regions[ix])):5d} regions, {int(data.mask[ix].sum()):6d} residues, "
              f"{int(data.struct[ix].sum()):6d} with DSSP, {int(data.angle[ix].sum()):6d} with phi/psi")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["accession", "fasta", "cluster"])
    ap.add_argument("--config", default=None)
    ap.add_argument("--clstr", default=None)
    ap.add_argument("--assignment", default=None, help="TSV with uniprot_acc and set columns")
    ap.add_argument("--regenerate", action="store_true", help="ignore the fixed assignment file")
    a = ap.parse_args()

    cfg = load_config(a.config)
    data = IDRData(resolve(cfg["data"]["dataset"]), resolve(cfg["data"]["index"]))
    out_dir = resolve(cfg["data"]["splits_dir"])
    os.makedirs(out_dir, exist_ok=True)
    frac, seed = tuple(cfg["split"]["fractions"]), cfg["split"]["seed"]

    if a.step == "accession":
        fixed = a.assignment or os.path.join(out_dir, "accession_split_assignment.tsv")
        if os.path.exists(fixed) and not a.regenerate:
            set_of = dict(line.rstrip("\n").split("\t") for line in list(open(fixed))[1:])
            missing = sorted(set(data.accessions) - set(set_of))
            if missing:
                sys.exit(f"{len(missing)} accessions are not in {fixed}, e.g. {missing[:5]}")
            labels = np.array([set_of[x] for x in data.accessions])
            tr, va, te = (np.where(labels == s)[0] for s in ("train", "val", "test"))
            source = os.path.basename(fixed)
        else:
            tr, va, te = grouped_split(data.accessions, frac, seed)
            source = f"grouped_split(seed={seed})"
            with open(fixed, "w") as f:
                f.write("uniprot_acc\tset\n")
                for ix, name in ((tr, "train"), (va, "val"), (te, "test")):
                    for acc in sorted(set(data.accessions[ix])):
                        f.write(f"{acc}\t{name}\n")
        assert not (set(data.accessions[tr]) & set(data.accessions[va]) or set(data.accessions[tr]) & set(data.accessions[te])
                    or set(data.accessions[va]) & set(data.accessions[te]))
        save_split(os.path.join(out_dir, "accession_split.json"), data.ids, tr, va, te, protocol="accession",
                   source=source)
        describe(data, "accession", tr, va, te)

    elif a.step == "fasta":
        path = os.path.join(out_dir, "idr_seqs.fasta")
        missing = []
        with open(path, "w") as f:
            for acc in sorted(set(data.accessions)):
                seq = fetch_uniprot(acc, resolve(cfg["data"]["uniprot_dir"]))
                if seq:
                    f.write(f">{acc}\n{seq}\n")
                else:
                    missing.append(acc)
        print(f"wrote {path}; accessions without a sequence: {missing or 'none'}")
        print("next: python preprocessing/all_pairs_alignment.py, then python preprocessing/homology_split.py")

    else:
        clstr = a.clstr or os.path.join(out_dir, "cdhit_c03.clstr")
        cluster_of = read_cdhit_clusters(clstr)
        missing = sorted(set(data.accessions) - set(cluster_of))
        if missing:
            sys.exit(f"{len(missing)} accessions are not in {clstr}, e.g. {missing[:5]}")
        names = cluster_split(cluster_of, frac, seed)
        set_of = np.array([names[cluster_of[acc]] for acc in data.accessions])
        tr, va, te = (np.where(set_of == s)[0] for s in ("train", "val", "test"))
        counts = {s: sum(1 for v in names.values() if v == s) for s in ("train", "val", "test")}
        save_split(os.path.join(out_dir, "cluster_split.json"), data.ids, tr, va, te, protocol="cdhit_c03",
                   seed=seed, clusters=counts)
        with open(os.path.join(out_dir, "cluster_assignment.json"), "w") as f:
            json.dump({acc: {"cluster": cluster_of[acc], "set": names[cluster_of[acc]]}
                       for acc in sorted(set(data.accessions))}, f, indent=1)
        print(f"{len(names)} clusters: {counts}")
        describe(data, "cluster", tr, va, te)


if __name__ == "__main__":
    main()
