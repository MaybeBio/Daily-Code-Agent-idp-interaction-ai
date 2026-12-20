"""
export_splits.py — write the split definitions used by every arm to one CSV.

Applies the same filter (all five geometric and five contact-network targets present,
length <= 256 aa) and the same cluster-aware split as finetune_arms.py, local_probes.py
and descriptor_baseline.py. Viral sequences form the out-of-distribution test set for
every seed; the remaining sequences are split by cluster 80/10/10 with the seed.

    python export_splits.py --bender ../data/BENDER_BIO.csv --out ../splits/splits.csv

Columns: UniProt_ID, kingdom, cluster_id, length, sequence, split_seed<s> for each seed,
with values train / val / test / ood.
"""

import argparse
import os

import pandas as pd

from finetune_arms import load_data, make_splits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bender", required=True)
    ap.add_argument("--out", default="../splits/splits.csv")
    ap.add_argument("--seeds", type=int, nargs="+", default=[42, 67, 93])
    a = ap.parse_args()

    df = load_data(a.bender)
    is_ood = df["kingdom"] == "Viruses"
    non_ood = df[~is_ood].assign(_row=lambda d: d.index)    # row id survives the split
    out = df[["UniProt_ID", "kingdom", "cluster_id", "sequence"]].copy()
    out["cluster_id"] = out["cluster_id"].astype("Int64")
    out.insert(3, "length", df["sequence"].str.len())
    for s in a.seeds:
        train, val, test = make_splits(non_ood, seed=s)
        lab = pd.Series("ood", index=df.index)
        for name, part in (("train", train), ("val", val), ("test", test)):
            lab.loc[part["_row"].values] = name
        out[f"split_seed{s}"] = lab.values
        print(f"seed {s}: " + ", ".join(f"{k} {v}" for k, v in lab.value_counts().items()))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    out.to_csv(a.out, index=False)
    print("wrote", a.out, f"({len(out)} sequences)")


if __name__ == "__main__":
    main()
