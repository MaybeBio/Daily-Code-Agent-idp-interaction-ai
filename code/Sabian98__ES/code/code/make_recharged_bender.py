"""
make_recharged_bender.py

Build a BENDER_BIO-format CSV whose targets come from Mpipi-Recharged instead of
CALVADOS-2, for a control asking whether the conclusions hold under an
independent force field.

Everything except the ten target columns is copied from BENDER_BIO.csv, so
sequence, kingdom and cluster_id are identical and make_splits() gives the same
train/val/test/OOD split for every seed. The only change between the CALVADOS-2
run and this run is the labels.

Recharged labels: Traj Level Analysis/Analysis_FDT_RECHARGED/recharged_300K_features.csv
(10,282 runs from /path/to/MPIPI_Recharged/300K, one DCD each,
second half of each trajectory, 1,000 frames; same bender_common geometry and Flory
code as BENDER_BIO).

Usage:
  python make_recharged_bender.py --policy keep_all
  python make_recharged_bender.py --policy <other>   # see apply_quality_policy
"""

import argparse
import hashlib
import json
import os

import pandas as pd

NAS = "/path/to/projects"
BIO = f"{NAS}/BENDER-BIO/BENDER_BIO.csv"
RECH = (f"{NAS}/BENDER-MT/analysis/Traj Level Analysis/Analysis_FDT_RECHARGED/"
        "recharged_300K_features.csv")
OUT_DIR = f"{NAS}/BENDER-BIO"

TARGETS = ["rg", "ree", "nu", "delta", "A0",
           "global_efficiency", "fragmentation_index", "avg_clustering",
           "transitivity", "degree_assortativity"]
# per-target uncertainty columns carried along so nothing CALVADOS-2 survives
ERRS = ["rg_err", "ree_err", "nu_err", "delta_err", "nu_fit_err", "nu_block_se",
        "nu_legacy", "nu_legacy_r2", "nu_r2_pass"]


def apply_quality_policy(df, policy):
    """
    df has one row per BENDER_BIO sequence with Recharged targets already swapped in,
    plus two boolean columns:
      nu_ok_cal  : CALVADOS-2 Flory fit passed (BENDER_BIO nu_r2_pass)
      nu_ok_rech : Recharged Flory fit passed (538 vs 982 failures among <=256 aa)
    Return the rows to keep.
    """
    if policy == "keep_all":          # same protocol as the CALVADOS-2 run; split identical
        return df
    if policy == "both_pass":         # sensitivity only: changes the split
        return df[df["nu_ok_cal"] & df["nu_ok_rech"]]
    raise ValueError(f"unknown policy {policy!r} (keep_all | both_pass)")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--policy", default="keep_all")
    args = ap.parse_args()

    bio = pd.read_csv(BIO, low_memory=False)
    rech = pd.read_csv(RECH, low_memory=False).set_index("UniProt_ID")
    assert set(bio.UniProt_ID) == set(rech.index), "ID sets differ"
    assert (rech.status == "ok").all()

    out = bio.copy()
    out["nu_ok_cal"] = out["nu_r2_pass"].astype(str) == "True"
    cols = [c for c in TARGETS + ERRS if c in out.columns and c in rech.columns]
    for c in cols:
        out[c] = out["UniProt_ID"].map(rech[c]).values
    out["nu_ok_rech"] = out["nu_r2_pass"].astype(str) == "True"
    out["label_source"] = "Mpipi-Recharged 300K"

    n0 = len(out)
    out = apply_quality_policy(out, args.policy).reset_index(drop=True)
    short = out["sequence"].str.len() <= 256
    print(f"kept {len(out)}/{n0}; <=256 aa: {short.sum()} "
          f"(viruses {(short & (out.kingdom == 'Viruses')).sum()})")

    path = os.path.join(OUT_DIR, f"BENDER_BIO_recharged_{args.policy}.csv")
    out.to_csv(path, index=False)
    prov = {"output": path, "policy": args.policy, "rows": len(out),
            "replaced_columns": cols, "bio": BIO, "bio_sha256": sha(BIO),
            "recharged": RECH, "recharged_sha256": sha(RECH),
            "script_sha256": sha(__file__)}
    with open(path + ".provenance.json", "w") as f:
        json.dump(prov, f, indent=2)
    print("wrote", path)


if __name__ == "__main__":
    main()
