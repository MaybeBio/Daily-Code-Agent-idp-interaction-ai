#!/usr/bin/env python3
"""
Offline check of the dataset, the splits and the manifests.

  python scripts/verify_dataset.py

Recounts everything from the arrays and prints it next to the expected totals; the split
tables are computed, not read from anywhere.
"""
import argparse
import json
import os
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import load_config, resolve  # noqa: E402
from disprot_spmnet.constants import SS8  # noqa: E402
from disprot_spmnet.data.dataset import IDRData  # noqa: E402
from disprot_spmnet.data.splits import load_split  # noqa: E402

EXPECTED = dict(samples=2534, residues=70_920, struct_residues=68_882, angle_residues=64_549)


def table(data, split, units=None):
    for name, ix in zip(("train", "val", "test"), split):
        row = (f"  {name:5s} proteins {len(set(data.accessions[ix])):4d}  regions {len(set(data.regions[ix])):4d}  "
               f"windows {len(ix):4d}  residues {int(data.mask[ix].sum()):6d}  DSSP {int(data.struct[ix].sum()):6d}  "
               f"phi/psi {int(data.angle[ix].sum()):6d}")
        if units is not None:
            row = f"  clusters {len({units[a] for a in data.accessions[ix]}):4d}" + row
        print(row)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    a = ap.parse_args()
    cfg = load_config(a.config)
    data = IDRData(resolve(cfg["data"]["dataset"]), resolve(cfg["data"]["index"]))
    ok = True

    s = data.summary()
    for k, v in EXPECTED.items():
        flag = "ok" if s[k] == v else "MISMATCH"
        ok &= s[k] == v
        print(f"{k:16s} {s[k]:7d}  (expected {v})  {flag}")
    print(f"{'no coordinates':16s} {int((data.mask & ~data.struct).sum()):7d}")
    print(f"{'proteins':16s} {len(set(data.accessions)):7d}")
    print(f"{'regions':16s} {len(set(data.regions)):7d}")
    print("tiers:", dict(Counter(data.index.drop_duplicates('primary_id')['match_type'])))
    counts = Counter(data.ss8[data.struct].tolist())
    print("SS8 counts:", {SS8[i]: counts[i] for i in range(8)})

    split_dir = resolve(cfg["data"]["splits_dir"])
    acc_json = os.path.join(split_dir, "accession_split.json")
    if os.path.exists(acc_json):
        sp = load_split(acc_json, data.ids)
        print("\naccession-grouped split")
        table(data, sp)
        acc = data.accessions
        if set(acc[sp[0]]) & set(acc[sp[2]]) or set(acc[sp[1]]) & set(acc[sp[2]]) or set(acc[sp[0]]) & set(acc[sp[1]]):
            print("  LEAK: an accession appears in two sets")
            ok = False
    else:
        print("\nno accession split yet (python preprocessing/make_splits.py accession)")

    cl_json = os.path.join(split_dir, "cluster_split.json")
    if os.path.exists(cl_json):
        assign = json.load(open(os.path.join(split_dir, "cluster_assignment.json")))
        units = {k: v["cluster"] for k, v in assign.items()}
        print("\nhomology-separated split (25% identity)")
        table(data, load_split(cl_json, data.ids), units)
    else:
        print("no homology split yet (see preprocessing/homology_split.py)")

    print("\nall checks passed" if ok else "\nSOME CHECKS FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
