#!/usr/bin/env python3
"""
Build the fixed-length NumPy dataset from region_ss_final.txt and region_columns/IDP_n.txt.

Per residue, 41 columns:
  0-20   one-hot amino acid (ACDEFGHIKLMNPQRSTVWY + X)
  21-27  Meiler properties, standardized over the 20 amino acids
  28     unused (kept at 0 so older files stay compatible; no PSSM is computed)
  29-37  DSSP one-hot H G I E B T S C, and '-' for residues without coordinates
  38     RSA = min(1, ACC / maxASA)   (Tien et al. 2013, theoretical)
  39-40  phi/180, psi/180            (0 where DSSP reports 360)
Padding is all zeros. Regions longer than --length are cut into consecutive windows
(IDP_n_1, IDP_n_2, ...).

Outputs: <out>.npz, <out>_features.npy and <out>_index.tsv

Usage:
  python build_numpy_dataset.py --results pdb_match_results --out data/processed/idp_dataset_L200
"""
import argparse
import csv
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.constants import AA20, AA21, MAX_ASA, N_COLUMNS, SS9, meiler_standardized  # noqa: E402


def read_regions(path):
    regions, lines = [], open(path, errors="replace").read().split("\n")
    for i, line in enumerate(lines):
        if line.startswith("IDP_"):
            parts = [p.strip() for p in line.split(" | ")]
            m = re.match(r"(\S+)\s+(-?\d+)-(-?\d+)", parts[3])
            regions.append(dict(pid=parts[0], region_id=parts[1], disprot_id=parts[2],
                                uniprot=m.group(1), start=int(m.group(2)), end=int(m.group(3)),
                                pdb_chain=parts[4], match_type=parts[5], seq=lines[i + 1].strip()))
    return regions


def read_columns(path):
    return [line.rstrip("\n").split("\t") for line in open(path, errors="replace")
            if line.strip() and not line.startswith(("#", "REGION_AA"))]


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


def region_features(seq, cols, phys):
    feat = np.zeros((len(seq), N_COLUMNS), np.float32)
    smask = np.zeros(len(seq), np.float32)
    amask = np.zeros(len(seq), np.float32)
    for j, (aa, row) in enumerate(zip(seq, cols)):
        feat[j, AA21.index(aa) if aa in AA20 else 20] = 1
        if aa in phys:
            feat[j, 21:28] = phys[aa]
        ss = row[2] if len(row) > 2 else "-"
        feat[j, 29 + SS9.index(ss if ss in SS9 else "C")] = 1
        if ss == "-":
            continue
        smask[j] = 1
        struct_aa, acc = row[1].upper(), num(row[3])
        if acc is not None and struct_aa in MAX_ASA:
            feat[j, 38] = min(1.0, acc / MAX_ASA[struct_aa])
        phi, psi = num(row[7]), num(row[8])
        if phi is not None and psi is not None and abs(phi) < 360 and abs(psi) < 360:
            feat[j, 39], feat[j, 40] = phi / 180.0, psi / 180.0
            amask[j] = 1
    return feat, smask, amask


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="pdb_match_results")
    ap.add_argument("--regions-file", default="region_ss_final.txt")
    ap.add_argument("--columns-dir", default="region_columns")
    ap.add_argument("--length", type=int, default=200)
    ap.add_argument("--out", default="data/processed/idp_dataset_L200")
    a = ap.parse_args()

    L, phys = a.length, meiler_standardized()
    regions = read_regions(os.path.join(a.results, a.regions_file))
    samples, index = [], []
    for r in regions:
        cols = read_columns(os.path.join(a.results, a.columns_dir, r["pid"] + ".txt"))
        if len(cols) != len(r["seq"]):
            print(f"  {r['pid']}: {len(cols)} column rows for {len(r['seq'])} residues, skipped")
            continue
        feat, smask, amask = region_features(r["seq"], cols, phys)
        n_win = math.ceil(len(r["seq"]) / L)
        for k in range(n_win):
            s, e = k * L, min(len(r["seq"]), (k + 1) * L)
            sid = r["pid"] if n_win == 1 else f"{r['pid']}_{k + 1}"
            samples.append((sid, feat[s:e], smask[s:e], amask[s:e]))
            index.append([sid, r["pid"], r["region_id"], r["disprot_id"], r["uniprot"], r["start"], r["end"],
                          f"{s + 1}-{e}", e - s, r["pdb_chain"], r["match_type"]])

    n = len(samples)
    features = np.zeros((n, L, N_COLUMNS), np.float32)
    mask, struct_mask, angle_mask = (np.zeros((n, L), np.float32) for _ in range(3))
    for i, (_, f, sm, am) in enumerate(samples):
        features[i, :len(f)] = f
        mask[i, :len(f)] = 1
        struct_mask[i, :len(f)] = sm
        angle_mask[i, :len(f)] = am
    ids = np.array([s[0] for s in samples])

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    np.savez_compressed(a.out + ".npz", features=features, mask=mask, struct_mask=struct_mask,
                        angle_mask=angle_mask, ids=ids)
    np.save(a.out + "_features.npy", features)
    with open(a.out + "_index.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample_id", "primary_id", "region_id", "disprot_id", "uniprot_acc", "region_start",
                    "region_end", "positions_in_region", "length", "pdb_chain", "match_type"])
        w.writerows(index)

    print(f"{n} samples from {len(regions)} regions, array {features.shape}")
    print(f"residues {int(mask.sum())}, with DSSP/RSA {int(struct_mask.sum())}, with phi/psi {int(angle_mask.sum())}")


if __name__ == "__main__":
    main()
