#!/usr/bin/env python3
"""
ProtT5-XL-U50 embeddings for every sample of the dataset (full-protein context).

Usage:
  python preprocessing/compute_embeddings.py                       # paths from configs/default.yaml
  python preprocessing/compute_embeddings.py --out data/embeddings/prott5_L200.npy

Needs a GPU for a reasonable run time (about 10-30 min on a T4). Full UniProt sequences are
downloaded once into data/raw/uniprot/.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import load_config, resolve  # noqa: E402
from disprot_spmnet.data.dataset import IDRData  # noqa: E402
from disprot_spmnet.embeddings import CONTEXT, PROTT5, ProtT5, embed_dataset  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--model", default=PROTT5)
    ap.add_argument("--context", type=int, default=CONTEXT)
    a = ap.parse_args()

    cfg = load_config(a.config)
    data = IDRData(resolve(cfg["data"]["dataset"]), resolve(cfg["data"]["index"]))
    out = resolve(a.out or cfg["data"]["embeddings"])
    os.makedirs(os.path.dirname(out), exist_ok=True)

    encoder = ProtT5(a.model)
    emb, how = embed_dataset(data, data.sequences(), resolve(cfg["data"]["uniprot_dir"]), encoder, a.context)
    np.save(out, emb)
    with open(out.replace(".npy", "_context.json"), "w") as f:
        json.dump(how, f, indent=1)
    print("saved", out, emb.shape, "| placement:", how)


if __name__ == "__main__":
    main()
