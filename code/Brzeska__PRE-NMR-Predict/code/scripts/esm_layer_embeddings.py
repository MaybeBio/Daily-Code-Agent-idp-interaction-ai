"""ESM-2 650M residue embeddings from every layer, for every protein in Data/sequences.fasta.

Writes Data/Features/esm2_650M/<protein>_emb_layers.npy, float32, shape (34, L, 1280):
  index 0      token embedding (before any transformer layer; depends only on amino-acid identity)
  index 1..32  residual stream after transformer layer k (no final layer norm)
  index 33     final layer after ESM's last layer norm (identical to <protein>_emb33.npy)
BOS/EOS positions are dropped, so row j is residue j+1.
Checks layer 33 against the existing _emb33.npy written by esm_features.py.
"""
import pathlib

import numpy as np
import torch
import esm

from esm_features import read_fasta

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "Data" / "Features" / "esm2_650M"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    model.eval()
    convert = alphabet.get_batch_converter()
    layers = list(range(model.num_layers + 1))                    # 0..33
    for name, seq in read_fasta(ROOT / "Data" / "sequences.fasta").items():
        _, _, toks = convert([(name, seq)])
        with torch.no_grad():
            out = model(toks, repr_layers=layers)
        L = len(seq)
        emb = np.stack([out["representations"][k][0, 1:L + 1].numpy() for k in layers]).astype(np.float32)
        old = OUT / f"{name}_emb33.npy"
        if old.exists():
            err = np.abs(np.load(old) - emb[33]).max()
            assert err < 1e-4, f"{name}: layer 33 differs from {old.name} by {err}"
        np.save(OUT / f"{name}_emb_layers.npy", emb)
        print(f"{name:5} L={L:3}  {emb.shape}  layer-33 check vs _emb33.npy: max diff "
              f"{err if old.exists() else float('nan'):.1e}")


if __name__ == "__main__":
    main()
