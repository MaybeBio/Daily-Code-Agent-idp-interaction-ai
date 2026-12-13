"""ESM-2 650M features for every protein in Data/sequences.fasta.

For each protein writes, under Data/Features/esm2_650M/:
  <protein>_attn_apc.npy   float16, shape (660, L, L): 33 layers x 20 heads.
                           Each map has the BOS/EOS tokens removed, is symmetrised
                           (A + A^T) and APC-corrected, the same preprocessing ESM's
                           own contact head applies before its logistic regression.
  <protein>_emb33.npy      float32, shape (L, 1280): final-layer residue embeddings.

Uses the cached weights in ~/.cache/torch/hub/checkpoints (no download if present).
"""
import pathlib

import numpy as np
import torch
import esm

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "Data" / "Features" / "esm2_650M"


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        elif line:
            seqs[name] += line
    return seqs


def apc(a):
    """Average product correction over the last two axes."""
    a1 = a.sum(-1, keepdims=True)
    a2 = a.sum(-2, keepdims=True)
    return a - a1 * a2 / a.sum((-1, -2), keepdims=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    model.eval()
    convert = alphabet.get_batch_converter()
    for name, seq in read_fasta(ROOT / "Data" / "sequences.fasta").items():
        _, _, toks = convert([(name, seq)])
        with torch.no_grad():
            out = model(toks, repr_layers=[33], need_head_weights=True)
        L = len(seq)
        att = out["attentions"][0, :, :, 1:L + 1, 1:L + 1]          # (33, 20, L, L), drop BOS/EOS
        att = att + att.transpose(-1, -2)
        att = apc(att).reshape(-1, L, L).numpy().astype(np.float16)  # (660, L, L)
        emb = out["representations"][33][0, 1:L + 1].numpy().astype(np.float32)
        np.save(OUT / f"{name}_attn_apc.npy", att)
        np.save(OUT / f"{name}_emb33.npy", emb)
        print(f"{name:5} L={L:3}  attn {att.shape}  emb {emb.shape}")


if __name__ == "__main__":
    main()
