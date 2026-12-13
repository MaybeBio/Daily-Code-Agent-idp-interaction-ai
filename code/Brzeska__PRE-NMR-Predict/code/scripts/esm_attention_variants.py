"""ESM-2 650M attention maps WITHOUT the contact-head preprocessing, for every protein in Data/sequences.fasta.

esm_features.py saves apc(A + A^T) (symmetrised, then APC), as ESM's contact head uses. This script saves the
other three combinations, same layout (660, L, L) = 33 layers x 20 heads, BOS/EOS dropped, float16:
  <protein>_attn_sym.npy      A + A^T          symmetrised, no APC
  <protein>_attn_dirapc.npy   apc(A)           not symmetrised (A[s, i] = attention from s to i), APC per map
  <protein>_attn_raw.npy      A                not symmetrised, no APC (raw attention probabilities)
Also recomputes apc(A + A^T) and checks it equals the existing <protein>_attn_apc.npy bit for bit.
"""
import pathlib

import numpy as np
import torch
import esm

from esm_features import read_fasta, apc

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "Data" / "Features" / "esm2_650M"


def main():
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    model.eval()
    convert = alphabet.get_batch_converter()
    for name, seq in read_fasta(ROOT / "Data" / "sequences.fasta").items():
        _, _, toks = convert([(name, seq)])
        with torch.no_grad():
            out = model(toks, repr_layers=[33], need_head_weights=True)
        L = len(seq)
        A = out["attentions"][0, :, :, 1:L + 1, 1:L + 1]                 # (33, 20, L, L), same slice as esm_features
        sym = A + A.transpose(-1, -2)
        ref = np.load(OUT / f"{name}_attn_apc.npy")
        same = np.array_equal(apc(sym).reshape(-1, L, L).numpy().astype(np.float16), ref)
        assert same, f"{name}: recomputed apc(A + A^T) differs from {name}_attn_apc.npy"
        np.save(OUT / f"{name}_attn_sym.npy", sym.reshape(-1, L, L).numpy().astype(np.float16))
        np.save(OUT / f"{name}_attn_dirapc.npy", apc(A).reshape(-1, L, L).numpy().astype(np.float16))
        np.save(OUT / f"{name}_attn_raw.npy", A.reshape(-1, L, L).numpy().astype(np.float16))
        print(f"{name:5} L={L:3}  saved sym / dirapc / raw  (apc(A+A^T) matches existing file: {same})")


if __name__ == "__main__":
    main()
