"""
kappa_decoding_preds.py

Per-sequence linear decoding of kappa on the viral sequences, for the scatter in Figure 3 of the journal
version. Same embeddings, split and ridge probe as local_probes.py (charge decoding), seed 42 only, for
mean-pooled IDP-ESM2-8M and random-weight ESM2-8M embeddings. Kappa is undefined for sequences without both
charge types, which are left out.

  python kappa_decoding_preds.py --bender BENDER_BIO.csv --out probe_analyses_10282

Writes kappa_decoding_preds_s42.csv (UniProt_ID, kappa_true, pred_IDP-ESM2-8M, pred_random-init).
"""

import argparse
import os

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import r2_score
from transformers import AutoModelForMaskedLM, AutoTokenizer

from finetune_arms import HF_ID, TOKENIZER, build_backbone, free, load_data, make_splits, pick_device
from local_probes import fit_ridge, mean_pooled


def run(bender, out, seed=42):
    device = pick_device(None)
    df = load_data(bender)
    seqs = list(dict.fromkeys(df["sequence"].tolist()))
    tok = AutoTokenizer.from_pretrained(TOKENIZER)
    mlm = AutoModelForMaskedLM.from_pretrained(HF_ID).to(device)
    emb = {"IDP-ESM2-8M": dict(zip(seqs, mean_pooled(seqs, tok, mlm.esm, device)))}
    del mlm; free(device)
    torch.manual_seed(seed)
    rnd = build_backbone("random").to(device)
    emb["random-init"] = dict(zip(seqs, mean_pooled(seqs, tok, rnd, device)))
    del rnd; free(device)
    ood = df[df.kingdom == "Viruses"].reset_index(drop=True)
    tr, va, _ = make_splits(df[df.kingdom != "Viruses"], seed=seed)
    parts = {k: d[np.isfinite(d.kappa)] for k, d in {"train": tr, "val": va, "ood": ood}.items()}
    res = parts["ood"][["UniProt_ID", "kappa"]].rename(columns={"kappa": "kappa_true"}).copy()
    for rep, e in emb.items():
        X = {k: np.stack([e[s] for s in d.sequence]) for k, d in parts.items()}
        m = fit_ridge(X["train"], parts["train"].kappa.values, X["val"], parts["val"].kappa.values)
        res[f"pred_{rep}"] = m.predict(X["ood"])
        print(rep, "viral R2", round(r2_score(res.kappa_true, res[f"pred_{rep}"]), 3))
    res.to_csv(os.path.join(out, f"kappa_decoding_preds_s{seed}.csv"), index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bender", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    run(a.bender, a.out)
