"""
local_probes.py

Two analyses on the same BENDER splits as finetune_arms.py (non-viral train
split for fitting, viral sequences as OOD test).

1. log p baseline — tests assumption A1b (I(T_PLM; Y | F) ≈ 0).
   Per-sequence MLM pseudo-log-likelihood under IDP-ESM2-8M. Unlike
   compute_esm2_perplexity.py (5 random 15% masks), residues are masked in
   7 strided passes (every 7th residue, ~14% per pass), so each residue is
   masked exactly once and the estimate has no sampling noise — noise would
   bias the baseline against A1b. log p = −Σ CE, mean_nll = −log p / L.
   Each target is regressed on [log p], [length], [log p, length] and, as the
   reference, on the frozen mean-pooled embedding, with ridge and gradient-
   boosted trees. Under A1b, [log p (+ length)] should come close to the
   embedding.

   Boosted trees are scikit-learn's HistGradientBoostingRegressor: XGBoost
   segfaults when loaded alongside PyTorch on macOS (clashing OpenMP runtimes).

2. Charge-feature decoding.
   Ridge probes from frozen mean-pooled embeddings to FCR, NCPR, |NCPR|,
   κ, SCD and SHD, for IDP-ESM2-8M, random-init ESM2-8M (the same backbone
   draw as finetune_arms.py's D_frozen_random for that seed) and 20-d
   amino-acid composition. Composition fixes FCR and NCPR exactly but not
   κ or SCD, so it separates "encodes composition" from "encodes patterning".

Usage:
    python local_probes.py --bender BENDER_BIO.csv --out local_probe_results/ \
        --seeds 42 67 93 [--check_ppl perplexity_results_8M.csv]
"""

import os
import argparse

import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import RidgeCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score
from tqdm import tqdm
from transformers import AutoModelForMaskedLM, AutoTokenizer

from finetune_arms import (BENDER_TARGETS, HF_ID, TOKENIZER, MAX_SEQ_LEN,
                           build_backbone, free, load_data, make_splits,
                           pick_device)

MASK_STRIDE = 7          # residues masked per pass = 1/7 ≈ 14%
ALPHAS      = np.logspace(-3, 4, 15)
PAD_TO      = 16         # few distinct batch shapes; MPS caches one graph per shape
AA          = "ACDEFGHIKLMNPQRSTVWY"

CHARGE_FEATURES = ["FCR", "NCPR", "abs_NCPR", "kappa", "SCD", "SHD"]

# ─────────────────────────────────────────────
# SEQUENCE-LEVEL QUANTITIES
# ─────────────────────────────────────────────

@torch.no_grad()
def pseudo_loglik(seqs, tokenizer, mlm, device, batch_size=32):
    """
    Strided-mask pseudo-log-likelihood: pass k masks residues with
    index ≡ k (mod MASK_STRIDE), so every residue is scored exactly once.
    Returns logp (sum of log-probs), mean_nll and ppl = exp(mean_nll).
    """
    mlm.eval()
    special = torch.tensor([tokenizer.cls_token_id, tokenizer.eos_token_id,
                            tokenizer.pad_token_id])
    seqs = sorted(seqs, key=len)
    rows = []
    for n, i in enumerate(tqdm(range(0, len(seqs), batch_size),
                               desc="Pseudo-log-likelihood")):
        batch = seqs[i:i+batch_size]
        # sequences are cut to MAX_SEQ_LEN here, so no tokenizer truncation
        tok = tokenizer([s[:MAX_SEQ_LEN] for s in batch], return_tensors="pt",
                        padding=True, pad_to_multiple_of=PAD_TO)
        ids, att = tok["input_ids"], tok["attention_mask"]
        residue = att.bool() & ~torch.isin(ids, special)
        pos     = torch.arange(ids.shape[1]).expand_as(ids)
        logp    = torch.zeros(len(batch))
        for k in range(MASK_STRIDE):
            mpos = residue & (pos % MASK_STRIDE == k)
            if not mpos.any():
                continue
            inp = ids.clone()
            inp[mpos] = tokenizer.mask_token_id
            logits = mlm(input_ids=inp.to(device),
                         attention_mask=att.to(device)).logits.float()
            lp = logits.log_softmax(-1).gather(
                -1, ids.to(device).unsqueeze(-1)).squeeze(-1).cpu()
            logp += (lp * mpos).sum(1)
            del logits, lp
        if n % 20 == 0:
            free(device)
        L = residue.sum(1).float()
        for j, s in enumerate(batch):
            nll = (-logp[j] / L[j]).item()
            rows.append({"sequence": s, "logp": logp[j].item(),
                         "mean_nll": nll, "ppl": float(np.exp(nll))})
    return pd.DataFrame(rows)


@torch.no_grad()
def mean_pooled(seqs, tokenizer, backbone, device, batch_size=32):
    """Mean over residue positions (CLS/EOS/pad excluded)."""
    backbone.eval()
    special = torch.tensor([tokenizer.cls_token_id, tokenizer.eos_token_id,
                            tokenizer.pad_token_id])
    out = []
    for n, i in enumerate(tqdm(range(0, len(seqs), batch_size),
                               desc="Mean-pooled embeddings")):
        tok = tokenizer([s[:MAX_SEQ_LEN] for s in seqs[i:i+batch_size]],
                        return_tensors="pt", padding=True,
                        pad_to_multiple_of=PAD_TO)
        ids, att = tok["input_ids"], tok["attention_mask"]
        hidden = backbone(input_ids=ids.to(device),
                          attention_mask=att.to(device)).last_hidden_state.float().cpu()
        keep = (att.bool() & ~torch.isin(ids, special)).unsqueeze(-1).float()
        out.append(((hidden * keep).sum(1) / keep.sum(1).clamp(min=1)).numpy())
        if n % 20 == 0:
            free(device)
    return np.concatenate(out)


def composition(seqs):
    X = np.zeros((len(seqs), len(AA)), dtype=np.float32)
    for i, s in enumerate(seqs):
        for c in s:
            j = AA.find(c)
            if j >= 0:
                X[i, j] += 1
        X[i] /= max(len(s), 1)
    return X

# ─────────────────────────────────────────────
# REGRESSORS
# ─────────────────────────────────────────────

def fit_ridge(Xtr, ytr, Xva, yva):
    return make_pipeline(StandardScaler(), RidgeCV(alphas=ALPHAS)).fit(Xtr, ytr)


def fit_gbt(Xtr, ytr, Xva, yva):
    """Boosted trees; iterations chosen by early stopping on the val split."""
    m = HistGradientBoostingRegressor(
        max_iter=1000, learning_rate=0.05, max_leaf_nodes=31,
        early_stopping=True, n_iter_no_change=50, random_state=0)
    return m.fit(Xtr, ytr, X_val=Xva, y_val=yva)


REGRESSORS = {"ridge": fit_ridge, "gbt": fit_gbt}

# ─────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────

def run(bender_csv, out_dir, seeds, split="cluster", device_str=None,
        check_ppl=None):
    os.makedirs(out_dir, exist_ok=True)
    device = pick_device(device_str)
    print(f"Device: {device}   Split: {split}")

    df = load_data(bender_csv)
    df["abs_NCPR"] = df["NCPR"].abs()
    df["length"]   = df["sequence"].str.len()
    seqs = list(dict.fromkeys(df["sequence"].tolist()))
    tokenizer = AutoTokenizer.from_pretrained(TOKENIZER)

    # ── pretrained quantities (same for every seed) ─────────────────
    mlm = AutoModelForMaskedLM.from_pretrained(HF_ID).to(device)
    pll = pseudo_loglik(seqs, tokenizer, mlm, device)
    emb_pre = dict(zip(seqs, mean_pooled(seqs, tokenizer, mlm.esm, device)))
    del mlm
    free(device)
    df = df.merge(pll, on="sequence", how="left")
    df[["sequence", "kingdom", "length", "mean_nll", "ppl", "logp"]].to_csv(
        os.path.join(out_dir, "logp_per_sequence.csv"), index=False)

    if check_ppl and os.path.exists(check_ppl):
        ref = pd.read_csv(check_ppl)[["sequence", "ppl_8M"]].merge(
            df[["sequence", "ppl"]], on="sequence")
        rho = spearmanr(ref["ppl_8M"], ref["ppl"]).statistic
        print(f"\nPerplexity check vs {os.path.basename(check_ppl)}: "
              f"Spearman ρ = {rho:.3f} (n = {len(ref)})")

    ood     = df[df["kingdom"] == "Viruses"].reset_index(drop=True)
    non_ood = df[df["kingdom"] != "Viruses"]
    if split == "random":
        non_ood = non_ood.drop(columns=["cluster_id"], errors="ignore")

    base_rows, probe_rows = [], []
    for seed in seeds:
        train_df, val_df, test_df = make_splits(non_ood, seed=seed)
        parts = {"train": train_df, "val": val_df, "test": test_df, "ood": ood}

        # random-init backbone drawn exactly as finetune_arms.py's D arm
        torch.manual_seed(seed)
        rnd = build_backbone("random").to(device)
        emb_rnd = dict(zip(seqs, mean_pooled(seqs, tokenizer, rnd, device)))
        del rnd
        free(device)

        def mat(kind, d):
            s = d["sequence"].tolist()
            if kind == "logp":        return d[["logp"]].values
            if kind == "length":      return d[["length"]].values.astype(float)
            if kind == "logp+length": return d[["logp", "length"]].values
            if kind == "IDP-ESM2-8M": return np.stack([emb_pre[x] for x in s])
            if kind == "random-init": return np.stack([emb_rnd[x] for x in s])
            if kind == "composition": return composition(s)
            raise ValueError(kind)

        # ── 1. log p baseline ────────────────────────────────────────
        for feats in ["length", "logp", "logp+length", "IDP-ESM2-8M"]:
            X = {k: mat(feats, d) for k, d in parts.items()}
            for t in BENDER_TARGETS:
                y = {k: d[t].values for k, d in parts.items()}
                for reg, fit in REGRESSORS.items():
                    m = fit(X["train"], y["train"], X["val"], y["val"])
                    base_rows.append({
                        "seed": seed, "features": feats, "model": reg,
                        "target": t,
                        "r2_test": r2_score(y["test"], m.predict(X["test"])),
                        "r2_ood":  r2_score(y["ood"],  m.predict(X["ood"]))})
            print(f"  seed {seed}: log p baseline — {feats} done")

        # ── 2. charge-feature decoding ───────────────────────────────
        for rep in ["IDP-ESM2-8M", "random-init", "composition"]:
            X = {k: mat(rep, d) for k, d in parts.items()}
            for f in CHARGE_FEATURES:
                # kappa is undefined for sequences without both charge types (NaN in the
                # 10,282 release); fit and score each feature on the rows where it is defined
                ok = {k: np.isfinite(d[f].values) for k, d in parts.items()}
                Xf = {k: X[k][ok[k]] for k in parts}
                y = {k: d[f].values[ok[k]] for k, d in parts.items()}
                m = fit_ridge(Xf["train"], y["train"], Xf["val"], y["val"])
                p_ood = m.predict(Xf["ood"])
                probe_rows.append({
                    "seed": seed, "representation": rep, "feature": f,
                    "n_ood": int(ok["ood"].sum()),
                    "r2_test": r2_score(y["test"], m.predict(Xf["test"])),
                    "r2_ood":  r2_score(y["ood"], p_ood),
                    "spearman_ood": spearmanr(y["ood"], p_ood).statistic})
            print(f"  seed {seed}: charge decoding — {rep} done")

    base  = pd.DataFrame(base_rows)
    probe = pd.DataFrame(probe_rows)
    base.to_csv(os.path.join(out_dir, "logp_baseline.csv"), index=False)
    probe.to_csv(os.path.join(out_dir, "charge_decoding.csv"), index=False)
    summarize(base, probe)


def _fmt(g, col):
    m, s = g[col].mean(), g[col].sem()
    return f"{m:6.3f}±{0 if np.isnan(s) else s:.3f}"


def summarize(base, probe):
    print(f"\n{'='*78}\n1. log p baseline — OOD R² (mean ± SE over seeds)")
    for reg in REGRESSORS:
        print(f"\n  [{reg}]  {'features':14s} " +
              " ".join(f"{t:>13s}" for t in BENDER_TARGETS))
        for feats in ["length", "logp", "logp+length", "IDP-ESM2-8M"]:
            cells = [_fmt(base[(base.model == reg) & (base.features == feats) &
                               (base.target == t)], "r2_ood")
                     for t in BENDER_TARGETS]
            print(f"          {feats:14s} " + " ".join(f"{c:>13s}" for c in cells))

    print(f"\n{'='*78}\n2. Charge-feature decoding (ridge) — OOD R² / Spearman ρ")
    print(f"  {'representation':14s} " +
          " ".join(f"{f:>21s}" for f in CHARGE_FEATURES))
    for rep in ["IDP-ESM2-8M", "random-init", "composition"]:
        cells = []
        for f in CHARGE_FEATURES:
            g = probe[(probe.representation == rep) & (probe.feature == f)]
            cells.append(f"{g.r2_ood.mean():6.3f} / {g.spearman_ood.mean():5.3f}")
        print(f"  {rep:14s} " + " ".join(f"{c:>21s}" for c in cells))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="log p baseline and charge-feature probes")
    p.add_argument("--bender", required=True)
    p.add_argument("--out", default="local_probe_results/")
    p.add_argument("--seeds", nargs="+", type=int, default=[42, 67, 93])
    p.add_argument("--split", choices=["cluster", "random"], default="cluster")
    p.add_argument("--device", default=None)
    p.add_argument("--check_ppl", default=None,
                   help="perplexity_results_8M.csv from the paper, to validate log p")
    a = p.parse_args()
    run(a.bender, a.out, a.seeds, a.split, a.device, a.check_ppl)
