"""
finetune_arms.py

Pretraining ablation with the architecture held fixed. Every arm uses the
IDP-ESM2-8M architecture; arms differ only in starting weights and in whether
the backbone is trained.

  A_scratch     : random init, backbone + GeoHead trained end-to-end
  B_evo_ft      : IDP-ESM2-8M weights, backbone + GeoHead trained end-to-end
  C_frozen_deep : IDP-ESM2-8M weights, frozen; DeepGeoHead probe
                  (position-aware pooling + 4×512 residual MLP, App. J)
  D_frozen_random: random-init weights (re-drawn per seed), frozen; same
                  DeepGeoHead probe as C (C − D = what pretraining puts in
                  the frozen representation)
  E_frozen_shallow / F_random_shallow: as C / D but with the paper's shallow
                  probe (mean pool + GeoHead, idp_esm2_virus.py settings),
                  to test whether the target-specific gap is a probe effect
  G_seqdance_deep / H_seqdance_shallow: frozen SeqDance-35M (ESM2-35M
                  architecture pretrained on MD/IDRome dynamics) with the
                  deep / shallow probe, loaded strictly from --seqdance
  I_prott5_deep / J_prott5_shallow: frozen ProtT5-XL (UniRef50) with the
                  deep / shallow probe; loading and tokenisation as in
                  run_prott5_geohead_on_bender.py
  L_geograph_deep / M_geograph_shallow: frozen GeoGraph (InstaDeepAI/GeoGraph, trained
                  on Human-IDRome CALVADOS-2 ensembles to predict geometric and
                  contact-graph descriptors) with the deep / shallow probe
  N_idp150_deep / O_idp150_shallow: frozen IDP-ESM2-150M (InstaDeepAI/IDP-ESM2-150M,
                  640-dim, same IDR pretraining as IDP-ESM2-8M) with the deep /
                  shallow probe, loaded with a strict check on every weight
  K_kestrel     : KESTREL from kestrel_ood_virus.py (one-hot transformer +
                  kingdom embedding, 10-target loss, batch 256, its own
                  training loop), with its LR picked like A/B's. Unlike the
                  paper's run it uses the same ≤256 aa data and split as the
                  other arms, so no sequence is truncated.

GeoHead and the split logic come from idp_esm2_virus.py, DeepGeoHead and its
training settings from run_deep_geohead.py, so each head is the one used in
the paper. All arms share one split per seed; as in those scripts, --seed
sets both the split and the initialisation.

A, B and K pick their LR on validation loss using the first seed
(candidates in ARMS), then keep it for the remaining seeds; the choice is
written to lr_sweep_<arm>.csv. C and D use the App. J probe settings unchanged; E and F use the
idp_esm2_virus.py GeoHead settings unchanged.

--split cluster (default) uses the cluster-aware split from idp_esm.py when
cluster_id is present; --split random reproduces run_deep_geohead.py's split.

## Usage

```
# everything in one process (local runs)
python finetune_arms.py --bender BENDER_BIO.csv --out ft_results/ \
    --arms A_scratch B_evo_ft C_frozen_deep --seeds 42 67 93

# one job per run (HPC; see submit_finetune_arms.sh)
#   LR candidate on the first seed → ft_results/lr_candidates/<arm>_lr<lr>/
python finetune_arms.py --mode candidate --arms A_scratch --seeds 42 --backbone_lr 1e-4 ...
#   one seed at the arm's best candidate LR (frozen arm: no LR needed)
python finetune_arms.py --mode seed --arms A_scratch --seeds 67 ...

# aggregate: promote each arm's winning candidate, mean ± SE, paired
# bootstrap CIs on OOD
python finetune_arms.py --out ft_results/ --summarize
```
"""

import os
import re
import copy
import glob
import json
import shutil
import argparse
import tempfile
from collections import deque

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.optim import AdamW
from torch.optim.lr_scheduler import CosineAnnealingLR
from torch.utils.data import Dataset, DataLoader
from tqdm import tqdm
from transformers import (AutoConfig, AutoModel, AutoTokenizer,
                          get_cosine_schedule_with_warmup)

from idp_esm2_virus import (BENDER_TARGETS, ESM2_MODELS, MAX_SEQ_LEN,
                            GeoHead, make_splits, r2_scores,
                            HEAD_LR as SHALLOW_LR,
                            HEAD_EPOCHS as SHALLOW_EPOCHS,
                            HEAD_PATIENCE as SHALLOW_PATIENCE)
from run_deep_geohead import (DeepGeoHead, HEAD_EPOCHS as DEEP_EPOCHS,
                              HEAD_PATIENCE as DEEP_PATIENCE,
                              HEAD_LR as DEEP_LR)
import kestrel_ood_virus as kestrel

# ─────────────────────────────────────────────
# CONSTANTS
# ─────────────────────────────────────────────

HF_ID     = ESM2_MODELS["8M"]["hf_id"]
TOKENIZER = ESM2_MODELS["8M"]["tokenizer"]   # ESM2 vocab, shared by all sizes

# SeqDance: ESM2-35M architecture; checkpoint keys are "esm2.<HF EsmModel key>"
SEQDANCE_ARCH = "facebook/esm2_t12_35M_UR50D"      # only its config is needed
SEQDANCE_CKPT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "seqdance.safetensors")  # overridden by --seqdance

# GeoGraph: published checkpoint + its repo (Apache-2.0); no special tokens, one token per residue
# GEOGRAPH_DIR holds model.ckpt (huggingface.co/InstaDeepAI/GeoGraph) and a clone of
# github.com/instadeepai/GeoGraph at geograph_repo/; default third_party/GeoGraph in the repo root
GEOGRAPH_DIR  = os.environ.get("GEOGRAPH_DIR", os.path.join(
    os.path.dirname(os.path.abspath(__file__)), os.pardir, "third_party", "GeoGraph"))
GEOGRAPH_CKPT = os.path.join(GEOGRAPH_DIR, "model.ckpt")
GEOGRAPH_SRC  = os.path.join(GEOGRAPH_DIR, "geograph_repo", "src")

# ProtT5: as run_prott5_geohead_on_bender.py (fp32 encoder, spaced residues). A local
# safetensors copy made by convert_prott5_safetensors.py is used when present, since
# transformers refuses the Hub's pytorch_model.bin with torch < 2.6.
PROTT5_HF_ID       = "Rostlab/prot_t5_xl_uniref50"
PROTT5_LOCAL       = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                  "prott5_xl_encoder")
PROTT5_EMBED_BATCH = 8

# Candidate backbone LRs per arm: pretrained weights need a small LR to avoid
# being overwritten; random init has nothing to preserve. Frozen arms have
# no backbone LR.
ARMS = {
    "A_scratch":       {"init": "random",        "backbone_lrs": [1e-4, 3e-4]},
    "B_evo_ft":        {"init": "pretrained",    "backbone_lrs": [2e-5, 5e-5]},
    "C_frozen_deep":   {"init": "frozen",        "backbone_lrs": [None]},
    "D_frozen_random": {"init": "frozen_random", "backbone_lrs": [None]},
    "E_frozen_shallow": {"init": "frozen",        "backbone_lrs": [None],
                         "probe": "shallow"},
    "F_random_shallow": {"init": "frozen_random", "backbone_lrs": [None],
                         "probe": "shallow"},
    "G_seqdance_deep":    {"init": "frozen", "backbone": "seqdance",
                           "backbone_lrs": [None]},
    "H_seqdance_shallow": {"init": "frozen", "backbone": "seqdance",
                           "backbone_lrs": [None], "probe": "shallow"},
    "I_prott5_deep":      {"init": "frozen", "backbone": "prott5",
                           "backbone_lrs": [None]},
    "J_prott5_shallow":   {"init": "frozen", "backbone": "prott5",
                           "backbone_lrs": [None], "probe": "shallow"},
    "L_geograph_deep":    {"init": "frozen", "backbone": "geograph",
                           "backbone_lrs": [None]},
    "M_geograph_shallow": {"init": "frozen", "backbone": "geograph",
                           "backbone_lrs": [None], "probe": "shallow"},
    "N_idp150_deep":      {"init": "frozen", "backbone": "idp_esm2_150m",
                           "backbone_lrs": [None]},
    "O_idp150_shallow":   {"init": "frozen", "backbone": "idp_esm2_150m",
                           "backbone_lrs": [None], "probe": "shallow"},
    # general (UniRef50) ESM2-8M, same architecture as IDP-ESM2-8M: on folded proteins the
    # IDR-pretrained model is out of domain, so this is the fair evolutionary encoder there
    "P_esm2_deep":        {"init": "frozen", "backbone": "esm2_8m",
                           "backbone_lrs": [None]},
    "Q_esm2_shallow":     {"init": "frozen", "backbone": "esm2_8m",
                           "backbone_lrs": [None], "probe": "shallow"},
    # pooling-vs-capacity 2×2 on frozen IDP-ESM2-8M (with C and E)
    "R_attn_shallow":     {"init": "frozen", "backbone_lrs": [None], "probe": "attn_shallow"},
    "S_mean_deep":        {"init": "frozen", "backbone_lrs": [None], "probe": "mean_deep"},
    # for KESTREL the candidates are the model LR (paper default 5e-4)
    "K_kestrel":        {"init": "kestrel", "backbone_lrs": [2e-4, 5e-4, 1e-3, 2e-3]},
}

# end-to-end arms (A, B)
HEAD_LR      = 1e-3
WEIGHT_DECAY = 1e-2
BATCH_SIZE   = 32
EPOCHS       = 40
PATIENCE     = 6      # on 3-epoch smoothed val loss, as in idp_esm2_virus.py
WARMUP_FRAC  = 0.05

# frozen arms: run_deep_geohead.py and idp_esm2_virus.py both use weight_decay 1e-4
DEEP_WD    = 1e-4
SHALLOW_WD = 1e-4

# KESTREL (K): kestrel_ood_virus.py defaults
KESTREL_BATCH    = int(os.environ.get("KESTREL_BATCH", 256))   # paper: 256
KESTREL_EPOCHS   = 100
KESTREL_PATIENCE = 15
KESTREL_WORKERS  = int(os.environ.get("KESTREL_WORKERS", 4))   # 0 on macOS: spawned workers restart every epoch

N_BOOT = 2000

# (baseline, comparison) pairs for paired bootstrap ΔR² = comparison − baseline
COMPARISONS = [("A_scratch", "B_evo_ft"),
               ("C_frozen_deep", "B_evo_ft"),
               ("A_scratch", "C_frozen_deep"),
               ("D_frozen_random", "C_frozen_deep"),
               ("F_random_shallow", "E_frozen_shallow"),
               ("F_random_shallow", "D_frozen_random"),
               ("E_frozen_shallow", "C_frozen_deep"),
               ("K_kestrel", "A_scratch"),
               ("K_kestrel", "E_frozen_shallow"),
               ("C_frozen_deep", "G_seqdance_deep"),
               ("E_frozen_shallow", "H_seqdance_shallow"),
               ("H_seqdance_shallow", "G_seqdance_deep"),
               ("J_prott5_shallow", "I_prott5_deep"),
               ("I_prott5_deep", "C_frozen_deep"),
               ("I_prott5_deep", "G_seqdance_deep"),
               ("M_geograph_shallow", "L_geograph_deep"),
               ("C_frozen_deep", "L_geograph_deep"),
               ("G_seqdance_deep", "L_geograph_deep"),
               ("C_frozen_deep", "N_idp150_deep"),
               ("E_frozen_shallow", "O_idp150_shallow"),
               ("O_idp150_shallow", "N_idp150_deep"),
               ("C_frozen_deep", "P_esm2_deep"),
               ("E_frozen_shallow", "Q_esm2_shallow"),
               ("Q_esm2_shallow", "P_esm2_deep"),
               ("K_kestrel", "P_esm2_deep"),
               ("E_frozen_shallow", "R_attn_shallow"),   # pooling, small head
               ("S_mean_deep", "C_frozen_deep"),         # pooling, big head
               ("E_frozen_shallow", "S_mean_deep"),      # capacity, mean pooling
               ("R_attn_shallow", "C_frozen_deep"),      # capacity, attention pooling
               ("K_kestrel", "N_idp150_deep"),
               ("N_idp150_deep", "L_geograph_deep"),
               ("I_prott5_deep", "N_idp150_deep"),
               ("N_idp150_deep", "G_seqdance_deep"),
               ("O_idp150_shallow", "H_seqdance_shallow"),
               ("K_kestrel", "G_seqdance_deep")]

# ─────────────────────────────────────────────
# DATA
# ─────────────────────────────────────────────

GEOMETRIC_TARGETS = list(BENDER_TARGETS)            # rg, ree, nu, delta, a0
NETWORK_TARGETS   = list(kestrel.GRAPH_TARGETS)     # contact-network descriptors
# Folded proteins (ATLAS, make_atlas_bender.py): MD flexibility and size, plus
# secondary-structure fractions as a positive control. Five targets, like the other sets.
ATLAS_TARGETS     = ["log_rmsf", "rg_nm", "helix_frac", "strand_frac", "coil_frac"]
TARGET_SET        = "geometric"


def use_target_set(name):
    """
    Switch every arm to the geometric (default), contact-network or ATLAS targets. All sets
    have five targets, so the probe heads are unchanged. On BENDER, KESTREL always trains on
    all ten and the matching outputs are read out, and the data filter keeps both label sets,
    so the sequences, split and seeds are identical for either set. On ATLAS, KESTREL trains
    the five ATLAS targets in its geometric slots (kestrel_frame).
    """
    global BENDER_TARGETS, TARGET_SET
    TARGET_SET = name
    BENDER_TARGETS = {"geometric": GEOMETRIC_TARGETS, "network": NETWORK_TARGETS,
                      "atlas": ATLAS_TARGETS}[name]


def load_data(path):
    """As load_bender in idp_esm2_virus.py, but accepts A0 or a0."""
    df = pd.read_csv(path)
    if "a0" not in df.columns and "A0" in df.columns:
        df = df.rename(columns={"A0": "a0"})
    required = (ATLAS_TARGETS if TARGET_SET == "atlas"
                else GEOMETRIC_TARGETS + NETWORK_TARGETS)
    df = df.dropna(subset=["sequence"] + required)
    n_before = len(df)
    df = df[df["sequence"].str.len() <= MAX_SEQ_LEN].reset_index(drop=True)
    print(f"BENDER: {n_before} → {len(df)} sequences (≤{MAX_SEQ_LEN} aa)")
    return df


# Extra prediction-only sets (--extra_eval), e.g. the SAXS constructs. Each is (name, df);
# evaluate_and_save writes preds_<arm>_s<seed>_<name>.csv for them after the usual splits.
EXTRA_EVAL = []


def load_extra(path):
    """
    A CSV with at least `sequence` (and `kingdom` for KESTREL; missing → "Unknown").
    Target columns may be absent or NaN; R² is then reported as NaN and only the
    predictions matter. Sequences longer than MAX_SEQ_LEN are dropped, not truncated.
    """
    df = pd.read_csv(path)
    if "a0" not in df.columns and "A0" in df.columns:
        df = df.rename(columns={"A0": "a0"})
    for c in GEOMETRIC_TARGETS + NETWORK_TARGETS + ATLAS_TARGETS:
        if c not in df.columns:
            df[c] = np.nan
    if "kingdom" not in df.columns:
        df["kingdom"] = "Unknown"
    n = len(df)
    df = df[df["sequence"].str.len() <= MAX_SEQ_LEN].reset_index(drop=True)
    name = os.path.splitext(os.path.basename(path))[0]
    print(f"extra eval {name}: {len(df)}/{n} sequences (≤{MAX_SEQ_LEN} aa)")
    return name, df


def norm_stats(train_df):
    t_mean = train_df[BENDER_TARGETS].mean().values.astype(np.float32)
    t_std  = train_df[BENDER_TARGETS].std().clip(lower=1e-6).values.astype(np.float32)
    return t_mean, t_std


def norm_targets(df, t_mean, t_std):
    y = df[BENDER_TARGETS].values.astype(np.float32)
    return torch.tensor((y - t_mean) / t_std, dtype=torch.float32)


class SeqDataset(Dataset):
    """Raw sequences, tokenised in the collate (arms A, B)."""
    def __init__(self, df, t_mean, t_std):
        self.seqs = [s[:MAX_SEQ_LEN] for s in df["sequence"].tolist()]
        self.y    = norm_targets(df, t_mean, t_std)

    def __len__(self):
        return len(self.seqs)

    def __getitem__(self, i):
        return self.seqs[i], self.y[i]


def make_collate(tokenizer):
    def collate(batch):
        seqs, ys = zip(*batch)
        tok = tokenizer(list(seqs), return_tensors="pt", padding=True,
                        truncation=True, max_length=MAX_SEQ_LEN + 2)
        return tok["input_ids"], tok["attention_mask"], torch.stack(ys)
    return collate


class EmbDataset(Dataset):
    """Cached frozen per-residue embeddings (frozen arms)."""
    def __init__(self, df, cache, t_mean, t_std):
        self.embs = [cache[s] for s in df["sequence"].tolist()]
        self.y    = norm_targets(df, t_mean, t_std)

    def __len__(self):
        return len(self.embs)

    def __getitem__(self, i):
        return self.embs[i], self.y[i]


def collate_emb(batch):
    embs, ys = zip(*batch)
    L = max(e.shape[0] for e in embs)
    x    = torch.zeros(len(embs), L, embs[0].shape[1])
    mask = torch.zeros(len(embs), L)
    for i, e in enumerate(embs):
        x[i, :e.shape[0]]    = e.float()
        mask[i, :e.shape[0]] = 1.0
    return x, mask, torch.stack(ys)


@torch.no_grad()
def embed_residues(seqs, tokenizer, backbone, device, batch_size=16):
    """
    Frozen per-residue embeddings keyed by sequence, CLS/EOS dropped and
    stored fp16 on CPU, as extract_per_residue in run_deep_geohead.py.
    """
    backbone.eval()
    uniq  = list(dict.fromkeys(seqs))
    cache = {}
    for i in tqdm(range(0, len(uniq), batch_size), desc="Embedding (frozen)"):
        batch = uniq[i:i+batch_size]
        tok = tokenizer([s[:MAX_SEQ_LEN] for s in batch], return_tensors="pt",
                        padding=True, truncation=True,
                        max_length=MAX_SEQ_LEN + 2)
        tok = {k: v.to(device) for k, v in tok.items()}
        hidden  = backbone(**tok).last_hidden_state
        lengths = tok["attention_mask"].sum(1).tolist()
        for j, s in enumerate(batch):
            cache[s] = hidden[j, 1:lengths[j]-1].half().cpu()
    return cache

# ─────────────────────────────────────────────
# MODELS
# ─────────────────────────────────────────────

def build_backbone(init):
    """Same config for every arm; only the weights differ."""
    if init == "random":
        cfg = AutoConfig.from_pretrained(HF_ID)
        return AutoModel.from_config(cfg, add_pooling_layer=False)
    return AutoModel.from_pretrained(HF_ID, add_pooling_layer=False)


def load_esm2_8m():
    """Frozen general ESM2-8M (facebook/esm2_t6_8M_UR50D), strict check on every weight."""
    model, info = AutoModel.from_pretrained(TOKENIZER, add_pooling_layer=False,
                                            output_loading_info=True)
    params  = dict(model.named_parameters())
    missing = [k for k in info["missing_keys"] if k in params]
    if missing:
        raise RuntimeError(f"ESM2-8M checkpoint is missing weights: {missing[:5]}")
    print(f"ESM2-8M (UniRef50): loaded all {len(params)} learned tensors")
    return model


def load_idp_esm2_150m():
    """
    Frozen IDP-ESM2-150M backbone. Any learned weight missing from the checkpoint
    would be left at random init, so a missing parameter is an error.
    """
    model, info = AutoModel.from_pretrained(ESM2_MODELS["150M"]["hf_id"],
                                            add_pooling_layer=False,
                                            output_loading_info=True)
    params  = dict(model.named_parameters())
    missing = [k for k in info["missing_keys"] if k in params]
    if missing:
        raise RuntimeError(f"IDP-ESM2-150M checkpoint is missing weights: {missing[:5]}")
    print(f"IDP-ESM2-150M: loaded all {len(params)} learned tensors "
          f"(hidden {model.config.hidden_size}, {model.config.num_hidden_layers} layers)")
    return model


def load_seqdance(path):
    """
    SeqDance backbone as an HF EsmModel: ESM2-35M architecture built from its
    config, then every learned weight loaded from the checkpoint. A partial
    load would silently leave random weights, so any missing parameter is an
    error. Buffers (rotary inv_freq) are recomputed from the config.
    """
    from safetensors.torch import load_file
    cfg   = AutoConfig.from_pretrained(SEQDANCE_ARCH)
    model = AutoModel.from_config(cfg, add_pooling_layer=False)
    sd = {k[len("esm2."):]: v for k, v in load_file(path).items()
          if k.startswith("esm2.")}
    params  = dict(model.named_parameters())
    missing = [k for k in model.load_state_dict(sd, strict=False).missing_keys
               if k in params]
    if missing:
        raise RuntimeError(f"SeqDance checkpoint is missing weights: {missing[:5]}")
    print(f"SeqDance: loaded all {len(params)} learned tensors from "
          f"{os.path.basename(path)}")
    return model


def prep_prott5(seq):
    """As prep_seq in run_prott5_geohead_on_bender.py."""
    return " ".join(re.sub(r"[UZOB]", "X", seq.upper()))


def load_prott5():
    from packaging.version import Version
    from transformers import T5EncoderModel, T5Tokenizer
    if os.path.isdir(PROTT5_LOCAL):
        src = PROTT5_LOCAL
    elif Version(torch.__version__.split("+")[0]) >= Version("2.6"):
        src = PROTT5_HF_ID
    else:
        raise RuntimeError(
            f"ProtT5's Hub checkpoint needs torch >= 2.6 (found {torch.__version__}). "
            f"Create {PROTT5_LOCAL} first: sbatch submit_convert_prott5.sh")
    print(f"ProtT5 weights: {src}")
    tok   = T5Tokenizer.from_pretrained(src, do_lower_case=False)
    model = T5EncoderModel.from_pretrained(src)
    return tok, model


@torch.no_grad()
def embed_residues_prott5(seqs, device, batch_size=PROTT5_EMBED_BATCH):
    """
    Frozen ProtT5 per-residue embeddings keyed by sequence (fp16 on CPU).
    ProtT5 gives one token per residue plus a trailing </s>; the </s> is
    dropped, as CLS/EOS are for ESM backbones.
    """
    tok, model = load_prott5()
    model = model.to(device).eval()
    uniq  = sorted(set(seqs), key=len)
    cache = {}
    for i in tqdm(range(0, len(uniq), batch_size), desc="Embedding (ProtT5)"):
        batch = uniq[i:i+batch_size]
        enc = tok([prep_prott5(s[:MAX_SEQ_LEN]) for s in batch],
                  return_tensors="pt", padding=True)
        enc = {k: v.to(device) for k, v in enc.items()}
        hidden = model(**enc).last_hidden_state
        n_tok  = enc["attention_mask"].sum(1).tolist()
        for j, s in enumerate(batch):
            L = min(len(s), MAX_SEQ_LEN)
            if n_tok[j] != L + 1:
                raise RuntimeError(f"ProtT5 gave {n_tok[j]} tokens for a {L}-residue sequence")
            cache[s] = hidden[j, :L].half().cpu()
    del model
    return cache


@torch.no_grad()
def embed_residues_geograph(seqs, device, batch_size=32):
    """
    Frozen GeoGraph per-residue embeddings keyed by sequence (fp16 on CPU). GeoGraph's
    tokenizer adds no special tokens, so token i is residue i; this is checked per sequence.
    """
    import sys
    if GEOGRAPH_SRC not in sys.path:
        sys.path.insert(0, GEOGRAPH_SRC)
    from geograph.model.geograph import GeoGraph
    ck    = torch.load(GEOGRAPH_CKPT, map_location="cpu", weights_only=False)
    # GeoGraph asks for the ESM2-650M tokenizer, which offline HPC nodes may not have cached.
    # Every ESM-2 size shares one tokenizer (same 33-token vocab.txt and EsmTokenizer config,
    # checked against the Hub), so use the ESM2-8M one every arm already needs.
    tok_cfg = ck["hyper_parameters"]["cfg"]["tokenizer"]
    if tok_cfg["model_name"].startswith("facebook/esm2_"):
        tok_cfg["model_name"] = TOKENIZER
    model = GeoGraph(**ck["hyper_parameters"])
    model.load_state_dict(ck["state_dict"], strict=True)
    model = model.to(device).eval()
    print(f"GeoGraph weights: {GEOGRAPH_CKPT}")
    uniq  = sorted(set(seqs), key=len)
    cache = {}
    for i in tqdm(range(0, len(uniq), batch_size), desc="Embedding (GeoGraph)"):
        batch = uniq[i:i+batch_size]
        inp = model.tokenize([s[:MAX_SEQ_LEN] for s in batch])
        inp = {k: v.to(device) for k, v in inp.items()}
        hidden = model(return_embeddings=True, return_geometric_features=False, **inp)["embeddings"]
        n_tok = inp["attention_mask"].sum(1).tolist()
        for j, s in enumerate(batch):
            L = min(len(s), MAX_SEQ_LEN)
            if n_tok[j] != L:
                raise RuntimeError(f"GeoGraph gave {n_tok[j]} tokens for a {L}-residue sequence")
            cache[s] = hidden[j, :L].half().cpu()
    del model
    return cache


class FinetuneRegressor(nn.Module):
    """ESM2 backbone → mean pool over residues (CLS/EOS excluded) → GeoHead."""
    def __init__(self, backbone, special_ids):
        super().__init__()
        self.backbone = backbone
        self.head     = GeoHead(backbone.config.hidden_size)
        self.register_buffer("special_ids",
                             torch.tensor(special_ids, dtype=torch.long),
                             persistent=False)

    def forward(self, input_ids, attention_mask):
        hidden = self.backbone(input_ids=input_ids,
                               attention_mask=attention_mask).last_hidden_state
        keep = attention_mask.bool() & ~torch.isin(input_ids, self.special_ids)
        keep = keep.unsqueeze(-1).to(hidden.dtype)
        pooled = (hidden * keep).sum(1) / keep.sum(1).clamp(min=1.0)
        return self.head(pooled)

class MeanPoolGeoHead(nn.Module):
    """Shallow probe on frozen per-residue embeddings: mean pool → GeoHead."""
    def __init__(self, hidden_dim):
        super().__init__()
        self.head = GeoHead(hidden_dim)

    def forward(self, x, mask):
        m = mask.unsqueeze(-1)
        return self.head((x * m).sum(1) / m.sum(1).clamp(min=1.0))

    def n_params(self):
        return self.head.n_params()


# Pooling-vs-capacity 2×2 control. The deep probe (DeepGeoHead) changes pooling
# (attention vs mean) and capacity (2.3M vs 42k parameters) at once; these two heads each
# change only one of the two:
#   E  mean pool + small head      (MeanPoolGeoHead)   R  attention pool + small head (new)
#   S  mean pool + big head (new)                      C  attention pool + big head (DeepGeoHead)
class AttnPoolGeoHead(nn.Module):
    """DeepGeoHead's attention pooling → the shallow GeoHead (same head as MeanPoolGeoHead)."""
    def __init__(self, hidden_dim):
        super().__init__()
        self.attn_q = nn.Linear(hidden_dim, 1, bias=False)
        self.head   = GeoHead(hidden_dim)

    def forward(self, x, mask):
        scores  = self.attn_q(x).squeeze(-1).masked_fill(mask == 0, -1e9)
        weights = torch.softmax(scores, dim=-1)
        return self.head((weights.unsqueeze(-1) * x).sum(1))

    def n_params(self):
        return sum(p.numel() for p in self.parameters() if p.requires_grad)


class MeanPoolDeepHead(DeepGeoHead):
    """DeepGeoHead's 4×512 residual MLP on mean-pooled embeddings (no attention pooling)."""
    def __init__(self, hidden_dim, n_out=None):
        super().__init__(hidden_dim, n_out=n_out or len(BENDER_TARGETS))
        del self.attn_q

    def forward(self, x, mask):
        m = mask.unsqueeze(-1)
        h = self.proj_in((x * m).sum(1) / m.sum(1).clamp(min=1.0))
        return self.out(self.blocks(h))

# ─────────────────────────────────────────────
# TRAIN / PREDICT
# ─────────────────────────────────────────────
# Both kinds of arm use loaders that yield (x, mask, y) and models called as
# model(x, mask), so one loop serves all arms.

@torch.no_grad()
def predict(model, dl, device, t_mean, t_std):
    """Return de-normalised predictions (N, n_targets)."""
    model.eval()
    out = []
    for x, mask, _ in dl:
        out.append(model(x.to(device), mask.to(device)).float().cpu())
    return torch.cat(out).numpy() * t_std + t_mean


@torch.no_grad()
def val_loss(model, dl, device):
    model.eval()
    tot, n = 0.0, 0
    for x, mask, y in dl:
        pred = model(x.to(device), mask.to(device))
        tot += F.mse_loss(pred, y.to(device), reduction="sum").item()
        n   += y.numel()
    return tot / n


def fit(model, opt, sched, sched_per_step, train_dl, val_dl, device,
        epochs, patience):
    """Train with 3-epoch smoothed val-loss early stopping; restores best."""
    print(f"{'Ep':>4} {'Trn':>8} {'Val':>8}")
    print("─" * 22)
    best, wait, best_state = float("inf"), 0, None
    window = deque(maxlen=3)
    for ep in range(epochs):
        model.train()
        tl = 0.0
        for x, mask, y in train_dl:
            loss = F.mse_loss(model(x.to(device), mask.to(device)), y.to(device))
            opt.zero_grad(); loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            if sched_per_step:
                sched.step()
            tl += loss.item()
        if not sched_per_step:
            sched.step()
        tl /= len(train_dl)
        vl = val_loss(model, val_dl, device)
        print(f"{ep+1:>4} {tl:>8.4f} {vl:>8.4f}")

        window.append(vl)
        smoothed = sum(window) / len(window)
        if smoothed < best:
            best, wait = smoothed, 0
            best_state = copy.deepcopy({k: v.cpu() for k, v in
                                        model.state_dict().items()})
        else:
            wait += 1
            if wait >= patience:
                print(f"Early stop @ ep {ep+1}")
                break
    model.load_state_dict(best_state)
    return best


def is_frozen(arm):
    return ARMS[arm]["init"].startswith("frozen")


def fmt_lr(lr):
    return "frozen" if lr is None else f"{lr:g}"


def train_arm(arm, train_df, val_df, tokenizer, device, seed, lr,
              epochs=None, cache_for=None):
    """
    Train one arm on one split. Returns (predict_fn, best smoothed val loss),
    where predict_fn(df) gives de-normalised predictions for any dataframe.
    """
    t_mean, t_std = norm_stats(train_df)
    # seed before construction so random init (A) and head init vary by seed
    torch.manual_seed(seed); np.random.seed(seed)

    if ARMS[arm]["init"] == "kestrel":
        return train_kestrel(train_df, val_df, device, seed, lr, epochs)
    if is_frozen(arm):
        cache = cache_for(arm, seed)
        def loader(df, shuffle):
            return DataLoader(EmbDataset(df, cache, t_mean, t_std),
                              batch_size=BATCH_SIZE, shuffle=shuffle,
                              collate_fn=collate_emb)
        train_dl, val_dl = loader(train_df, True), loader(val_df, False)
        hidden = next(iter(cache.values())).shape[1]
        probe = ARMS[arm].get("probe", "deep")
        if probe in ("shallow", "attn_shallow"):      # small head: shallow-probe settings
            head = MeanPoolGeoHead if probe == "shallow" else AttnPoolGeoHead
            model, head_lr, wd = head(hidden), SHALLOW_LR, SHALLOW_WD
            epochs, patience   = epochs or SHALLOW_EPOCHS, SHALLOW_PATIENCE
        elif probe == "mean_deep":                    # big head: deep-probe settings
            model, head_lr, wd = MeanPoolDeepHead(hidden), DEEP_LR, DEEP_WD
            epochs, patience   = epochs or DEEP_EPOCHS, DEEP_PATIENCE
        else:
            model, head_lr, wd = DeepGeoHead(hidden), DEEP_LR, DEEP_WD
            epochs, patience   = epochs or DEEP_EPOCHS, DEEP_PATIENCE
        model = model.to(device)
        opt   = AdamW(model.parameters(), lr=head_lr, weight_decay=wd)
        sched, per_step = CosineAnnealingLR(opt, T_max=epochs), False
        backbone_name = {"seqdance": "SeqDance-35M", "prott5": "ProtT5-XL",
                         "geograph": "GeoGraph",
                         "idp_esm2_150m": "IDP-ESM2-150M",
                         "esm2_8m": "ESM2-8M (UniRef50)"}.get(
            ARMS[arm].get("backbone"),
            "IDP-ESM2-8M" if ARMS[arm]["init"] == "frozen" else "random-init ESM2-8M")
        print(f"\nTraining {arm} (seed {seed}) — frozen {backbone_name}, "
              f"{type(model).__name__} {model.n_params():,} params @ lr {head_lr:g}")
    else:
        collate = make_collate(tokenizer)
        def loader(df, shuffle):
            return DataLoader(SeqDataset(df, t_mean, t_std),
                              batch_size=BATCH_SIZE, shuffle=shuffle,
                              collate_fn=collate)
        train_dl, val_dl = loader(train_df, True), loader(val_df, False)
        special_ids = [tokenizer.cls_token_id, tokenizer.eos_token_id,
                       tokenizer.pad_token_id]
        model  = FinetuneRegressor(build_backbone(ARMS[arm]["init"]),
                                   special_ids).to(device)
        epochs = epochs or EPOCHS
        opt = AdamW([
            {"params": model.backbone.parameters(), "lr": lr},
            {"params": model.head.parameters(),     "lr": HEAD_LR},
        ], weight_decay=WEIGHT_DECAY)
        total = epochs * len(train_dl)
        sched = get_cosine_schedule_with_warmup(opt, int(WARMUP_FRAC * total), total)
        per_step, patience = True, PATIENCE
        n_bb = sum(p.numel() for p in model.backbone.parameters())
        print(f"\nTraining {arm} (seed {seed}) — init={ARMS[arm]['init']}, "
              f"backbone {n_bb:,} params @ lr {lr:g}, head @ lr {HEAD_LR:g}")

    best = fit(model, opt, sched, per_step, train_dl, val_dl, device,
               epochs, patience)

    def predict_fn(df):
        return predict(model, loader(df, False), device, t_mean, t_std)
    return predict_fn, best


def kestrel_frame(df):
    """
    KESTREL's dataset expects A0 (not a0) and the contact-network targets. On ATLAS the five
    targets go into its five geometric slots and the network slots stay empty (NaN → 0 after
    normalisation, so the separate network head only learns a constant).
    """
    out = df.copy()
    if TARGET_SET == "atlas":
        for slot, t in zip(kestrel.GEO_TARGETS, ATLAS_TARGETS):
            out[slot] = out[t]
        for c in kestrel.GRAPH_TARGETS:
            out[c] = np.nan
        return out
    out["A0"] = out["a0"]
    for c in kestrel.GRAPH_TARGETS:
        if c not in out.columns:
            out[c] = np.nan
    return out


def kestrel_readout():
    """Indices of KESTREL's ten outputs that correspond to BENDER_TARGETS."""
    if TARGET_SET == "atlas":
        return list(range(len(ATLAS_TARGETS)))
    return [kestrel.ALL_TARGETS.index("A0" if t == "a0" else t) for t in BENDER_TARGETS]


def train_kestrel(train_df, val_df, device, seed, lr, epochs=None):
    """
    Train KESTREL with its own train_model(); only the data, split and LR
    come from here. Returns (predict_fn, best 3-epoch smoothed val loss),
    the same criterion train_model() early-stops on.
    """
    tr    = kestrel_frame(train_df)
    stats = {"mean": tr[kestrel.ALL_TARGETS].mean(),
             "std":  tr[kestrel.ALL_TARGETS].std().clip(lower=1e-6)}
    vocab = kestrel.build_kingdom_vocab(tr)

    def loader(df, shuffle):
        ds = kestrel.IDPDataset(kestrel_frame(df), MAX_SEQ_LEN, stats, vocab)
        return DataLoader(ds, batch_size=KESTREL_BATCH, shuffle=shuffle,
                          num_workers=KESTREL_WORKERS)

    model = kestrel.KESTREL(n_kingdoms=len(vocab), kingdom_dim=kestrel.KINGDOM_DIM)
    print(f"\nTraining K_kestrel (seed {seed}) — {model.n_params():,} params "
          f"@ lr {lr:g}, batch {KESTREL_BATCH}")
    tmp = tempfile.mkdtemp()
    try:
        model = kestrel.train_model(
            model, loader(train_df, True), loader(val_df, False), tmp,
            "kestrel", epochs or KESTREL_EPOCHS, KESTREL_PATIENCE, lr,
            device=device, is_kestrel=True, smooth_window=3)
        hist = pd.read_csv(os.path.join(tmp, "kestrel_history.csv"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    best = float(hist["val"].rolling(3, min_periods=1).mean().min())

    idx  = kestrel_readout()
    mean = stats["mean"].values[idx].astype(np.float32)
    std  = stats["std"].values[idx].astype(np.float32)

    def predict_fn(df):
        _, p, _, _ = kestrel.evaluate(model, loader(df, False), device, True)
        return p[:, idx].numpy() * std + mean
    return predict_fn, best


def save_preds(df, preds, path):
    keys = [c for c in ["traj_id", "UniProt_ID", "kingdom"] if c in df.columns]
    out = df[["sequence"] + keys].copy()
    for i, t in enumerate(BENDER_TARGETS):
        out[f"{t}_true"] = df[t].values
        out[f"{t}_pred"] = preds[:, i]
    out.to_csv(path, index=False)


def evaluate_and_save(predict_fn, arm, seed, lr, splits, out_dir):
    rows = []
    for split, df in list(splits) + EXTRA_EVAL:
        preds = predict_fn(df)
        if df[BENDER_TARGETS].isna().all().all():      # prediction-only set
            r2 = {t: float("nan") for t in BENDER_TARGETS}
        else:
            r2 = r2_scores(torch.tensor(preds),
                           torch.tensor(df[BENDER_TARGETS].values.astype(np.float32)),
                           BENDER_TARGETS)
        save_preds(df, preds, os.path.join(
            out_dir, f"preds_{arm}_s{seed}_{split}.csv"))
        rows.append({"arm": arm, "seed": seed, "backbone_lr": lr,
                     "split": split, **r2})
        print(f"  {split:12s} " + "  ".join(
            f"{t}={r2[t]:.3f}" for t in BENDER_TARGETS))
    pd.DataFrame(rows).to_csv(
        os.path.join(out_dir, f"results_{arm}_s{seed}.csv"), index=False)

# ─────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────

def pick_device(device_str):
    if device_str:
        return torch.device(device_str)
    if torch.cuda.is_available():
        return torch.device("cuda")
    if torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def free(device):
    if device.type == "cuda":
        torch.cuda.empty_cache()
    elif device.type == "mps":
        torch.mps.empty_cache()


def setup(bender_csv, arms, device_str, split):
    """Load data, tokenizer and a cache_for(arm, seed) for frozen arms."""
    device = pick_device(device_str)
    print(f"Device: {device}   Split: {split}")

    df      = load_data(bender_csv)
    # BENDER holds out viruses; a CSV with an is_ood column (ATLAS: held-out folds) uses that
    is_ood  = (df["is_ood"].astype(str).str.lower() == "true" if "is_ood" in df.columns
               else df["kingdom"] == "Viruses")
    ood     = df[is_ood].reset_index(drop=True)
    non_ood = df[~is_ood]
    print(f"OOD: {len(ood)}   non-OOD: {len(non_ood)}")
    if split == "random":
        non_ood = non_ood.drop(columns=["cluster_id"], errors="ignore")
    tokenizer = AutoTokenizer.from_pretrained(TOKENIZER)

    # frozen arms embed the extra-eval sequences together with BENDER's
    seqs  = df["sequence"].tolist()
    seqs += [s for _, e in EXTRA_EVAL for s in e["sequence"].tolist()]
    store = {}

    def cache_for(arm, seed):
        """
        Frozen embeddings for this arm. Pretrained ones (IDP-ESM2, SeqDance)
        are the same for every seed; random-init ones use a backbone drawn
        with this seed. Only one random-init cache is kept at a time to bound
        memory.
        """
        init = ARMS[arm]["init"]
        src  = ARMS[arm].get("backbone", "idp_esm2")
        key  = src if init == "frozen" else f"random_{seed}"
        if key not in store:
            if init == "frozen_random":
                for k in [k for k in store if k.startswith("random_")]:
                    del store[k]
                torch.manual_seed(seed)
            if src == "prott5":
                store[key] = embed_residues_prott5(seqs, device)
            elif src == "geograph":
                store[key] = embed_residues_geograph(seqs, device)
            else:
                if src == "seqdance":
                    backbone = load_seqdance(SEQDANCE_CKPT)
                elif src == "idp_esm2_150m":
                    backbone = load_idp_esm2_150m()
                elif src == "esm2_8m":
                    backbone = load_esm2_8m()
                else:
                    backbone = build_backbone(
                        "pretrained" if init == "frozen" else "random")
                backbone = backbone.to(device)
                store[key] = embed_residues(seqs, tokenizer, backbone, device)
                del backbone
            free(device)
        return store[key]

    return device, ood, non_ood, tokenizer, cache_for


# --subsample_train N: keep N training sequences (seeded), with val/test unchanged. Used for
# the data-size control: BENDER cut to the size of the ATLAS training split.
SUBSAMPLE_TRAIN = None


def split_data(non_ood, seed):
    train_df, val_df, test_df = make_splits(non_ood, seed=seed)
    if SUBSAMPLE_TRAIN and SUBSAMPLE_TRAIN < len(train_df):
        train_df = train_df.sample(n=SUBSAMPLE_TRAIN, random_state=seed).reset_index(drop=True)
        print(f"Training set subsampled to {len(train_df)} (seed {seed})")
    return train_df, val_df, test_df


def candidate_dir(out_dir, arm, lr):
    return os.path.join(out_dir, "lr_candidates", f"{arm}_lr{lr:g}")


def read_candidates(out_dir, arm):
    return [json.load(open(f)) for f in glob.glob(
        os.path.join(out_dir, "lr_candidates", f"{arm}_lr*", "val.json"))]


def select_lr(out_dir, arm):
    """Backbone LR with the lowest validation loss among the arm's candidates."""
    if is_frozen(arm):
        return None
    cands = read_candidates(out_dir, arm)
    if not cands:
        raise FileNotFoundError(
            f"No LR candidates for {arm} in {out_dir}/lr_candidates; "
            f"run --mode candidate first")
    return min(cands, key=lambda c: c["best_val_loss"])["backbone_lr"]


def run_single(bender_csv, out_dir, arm, seed, mode, lr=None, device_str=None,
               epochs=None, split="cluster"):
    """
    One training run, for one job per run on a cluster.
      candidate: train at the given LR; outputs + val loss go to
                 lr_candidates/<arm>_lr<lr>/ and are promoted by summarize()
                 if this LR wins.
      seed:      train at the given LR if one is passed, else at the arm's best candidate
                 LR; outputs go to out_dir.
    """
    frozen = is_frozen(arm)
    if mode == "candidate":
        if frozen or lr is None:
            raise ValueError("--mode candidate needs a non-frozen arm and --backbone_lr")
        dest = candidate_dir(out_dir, arm, lr)
    else:
        lr   = lr if lr is not None else select_lr(out_dir, arm)
        dest = out_dir
        print(f"{arm}: backbone lr = {fmt_lr(lr)}")
    os.makedirs(dest, exist_ok=True)

    device, ood, non_ood, tokenizer, cache_for = setup(bender_csv, [arm], device_str, split)
    train_df, val_df, test_df = split_data(non_ood, seed)
    splits = [("bender_test", test_df), ("ood_viruses", ood)]

    predict_fn, vl = train_arm(arm, train_df, val_df, tokenizer, device,
                               seed, lr, epochs, cache_for)
    evaluate_and_save(predict_fn, arm, seed, lr, splits, dest)
    if mode == "candidate":
        with open(os.path.join(dest, "val.json"), "w") as f:
            json.dump({"arm": arm, "backbone_lr": lr, "seed": seed,
                       "best_val_loss": vl}, f)
        print(f"  → {arm} lr={lr:g}: best smoothed val loss {vl:.4f}")


def run(bender_csv, out_dir, arms, seeds, device_str=None, epochs=None,
        backbone_lr=None, split="cluster", skip_summary=False):
    os.makedirs(out_dir, exist_ok=True)
    device, ood, non_ood, tokenizer, cache_for = setup(bender_csv, arms, device_str, split)

    # ── first seed: pick each arm's backbone LR on validation loss ───
    # The winning model on this seed is kept and evaluated, not retrained.
    sweep_seed = seeds[0]
    train_df, val_df, test_df = split_data(non_ood, sweep_seed)
    splits = [("bender_test", test_df), ("ood_viruses", ood)]
    chosen, sweep_rows = {}, []
    for arm in arms:
        frozen = is_frozen(arm)
        lrs = ARMS[arm]["backbone_lrs"] if frozen or not backbone_lr else [backbone_lr]
        best = None
        for lr in lrs:
            predict_fn, vl = train_arm(arm, train_df, val_df, tokenizer, device,
                                       sweep_seed, lr, epochs, cache_for)
            if not frozen:
                sweep_rows.append({"arm": arm, "backbone_lr": lr,
                                   "best_val_loss": vl})
                print(f"  → {arm} lr={lr:g}: best smoothed val loss {vl:.4f}")
            if best is None or vl < best[0]:
                best = (vl, lr, predict_fn)
            else:
                del predict_fn
            free(device)
        _, lr, predict_fn = best
        chosen[arm] = lr
        print(f"\n{arm}: backbone lr = {fmt_lr(lr)}")
        evaluate_and_save(predict_fn, arm, sweep_seed, lr, splits, out_dir)
        del predict_fn, best
        free(device)

    # one file per arm so parallel per-arm jobs don't overwrite each other
    if sweep_rows:
        sweep = pd.DataFrame(sweep_rows)
        sweep["chosen"] = [chosen[a] == lr for a, lr in
                           zip(sweep["arm"], sweep["backbone_lr"])]
        for arm, grp in sweep.groupby("arm"):
            grp.to_csv(os.path.join(out_dir, f"lr_sweep_{arm}.csv"), index=False)

    # ── remaining seeds at the selected LR ───────────────────────────
    for seed in seeds[1:]:
        train_df, val_df, test_df = split_data(non_ood, seed)
        splits = [("bender_test", test_df), ("ood_viruses", ood)]
        for arm in arms:
            predict_fn, _ = train_arm(arm, train_df, val_df, tokenizer, device,
                                      seed, chosen[arm], epochs, cache_for)
            evaluate_and_save(predict_fn, arm, seed, chosen[arm], splits, out_dir)
            del predict_fn
            free(device)

    if not skip_summary:
        summarize(out_dir)

# ─────────────────────────────────────────────
# SUMMARY
# ─────────────────────────────────────────────

def _r2(y, yh):
    return 1 - ((y - yh) ** 2).sum() / (((y - y.mean()) ** 2).sum() + 1e-10)


def paired_bootstrap(out_dir, arm_a, arm_b, split="ood_viruses",
                     n_boot=N_BOOT, seed=0):
    """
    95% CI for R²(arm_b) − R²(arm_a), resampling sequences. The OOD set is the
    same for every seed and arm, so per-seed differences are averaged within
    each resample. Only seeds present for both arms are used.
    """
    def seeds_of(arm):
        return {int(re.search(r"_s(\d+)_", os.path.basename(p)).group(1))
                for p in glob.glob(os.path.join(
                    out_dir, f"preds_{arm}_s*_{split}.csv"))}

    pairs = []
    for s in sorted(seeds_of(arm_a) & seeds_of(arm_b)):
        da = pd.read_csv(os.path.join(out_dir, f"preds_{arm_a}_s{s}_{split}.csv"))
        db = pd.read_csv(os.path.join(out_dir, f"preds_{arm_b}_s{s}_{split}.csv"))
        assert (da["sequence"] == db["sequence"]).all(), "row mismatch"
        pairs.append((da, db))
    if not pairs:
        return None

    n   = len(pairs[0][0])
    idx = np.random.default_rng(seed).integers(0, n, size=(n_boot, n))
    rows = []
    for t in BENDER_TARGETS:
        obs, boots = [], np.zeros(n_boot)
        for da, db in pairs:
            y, ya, yb = (da[f"{t}_true"].values, da[f"{t}_pred"].values,
                         db[f"{t}_pred"].values)
            obs.append(_r2(y, yb) - _r2(y, ya))
            for b in range(n_boot):
                i = idx[b]
                boots[b] += _r2(y[i], yb[i]) - _r2(y[i], ya[i])
        boots /= len(pairs)
        lo, hi = np.percentile(boots, [2.5, 97.5])
        rows.append({"target": t, "delta_r2": np.mean(obs),
                     "ci_lo": lo, "ci_hi": hi, "n_seeds": len(pairs)})
    return pd.DataFrame(rows)


def promote_candidates(out_dir):
    """
    For arms trained as one job per run: copy the winning LR candidate's
    first-seed outputs into out_dir and write lr_sweep_<arm>.csv.
    """
    for arm in ARMS:
        cands = read_candidates(out_dir, arm)
        if not cands:
            continue
        best = select_lr(out_dir, arm)
        pd.DataFrame([{"arm": arm, "backbone_lr": c["backbone_lr"],
                       "best_val_loss": c["best_val_loss"],
                       "chosen": c["backbone_lr"] == best} for c in cands]
                     ).sort_values("backbone_lr").to_csv(
            os.path.join(out_dir, f"lr_sweep_{arm}.csv"), index=False)
        src = candidate_dir(out_dir, arm, best)
        for f in glob.glob(os.path.join(src, "results_*.csv")) + \
                 glob.glob(os.path.join(src, "preds_*.csv")):
            shutil.copy(f, out_dir)


def summarize(out_dir):
    promote_candidates(out_dir)
    files = glob.glob(os.path.join(out_dir, "results_*_s*.csv"))
    if not files:
        print("No results found."); return
    res = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    res.to_csv(os.path.join(out_dir, "all_results.csv"), index=False)

    sweeps = glob.glob(os.path.join(out_dir, "lr_sweep_*.csv"))
    if sweeps:
        sweep = pd.concat([pd.read_csv(f) for f in sweeps], ignore_index=True)
        sweep.to_csv(os.path.join(out_dir, "lr_sweep.csv"), index=False)
        print("\nBackbone LR selection (val loss, first seed)")
        for _, r in sweep.iterrows():
            print(f"  {r['arm']:14s} lr={r['backbone_lr']:g}  "
                  f"val={r['best_val_loss']:.4f}{'  ← chosen' if r['chosen'] else ''}")

    g    = res.groupby(["split", "arm"])[BENDER_TARGETS]
    mean = g.mean()
    se   = g.std(ddof=1) / np.sqrt(g.count())
    print(f"\n{'='*70}\nR² mean ± SE across seeds")
    for (split, arm), m in mean.iterrows():
        s = se.loc[(split, arm)]
        print(f"{split:12s} {arm:14s} " + "  ".join(
            f"{t}={m[t]:.3f}±{0 if np.isnan(s[t]) else s[t]:.3f}"
            for t in BENDER_TARGETS))

    for arm_a, arm_b in COMPARISONS:
        boot = paired_bootstrap(out_dir, arm_a, arm_b)
        if boot is None:
            continue
        boot.to_csv(os.path.join(out_dir, f"bootstrap_{arm_b}_minus_{arm_a}_ood.csv"),
                    index=False)
        print(f"\nOOD ΔR² ({arm_b} − {arm_a}), paired bootstrap 95% CI")
        for _, r in boot.iterrows():
            print(f"  {r['target']:6s} {r['delta_r2']:+.3f} "
                  f"[{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}]  (n_seeds={r['n_seeds']})")

# ─────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────

if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description="Pretraining ablation on BENDER: scratch vs. evo fine-tuned vs. frozen deep probe")
    p.add_argument("--bender", help="Path to BENDER CSV (A0 or a0 column)")
    p.add_argument("--out", default="ft_results/")
    p.add_argument("--arms", nargs="+", default=list(ARMS), choices=list(ARMS))
    p.add_argument("--seeds", nargs="+", type=int, default=[42, 67, 93])
    p.add_argument("--split", choices=["cluster", "random"], default="cluster",
                   help="cluster: idp_esm.py split; random: run_deep_geohead.py split")
    p.add_argument("--epochs", type=int, default=None,
                   help=f"Max epochs for every arm (default {EPOCHS} for A/B, "
                        f"{DEEP_EPOCHS} for C)")
    p.add_argument("--backbone_lr", type=float, default=None,
                   help="Use this backbone LR for A/B and skip LR selection")
    p.add_argument("--device", default=None)
    p.add_argument("--seqdance", default=SEQDANCE_CKPT,
                   help="SeqDance safetensors checkpoint (arms G, H)")
    p.add_argument("--summarize", action="store_true",
                   help="Only aggregate existing results in --out")
    p.add_argument("--skip_summary", action="store_true",
                   help="Don't aggregate at the end (for parallel per-arm jobs)")
    p.add_argument("--mode", choices=["all", "candidate", "seed"], default="all",
                   help="all: every arm/seed in one process; candidate/seed: "
                        "one run per job (one arm, one seed)")
    p.add_argument("--target_set", choices=["geometric", "network", "atlas"], default="geometric",
                   help="geometric: rg, ree, nu, delta, a0; network: contact-network descriptors; "
                        "atlas: log_rmsf, rg_nm, helix/strand/coil fractions (ATLAS CSV)")
    p.add_argument("--subsample_train", type=int, default=None, metavar="N",
                   help="Keep N training sequences per seed (data-size control)")
    p.add_argument("--list_lrs", metavar="ARM", choices=list(ARMS),
                   help="Print the arm's candidate backbone LRs (none if frozen) and exit")
    p.add_argument("--extra_eval", nargs="*", default=[], metavar="CSV",
                   help="Extra prediction-only sets (sequence, kingdom); writes "
                        "preds_<arm>_s<seed>_<csv name>.csv, e.g. saxs_eval_63.csv")
    a = p.parse_args()
    SEQDANCE_CKPT = a.seqdance
    use_target_set(a.target_set)
    EXTRA_EVAL[:] = [load_extra(f) for f in a.extra_eval]
    SUBSAMPLE_TRAIN = a.subsample_train

    if a.list_lrs:
        print(" ".join(f"{lr:g}" for lr in ARMS[a.list_lrs]["backbone_lrs"]
                       if lr is not None))
    elif a.summarize:
        summarize(a.out)
    else:
        if not a.bender:
            p.error("--bender is required unless --summarize")
        if a.mode == "all":
            run(a.bender, a.out, a.arms, a.seeds, a.device, a.epochs,
                a.backbone_lr, a.split, a.skip_summary)
        else:
            if len(a.arms) != 1 or len(a.seeds) != 1:
                p.error(f"--mode {a.mode} takes exactly one --arms and one --seeds")
            run_single(a.bender, a.out, a.arms[0], a.seeds[0], a.mode,
                       a.backbone_lr, a.device, a.epochs, a.split)
