"""
run_deep_geohead.py

Deep probing ablation for IDP-ESM2-8M on BENDER.

Trains a high-capacity residual MLP head (4 layers, 512-wide, LayerNorm,
position-aware attention pooling, ~2.3M params) on frozen IDP-ESM2-8M
embeddings.  Answers whether a far more expressive probe closes the ν gap
to KESTREL, or whether the bottleneck is in the frozen representations.

Usage:
    python run_deep_geohead.py \
        --bender '/path/to/BENDER_BIO/BENDER_BIO.csv' \
        --out    '/path/to/ES_results/IDP ESM/deep_probe_results/' \
        --seeds  42 67 93 --device mps
"""

import os, argparse
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.optim import AdamW
from torch.optim.lr_scheduler import CosineAnnealingLR
from torch.utils.data import Dataset, DataLoader
import numpy as np
import pandas as pd
from collections import deque
from tqdm import tqdm
from transformers import AutoTokenizer, AutoModel

# ─────────────────────────────────────────────
# CONSTANTS  (match idp_esm.py exactly)
# ─────────────────────────────────────────────
BENDER_TARGETS = ["rg", "ree", "nu", "delta", "A0"]
ESM2_8M = {
    "hf_id":      "InstaDeepAI/IDP-ESM2-8M",
    "tokenizer":  "facebook/esm2_t6_8M_UR50D",
    "hidden_dim": 320,
}
MAX_SEQ_LEN    = 256
BATCH_SIZE     = 32
HEAD_EPOCHS    = 300
HEAD_PATIENCE  = 30
HEAD_LR        = 1e-3    # lower LR for deeper network
HEAD_DROPOUT   = 0.1

# ─────────────────────────────────────────────
# HEAD ARCHITECTURE
# ─────────────────────────────────────────────

class _ResBlock(nn.Module):
    def __init__(self, H, dropout):
        super().__init__()
        self.block = nn.Sequential(
            nn.LayerNorm(H),
            nn.Linear(H, H), nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(H, H),
        )
    def forward(self, x):
        return x + self.block(x)


class DeepGeoHead(nn.Module):
    """
    Position-aware attention pooling + 4-layer residual MLP (512-wide).
    ~2.3M trainable parameters vs ~42k for the shallow baseline.
    """
    def __init__(self, hidden_dim, n_out=len(BENDER_TARGETS),
                 H=512, n_blocks=4, dropout=HEAD_DROPOUT):
        super().__init__()
        self.attn_q  = nn.Linear(hidden_dim, 1, bias=False)
        self.proj_in = nn.Linear(hidden_dim, H)
        self.blocks  = nn.Sequential(*[_ResBlock(H, dropout) for _ in range(n_blocks)])
        self.out     = nn.Sequential(
            nn.LayerNorm(H),
            nn.Linear(H, 128), nn.SiLU(),
            nn.Linear(128, n_out),
        )

    def forward(self, x, mask):
        # x: (B, L, D)   mask: (B, L) float, 1=real
        scores  = self.attn_q(x).squeeze(-1)            # (B, L)
        scores  = scores.masked_fill(mask == 0, -1e9)
        weights = torch.softmax(scores, dim=-1)          # (B, L)
        pooled  = (weights.unsqueeze(-1) * x).sum(1)    # (B, D)
        h = self.proj_in(pooled)                         # (B, H)
        h = self.blocks(h)
        return self.out(h)

    def n_params(self):
        return sum(p.numel() for p in self.parameters() if p.requires_grad)


# ─────────────────────────────────────────────
# DATA
# ─────────────────────────────────────────────

def load_bender(path):
    df = pd.read_csv(path)
    df = df.dropna(subset=["sequence"] + BENDER_TARGETS)
    n_before = len(df)
    df = df[df["sequence"].str.len() <= MAX_SEQ_LEN].reset_index(drop=True)
    print(f"BENDER: {n_before} → {len(df)} sequences (≤{MAX_SEQ_LEN} aa)")
    return df


def make_splits(df, seed):
    rng  = np.random.default_rng(seed)
    ood  = df[df["kingdom"] == "Viruses"].reset_index(drop=True)
    rest = df[df["kingdom"] != "Viruses"].reset_index(drop=True)
    idx  = rng.permutation(len(rest))
    n1   = int(0.80 * len(idx)); n2 = int(0.10 * len(idx))
    train = rest.iloc[idx[:n1]].reset_index(drop=True)
    val   = rest.iloc[idx[n1:n1+n2]].reset_index(drop=True)
    test  = rest.iloc[idx[n1+n2:]].reset_index(drop=True)
    print(f"Split (seed {seed}): train={len(train)} val={len(val)} "
          f"test={len(test)} ood={len(ood)}")
    return train, val, test, ood


class SeqEmbDataset(Dataset):
    def __init__(self, emb_list, mask_list, targets_df, t_mean, t_std):
        self.embs   = emb_list
        self.masks  = mask_list
        t_raw = torch.tensor(targets_df[BENDER_TARGETS].values.astype(float),
                             dtype=torch.float32)
        self.t_raw  = t_raw
        self.mean   = torch.tensor(t_mean, dtype=torch.float32)
        self.std    = torch.tensor(t_std,  dtype=torch.float32)
        self.t_norm = torch.nan_to_num((t_raw - self.mean) / self.std, nan=0.0)

    def __len__(self): return len(self.embs)

    def __getitem__(self, idx):
        return (self.embs[idx].float(), self.masks[idx],
                self.t_norm[idx], self.t_raw[idx])


def collate(batch):
    embs, masks, t_norm, t_raw = zip(*batch)
    max_len = max(e.shape[0] for e in embs)
    D = embs[0].shape[1]; B = len(embs)
    emb_pad  = torch.zeros(B, max_len, D)
    mask_pad = torch.zeros(B, max_len)
    for i, (e, m) in enumerate(zip(embs, masks)):
        L = e.shape[0]
        emb_pad[i, :L]  = e
        mask_pad[i, :L] = m
    return emb_pad, mask_pad, torch.stack(t_norm), torch.stack(t_raw)


# ─────────────────────────────────────────────
# EMBEDDING EXTRACTION
# ─────────────────────────────────────────────

@torch.no_grad()
def extract_per_residue(sequences, tokenizer, model, device, batch_size=16):
    emb_list, mask_list = [], []
    for i in tqdm(range(0, len(sequences), batch_size), desc="Extracting"):
        batch  = [s[:MAX_SEQ_LEN] for s in sequences[i:i+batch_size]]
        inputs = tokenizer(batch, return_tensors="pt", padding=True,
                           truncation=True, max_length=MAX_SEQ_LEN + 2)
        inputs = {k: v.to(device) for k, v in inputs.items()}
        out    = model(**inputs)
        hidden = out.last_hidden_state
        amask  = inputs["attention_mask"].float()
        for j in range(len(batch)):
            lengths = int(amask[j].sum().item())
            h = hidden[j, 1:lengths-1, :].cpu().half()
            m = amask[j, 1:lengths-1].cpu().float()
            emb_list.append(h)
            mask_list.append(m)
    return emb_list, mask_list


# ─────────────────────────────────────────────
# TRAINING
# ─────────────────────────────────────────────

def r2(pred, target):
    ss_res = ((target - pred) ** 2).sum(0)
    ss_tot = ((target - target.mean(0)) ** 2).sum(0) + 1e-10
    result = (1 - ss_res / ss_tot).tolist()
    return result if isinstance(result, list) else [result]


def train_head(train_ds, val_ds, out_dir, name, device):
    os.makedirs(out_dir, exist_ok=True)
    hidden_dim = ESM2_8M["hidden_dim"]
    train_dl = DataLoader(train_ds, batch_size=BATCH_SIZE, shuffle=True,
                          collate_fn=collate, num_workers=0)
    val_dl   = DataLoader(val_ds,   batch_size=BATCH_SIZE, shuffle=False,
                          collate_fn=collate, num_workers=0)

    model = DeepGeoHead(hidden_dim).to(device)
    opt   = AdamW(model.parameters(), lr=HEAD_LR, weight_decay=1e-4)
    sched = CosineAnnealingLR(opt, T_max=HEAD_EPOCHS)
    best, wait = float("inf"), 0
    ckpt = os.path.join(out_dir, f"{name}_best.pt")
    win  = deque(maxlen=3)

    print(f"\n{name}  ({model.n_params():,} trainable params)")
    print(f"{'Ep':>4} {'TrainL':>8} {'ValL':>8} {'nu_R2':>8}")
    print("─" * 36)

    nu_idx = BENDER_TARGETS.index("nu")

    for ep in range(HEAD_EPOCHS):
        model.train(); tl = 0
        for emb, mask, t, _ in train_dl:
            emb, mask, t = emb.to(device), mask.to(device), t.to(device)
            loss = F.mse_loss(model(emb, mask), t)
            opt.zero_grad(); loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step(); tl += loss.item()
        tl /= len(train_dl); sched.step()

        model.eval(); vl = 0; vp, vt = [], []
        with torch.no_grad():
            for emb, mask, t, t_raw in val_dl:
                emb, mask, t = emb.to(device), mask.to(device), t.to(device)
                p = model(emb, mask)
                vl += F.mse_loss(p, t).item()
                vp.append(p.cpu()); vt.append(t_raw)
        vl /= len(val_dl)
        vp = torch.cat(vp); vt = torch.cat(vt)
        t_mean_t = train_ds.mean.clone(); t_std_t = train_ds.std.clone()
        vp_raw = vp * t_std_t + t_mean_t
        y = vt[:, nu_idx].numpy(); yh = vp_raw[:, nu_idx].numpy()
        nu_r2 = float(1 - ((y-yh)**2).sum() / (((y-y.mean())**2).sum() + 1e-10))

        if ep % 25 == 0 or ep < 5:
            print(f"{ep+1:>4} {tl:>8.4f} {vl:>8.4f} {nu_r2:>8.3f}")

        win.append(vl)
        sm = sum(win) / len(win)
        if sm < best:
            best = sm; wait = 0
            torch.save({"state_dict": model.state_dict(),
                        "t_mean": train_ds.mean.tolist(),
                        "t_std":  train_ds.std.tolist()}, ckpt)
        else:
            wait += 1
            if wait >= HEAD_PATIENCE:
                print(f"Early stop @ ep {ep+1}"); break

    ckpt_data = torch.load(ckpt, map_location=device, weights_only=False)
    model.load_state_dict(ckpt_data["state_dict"])
    return model, np.array(ckpt_data["t_mean"]), np.array(ckpt_data["t_std"])


@torch.no_grad()
def evaluate(model, ds, t_mean, t_std, split_name, device):
    dl = DataLoader(ds, batch_size=BATCH_SIZE, shuffle=False,
                    collate_fn=collate, num_workers=0)
    model.eval(); preds, targets = [], []
    t_mean_t = torch.tensor(t_mean, dtype=torch.float32)
    t_std_t  = torch.tensor(t_std,  dtype=torch.float32)
    for emb, mask, _, t_raw in dl:
        emb, mask = emb.to(device), mask.to(device)
        p = model(emb, mask).cpu() * t_std_t + t_mean_t
        preds.append(p); targets.append(t_raw)
    preds   = torch.cat(preds)
    targets = torch.cat(targets)
    scores  = r2(preds, targets)
    print(f"\n-- {split_name} --")
    for tgt, s in zip(BENDER_TARGETS, scores):
        print(f"  {tgt:<8} R2={s:.4f}")
    return dict(zip(BENDER_TARGETS, scores))


# ─────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────

def run(bender_csv, out_dir, seeds, device_str=None):
    os.makedirs(out_dir, exist_ok=True)
    device = (torch.device(device_str) if device_str
              else torch.device("cuda" if torch.cuda.is_available() else "cpu"))
    print(f"Device: {device}")

    df = load_bender(bender_csv)

    print(f"\nLoading IDP-ESM2-8M backbone …")
    tokenizer = AutoTokenizer.from_pretrained(ESM2_8M["tokenizer"])
    backbone  = AutoModel.from_pretrained(ESM2_8M["hf_id"])
    backbone.eval().to(device)
    for p in backbone.parameters(): p.requires_grad = False

    all_rows = []

    for seed in seeds:
        print(f"\n{'='*60}\nSEED {seed}\n{'='*60}")
        torch.manual_seed(seed); np.random.seed(seed)

        train_df, val_df, test_df, ood_df = make_splits(df, seed)

        print("\nExtracting per-residue embeddings …")
        train_emb, train_mask = extract_per_residue(
            train_df["sequence"].tolist(), tokenizer, backbone, device)
        val_emb,   val_mask   = extract_per_residue(
            val_df["sequence"].tolist(),   tokenizer, backbone, device)
        test_emb,  test_mask  = extract_per_residue(
            test_df["sequence"].tolist(),  tokenizer, backbone, device)
        ood_emb,   ood_mask   = extract_per_residue(
            ood_df["sequence"].tolist(),   tokenizer, backbone, device)

        t_mean = train_df[BENDER_TARGETS].mean().values.astype(float)
        t_std  = train_df[BENDER_TARGETS].std().clip(lower=1e-6).values.astype(float)

        train_ds = SeqEmbDataset(train_emb, train_mask, train_df, t_mean, t_std)
        val_ds   = SeqEmbDataset(val_emb,   val_mask,   val_df,   t_mean, t_std)
        test_ds  = SeqEmbDataset(test_emb,  test_mask,  test_df,  t_mean, t_std)
        ood_ds   = SeqEmbDataset(ood_emb,   ood_mask,   ood_df,   t_mean, t_std)

        name  = f"seed{seed}_deep_pos_aware"
        model, tm, ts = train_head(
            train_ds, val_ds,
            os.path.join(out_dir, f"seed{seed}"), name, device)

        for split_name, ds in [("test", test_ds), ("ood_viruses", ood_ds)]:
            scores = evaluate(model, ds, tm, ts, f"{name} / {split_name}", device)
            for tgt, s in scores.items():
                all_rows.append({
                    "seed": seed, "head": "deep_pos_aware",
                    "split": split_name, "target": tgt, "r2": s,
                })

    out_df   = pd.DataFrame(all_rows)
    out_path = os.path.join(out_dir, "deep_probe_results.csv")
    out_df.to_csv(out_path, index=False)
    print(f"\nResults saved to {out_path}")

    print(f"\n{'='*70}")
    print("OOD VIRAL R2  —  DeepGeoHead  (mean ± SE across seeds)")
    print(f"{'Target':10s} {'DeepPosAware':>14} {'vs KESTREL':>12}")
    print("─" * 40)
    kestrel = {"nu": 0.898, "A0": 0.806}
    ood = out_df[out_df["split"] == "ood_viruses"]
    for tgt in BENDER_TARGETS:
        dp = ood[ood["target"] == tgt]["r2"]
        k  = kestrel.get(tgt)
        k_str = f"  ES={dp.mean()/k:.3f}" if k else ""
        print(f"{tgt:10s} {dp.mean():>8.4f}±{dp.sem():.4f}{k_str}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--bender",  required=True)
    p.add_argument("--out",     default="deep_probe_results/")
    p.add_argument("--seeds",   nargs="+", type=int, default=[42, 67, 93])
    p.add_argument("--device",  default=None)
    a = p.parse_args()
    run(a.bender, a.out, a.seeds, a.device)
