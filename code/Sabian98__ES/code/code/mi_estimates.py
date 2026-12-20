"""
mi_estimates.py

KSG and MINE estimates of I(T; Y | log p) on the viral test set under the matched protocol
(Appendix L). The estimator code below is unchanged from our preliminary analysis: statistics
network [d+1] -> ELU(256) -> ELU(128) -> 1, Adam at 3e-4, batch 256, 2,000 gradient steps,
Donsker-Varadhan bound with EMA-corrected gradients (Belghazi et al. 2018), estimate averaged
over the last 20% of steps, I(T; Y | Z) = I([T, Z]; Y) - I(Z; Y) from two networks, a
1,000-resample bootstrap interval, and KSG (Kraskov et al. 2004) with k = 3, 5, 10 on a
50-component PCA of the standardised embedding, each MI term clipped at zero.

Two inputs differ from the preliminary analysis, which used the mean-pooled embedding of the
original ESM2-8M and conditioned on the random-mask log-perplexity of IDP-ESM2-8M:
  T = mean-pooled final-layer embedding of IDP-ESM2-8M (320-d, CLS/EOS excluded)
  Z = strided pseudo-log-likelihood log p of IDP-ESM2-8M (local_probes.py), as in the paper
Sequences are the 1,015 viral sequences of the matched filter (load_data, <= 256 aa).

    python mi_estimates.py --bender ../data/BENDER_BIO.csv \
        --logp ../results/probe_analyses/logp_per_sequence.csv --out mi_results/

Writes mi_estimates.csv (one row per target and MINE seed) and mi_summary.csv (mean and s.d.
over seeds, KSG at each k with its two chain-rule terms, and the KSG difference before
clipping the conditional term).
"""

import os
import math
import argparse

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from scipy.special import digamma
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler
from tqdm import tqdm
from transformers import AutoTokenizer, EsmModel

from finetune_arms import load_data

TARGETS = ["rg", "ree", "nu", "delta", "a0"]
IDP_ESM2_8M = "InstaDeepAI/IDP-ESM2-8M"
TOKENIZER   = "facebook/esm2_t6_8M_UR50D"

MINE_H1      = 256      # network hidden-1
MINE_H2      = 128      # network hidden-2
EMA_ALPHA    = 0.01     # EMA smoothing factor (Eq. 12, Belghazi 2018)
LR           = 3e-4
BATCH_SIZE   = 256
PCA_DIMS     = 50       # KSG embedding compression
KSG_K        = 5        # KSG neighbours (default)

# ─────────────────────────────────────────────────────────────────────────────
# ESTIMATORS (unchanged from the preliminary analysis)
# ─────────────────────────────────────────────────────────────────────────────

class StatNet(nn.Module):
    """T_θ : X × Y → ℝ  (the statistics network)."""
    def __init__(self, x_dim: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(x_dim + 1, MINE_H1), nn.ELU(),
            nn.Linear(MINE_H1,   MINE_H2), nn.ELU(),
            nn.Linear(MINE_H2,   1),
        )

    def forward(self, x: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
        """Return T_θ(x, y), shape (B,)."""
        return self.net(torch.cat([x, y], dim=-1)).squeeze(-1)


# ─────────────────────────────────────────────────────────────────────────────
# MINE TRAINING  (Algorithm 1 + Eq. 12, Belghazi 2018)
# ─────────────────────────────────────────────────────────────────────────────

def train_mine(X_np: np.ndarray,
               Y_np: np.ndarray,
               n_epochs: int = 600,
               lr: float = LR,
               batch_size: int = BATCH_SIZE,
               device: str = "cpu",
               seed: int = 0) -> float:
    """
    Train MINE on I(X ; Y) via the DV lower bound with EMA gradient
    correction (Belghazi 2018, Algorithm 1 + Eq. 12).

    Returns
    -------
    float
        MINE estimate of I(X ; Y) in nats, averaged over the last 20 %
        of training epochs (convergence window).
    """
    torch.manual_seed(seed)
    np.random.seed(seed)

    X = torch.tensor(X_np, dtype=torch.float32, device=device)
    Y = torch.tensor(Y_np, dtype=torch.float32, device=device).reshape(-1, 1)
    N = len(X)

    net = StatNet(x_dim=X.shape[1]).to(device)
    opt = torch.optim.Adam(net.parameters(), lr=lr)

    et_ema   = 1.0          # exponential moving average of E[e^{T_marginal}]
    mi_trace = []           # DV value estimate per epoch

    for epoch in range(n_epochs):
        # ── Algorithm 1: draw joint and marginal mini-batches ─────────────
        idx_j = torch.randperm(N, device=device)[:batch_size]
        idx_m = torch.randperm(N, device=device)[:batch_size]   # shuffle Y

        t_joint   = net(X[idx_j], Y[idx_j])          # T_θ ~ P_{XY}
        t_marginal = net(X[idx_j], Y[idx_m])          # T_θ ~ P_X ⊗ P_Y

        # ── EMA update for bias-corrected denominator (Eq. 12) ───────────
        et = torch.exp(t_marginal).mean()
        et_ema = EMA_ALPHA * et.item() + (1.0 - EMA_ALPHA) * et_ema

        # ── Loss (bias-corrected gradient, Eq. 12) ────────────────────────
        # Gradient of log(et) is scaled by (et/et_ema) so the effective
        # denominator in ∇V becomes et_ema instead of et  →  lower variance.
        loss = -(t_joint.mean()
                 - torch.log(et.clamp(min=1e-20)) * (et / et_ema).detach())

        opt.zero_grad()
        loss.backward()
        opt.step()

        # ── DV value estimate for monitoring (unbiased) ───────────────────
        with torch.no_grad():
            mi_hat = t_joint.mean().item() - math.log(max(et.item(), 1e-20))
        mi_trace.append(mi_hat)

    burn_in = int(0.8 * n_epochs)
    return float(np.mean(mi_trace[burn_in:]))


def mine_multi_seed(X_np: np.ndarray,
                    Y_np: np.ndarray,
                    n_seeds: int = 5,
                    seed_offset: int = 0,
                    **kwargs) -> tuple[float, float]:
    """Run MINE with n_seeds random seeds; return (mean, std)."""
    ests = [train_mine(X_np, Y_np, seed=seed_offset + s, **kwargs)
            for s in range(n_seeds)]
    return float(np.mean(ests)), float(np.std(ests))


# ─────────────────────────────────────────────────────────────────────────────
# CONDITIONAL MI VIA CHAIN RULE
# ─────────────────────────────────────────────────────────────────────────────

def estimate_conditional_mine(T_np: np.ndarray,
                               Y_np: np.ndarray,
                               Z_np: np.ndarray,
                               n_seeds: int = 5,
                               seed_offset: int = 0,
                               device: str = "cpu",
                               **kwargs) -> dict:
    """
    Estimate ε_A1 = I(T ; Y | Z) via chain rule:
        I(T ; Y | Z) = I([T, Z] ; Y) - I(Z ; Y)

    Parameters
    ----------
    T_np : (N, 320)  ESM2-8M mean-pool embeddings (standardised)
    Y_np : (N,)      IDP target (standardised)
    Z_np : (N,)      log-perplexity (standardised)

    Returns
    -------
    dict with keys: I_full, I_full_sd, I_null, I_null_sd, eps_A1, eps_A1_sd
    """
    Z = Z_np.reshape(-1, 1)

    # [T, Z] → Y :  I([T_PLM, log_ppl] ; Y)
    X_full = np.concatenate([T_np, Z], axis=1)      # (N, 321)
    # [Z]   → Y :  I(log_ppl ; Y)
    X_null = Z                                        # (N, 1)

    mu_f, sd_f = mine_multi_seed(X_full, Y_np, n_seeds=n_seeds,
                                  seed_offset=seed_offset, device=device, **kwargs)
    mu_n, sd_n = mine_multi_seed(X_null, Y_np, n_seeds=n_seeds,
                                  seed_offset=seed_offset, device=device, **kwargs)

    eps     = mu_f - mu_n
    eps_sd  = math.sqrt(sd_f**2 + sd_n**2)

    return dict(I_full=mu_f, I_full_sd=sd_f,
                I_null=mu_n, I_null_sd=sd_n,
                eps_A1=eps,  eps_A1_sd=eps_sd)


# ─────────────────────────────────────────────────────────────────────────────
# BOOTSTRAP 95 % CI
# Fit n_seeds networks on full data, then evaluate DV on bootstrap resamples
# (no re-training — fast at N=1015, captures sampling uncertainty).
# ─────────────────────────────────────────────────────────────────────────────

def bootstrap_ci_mine(X_np: np.ndarray,
                      Y_np: np.ndarray,
                      n_boot: int = 1000,
                      n_seeds: int = 3,
                      ci: float = 0.95,
                      device: str = "cpu",
                      seed_start: int = 0,
                      **kwargs) -> tuple[float, float]:
    """
    95 % bootstrap CI for the MINE estimate of I(X ; Y).
    Networks are trained once on full data; CI is over resampled DV values.
    """
    X = torch.tensor(X_np, dtype=torch.float32, device=device)
    Y = torch.tensor(Y_np, dtype=torch.float32, device=device).reshape(-1, 1)
    N = len(X)
    n_epochs = kwargs.get("n_epochs", 600)
    lr       = kwargs.get("lr", LR)

    # Train networks on full data
    nets = []
    for s in range(n_seeds):
        net = StatNet(x_dim=X.shape[1]).to(device)
        opt = torch.optim.Adam(net.parameters(), lr=lr)
        et_ema = 1.0
        torch.manual_seed(seed_start + s); np.random.seed(seed_start + s)
        for _ in range(n_epochs):
            idx_j = torch.randperm(N, device=device)[:BATCH_SIZE]
            idx_m = torch.randperm(N, device=device)[:BATCH_SIZE]
            t_j   = net(X[idx_j], Y[idx_j])
            t_m   = net(X[idx_j], Y[idx_m])
            et    = torch.exp(t_m).mean()
            et_ema = EMA_ALPHA * et.item() + (1 - EMA_ALPHA) * et_ema
            loss  = -(t_j.mean()
                      - torch.log(et.clamp(1e-20)) * (et / et_ema).detach())
            opt.zero_grad(); loss.backward(); opt.step()
        nets.append(net)

    # Bootstrap: forward-pass only
    boot_mi = []
    rng = np.random.default_rng(42)
    with torch.no_grad():
        for _ in range(n_boot):
            idx   = rng.integers(0, N, size=N)
            idx_m = rng.permutation(idx)
            x_b   = X[idx]; y_b = Y[idx]; y_m = Y[idx_m]
            mi_b_list = []
            for net in nets:
                t_j = net(x_b, y_b)
                t_m = net(x_b, y_m)
                mi_b_list.append(
                    t_j.mean().item()
                    - math.log(max(torch.exp(t_m).mean().item(), 1e-20))
                )
            boot_mi.append(float(np.mean(mi_b_list)))

    alpha = (1 - ci) / 2
    lo = float(np.percentile(boot_mi, alpha * 100))
    hi = float(np.percentile(boot_mi, (1 - alpha) * 100))
    return lo, hi


def bootstrap_ci_conditional(T_np, Y_np, Z_np,
                              n_boot=1000, n_seeds=3,
                              ci=0.95, device="cpu",
                              seed_start=0, **kwargs):
    """
    Bootstrap CI for ε_A1 = I(T;Y|Z) = I([T,Z];Y) - I(Z;Y).
    Each bootstrap replicate evaluates both terms and subtracts.
    """
    Z = Z_np.reshape(-1, 1)
    X_full = np.concatenate([T_np, Z], axis=1)
    X_null = Z

    lo_f, hi_f = bootstrap_ci_mine(X_full, Y_np, n_boot, n_seeds,
                                    ci, device, seed_start=seed_start, **kwargs)
    lo_n, hi_n = bootstrap_ci_mine(X_null, Y_np, n_boot, n_seeds,
                                    ci, device, seed_start=seed_start, **kwargs)

    # Propagate: ε = full - null; width adds in quadrature
    # For a proper bootstrap, we ideally pair replicates — approximate here.
    lo = lo_f - hi_n   # conservative lower bound
    hi = hi_f - lo_n   # conservative upper bound
    return lo, hi


# ─────────────────────────────────────────────────────────────────────────────
# KSG CROSS-VALIDATION  (Kraskov, Stögbauer, Grassberger, 2004)
# ─────────────────────────────────────────────────────────────────────────────

def ksg_mi(X: np.ndarray, Y: np.ndarray, k: int = KSG_K) -> float:
    """
    KSG MI estimator, Algorithm 1 (Kraskov et al. 2004).
    I(X ; Y) = ψ(k) + ψ(N) − ⟨ψ(n_x + 1)⟩ − ⟨ψ(n_y + 1)⟩

    Works for multi-dim X, Y (Chebyshev / L-∞ metric in joint space).
    """
    if X.ndim == 1: X = X.reshape(-1, 1)
    if Y.ndim == 1: Y = Y.reshape(-1, 1)
    N = len(X)
    XY = np.hstack([X, Y])

    # k-NN in joint space — Chebyshev distance (= L-∞)
    nn_xy = NearestNeighbors(n_neighbors=k + 1, metric="chebyshev",
                             algorithm="ball_tree")
    nn_xy.fit(XY)
    dists = nn_xy.kneighbors(XY)[0][:, k]       # distance to k-th neighbour
    # Open ball: subtract tiny eps so boundary points are excluded
    eps = np.nextafter(dists, 0)

    # Count points within eps in each marginal space
    def marginal_counts(Z: np.ndarray) -> np.ndarray:
        nn_z = NearestNeighbors(metric="chebyshev", algorithm="ball_tree")
        nn_z.fit(Z)
        indices = nn_z.radius_neighbors(Z, radius=eps,
                                        return_distance=False,
                                        sort_results=False)
        return np.array([len(idx) - 1 for idx in indices])   # exclude self

    nx = marginal_counts(X)
    ny = marginal_counts(Y)

    mi = (digamma(k) + digamma(N)
          - np.mean(digamma(nx + 1))
          - np.mean(digamma(ny + 1)))
    return max(0.0, float(mi))


def ksg_conditional_mi(T_np: np.ndarray,
                        Y_np: np.ndarray,
                        Z_np: np.ndarray,
                        pca_dims: int = PCA_DIMS,
                        k: int = KSG_K) -> float:
    """
    KSG estimate of I(T ; Y | Z) using chain rule.
    PCA compresses T from 320 → pca_dims before KSG to avoid
    the curse of dimensionality.
    """
    scaler = StandardScaler()
    T_sc   = scaler.fit_transform(T_np)
    n_comp = min(pca_dims, T_np.shape[0] - 1, T_np.shape[1])
    T_pca  = PCA(n_components=n_comp).fit_transform(T_sc)     # (N, 50)

    Z = Z_np.reshape(-1, 1)
    TZ = np.hstack([T_pca, Z])                                 # (N, 51)

    mi_full = ksg_mi(TZ, Y_np.reshape(-1, 1), k=k)
    mi_null = ksg_mi(Z,  Y_np.reshape(-1, 1), k=k)
    return max(0.0, mi_full - mi_null)


# ─────────────────────────────────────────────────────────────────────────────
# IDP-ESM2-8M EMBEDDINGS
# ─────────────────────────────────────────────────────────────────────────────

@torch.no_grad()
def idp_esm2_embeddings(sequences, device, batch_size=32):
    """Mean-pooled final-layer IDP-ESM2-8M embeddings, CLS and EOS excluded."""
    tok = AutoTokenizer.from_pretrained(TOKENIZER)
    esm = EsmModel.from_pretrained(IDP_ESM2_8M, add_pooling_layer=False).eval().to(device)
    out = []
    for i in tqdm(range(0, len(sequences), batch_size), desc="IDP-ESM2-8M embed"):
        enc = tok(sequences[i:i + batch_size], return_tensors="pt", padding=True).to(device)
        h = esm(**enc).last_hidden_state
        m = enc["attention_mask"].clone().float()
        m[:, 0] = 0.0
        for j, ids in enumerate(enc["input_ids"]):
            m[j, (ids == tok.eos_token_id).nonzero(as_tuple=True)[0]] = 0.0
        out.append(((h * m.unsqueeze(-1)).sum(1) / m.sum(1, keepdim=True)).cpu().numpy())
    return np.concatenate(out)


def ksg_terms(T_np, Y_np, Z_np, k):
    """The two KSG terms of the chain rule, as in ksg_conditional_mi."""
    T_pca = PCA(n_components=min(PCA_DIMS, *T_np.shape)).fit_transform(
        StandardScaler().fit_transform(T_np))
    Z = Z_np.reshape(-1, 1)
    return (ksg_mi(np.hstack([T_pca, Z]), Y_np.reshape(-1, 1), k=k),
            ksg_mi(Z, Y_np.reshape(-1, 1), k=k))


def run(bender_csv, logp_csv, out_dir, n_seeds, n_epochs, n_boot, device_str):
    os.makedirs(out_dir, exist_ok=True)
    device = torch.device(device_str)
    df = load_data(bender_csv)
    viral = df[df["kingdom"] == "Viruses"].reset_index(drop=True)
    lp = pd.read_csv(logp_csv)[["sequence", "logp"]].drop_duplicates("sequence")
    viral = viral.merge(lp, on="sequence", how="left")
    assert viral["logp"].notna().all(), "log p missing for some viral sequences"
    print(f"Viral sequences: {len(viral)}")

    cache = os.path.join(out_dir, "idp_esm2_8m_viral_embeddings.npy")
    if os.path.exists(cache):
        T_raw = np.load(cache)
    else:
        T_raw = idp_esm2_embeddings(viral["sequence"].tolist(), device)
        np.save(cache, T_raw)
    T = StandardScaler().fit_transform(T_raw)
    Z = StandardScaler().fit_transform(viral[["logp"]].values.astype(np.float32)).ravel()
    kw = dict(n_epochs=n_epochs, lr=LR, device=str(device))

    rows, summ = [], []
    for t in TARGETS:
        y = viral[t].values.astype(np.float32)
        Y = (y - y.mean()) / (y.std() + 1e-8)
        ksg = {}
        for k in (3, 5, 10):
            full, null = ksg_terms(T, Y, Z, k)
            ksg[f"ksg_k{k}_full"], ksg[f"ksg_k{k}_null"] = full, null
            ksg[f"ksg_k{k}"] = max(0.0, full - null)
            ksg[f"ksg_k{k}_unclipped"] = full - null
        for s in range(n_seeds):
            res = estimate_conditional_mine(T, Y, Z, n_seeds=1, seed_offset=s, **kw)
            lo, hi = bootstrap_ci_conditional(T, Y, Z, n_boot=n_boot, n_seeds=1,
                                              ci=0.95, seed_start=s, **kw)
            rows.append(dict(target=t, seed=s, I_full=res["I_full"], I_null=res["I_null"],
                             eps_mine=res["eps_A1"], ci_lo=lo, ci_hi=hi, **ksg))
            print(f"{t:6s} seed {s}: MINE {res['eps_A1']:.3f} [{lo:.3f}, {hi:.3f}]  "
                  f"KSG k5 {ksg['ksg_k5']:.4f} (unclipped {ksg['ksg_k5_unclipped']:+.4f})")
        e = pd.DataFrame([r for r in rows if r["target"] == t])
        summ.append(dict(target=t, n=len(viral), mine_mean=e.eps_mine.mean(),
                         mine_sd=e.eps_mine.std(ddof=1), I_full=e.I_full.mean(),
                         I_null=e.I_null.mean(), **ksg))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "mi_estimates.csv"), index=False,
                              float_format="%.6f")
    pd.DataFrame(summ).to_csv(os.path.join(out_dir, "mi_summary.csv"), index=False,
                              float_format="%.6f")
    print(pd.DataFrame(summ).round(4).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="KSG and MINE estimates of I(T; Y | log p)")
    p.add_argument("--bender", required=True)
    p.add_argument("--logp", required=True, help="logp_per_sequence.csv from local_probes.py")
    p.add_argument("--out", default="mi_results/")
    p.add_argument("--n_seeds", type=int, default=5)
    p.add_argument("--epochs", type=int, default=2000, help="MINE gradient steps per run")
    p.add_argument("--n_boot", type=int, default=1000)
    p.add_argument("--device", default="cpu")
    a = p.parse_args()
    run(a.bender, a.logp, a.out, a.n_seeds, a.epochs, a.n_boot, a.device)
