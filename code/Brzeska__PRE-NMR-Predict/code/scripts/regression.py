"""Linear regression of ln<r^-6> on ESM-2 attention features, with protein-held-out CV.

Data
  Target   y = ln<r^-6> (A^-6) for every measured (dataset, spin-label site, residue) with
           |residue - site| >= --min-sep (default 6, as in Rao et al.), used for fitting and scoring;
           the same values as Data/Converted/matrices/ln_r6. Zero-PRE points are dropped.
  Features for pair (site s, residue i) of protein p:
           attn  660 values: symmetrised, APC-corrected ESM-2 650M attention A[:, s, i]   (penalised)
           sep   ln(1 + |i - s|), the polymer baseline                                     (unpenalised)
  Offsets  one unpenalised intercept per dataset (absorbs the tau_c / R2 scale error), or with
           --offset-level site one per spin-label site (also absorbs per-label scale, e.g. labelling efficiency).
  Unpenalised terms are profiled out exactly: y and the attention features are residualised
  (weighted) on the dataset dummies and sep before the penalised fit (Frisch-Waugh-Lovell).

Noise model / loss
  sigma_i  measurement error of y: sigma_Gamma2 / Gamma2. Gamma2 data use reported errors;
           ratio data propagate sigma_I (reported for Tesei A2, else --sigma-ratio).
  weights  w_i = 1 / (sigma_i^2 + tau^2); tau is the intrinsic scatter, estimated in each
           training set from a separation-only baseline (robust MAD).
  wmse     weighted least squares.  whuber  weighted Huber via IRLS, threshold --delta
           in units of sqrt(sigma_i^2 + tau^2).

Penalties  ridge (L2), lasso (L1), enet (L1 + L2, l1_ratio 0.5) on standardised attention features.

Evaluation
  Outer loop: leave one protein out (both alphaSyn datasets held out together).
  Inner loop: leave one protein out over the training proteins, to choose lambda by
  pooled weighted MSE after removing each dataset's mean residual.
  The held-out protein's offset is unknowable, so every metric is computed after
  subtracting that dataset's weighted mean residual ("up to a constant"):
    R2c        1 - weighted residual variance / weighted variance of y
    spearman   rank correlation of y and prediction over the whole dataset
    site_rho   mean Spearman within each spin-label profile (sites with >= 8 points)
    wrmse      weighted RMSE after centring

Usage
  python scripts/regression.py                       # default configurations
  python scripts/regression.py --configs attn_ridge sep_only attn_ridge_huber
"""
import argparse
import pathlib
import time
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import enet_path

warnings.filterwarnings("ignore", category=ConvergenceWarning)

ROOT = pathlib.Path(__file__).resolve().parents[1]
FEAT = ROOT / "Data" / "Features" / "esm2_650M"
TRUST_RATIO_ERRORS = {"Tesei2021|A2"}

CONFIGS = {
    "offset_only":      dict(features=(), penalty="none", loss="wmse"),
    "sep_only":         dict(features=("sep",), penalty="none", loss="wmse"),
    "attn_ridge":       dict(features=("attn", "sep"), penalty="ridge", loss="wmse"),
    "attn_ridge_nosep": dict(features=("attn",), penalty="ridge", loss="wmse"),
    "attn_ridge_huber": dict(features=("attn", "sep"), penalty="ridge", loss="whuber"),
    "attn_lasso":       dict(features=("attn", "sep"), penalty="lasso", loss="wmse"),
    "attn_enet":        dict(features=("attn", "sep"), penalty="enet", loss="wmse"),
}
GRIDS = {
    "none":  np.array([1e-8]),
    "ridge": np.logspace(-3, 3, 13),
    "lasso": np.logspace(-0.5, -4, 8),
    "enet":  np.logspace(-0.5, -4, 8),
}
L1_RATIO = {"lasso": 1.0, "enet": 0.5}


# ----------------------------------------------------------------------------- data
def load_observations(sigma_ratio):
    d = pd.read_csv(ROOT / "Data" / "Converted" / "pre_r6_long.csv")
    par = pd.read_csv(ROOT / "Data" / "Converted" / "parameters.csv")
    par["dataset"] = par.source + "|" + par.protein
    par = par.set_index("dataset")
    d = d[d["r6_A-6"] > 0].copy()
    d["dataset"] = d.source + "|" + d.protein
    d["y"] = np.log(d["r6_A-6"])
    G = d["gamma2_s-1"].to_numpy()
    sig = np.zeros(len(d))
    for key, idx in d.groupby("dataset").indices.items():
        if par.loc[key, "observable"] == "Gamma2":
            sG = d["gamma2_err_s-1"].to_numpy()[idx]
        else:
            r2, t = par.loc[key, "r2_dia_s-1"], par.loc[key, "inept_ms"] * 1e-3
            I = d.value_raw.to_numpy()[idx]
            sI = d.error_raw.to_numpy()[idx] if key in TRUST_RATIO_ERRORS else np.full(len(idx), sigma_ratio)
            sG = sI / (I * (t + 1.0 / (r2 + G[idx])))
        sig[idx] = np.nan_to_num(sG / G[idx], nan=0.0)
    d["sigma"] = sig
    d["group"] = d.protein                     # CV unit: the protein
    d["og"] = d.dataset                        # offset group (set per run: dataset or dataset|site)
    return d.reset_index(drop=True)


def build_features(obs, features):
    """Returns (P, U): penalised attention features and unpenalised extra columns."""
    P = np.zeros((len(obs), 0))
    U = np.zeros((len(obs), 0))
    if "attn" in features:
        P = np.empty((len(obs), 660), np.float64)
        for p, idx in obs.groupby("protein").indices.items():
            A = np.load(FEAT / f"{p}_attn_apc.npy", mmap_mode="r")
            s = obs.site.to_numpy()[idx] - 1
            r = obs.residue.to_numpy()[idx] - 1
            P[idx] = np.asarray(A[:, s, r], dtype=np.float64).T
    if "sep" in features:
        U = np.log1p(np.abs(obs.residue - obs.site)).to_numpy(float)[:, None]
    return P, U


# ----------------------------------------------------------------------------- fitting
def demean(M, w, ds):
    Mc = M.copy()
    for g in np.unique(ds):
        m = ds == g
        ww = w[m] / w[m].sum()
        Mc[m] -= ww @ M[m]
    return Mc


def partial_out(P, U, y, w, ds):
    """Weighted residuals of P and y on [dataset dummies, U]; also the demeaned U, P, y."""
    Pd, Ud, yd = demean(P, w, ds), demean(U, w, ds), demean(y[:, None], w, ds)[:, 0]
    if U.shape[1] == 0:
        return Pd, yd, Pd, Ud, yd
    G = Ud.T @ (Ud * w[:, None])
    proj = lambda M: M - Ud @ np.linalg.solve(G, Ud.T @ (M * w[:, None]))
    return proj(Pd), proj(yd[:, None])[:, 0], Pd, Ud, yd


def estimate_tau(obs, floor=0.1):
    """Intrinsic scatter from a separation-only baseline (robust), minus measurement error."""
    U = np.log1p(np.abs(obs.residue - obs.site)).to_numpy(float)[:, None]
    _, yr, _, _, _ = partial_out(np.zeros((len(obs), 0)), U, obs.y.to_numpy(), np.ones(len(obs)),
                                 obs.og.to_numpy())
    mad = 1.4826 * np.median(np.abs(yr - np.median(yr)))
    return float(np.sqrt(max(floor ** 2, mad ** 2 - np.median(obs.sigma.to_numpy() ** 2))))


def solve(Xs, ys, w, penalty, lams):
    """Coefficients (p, n_lambda) minimising sum(w~ r^2) + penalty, w~ = w / sum(w)."""
    p = Xs.shape[1]
    if p == 0:
        return np.zeros((0, len(lams)))
    wn = w / w.sum()
    if penalty in ("none", "ridge"):
        A = Xs.T @ (Xs * wn[:, None])
        b = Xs.T @ (wn * ys)
        if len(lams) == 1:
            return np.linalg.solve(A + lams[0] * np.eye(p), b)[:, None]
        e, V = np.linalg.eigh(A)
        Vb = V.T @ b
        return np.stack([V @ (Vb / (e + lam)) for lam in lams], axis=1)
    sw = np.sqrt(wn * len(w))                  # enet_path: (1/2n)||y - Xb||^2 + alpha * pen
    alphas, coefs, _ = enet_path(Xs * sw[:, None], ys * sw, l1_ratio=L1_RATIO[penalty],
                                 alphas=np.sort(lams)[::-1], max_iter=5000, tol=1e-4)
    order = {a: k for k, a in enumerate(alphas)}
    return np.stack([coefs[:, order[lam]] for lam in lams], axis=1)


def fit(P, U, obs, w, cfg, lams, delta):
    """Fit for each lambda. Returns list of models (scale, beta for P, gamma for U)."""
    ds = obs.og.to_numpy()
    y = obs.y.to_numpy()
    scale = np.sqrt((w / w.sum()) @ demean(P, w, ds) ** 2) if P.shape[1] else np.ones(0)
    scale[scale == 0] = 1.0

    def gamma_for(beta, Pd, Ud, yd, ww):
        if Ud.shape[1] == 0:
            return np.zeros(0)
        r = yd - (Pd / scale) @ beta
        return np.linalg.solve(Ud.T @ (Ud * ww[:, None]), Ud.T @ (ww * r))

    if cfg["loss"] == "wmse":
        Pr, yr, Pd, Ud, yd = partial_out(P, U, y, w, ds)
        B = solve(Pr / scale, yr, w, cfg["penalty"], lams)
        return [(scale, B[:, k], gamma_for(B[:, k], Pd, Ud, yd, w)) for k in range(len(lams))]
    models = []
    for lam in lams:                           # weighted Huber by IRLS
        h = np.ones(len(y))
        for _ in range(30):
            ww = w * h
            Pr, yr, Pd, Ud, yd = partial_out(P, U, y, ww, ds)
            beta = solve(Pr / scale, yr, ww, cfg["penalty"], [lam])[:, 0]
            u = (yr - (Pr / scale) @ beta) * np.sqrt(w)
            hn = np.minimum(1.0, delta / np.maximum(np.abs(u), 1e-12))
            if np.max(np.abs(hn - h)) < 1e-3:
                break
            h = hn
        models.append((scale, beta, gamma_for(beta, Pd, Ud, yd, ww)))
    return models


def predict(P, U, model):
    scale, beta, gamma = model
    out = np.zeros(len(P))
    if P.shape[1]:
        out += (P / scale) @ beta
    if U.shape[1]:
        out += U @ gamma
    return out


# ----------------------------------------------------------------------------- metrics
def centred(y, yhat, w):
    r = y - yhat
    return r - (w @ r) / w.sum()


def metrics(sub, yhat, w):
    y = sub.y.to_numpy()
    og = sub.og.to_numpy()
    rc, yv = np.empty_like(y), np.empty_like(y)
    for g in np.unique(og):                    # centre within each offset group
        m = og == g
        rc[m] = centred(y[m], yhat[m], w[m])
        yv[m] = y[m] - (w[m] @ y[m]) / w[m].sum()
    out = dict(n=len(y), wrmse=float(np.sqrt((w @ rc ** 2) / w.sum())),
               R2c=float(1 - (w @ rc ** 2) / (w @ yv ** 2)))
    if np.ptp(yhat) > 0:
        out["spearman"] = float(stats.spearmanr(y, yhat).statistic)
        rhos = [stats.spearmanr(y[m], yhat[m]).statistic
                for m in (sub.site.to_numpy()[:, None] == np.unique(sub.site)).T if m.sum() >= 8]
        out["site_rho"] = float(np.nanmean(rhos))
    else:
        out["spearman"] = out["site_rho"] = np.nan
    return out


def pooled_wmse(obs, yhat, w):
    tot, wsum = 0.0, 0.0
    for g, idx in obs.groupby("og").indices.items():
        rc = centred(obs.y.to_numpy()[idx], yhat[idx], w[idx])
        tot += w[idx] @ rc ** 2
        wsum += w[idx].sum()
    return tot / wsum


# ----------------------------------------------------------------------------- CV
def run_config(name, cfg, obs, args):
    P, U = build_features(obs, cfg["features"])
    lams = GRIDS[cfg["penalty"]] if P.shape[1] else GRIDS["none"]
    groups = obs.group.to_numpy()
    rows, preds = [], np.full(len(obs), np.nan)
    for g_out in np.unique(groups):
        tr, te = groups != g_out, groups == g_out
        otr = obs[tr].reset_index(drop=True)
        tau = estimate_tau(otr)
        w_all = 1.0 / (obs.sigma.to_numpy() ** 2 + tau ** 2)
        Ptr, Utr, wtr = P[tr], U[tr], w_all[tr]
        k_best = 0
        if len(lams) > 1:                      # inner LOPO over training proteins
            inner = np.zeros(len(lams))
            gtr = otr.group.to_numpy()
            for g_in in np.unique(gtr):
                a, b = gtr != g_in, gtr == g_in
                models = fit(Ptr[a], Utr[a], otr[a].reset_index(drop=True), wtr[a], cfg, lams, args.delta)
                ob = otr[b].reset_index(drop=True)
                for k, mdl in enumerate(models):
                    inner[k] += pooled_wmse(ob, predict(Ptr[b], Utr[b], mdl), wtr[b]) * b.sum()
            k_best = int(np.argmin(inner))
        mdl = fit(Ptr, Utr, otr, wtr, cfg, [lams[k_best]], args.delta)[0]
        yhat = predict(P[te], U[te], mdl)
        preds[te] = yhat
        ote = obs[te].reset_index(drop=True)
        for key, idx in ote.groupby("dataset").indices.items():
            m = metrics(ote.iloc[idx], yhat[idx], w_all[te][idx])
            rows.append(dict(config=name, held_out=g_out, dataset=key, lam=lams[k_best], tau=tau,
                             sep_coef=float(mdl[2][0]) if len(mdl[2]) else np.nan,
                             nonzero=int(np.sum(np.abs(mdl[1]) > 1e-10)), **m))
    return pd.DataFrame(rows), preds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--configs", nargs="+", default=[c for c in CONFIGS if c != "attn_ridge_huber"],
                    help="attn_ridge_huber is slower (minutes); add it explicitly")
    ap.add_argument("--sigma-ratio", type=float, default=0.05, help="assumed sigma of Ipara/Idia where not reported")
    ap.add_argument("--delta", type=float, default=1.5, help="Huber threshold, in units of the per-point sigma")
    ap.add_argument("--offset-level", choices=["dataset", "site"], default="dataset",
                    help="unpenalised offset per dataset, or per spin-label site within a dataset")
    ap.add_argument("--min-sep", type=int, default=6,
                    help="use only pairs with |i - site| >= this, for fitting and scoring (Rao et al. use 6)")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    name = "regression" + ("" if args.offset_level == "dataset" else "_site_offsets") \
        + ("" if args.min_sep == 0 else f"_minsep{args.min_sep}")
    out = pathlib.Path(args.out or ROOT / "results" / name)
    out.mkdir(parents=True, exist_ok=True)

    obs = load_observations(args.sigma_ratio)
    n0 = len(obs)
    obs = obs[(obs.residue - obs.site).abs() >= args.min_sep].reset_index(drop=True)
    print(f"min separation {args.min_sep}: kept {len(obs)} of {n0} pairs")
    if args.offset_level == "site":
        obs["og"] = obs.dataset + "|" + obs.site.astype(str)
    print(f"offsets per {args.offset_level}: {obs.og.nunique()} offset groups")
    print(f"{len(obs)} observations, {obs.dataset.nunique()} datasets, {obs.group.nunique()} proteins")
    folds, pred_cols = [], {}
    for name in args.configs:
        t0 = time.time()
        df, preds = run_config(name, CONFIGS[name], obs, args)
        folds.append(df)
        pred_cols[name] = preds
        print(f"  {name:18} done in {time.time() - t0:5.1f}s")

    folds = pd.concat(folds, ignore_index=True)
    folds.to_csv(out / "cv_folds.csv", index=False)
    pd.concat([obs[["dataset", "protein", "site", "residue", "y", "sigma"]], pd.DataFrame(pred_cols)], axis=1) \
        .to_csv(out / "cv_predictions.csv", index=False)
    summ = folds.groupby("config", sort=False)[["R2c", "spearman", "site_rho", "wrmse"]].mean()
    summ["median_lambda"] = folds.groupby("config", sort=False).lam.median()
    summ["median_sep_coef"] = folds.groupby("config", sort=False).sep_coef.median()
    summ.to_csv(out / "cv_summary.csv")
    print("\nMean over the 8 held-out datasets (protein-held-out CV, metrics after removing each dataset's offset):")
    print(summ.round(3).to_string())
    print("\nR2c by held-out dataset:")
    print(folds.pivot(index="dataset", columns="config", values="R2c")[args.configs].round(2).to_string())


if __name__ == "__main__":
    main()
