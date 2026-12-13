"""Noise ceiling: the highest R2c any model could reach on each dataset, given the reported error bars.

A perfect model predicts the true ln<r^-6>; what is left is measurement noise e_i with sd sigma_i (ln units, as
in regression.load_observations). With the CV's metric (weighted, offset removed),
    E[ sum w (e - e_bar_w)^2 ] = sum w sigma^2 - sum w^2 sigma^2 / sum w
    ceiling = 1 - that / sum w (y - y_bar_w)^2
using the same observations (|i - s| >= 6) and the same weights w = 1/(sigma^2 + tau^2) as the CV fold in which
the dataset is held out (tau read from the CV results).

Two versions
  per dataset   one free offset per dataset, exactly the CV's R2c (assumes differences between label sites are real)
  within site   one free offset per spin-label site (conservative: treats every site's overall level as possibly
                an artifact, e.g. labelling efficiency, and scores only the shape of each profile).
                Model scores in this version are recomputed from the saved CV predictions, re-centred per site.
Also printed: unweighted per-dataset ceiling on points with sigma < 1 (drops points whose Gamma2 is smaller than
its own error bar, which on a log scale carry no information and get almost no weight in the CV).

Only datasets with measured per-point errors are reported: OPN, FUS, Sic1 (Gamma2 errors), A2 (ratio errors).
Tesei aSyn has a flat 0.01 placeholder and the Robustelli sets have none; the pipeline assumes sigma_I = 0.05
for them, so a ceiling there would only restate that assumption. (The two aSyn datasets cannot serve as
replicates of each other: at their 5 shared sites they are the same measurements, r = 0.99-1.00.)

Both versions are upper limits: error bars omit any error that varies point to point beyond the reported noise
(e.g. conversion assumptions such as R2,dia and the INEPT time for ratio data).
"""
import numpy as np
import pandas as pd

import regression as R

ROOT = R.ROOT
MEASURED = ["Tesei2021|OPN", "Tesei2021|FUS", "Tesei2021|Sic1", "Tesei2021|A2"]
MODELS = ["sep_only", "attn_ridge", "emb33_pc16_ridge", "aa_id"]


def ceiling(y, s, w, groups):
    """1 - expected weighted noise SS / weighted SS of y, with a free offset per group."""
    e2 = ss = 0.0
    for g in np.unique(groups):
        m = groups == g
        wm, ym, sm = w[m], y[m], s[m]
        e2 += wm @ sm ** 2 - (wm ** 2) @ sm ** 2 / wm.sum()
        ss += wm @ (ym - (wm @ ym) / wm.sum()) ** 2
    return 1 - e2 / ss


def r2c(y, yhat, w, groups):
    """The CV's R2c, with a free offset per group."""
    num = den = 0.0
    for g in np.unique(groups):
        m = groups == g
        wm, r, ym = w[m], y[m] - yhat[m], y[m]
        num += wm @ (r - (wm @ r) / wm.sum()) ** 2
        den += wm @ (ym - (wm @ ym) / wm.sum()) ** 2
    return 1 - num / den


def main():
    folds = pd.concat([pd.read_csv(ROOT / "results" / f / "cv_folds.csv")
                       for f in ("regression_features_minsep6", "regression_identity_minsep6")])
    taus = folds.groupby("dataset").tau.agg(["min", "max"])
    assert np.allclose(taus["min"], taus["max"]), "tau differs between configs for the same fold"
    preds = pd.read_csv(ROOT / "results" / "regression_features_minsep6" / "cv_predictions.csv")
    preds_id = pd.read_csv(ROOT / "results" / "regression_identity_minsep6" / "cv_predictions.csv")
    key = ["dataset", "site", "residue"]
    assert (preds[key].values == preds_id[key].values).all()
    preds["aa_id"] = preds_id["aa_id"]

    obs = R.load_observations(0.05)
    obs = obs[(obs.residue - obs.site).abs() >= 6].reset_index(drop=True)
    assert (obs[key].values == preds[key].values).all() and np.allclose(obs.y, preds.y)

    rows = []
    for ds in MEASURED:
        g = preds[preds.dataset == ds]
        y, s, site = g.y.to_numpy(), g.sigma.to_numpy(), g.site.to_numpy()
        w = 1.0 / (s ** 2 + taus.loc[ds, "min"] ** 2)
        one = np.zeros(len(y))
        row = dict(dataset=ds, n=len(y), tau=taus.loc[ds, "min"], median_sigma=np.median(s),
                   n_sigma_over_1=int((s > 1).sum()),
                   ceiling=ceiling(y, s, w, one))
        k = s < 1
        row["ceiling_unweighted_sigma_lt_1"] = ceiling(y[k], s[k], np.ones(k.sum()), one[k])
        for m in MODELS:
            row[m] = r2c(y, g[m].to_numpy(), w, one)
        cvd = folds[folds.dataset == ds].groupby("config").R2c       # sep_only is in both result folders
        assert (cvd.max() - cvd.min()).max() < 1e-12
        cv = cvd.first()
        for m in MODELS:                                   # must equal the CV's own numbers
            assert abs(row[m] - cv[m]) < 1e-9, (ds, m, row[m], cv[m])
        row["ceiling_within_site"] = ceiling(y, s, w, site)
        for m in MODELS:
            row[f"{m}_within_site"] = r2c(y, g[m].to_numpy(), w, site)
        rows.append(row)
    out = pd.DataFrame(rows).set_index("dataset")
    out.to_csv(ROOT / "results" / "noise_ceiling.csv")
    pd.set_option("display.width", 250)
    print(out.round(3).T.to_string())


if __name__ == "__main__":
    main()
