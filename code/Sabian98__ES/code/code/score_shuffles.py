"""
score_shuffles.py

Do models follow what residue arrangement does to ν? Uses the Hub Shuffle set (shuffle_eval.csv:
three composition-preserving CALVADOS-2 shuffles per BENDER protein) and the finetune_arms.py
outputs of each run:
  preds_<arm>_s<seed>_shuffle_eval.csv      predictions for the shuffles
  preds_<arm>_s<seed>_ood_viruses.csv       predictions for the viral wild types (held out in every run)
  preds_<arm>_s<seed>_bender_test.csv       predictions for that seed's test-split wild types

Primary test, wild type against its shuffles. For each parent whose wild type was never trained on
(a viral parent, or a parent in that seed's test split), the simulated change is
Δν = mean ν of its shuffles - ν of the wild type, and the predicted change is the same difference of
predictions. Reported: Pearson r and Spearman ρ of predicted against simulated Δν, the slope
(how much of the simulated change the model reproduces), and the same for Δκ and ΔSCD as physics
baselines. Composition is identical within each parent, so only arrangement can move Δν.
Secondary test: correlation of ν among the three shuffles of each parent after subtracting the
parent mean (small arrangement contrast, since random shuffles have similar κ).

Usage: python score_shuffles.py --eval shuffle_eval.csv --runs DIR [DIR ...] [--out PREFIX]
"""

import argparse
import glob
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def read_preds(path, idcol="UniProt_ID"):
    d = pd.read_csv(path)
    if idcol not in d.columns:
        raise ValueError(f"{path} has no {idcol} column (rerun with the current finetune_arms.py)")
    return d.set_index(idcol)["nu_pred"]


def stats(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[ok], np.asarray(y)[ok]
    if len(x) < 5:
        return {"n": len(x), "pearson_r": np.nan, "spearman_rho": np.nan, "slope": np.nan}
    return {"n": int(len(x)), "pearson_r": float(np.corrcoef(x, y)[0, 1]),
            "spearman_rho": float(spearmanr(x, y).correlation),
            "slope": float(np.polyfit(y, x, 1)[0])}          # predicted change per unit simulated change


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval", required=True)
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    ev = pd.read_csv(a.eval)
    ev = ev.groupby("parent").filter(lambda g: len(g) == 3)
    sh_true = ev.groupby("parent").agg(nu_sh=("nu", "mean"), wt_nu=("wt_nu", "first"),
                                       k_sh=("kappa", "mean"), wt_k=("wt_kappa", "first"),
                                       s_sh=("SCD", "mean"), wt_s=("wt_SCD", "first"),
                                       kingdom=("kingdom", "first"))
    sh_true["dnu"] = sh_true.nu_sh - sh_true.wt_nu
    sh_true["dk"] = sh_true.k_sh - sh_true.wt_k
    sh_true["ds"] = sh_true.s_sh - sh_true.wt_s

    rows, sec = [], []
    for run in a.runs:
        for f in sorted(glob.glob(os.path.join(run, "preds_*_s*_shuffle_eval.csv"))):
            arm, seed = re.match(r"preds_(.+)_s(\d+)_shuffle_eval\.csv", os.path.basename(f)).groups()
            shp = read_preds(f)
            wt = pd.concat([read_preds(os.path.join(run, f"preds_{arm}_s{seed}_{s}.csv"))
                            for s in ("ood_viruses", "bender_test")
                            if os.path.exists(os.path.join(run, f"preds_{arm}_s{seed}_{s}.csv"))])
            wt = wt[~wt.index.duplicated()]
            e = ev.assign(pred=ev.UniProt_ID.map(shp))
            p = e.groupby("parent").pred.mean().rename("pred_sh").to_frame().join(sh_true)
            p["pred_wt"] = p.index.map(wt)
            p = p.dropna(subset=["pred_wt", "pred_sh"])
            p["dpred"] = p.pred_sh - p.pred_wt
            for subset, q in [("held-out wild types", p), ("viral wild types", p[p.kingdom == "Viruses"])]:
                rows.append({"run": os.path.basename(run.rstrip("/")), "arm": arm, "seed": int(seed),
                             "subset": subset, **stats(q.dpred, q.dnu)})
            e = e.dropna(subset=["pred"])
            c = e.assign(cp=e.pred - e.groupby("parent").pred.transform("mean"),
                         ct=e.nu - e.groupby("parent").nu.transform("mean"))
            sec.append({"run": os.path.basename(run.rstrip("/")), "arm": arm, "seed": int(seed),
                        **stats(c.cp, c.ct)})

    res = pd.DataFrame(rows)
    base = pd.DataFrame([{"arm": "physics: Δκ", "subset": "all parents", **stats(-sh_true.dk, sh_true.dnu)},
                         {"arm": "physics: ΔSCD", "subset": "all parents", **stats(sh_true.ds, sh_true.dnu)}])
    print("Physics baselines over all 3-shuffle parents (sign set so positive = physically expected):")
    print(base[["arm", "n", "pearson_r", "spearman_rho"]].round(3).to_string(index=False))
    if len(res):
        g = res.groupby(["subset", "arm"])[["n", "pearson_r", "spearman_rho", "slope"]]
        print("\nWild type against its shuffles, predicted vs simulated Δν (mean over seeds):")
        print(g.mean().round(3).to_string())
        s = pd.DataFrame(sec).groupby("arm")[["n", "pearson_r", "spearman_rho"]].mean()
        print("\nAmong shuffles, after subtracting each parent's mean (secondary):")
        print(s.round(3).to_string())
        if a.out:
            res.to_csv(a.out + "_wt_vs_shuffle_per_seed.csv", index=False)
            pd.DataFrame(sec).to_csv(a.out + "_among_shuffles_per_seed.csv", index=False)
            base.to_csv(a.out + "_physics_baselines.csv", index=False)


if __name__ == "__main__":
    main()
