"""
score_saxs.py

Score every model's SAXS predictions against experiment.

Inputs
  saxs_eval_63.csv     63 SASBDB constructs <= 256 aa (make_saxs_eval.py): SAXS Rg and
                       nu_eff, plus simulated Rg / nu_eff from CALVADOS-2, Mpipi-GG, Recharged
  <run>/preds_<arm>_s<seed>_saxs_eval_63.csv   predictions from finetune_arms.py --extra_eval

Metrics, per run (label set) x arm, averaged over seeds (seed SD reported):
  Rg  : MARE (%) and Pearson r of predicted vs SAXS Rg
  nu  : Pearson r of predicted nu vs SAXS nu_eff, and of nu_eff computed from predicted Rg
        (nu_eff = ln(Rg / 0.1963) / ln N, the benchmark's definition) vs SAXS nu_eff
The simulations themselves are scored the same way as reference rows. Main set: the
primary constructs (set == strict); all 63 are reported too.

Note: SAXS nu_eff is derived from Rg with a fixed prefactor, so it is a size-normalised Rg,
not an independent measurement of the Flory exponent fitted from intramolecular distances.

Usage: python score_saxs.py --saxs saxs_eval_63.csv --run calvados=<dir> --run recharged=<dir>
"""

import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

R0 = 0.1963   # nm, the benchmark's fixed prefactor for nu_eff


def nu_eff(rg_nm, n):
    return np.log(rg_nm / R0) / np.log(n)


def metrics(pred_rg, pred_nu, saxs_rg, saxs_nu, n):
    out = {"rg_mare_pct": float(np.mean(np.abs(pred_rg - saxs_rg) / saxs_rg) * 100),
           "rg_r": float(np.corrcoef(pred_rg, saxs_rg)[0, 1]),
           "nu_eff_from_rg_r": float(np.corrcoef(nu_eff(pred_rg, n), saxs_nu)[0, 1])}
    out["nu_r"] = (float(np.corrcoef(pred_nu, saxs_nu)[0, 1])
                   if pred_nu is not None else np.nan)
    return out


def score_run(label, d, saxs, subset):
    rows = []
    for f in sorted(glob.glob(os.path.join(d, "preds_*_s*_saxs_eval_63.csv"))):
        m = re.match(r"preds_(.+)_s(\d+)_saxs_eval_63\.csv", os.path.basename(f))
        arm, seed = m.group(1), int(m.group(2))
        p = pd.read_csv(f)[["traj_id", "rg_pred", "nu_pred"]].merge(saxs, on="traj_id")
        p = p[p["set"].isin(subset)]
        rows.append({"labels": label, "arm": arm, "seed": seed, "n": len(p),
                     **metrics(p.rg_pred.values, p.nu_pred.values,
                               p.saxs_rg_nm.values, p.nu_saxs.values, p.n_res.values)})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--saxs", required=True)
    ap.add_argument("--run", action="append", required=True, help="label=results_dir")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    saxs = pd.read_csv(a.saxs)

    for name, subset in [("primary (set == strict)", ["strict"]),
                         ("all 63", ["strict", "no_uniprot_map"])]:
        s = saxs[saxs["set"].isin(subset)]
        print(f"\n=== {name}: {len(s)} constructs ===")
        ref = []
        for sim, rg_col, nu_col in [("CALVADOS-2 sim", "cal_rg_nm", "nu_cal"),
                                    ("Mpipi-GG sim", "gg_rg_nm", "nu_gg"),
                                    ("Recharged sim", "rech_rg_nm", "nu_rech")]:
            ref.append({"model": sim, **metrics(s[rg_col].values, s[nu_col].values,
                                                s.saxs_rg_nm.values, s.nu_saxs.values,
                                                s.n_res.values)})
        print(pd.DataFrame(ref).set_index("model").round(3).to_string())

        res = pd.concat([score_run(*kv.split("=", 1), saxs, subset) for kv in a.run])
        cols = ["rg_mare_pct", "rg_r", "nu_r", "nu_eff_from_rg_r"]
        g = res.groupby(["labels", "arm"])
        table = g[cols].mean().round(3)
        table["rg_r_sd"] = g["rg_r"].std(ddof=1).round(3)
        table["seeds"] = g.size()
        print(table.to_string())
        if a.out:
            tag = "primary" if "strict" == subset[-1] else "all"
            res.to_csv(f"{a.out}_{tag}_per_seed.csv", index=False)
            table.to_csv(f"{a.out}_{tag}.csv")


if __name__ == "__main__":
    main()
