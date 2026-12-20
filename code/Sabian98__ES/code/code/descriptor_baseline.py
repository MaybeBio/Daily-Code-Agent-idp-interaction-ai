"""
descriptor_baseline.py — hand-crafted sequence-descriptor baseline under the matched protocol.

Recomputes the preprint's CIDER baseline (old Appendix K) on the same data, filter, cluster
split, seeds and regressors as local_probes.py, so it is directly comparable to the log p
baseline and to the arms in ft_results/.

  Feature sets
    composition+length   20 amino-acid fractions + length
    composition-derived  composition+length + FCR, NCPR, |NCPR|, mean hydropathy
                         (all functions of composition, given explicitly)
    descriptors          composition-derived + kappa, SCD, SHD (patterning; values from BENDER)
  The difference between the last two sets is what charge / hydropathy patterning adds.
  Regressors: RidgeCV and histogram gradient-boosted trees (early stopping on validation).

  python descriptor_baseline.py --bender BENDER_BIO.csv --out local_probe_results/ \
      --seeds 42 67 93

Writes descriptor_baseline.csv (seed, features, model, target, r2_test, r2_ood).
"""

import argparse
import os

import numpy as np
import pandas as pd
from sklearn.metrics import r2_score

from finetune_arms import BENDER_TARGETS, load_data, make_splits
from local_probes import REGRESSORS, composition

COMP_DERIVED = ["FCR", "NCPR", "abs_NCPR", "hydropathy_avg"]
PATTERNING   = ["kappa", "SCD", "SHD"]
SCALARS      = COMP_DERIVED + PATTERNING
FEATURE_SETS = ["composition+length", "composition-derived", "descriptors"]


def features(d, kind):
    comp = composition(d["sequence"].tolist())
    base = np.column_stack([comp, d["length"].values.astype(float)])
    if kind == "composition+length":
        return base
    if kind == "composition-derived":
        return np.column_stack([base, d[COMP_DERIVED].values.astype(float)])
    if kind == "descriptors":
        return np.column_stack([base, d[SCALARS].values.astype(float)])
    raise ValueError(kind)


def run(bender_csv, out_dir, seeds):
    os.makedirs(out_dir, exist_ok=True)
    df = load_data(bender_csv)
    df["abs_NCPR"] = df["NCPR"].abs()
    df["length"] = df["sequence"].str.len()
    # kappa is undefined (NaN) for the few sequences without both charge types; these are
    # filled with the training-set median of each seed below, so ridge can use the descriptors
    assert df[[c for c in SCALARS if c != "kappa"]].notna().all().all(), "missing descriptor values"
    print(f"kappa undefined for {int(df['kappa'].isna().sum())} sequences (filled per seed)")
    ood = df[df["kingdom"] == "Viruses"].reset_index(drop=True)
    non_ood = df[df["kingdom"] != "Viruses"]

    rows = []
    for seed in seeds:
        tr, va, te = make_splits(non_ood, seed=seed)
        parts = {"train": tr, "val": va, "test": te, "ood": ood}
        k_fill = tr["kappa"].median()
        parts = {k: d.assign(kappa=d["kappa"].fillna(k_fill)) for k, d in parts.items()}
        print(f"seed {seed}: {len(tr)} / {len(va)} / {len(te)}  OOD {len(ood)}")
        for kind in FEATURE_SETS:
            X = {k: features(d, kind) for k, d in parts.items()}
            for t in BENDER_TARGETS:
                y = {k: d[t].values for k, d in parts.items()}
                for reg, fit in REGRESSORS.items():
                    m = fit(X["train"], y["train"], X["val"], y["val"])
                    rows.append({"seed": seed, "features": kind, "model": reg, "target": t,
                                 "r2_test": r2_score(y["test"], m.predict(X["test"])),
                                 "r2_ood": r2_score(y["ood"], m.predict(X["ood"]))})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(out_dir, "descriptor_baseline.csv"), index=False)
    print(out.groupby(["features", "model", "target"]).r2_ood.agg(["mean", "sem"]).round(3)
          .unstack("target").to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bender", required=True)
    ap.add_argument("--out", default="local_probe_results")
    ap.add_argument("--seeds", type=int, nargs="+", default=[42, 67, 93])
    a = ap.parse_args()
    run(a.bender, a.out, a.seeds)
