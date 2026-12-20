"""
charge_from_logp.py

Charge descriptors (FCR, NCPR, |NCPR|, kappa, SCD, SHD) predicted from the PLM log-likelihood and length,
the selection-proxy counterpart of the charge decoding in local_probes.py. Uses the per-sequence log p
written by local_probes.py, the same splits (make_splits) and the same regressors (ridge, boosted trees).
Each feature is fitted and scored on the rows where it is defined (kappa is NaN without both charge types).

  python charge_from_logp.py --bender BENDER_BIO.csv --probe_dir probe_analyses_10282 --seeds 42 67 93

Writes charge_from_logp.csv (seed, model, feature, n_ood, r2_ood) into --probe_dir.
"""

import argparse
import os

import numpy as np
import pandas as pd
from sklearn.metrics import r2_score

from finetune_arms import load_data, make_splits
from local_probes import CHARGE_FEATURES, REGRESSORS


def run(bender_csv, probe_dir, seeds):
    df = load_data(bender_csv)
    df["abs_NCPR"] = df["NCPR"].abs()
    df["length"] = df["sequence"].str.len()
    lp = pd.read_csv(os.path.join(probe_dir, "logp_per_sequence.csv"))
    key = "sequence" if "sequence" in lp.columns else "UniProt_ID"
    df = df.merge(lp[[key, "logp"]].drop_duplicates(key), on=key, how="left")
    assert df["logp"].notna().all(), "log p missing for some sequences"
    ood = df[df["kingdom"] == "Viruses"].reset_index(drop=True)
    non_ood = df[df["kingdom"] != "Viruses"]
    rows = []
    for seed in seeds:
        tr, va, te = make_splits(non_ood, seed=seed)
        parts = {"train": tr, "val": va, "ood": ood}
        for f in CHARGE_FEATURES:
            ok = {k: np.isfinite(d[f].values) for k, d in parts.items()}
            X = {k: d[["logp", "length"]].values[ok[k]] for k, d in parts.items()}
            y = {k: d[f].values[ok[k]] for k, d in parts.items()}
            for reg, fit in REGRESSORS.items():
                m = fit(X["train"], y["train"], X["val"], y["val"])
                rows.append({"seed": seed, "model": reg, "feature": f, "n_ood": int(ok["ood"].sum()),
                             "r2_ood": r2_score(y["ood"], m.predict(X["ood"]))})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(probe_dir, "charge_from_logp.csv"), index=False)
    print(out.groupby(["model", "feature"]).r2_ood.mean().unstack().round(3))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bender", required=True)
    ap.add_argument("--probe_dir", required=True)
    ap.add_argument("--seeds", type=int, nargs="+", default=[42, 67, 93])
    a = ap.parse_args()
    run(a.bender, a.probe_dir, a.seeds)
