#!/usr/bin/env python3
"""
Results tables and paired statistics from the saved test predictions.

  python scripts/compare.py                                  # accession-grouped split
  python scripts/compare.py --protocol cluster
  python scripts/compare.py --reference ProteinLM --models ProteinLM-wide ProteinLM+SE DisProt-SpMNet

Writes, to results/<protocol>/:
  summary.tsv           mean and std over seeds of every metric (residue-weighted)
  summary_protein.tsv   the same metrics macro-averaged over proteins
  paired_tests.tsv      for each model vs the reference: block-bootstrap 95% CI of the
                        difference, paired Wilcoxon and t-test over units, BH-adjusted p
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import load_config, resolve  # noqa: E402
from disprot_spmnet.experiments import MAIN_MODELS  # noqa: E402
from disprot_spmnet.metrics import KEY_METRICS, per_unit_metrics  # noqa: E402
from disprot_spmnet.pipeline import load_data, run_dir, unit_map  # noqa: E402
from disprot_spmnet.stats import BOOT_METRICS, benjamini_hochberg, block_bootstrap_diff, paired_unit_tests  # noqa: E402


def load_preds(folder):
    files = sorted(glob.glob(os.path.join(folder, "pred_seed_*.npz")))
    return [dict(np.load(f)) for f in files]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--protocol", choices=["accession", "cluster"], default="accession")
    ap.add_argument("--reference", default="ProteinLM")
    ap.add_argument("--models", nargs="+", default=None)
    ap.add_argument("--output-dir", default=None)
    a = ap.parse_args()

    cfg = load_config(a.config, {"output_dir": a.output_dir} if a.output_dir else None)
    base = os.path.join(resolve(cfg.get("output_dir", "results")), a.protocol)
    data = load_data(cfg)
    units = unit_map(cfg, data, a.protocol)
    protein_of = unit_map(cfg, data, "accession")

    # summary over everything that has been trained under this protocol
    rows, prow = [], []
    for mfile in sorted(glob.glob(os.path.join(base, "*", "metrics.json"))):
        m = json.load(open(mfile))
        row = {"model": m["model"]}
        for k, v in m["summary"].items():
            row[k] = v["mean"]
            row[f"{k}_std"] = v["std"]
        rows.append(row)
        preds = load_preds(os.path.dirname(mfile))
        per_seed = []
        for P in preds:
            pu = per_unit_metrics(P, protein_of)
            keys = [k for k in KEY_METRICS if k in next(iter(pu.values()))]
            per_seed.append({k: float(np.nanmean([v[k] for v in pu.values()])) for k in keys})
        prow.append({"model": m["model"], **{k: float(np.mean([s[k] for s in per_seed])) for k in per_seed[0]}})
    if not rows:
        sys.exit(f"no trained models under {base}")
    pd.DataFrame(rows).to_csv(os.path.join(base, "summary.tsv"), sep="\t", index=False)
    pd.DataFrame(prow).to_csv(os.path.join(base, "summary_protein.tsv"), sep="\t", index=False)
    print(pd.DataFrame(rows)[["model"] + [k for k in KEY_METRICS if k in rows[0]]].to_string(index=False))

    # paired comparisons against the reference
    models = a.models or [m for m in MAIN_MODELS if m != a.reference]
    ref = load_preds(run_dir(cfg, a.protocol, a.reference))
    if not ref:
        sys.exit(f"no predictions for the reference model {a.reference}")
    tests = []
    for name in models:
        other = load_preds(run_dir(cfg, a.protocol, name))
        if not other:
            print(f"skip {name}: not trained")
            continue
        n = min(len(ref), len(other))
        ci = block_bootstrap_diff(ref[:n], other[:n], units, cfg["evaluation"]["n_bootstrap"],
                                  cfg["evaluation"]["bootstrap_seed"])
        pt = paired_unit_tests(ref[:n], other[:n], units)
        for k in BOOT_METRICS:
            tests.append(dict(model=name, reference=a.reference, metric=k, diff=ci[k][0], ci_low=ci[k][1],
                              ci_high=ci[k][2], n_units=pt[k]["n_units"], wilcoxon_p=pt[k]["wilcoxon_p"],
                              ttest_p=pt[k]["ttest_p"]))
    if tests:
        df = pd.DataFrame(tests)
        df["wilcoxon_p_fdr"] = benjamini_hochberg(df["wilcoxon_p"])
        df["ttest_p_fdr"] = benjamini_hochberg(df["ttest_p"])
        df.to_csv(os.path.join(base, "paired_tests.tsv"), sep="\t", index=False)
        print(df.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print("tables written to", base)


if __name__ == "__main__":
    main()
