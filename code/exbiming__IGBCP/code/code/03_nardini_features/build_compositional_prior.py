#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed

from nardini90_core import COMPOSITIONAL_FEATURES, STAGE2_META_COLUMNS, compute_compositional_raw, zscore_from_prior


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build species-specific compositional priors and z-scores.")
    parser.add_argument("--input", required=True, help="Stage 2 raw_idrs_main.tsv")
    parser.add_argument("--output-dir", required=True, help="Species stage 3 output directory")
    parser.add_argument("--workers", type=int, default=48)
    return parser.parse_args()


def compute_one(record: tuple[int, str]) -> dict[str, float]:
    _, seq = record
    return compute_compositional_raw(seq)


def main() -> None:
    args = parse_args()
    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    priors_dir = output_dir / "priors"
    tables_dir = output_dir / "tables"
    logs_dir = output_dir / "logs"
    priors_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path, sep="\t")
    if not set(STAGE2_META_COLUMNS).issubset(df.columns):
        missing = [col for col in STAGE2_META_COLUMNS if col not in df.columns]
        raise ValueError(f"Missing stage 2 metadata columns: {missing}")

    records = list(df[["idr_id", "sequence"]].itertuples(index=False, name=None))
    raw_rows = Parallel(n_jobs=args.workers, backend="loky", verbose=10)(
        delayed(compute_one)(record) for record in records
    )
    raw_df = pd.DataFrame(raw_rows, columns=COMPOSITIONAL_FEATURES)
    raw_full = pd.concat([df[STAGE2_META_COLUMNS].reset_index(drop=True), raw_df], axis=1)
    raw_full.to_csv(tables_dir / "compositional_raw.tsv.gz", sep="\t", index=False, compression="gzip")

    prior_df = pd.DataFrame(
        {
            "Feature": COMPOSITIONAL_FEATURES,
            "Mean": [raw_df[col].mean() for col in COMPOSITIONAL_FEATURES],
            "Std": [raw_df[col].std(ddof=0) for col in COMPOSITIONAL_FEATURES],
            "Count": int(len(raw_df)),
        }
    )
    prior_df["Std_is_zero"] = prior_df["Std"] == 0
    prior_df.to_csv(priors_dir / "compositional_prior.tsv", sep="\t", index=False)

    mean_map = dict(zip(prior_df["Feature"], prior_df["Mean"]))
    std_map = dict(zip(prior_df["Feature"], prior_df["Std"]))
    z_df = raw_df.copy()
    for feature in COMPOSITIONAL_FEATURES:
        z_df[feature] = z_df[feature].map(lambda value, f=feature: zscore_from_prior(value, mean_map[f], std_map[f]))
    z_full = pd.concat([df[STAGE2_META_COLUMNS].reset_index(drop=True), z_df], axis=1)
    z_full.to_csv(tables_dir / "compositional_z.tsv.gz", sep="\t", index=False, compression="gzip")

    qc_rows = []
    for feature in COMPOSITIONAL_FEATURES:
        qc_rows.append(
            {
                "Feature": feature,
                "Raw_Mean": float(raw_df[feature].mean()),
                "Raw_Std": float(raw_df[feature].std(ddof=0)),
                "Z_Mean": float(z_df[feature].mean()),
                "Z_Std": float(z_df[feature].std(ddof=0)),
                "Zero_Std_Prior": bool(std_map[feature] == 0),
            }
        )
    pd.DataFrame(qc_rows).to_csv(tables_dir / "compositional_qc_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
