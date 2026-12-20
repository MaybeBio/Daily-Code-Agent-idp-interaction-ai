#!/usr/bin/env python3

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed

from nardini90_core import PATTERNING_FEATURES, STAGE2_META_COLUMNS, compute_patterning_zscores, stable_seed_from_key


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run source-aligned patterning z-scores in chunks.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--scrambles", type=int, required=True)
    parser.add_argument("--workers", type=int, default=48)
    parser.add_argument("--chunk-size", type=int, default=500)
    parser.add_argument("--base-seed", type=int, default=1729)
    parser.add_argument("--engine", choices=["auto", "python", "numba"], default="auto")
    parser.add_argument("--resume", action="store_true")
    return parser.parse_args()


def compute_one(record: dict[str, object], scrambles: int, base_seed: int, engine: str) -> dict[str, object]:
    start = time.time()
    row = {key: record[key] for key in STAGE2_META_COLUMNS}
    row["status"] = "ok"
    row["error"] = ""
    try:
        zscores = compute_patterning_zscores(
            str(record["sequence"]),
            num_scrams=int(scrambles),
            seed=stable_seed_from_key(f"{record['idr_id']}|{scrambles}", base_seed=base_seed),
            engine=engine,
        )
        row.update(zscores)
    except Exception as exc:  # noqa: BLE001
        row["status"] = "failed"
        row["error"] = str(exc)
        for feature in PATTERNING_FEATURES:
            row[feature] = math.nan
    row["runtime_sec"] = float(time.time() - start)
    return row


def main() -> None:
    args = parse_args()
    output_dir = Path(args.output_dir)
    chunk_dir = output_dir / "patterning_chunks"
    summary_dir = output_dir / "summaries"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = summary_dir / "patterning_chunk_manifest.tsv"

    df = pd.read_csv(args.input, sep="\t")
    total_chunks = math.ceil(len(df) / args.chunk_size)
    chunk_rows = []

    for chunk_idx in range(total_chunks):
        start_row = chunk_idx * args.chunk_size
        end_row = min((chunk_idx + 1) * args.chunk_size, len(df))
        out_path = chunk_dir / f"chunk_{chunk_idx + 1:05d}.tsv.gz"
        if args.resume and out_path.exists():
            chunk_rows.append(
                {
                    "chunk_id": chunk_idx + 1,
                    "start_row": start_row,
                    "end_row": end_row,
                    "n_rows": end_row - start_row,
                    "status": "skipped_existing",
                }
            )
            continue

        chunk = df.iloc[start_row:end_row].copy()
        records = chunk.to_dict(orient="records")
        t0 = time.time()
        results = Parallel(n_jobs=args.workers, backend="loky", verbose=10)(
            delayed(compute_one)(record, args.scrambles, args.base_seed, args.engine) for record in records
        )
        result_df = pd.DataFrame(results)
        result_df.to_csv(out_path, sep="\t", index=False, compression="gzip")

        chunk_rows.append(
            {
                "chunk_id": chunk_idx + 1,
                "start_row": start_row,
                "end_row": end_row,
                "n_rows": end_row - start_row,
                "status": "done",
                "elapsed_sec": float(time.time() - t0),
                "failed_rows": int((result_df["status"] != "ok").sum()),
            }
        )
        pd.DataFrame(chunk_rows).to_csv(manifest_path, sep="\t", index=False)

    pd.DataFrame(chunk_rows).to_csv(manifest_path, sep="\t", index=False)


if __name__ == "__main__":
    main()
