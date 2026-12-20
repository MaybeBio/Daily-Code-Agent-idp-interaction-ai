#!/usr/bin/env python3

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run stage 3 NARDINI+ generation from a manifest.")
    parser.add_argument("--manifest", required=True, help="TSV with panel_id, stage2_input_path, server_stage3_species_dir")
    parser.add_argument("--code-dir", required=True, help="Server code/s03_zsv directory")
    parser.add_argument("--workers", type=int, default=56)
    parser.add_argument("--scrambles", type=int, default=100000)
    parser.add_argument("--chunk-size", type=int, default=100)
    parser.add_argument("--engine", choices=["auto", "python", "numba"], default="auto")
    parser.add_argument("--panels", nargs="*", default=None, help="Optional panel_id subset")
    parser.add_argument("--resume", action="store_true")
    return parser.parse_args()


def run_cmd(cmd: list[str]) -> None:
    print("$", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def main() -> None:
    args = parse_args()
    manifest = pd.read_csv(args.manifest, sep="\t")
    required = ["panel_id", "stage2_input_path", "server_stage3_species_dir"]
    missing = [col for col in required if col not in manifest.columns]
    if missing:
        raise ValueError(f"Manifest missing required columns: {missing}")

    if args.panels:
        manifest = manifest[manifest["panel_id"].isin(args.panels)].copy()

    if manifest.empty:
        raise ValueError("No rows selected from manifest")

    code_dir = Path(args.code_dir)

    for _, row in manifest.iterrows():
        panel_id = str(row["panel_id"])
        input_tsv = str(row["stage2_input_path"])
        species_dir = Path(str(row["server_stage3_species_dir"]))
        species_dir.mkdir(parents=True, exist_ok=True)

        run_cmd(
            [
                "python",
                str(code_dir / "build_compositional_prior.py"),
                "--input",
                input_tsv,
                "--output-dir",
                str(species_dir),
                "--workers",
                str(args.workers),
            ]
        )

        patt_cmd = [
            "python",
            str(code_dir / "run_patterning_chunks.py"),
            "--input",
            input_tsv,
            "--output-dir",
            str(species_dir / "patterning"),
            "--scrambles",
            str(args.scrambles),
            "--workers",
            str(args.workers),
            "--chunk-size",
            str(args.chunk_size),
            "--engine",
            str(args.engine),
        ]
        if args.resume:
            patt_cmd.append("--resume")
        run_cmd(patt_cmd)

        run_cmd(
            [
                "python",
                str(code_dir / "merge_species_zsv.py"),
                "--species-dir",
                str(species_dir),
            ]
        )

        print(f"[done] {panel_id}", flush=True)


if __name__ == "__main__":
    main()
