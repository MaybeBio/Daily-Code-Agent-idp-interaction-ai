#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run_one(job: dict[str, str], script: Path, clip_cutoff: float, terminus_window: int, reps_per_cluster: int, omp_threads: int) -> tuple[str, int, str]:
    output_dir = Path(job["output_dir"]).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "python",
        str(script),
        "--input-zsv",
        job["input_zsv"],
        "--feature-manifest",
        job["feature_manifest"],
        "--centroids",
        job["centroids"],
        "--output-dir",
        str(output_dir),
        "--branch-name",
        job["branch_name"],
        "--clip-cutoff",
        str(clip_cutoff),
        "--human-terminus-window",
        str(terminus_window),
        "--representatives-per-cluster",
        str(reps_per_cluster),
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    env["OPENBLAS_NUM_THREADS"] = str(omp_threads)
    env["MKL_NUM_THREADS"] = str(omp_threads)
    env["NUMEXPR_NUM_THREADS"] = str(omp_threads)
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False, env=env)
    (output_dir / "command.txt").write_text(" ".join(cmd) + "\n", encoding="utf-8")
    (output_dir / "stdout.log").write_text(proc.stdout, encoding="utf-8")
    (output_dir / "stderr.log").write_text(proc.stderr, encoding="utf-8")
    return f"{job['panel_id']}/{job['branch_name']}_k{job['k']}", proc.returncode, str(output_dir)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--script", required=True)
    parser.add_argument("--status-out", required=True)
    parser.add_argument("--workers", type=int, default=48)
    parser.add_argument("--omp-threads-per-job", type=int, default=1)
    parser.add_argument("--clip-cutoff", type=float, default=3.0)
    parser.add_argument("--human-terminus-window", type=int, default=10)
    parser.add_argument("--representatives-per-cluster", type=int, default=10)
    args = parser.parse_args()

    manifest = Path(args.manifest).resolve()
    script = Path(args.script).resolve()
    status_out = Path(args.status_out).resolve()
    status_out.parent.mkdir(parents=True, exist_ok=True)
    jobs = read_manifest(manifest)

    run_metadata = {
        "manifest": str(manifest),
        "script": str(script),
        "workers": int(args.workers),
        "omp_threads_per_job": int(args.omp_threads_per_job),
        "clip_cutoff": float(args.clip_cutoff),
        "human_terminus_window": int(args.human_terminus_window),
        "representatives_per_cluster": int(args.representatives_per_cluster),
        "job_n": int(len(jobs)),
    }
    (status_out.parent / "run_metadata.json").write_text(json.dumps(run_metadata, indent=2) + "\n", encoding="utf-8")

    rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        future_map = {
            pool.submit(
                run_one,
                job,
                script,
                args.clip_cutoff,
                args.human_terminus_window,
                args.representatives_per_cluster,
                args.omp_threads_per_job,
            ): job
            for job in jobs
        }
        for future in as_completed(future_map):
            label, returncode, output_dir = future.result()
            rows.append(
                {
                    "job_label": label,
                    "panel_id": future_map[future]["panel_id"],
                    "branch_name": future_map[future]["branch_name"],
                    "k": future_map[future]["k"],
                    "return_code": int(returncode),
                    "output_dir": output_dir,
                }
            )

    out_df = pd.DataFrame(rows).sort_values(["panel_id", "branch_name", "k"])
    out_df.to_csv(status_out, sep="\t", index=False)
    if (out_df["return_code"] != 0).any():
        raise SystemExit("One or more stage6 jobs failed")


if __name__ == "__main__":
    import pandas as pd
    main()
