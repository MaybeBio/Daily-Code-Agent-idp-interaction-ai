#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def read_gate_manifest(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def run_one(job: dict[str, str], runner: Path, output_root: Path) -> tuple[str, int, str]:
    return run_one_with_exec(job, runner, output_root, None, None)


def run_one_with_exec(
    job: dict[str, str],
    runner: Path,
    output_root: Path,
    rscript_bin: str | None,
    conda_env: str | None,
) -> tuple[str, int, str]:
    branch = job["branch_label"]
    gate_id = job["gate_id"]
    output_dir = output_root / branch / gate_id
    ensure_dir(output_dir)
    kegg_id_map = job.get("kegg_id_map", "NA")
    exec_prefix: list[str]
    rscript = rscript_bin or "Rscript"
    if conda_env:
        exec_prefix = ["conda", "run", "-n", conda_env, rscript]
    else:
        exec_prefix = [rscript]
    cmd = exec_prefix + [
        str(runner),
        job["assignment_tsv"],
        str(output_dir),
        branch,
        job["gate_label"],
        job["nonlinker_threshold"],
        job["linker_threshold"],
        job["go_dir"],
        job["kegg_dir"],
        kegg_id_map,
        job["loc_term2gene"],
        job["loc_term2name"],
        job["loc_label"],
    ]
    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    (output_dir / "command.txt").write_text(" ".join(cmd) + "\n", encoding="utf-8")
    (output_dir / "stdout.log").write_text(proc.stdout, encoding="utf-8")
    (output_dir / "stderr.log").write_text(proc.stderr, encoding="utf-8")
    return gate_id if branch == "" else f"{branch}/{gate_id}", proc.returncode, str(output_dir)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gate-manifest", required=True)
    parser.add_argument("--runner", required=True)
    parser.add_argument("--output-root", required=True)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--rscript-bin", default="Rscript")
    parser.add_argument("--conda-env", default="")
    args = parser.parse_args()

    gate_manifest = Path(args.gate_manifest).resolve()
    runner = Path(args.runner).resolve()
    output_root = Path(args.output_root).resolve()
    ensure_dir(output_root)

    jobs = read_gate_manifest(gate_manifest)
    (output_root / "gate_manifest_snapshot.tsv").write_text(
        gate_manifest.read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    run_metadata = {
        "added_item_2026_03_31": True,
        "purpose": "stage07 reviewer-oriented gate sweep metadata addition",
        "gate_manifest": str(gate_manifest),
        "runner": str(runner),
        "output_root": str(output_root),
        "workers": int(args.workers),
        "rscript_bin": str(args.rscript_bin),
        "conda_env": str(args.conda_env),
        "job_n": int(len(jobs)),
    }
    (output_root / "run_metadata.json").write_text(
        json.dumps(run_metadata, indent=2, ensure_ascii=True) + "\n",
        encoding="utf-8",
    )
    status_rows: list[dict[str, str]] = []

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        future_map = {
            pool.submit(
                run_one_with_exec,
                job,
                runner,
                output_root,
                str(args.rscript_bin),
                str(args.conda_env) if str(args.conda_env) else None,
            ): job
            for job in jobs
        }
        for future in as_completed(future_map):
            job = future_map[future]
            label, returncode, output_dir = future.result()
            status_rows.append(
                {
                    "branch_label": job["branch_label"],
                    "gate_id": job["gate_id"],
                    "gate_label": job["gate_label"],
                    "nonlinker_threshold": job["nonlinker_threshold"],
                    "linker_threshold": job["linker_threshold"],
                    "return_code": str(returncode),
                    "output_dir": output_dir,
                }
            )

    status_rows.sort(key=lambda x: (x["branch_label"], x["gate_id"]))
    status_path = output_root / "gate_sweep_run_status.tsv"
    with status_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "branch_label",
                "gate_id",
                "gate_label",
                "nonlinker_threshold",
                "linker_threshold",
                "return_code",
                "output_dir",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(status_rows)
    nonzero = [row for row in status_rows if row["return_code"] != "0"]
    if nonzero:
        raise SystemExit(f"stage7 gate sweep had {len(nonzero)} failed jobs")


if __name__ == "__main__":
    main()
