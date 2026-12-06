#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import os
import signal
import subprocess
import time
from pathlib import Path


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Run FReSa/AFflecto container from a params file.")

    ap.add_argument("--accession", required=True)
    ap.add_argument("--params-file", required=True)
    ap.add_argument("--run-dir", required=True)

    ap.add_argument("--use-apptainer", action="store_true")
    ap.add_argument("--apptainer-bin", default="apptainer")
    ap.add_argument("--container", required=True)
    ap.add_argument("--fresa-binary", default="./fresa")

    ap.add_argument("--binds", default="")
    ap.add_argument("--requested-conformers", type=int, required=True)
    ap.add_argument("--timeout-min", type=int, default=100)

    ap.add_argument("--check-file", default="fresa_check.tsv")
    ap.add_argument("--meta-json", required=True)

    return ap.parse_args()


def existing_binds(bind_string: str) -> list[str]:
    binds = []

    for raw in bind_string.split(","):
        raw = raw.strip()
        if not raw:
            continue

        src = raw.split(":", 1)[0]

        if Path(src).exists():
            binds.append(raw)
        else:
            print(f"[WARN] Skipping bind because source does not exist: {raw}")

    return binds


def build_command(
    args: argparse.Namespace,
    params_file_abs: Path,
) -> list[str]:
    if args.use_apptainer:
        cmd = [args.apptainer_bin, "run"]

        for bind in existing_binds(args.binds):
            cmd.extend(["-B", bind])

        # The distributed image expands its arguments without shell quoting.
        # Give its runscript a fixed, whitespace-free path to the parameter file.
        cmd.extend(["-B", str(Path(args.run_dir).resolve()),
                    "-B", f"{params_file_abs}:/afflecto-params.txt:ro",
                    args.container, "/afflecto-params.txt"])
        return cmd

    return [args.fresa_binary, str(params_file_abs)]


def validate_pdb(path: Path, expected_length: int) -> str:
    """Check finalized, single-chain FReSa PDBs in one streaming pass."""
    previous_ca = None
    count = 0
    last_record = b""
    with path.open("rb") as stream:
        for line in stream:
            record = line[:6].strip()
            if record:
                last_record = record
            if record != b"ATOM":
                continue
            try:
                index = int(line[22:26])
                if len(line.rstrip()) < 54 or not all(
                    math.isfinite(float(line[start:start + 8])) for start in (30, 38, 46)
                ):
                    return "invalid coordinates"
            except ValueError:
                return "malformed ATOM record"
            if line[12:16].strip() == b"CA":
                if previous_ca is not None and (line[21:22], index - 1) != previous_ca:
                    return "discontinuous C-alpha coverage"
                previous_ca = (line[21:22], index)
                count += 1
    if count != expected_length:
        return f"expected {expected_length} C-alpha atoms, found {count}"
    if last_record not in (b"TER", b"END", b"ENDMDL"):
        return "missing terminal record"
    return ""


def execute(cmd, run_dir, timeout):
    with (run_dir / "fresa_stdout.log").open("w") as stdout, (run_dir / "fresa_stderr.log").open("w") as stderr:
        try:
            proc = subprocess.Popen(cmd, cwd=run_dir, stdout=stdout, stderr=stderr, start_new_session=True)
        except OSError as exc:
            print(exc, file=stderr)
            return "launch_failure", None
        try:
            rc = proc.wait(timeout=timeout)
            return ("normal_exit" if rc == 0 else "nonzero_exit"), rc
        except subprocess.TimeoutExpired:
            # The launcher can exit before its workers. Stop the entire group.
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait(timeout=10)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                pass
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            return "timeout", proc.wait()


def main() -> None:
    args = parse_args()
    run_dir = Path(args.run_dir).resolve()
    params = Path(args.params_file).resolve()
    requested = args.requested_conformers
    if requested <= 0 or not params.is_file():
        raise SystemExit("A positive conformer count and an existing parameter file are required")
    region_meta = run_dir / f"{args.accession}.region_meta.json"
    length = json.loads(region_meta.read_text())["len"]
    if not isinstance(length, int) or length <= 0:
        raise ValueError(f"Invalid protein length in {region_meta}")
    pdbs = run_dir / "PDBs"
    if pdbs.exists():
        raise SystemExit("Attempt directory already contains PDBs; use a fresh attempt directory")

    cmd = build_command(args, params)
    start = time.monotonic()
    outcome, rc = execute(cmd, run_dir, args.timeout_min * 60)
    # Retain known fatal stderr diagnostics even if the launcher exits zero.
    fatal_messages = ("Segmentation fault", "std::bad_alloc", "core dumped")
    diagnostics = set()
    with (run_dir / "fresa_stderr.log").open(errors="replace") as stream:
        for line in stream:
            diagnostics.update(message for message in fatal_messages if message in line)

    valid = invalid = 0
    inventory = run_dir / "conformers.tsv"
    validation_start = time.monotonic()
    with inventory.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["path", "status", "reason"])
        for path in pdbs.iterdir() if pdbs.is_dir() else ():
            if not re.fullmatch(r"Conformation[0-9]+\.pdb", path.name, re.IGNORECASE):
                continue
            reason = validate_pdb(path, length) if path.is_file() else "not a regular file"
            writer.writerow([str(path.relative_to(run_dir)), "invalid" if reason else "valid", reason])
            if reason:
                invalid += 1
            else:
                valid += 1
    validation_seconds = time.monotonic() - validation_start
    status = "complete" if valid >= requested else ("partial" if valid else "failed")
    clean = status == "complete" and outcome == "normal_exit" and invalid == 0 and not diagnostics
    elapsed = round((time.monotonic() - start) / 60, 4)
    check = run_dir / args.check_file
    check.write_text(f"{valid}\t{requested}\t{status}\t{elapsed}\t{outcome}\t{invalid}\n")
    meta = {
        "accession": args.accession,
        "requested_conformers": requested,
        "generated_conformers": valid,
        "invalid_conformers": invalid,
        "candidate_count": valid + invalid,
        "status": status,
        "clean": clean,
        "execution_outcome": outcome,
        "child_returncode": rc,
        "timed_out": outcome == "timeout",
        "stderr_diagnostics": sorted(diagnostics),
        "elapsed_min": elapsed,
        "validation_seconds": validation_seconds,
        "run_dir": ".",
        "params_file": os.path.relpath(params, run_dir),
        "check_file": args.check_file,
        "stdout_log": "fresa_stdout.log",
        "stderr_log": "fresa_stderr.log",
        "conformer_manifest": inventory.name,
        "use_apptainer": args.use_apptainer,
        "container": args.container,
        "command": cmd,
    }
    Path(args.meta_json).write_text(json.dumps(meta, indent=2) + "\n")
    print(f"{args.accession}: {status}, {valid}/{requested} valid, {invalid} invalid, {outcome}")
    if not clean:
        raise SystemExit(42)


if __name__ == "__main__":
    main()
