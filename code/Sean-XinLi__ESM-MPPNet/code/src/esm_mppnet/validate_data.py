"""Validate the six-line annotated protein files used by ESM-MPPNet."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")
SS_CODES = set("CHEGITSB-")


def validate_file(path: Path) -> dict[str, object]:
    # Blank annotation lines are meaningful missing values and must not be removed.
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines()]
    while lines and not lines[-1]:
        lines.pop()
    if len(lines) < 2 or not lines[0].startswith(">"):
        raise ValueError("expected a FASTA header and sequence")
    protein_id = lines[0][1:].split()[0]
    sequence = lines[1].upper()
    invalid = sorted(set(sequence) - AMINO_ACIDS)
    if invalid:
        raise ValueError(f"invalid amino-acid codes: {invalid}")
    if len(lines) >= 3 and lines[2] and (
        len(lines[2]) != len(sequence) or set(lines[2]) - SS_CODES
    ):
        raise ValueError("secondary-structure labels do not match the sequence")
    if len(lines) >= 4 and lines[3]:
        rsa = [float(value) for value in lines[3].split(",")]
        if len(rsa) != len(sequence):
            raise ValueError("RSA labels do not match the sequence")
    for line_index, label in ((4, "disorder"), (5, "domain"), (6, "binding")):
        if len(lines) > line_index and lines[line_index] and len(lines[line_index]) != len(sequence):
            raise ValueError(f"{label} labels do not match the sequence")
    return {"protein_id": protein_id, "length": len(sequence), "annotation_lines": len(lines) - 2}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="Annotated file or directory containing *.fasta")
    args = parser.parse_args()
    paths = [args.path] if args.path.is_file() else sorted(args.path.glob("*.fasta"))
    failures: list[dict[str, str]] = []
    records = []
    for path in paths:
        try:
            records.append(validate_file(path))
        except Exception as error:  # report every invalid record in one run
            failures.append({"path": str(path), "error": str(error)})
    summary = {
        "files": len(paths),
        "valid": len(records),
        "invalid": len(failures),
        "residues": sum(int(record["length"]) for record in records),
        "failures": failures[:20],
    }
    print(json.dumps(summary, indent=2))
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
