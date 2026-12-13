#!/usr/bin/env python
"""Sequence panorama via localCIDER (the Pappu-lab IDP sequence-parameter suite).

Computes the full set of single-sequence physicochemical/phase-separation
descriptors used to characterize an intrinsically disordered protein:

    FCR, NCPR, kappa (charge patterning), SCD, omega, mean net charge,
    Uversky hydropathy, aromatic fraction, positive/negative fractions,
    disorder-promoting / expanding fractions, Das-Pappu density-of-states
    region, molecular weight, isoelectric point, length.

Optional ``--profiles`` adds per-window linear hydropathy / NCPR / sigma
arrays (localCIDER built-in windowing).

Execution uses a normally installed Python environment with localCIDER.
This standalone Skill helper does not depend on a Faculty runtime package.

Error contract (matching uniprot/hpa/pathway-query)::

    {"ok": false, "error": {"code": "...", "message": "..."}}

with codes ``missing_input``, ``invalid_sequence``, ``tool_env_missing``.
"""

from __future__ import annotations

import argparse
import json
import sys

try:
    from localcider.sequenceParameters import SequenceParameters
except ImportError:  # pragma: no cover - exercised only without the env
    SequenceParameters = None  # type: ignore[assignment]

_REGION_LABELS = {
    1: "weak polyampholyte / polyelectrolyte",
    2: "intermediate (Janus)",
    3: "strong polyampholyte",
    4: "strong polyelectrolyte (polyanion)",
    5: "strong polyelectrolyte (polycation)",
}

_VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
_PROFILE_WINDOW = 5


def _emit_error(code: str, message: str) -> None:
    print(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False))


def _panorama(sequence: str, *, profiles: bool) -> dict:
    sp = SequenceParameters(sequence.upper())
    aa = sp.get_amino_acid_fractions()
    aromatic = aa.get("F", 0.0) + aa.get("W", 0.0) + aa.get("Y", 0.0)
    region = int(sp.get_phasePlotRegion())
    result: dict = {
        "length": int(sp.get_length()),
        "molecular_weight": float(sp.get_molecular_weight()),
        "isoelectric_point": float(sp.get_isoelectric_point()),
        "fcr": float(sp.get_FCR()),
        "ncpr": float(sp.get_NCPR()),
        "kappa": None if float(sp.get_kappa()) < 0 else float(sp.get_kappa()),
        "kappa_note": "not applicable: localCIDER sentinel" if float(sp.get_kappa()) < 0 else None,
        "scd": float(sp.get_SCD()),
        "omega": float(sp.get_Omega()),
        "mean_net_charge": float(sp.get_mean_net_charge()),
        "uversky_hydropathy": float(sp.get_uversky_hydropathy()),
        "aromatic_fraction": float(aromatic),
        "fraction_positive": float(sp.get_fraction_positive()),
        "fraction_negative": float(sp.get_fraction_negative()),
        "fraction_disorder_promoting": float(sp.get_fraction_disorder_promoting()),
        "fraction_expanding": float(sp.get_fraction_expanding()),
        "das_pappu_region": region,
        "das_pappu_label": _REGION_LABELS.get(region, "unknown"),
    }
    if profiles:
        result["profile_window_length"] = _PROFILE_WINDOW
        if len(sequence) < _PROFILE_WINDOW:
            result.update(profiles={}, profile_positions=[], profile_status="sequence_shorter_than_window")
        else:
            tracks = {
                "hydropathy": sp.get_linear_hydropathy(_PROFILE_WINDOW),
                "ncpr": sp.get_linear_NCPR(_PROFILE_WINDOW),
                "sigma": sp.get_linear_sigma(_PROFILE_WINDOW),
            }
            positions = list(range(1, len(sequence) + 1))
            if any(track.shape != (2, len(sequence)) or track[0].tolist() != positions
                   for track in tracks.values()):
                raise ValueError("unexpected localCIDER profile positions or shape")
            # The native arrays pad both ends with zeros. Keep complete windows only.
            flank = _PROFILE_WINDOW // 2
            centers = slice(flank, len(sequence) - flank)
            result["profiles"] = {
                name: [float(value) for value in track[1][centers]] for name, track in tracks.items()
            }
            result["profile_positions"] = positions[centers]
            result["profile_status"] = "completed"
    return result


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    current_id = ""
    current_seq: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if current_id:
                records.append((current_id, "".join(current_seq)))
            current_id = line[1:].split()[0]
            current_seq = []
        elif line:
            current_seq.append(line)
    if current_id:
        records.append((current_id, "".join(current_seq)))
    return records


def _render_md(rows: list[dict]) -> str:
    lines = ["| field | " + " | ".join(r["accession"] for r in rows) + " |"]
    lines.append("| --- | " + " | ".join("---" for _ in rows) + " |")
    keys = [
        ("length", "length"),
        ("molecular_weight", "molecular_weight"),
        ("isoelectric_point", "isoelectric_point"),
        ("fcr", "fcr (fraction charged residues)"),
        ("ncpr", "ncpr (net charge per residue)"),
        ("kappa", "kappa (charge patterning)"),
        ("scd", "scd (sequence charge decoration)"),
        ("omega", "omega"),
        ("mean_net_charge", "mean_net_charge"),
        ("uversky_hydropathy", "uversky_hydropathy"),
        ("aromatic_fraction", "aromatic_fraction (F+W+Y)"),
        ("fraction_positive", "fraction_positive"),
        ("fraction_negative", "fraction_negative"),
        ("fraction_disorder_promoting", "fraction_disorder_promoting"),
        ("fraction_expanding", "fraction_expanding"),
        ("das_pappu_region", "das_pappu_region (1-5)"),
        ("das_pappu_label", "das_pappu_label"),
    ]
    for key, label in keys:
        line = f"| {label} | " + " | ".join(
            _fmt(r["panorama"][key]) for r in rows
        ) + " |"
        lines.append(line)
    return "\n".join(lines)


def _fmt(value: object) -> str:
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seq", help="inline protein sequence")
    parser.add_argument("--input", help="FASTA file (one or more sequences)")
    parser.add_argument("--format", choices=["json", "md"], default="json")
    parser.add_argument("--profiles", action="store_true", help="add per-window profiles")
    parser.add_argument("--out", help="write output to a file instead of stdout")
    args = parser.parse_args()

    if SequenceParameters is None:
        _emit_error(
            "tool_env_missing",
            "localcider is not importable; execute this skill helper with a Python environment containing localCIDER.",
        )
        sys.exit(1)

    if not args.seq and not args.input:
        _emit_error("missing_input", "Provide --seq or --input (FASTA).")
        sys.exit(1)

    sequences: list[tuple[str, str]]
    if args.seq:
        sequences = [("query", args.seq)]
    else:
        try:
            text = open(args.input, encoding="utf-8").read()
        except OSError as exc:
            _emit_error("file_not_found", str(exc))
            sys.exit(1)
        sequences = _parse_fasta(text)
        if not sequences:
            _emit_error("invalid_sequence", "No FASTA records found in --input.")
            sys.exit(1)

    rows: list[dict] = []
    for accession, seq in sequences:
        clean = "".join(seq.upper().split())
        bad = sorted({c for c in clean if c not in _VALID_AA})
        if bad:
            _emit_error(
                "invalid_sequence",
                f"{accession}: unsupported residue(s) {', '.join(bad)}.",
            )
            sys.exit(1)
        if not clean:
            _emit_error("invalid_sequence", f"{accession}: empty sequence.")
            sys.exit(1)
        try:
            rows.append(
                {"accession": accession, "panorama": _panorama(clean, profiles=args.profiles)}
            )
        except Exception as exc:  # pragma: no cover - defensive
            _emit_error("invalid_sequence", f"{accession}: {exc}")
            sys.exit(1)

    if args.format == "md":
        text_out = _render_md(rows)
    else:
        payload = rows[0] if len(rows) == 1 else {"results": rows}
        text_out = json.dumps({"ok": True, **payload}, ensure_ascii=False, indent=2)

    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text_out + "\n")
    else:
        print(text_out)


if __name__ == "__main__":
    main()
