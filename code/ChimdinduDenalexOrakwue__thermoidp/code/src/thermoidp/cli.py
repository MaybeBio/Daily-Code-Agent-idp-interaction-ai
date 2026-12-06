"""Command-line interface for ThermoIDP (`thermoidp`).

Subcommands:
    thermoidp score    Score mutations directly or from a DMS CSV file.
    thermoidp fuse     Zero-shot fusion of pLM scores with ThermoIDP (+ optional AF2 pLDDT gate).
    thermoidp presets  List built-in amyloid / IDP preset sequences and benchmark summaries.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys
from typing import List, Optional, Sequence

from . import __version__
from .core import (
    clean_sequence,
    scan_single_mutants,
    score_dms_csv,
    score_mutations,
)
from .fusion import fuse_af2_gated, fuse_plm_scores
from .presets import PRESETS, get_preset


def _resolve_sequence(seq_arg: Optional[str], fasta_arg: Optional[str], preset_arg: Optional[str]) -> tuple[str, Optional[int]]:
    provided = sum(x is not None for x in (seq_arg, fasta_arg, preset_arg))
    if provided != 1:
        raise SystemExit("Error: provide exactly one of --seq, --fasta, or --preset.")
    if preset_arg is not None:
        preset = get_preset(preset_arg)
        return preset.sequence, preset.example_offset
    if fasta_arg is not None:
        text = Path(fasta_arg).read_text(encoding="utf-8")
        return clean_sequence(text), None
    assert seq_arg is not None
    return clean_sequence(seq_arg), None


def _cmd_score(args: argparse.Namespace) -> int:
    wt_seq, preset_offset = _resolve_sequence(args.seq, args.fasta, args.preset)
    offset = args.offset if args.offset is not None else (preset_offset if preset_offset is not None else 1)

    if args.input_csv:
        rows = score_dms_csv(
            input_csv=args.input_csv,
            wt_seq=wt_seq,
            output_csv=args.output,
            mode=args.mode,
            mutant_col=args.mutant_col,
            score_col=args.score_col,
            offset=offset,
            include_components=args.components,
            validate_wt=not args.no_validate_wt,
            backend=args.backend,
        )
        if args.output:
            print(f"Scored {len(rows)} variants -> {args.output}")
        elif args.format == "json":
            print(json.dumps(rows, indent=2))
        else:
            if rows:
                writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0].keys()), lineterminator="\n")
                writer.writeheader()
                for r in rows:
                    writer.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})
        return 0

    if args.scan_all:
        results = scan_single_mutants(wt_seq, mode=args.mode, offset=offset, backend=args.backend)
    else:
        muts: List[str] = []
        for raw in args.mutations:
            for part in raw.split(","):
                tok = part.strip()
                if tok:
                    muts.append(tok)
        if not muts:
            raise SystemExit("Error: pass one or more mutations (e.g. E22G A21G), --scan-all, or --input-csv.")
        results = score_mutations(
            wt_seq,
            muts,
            mode=args.mode,
            offset=offset,
            validate_wt=not args.no_validate_wt,
            backend=args.backend,
        )

    if args.output:
        out_path = Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        if args.format == "json" or out_path.suffix.lower() == ".json":
            out_path.write_text(
                json.dumps([r.to_dict(flatten_breakdown=False) for r in results], indent=2) + "\n",
                encoding="utf-8",
            )
        else:
            dicts = [r.to_dict(flatten_breakdown=args.components) for r in results]
            if not args.components:
                for d in dicts:
                    d.pop("breakdown", None)
            fields = list(dicts[0].keys()) if dicts else ["mutant", "score"]
            with out_path.open("w", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
                for d in dicts:
                    writer.writerow({k: f"{v:.8f}" if isinstance(v, float) else v for k, v in d.items()})
        print(f"Scored {len(results)} variants -> {out_path}")
        return 0

    if args.format == "json":
        print(json.dumps([r.to_dict(flatten_breakdown=False) for r in results], indent=2))
        return 0

    if args.format == "csv":
        dicts = [r.to_dict(flatten_breakdown=args.components) for r in results]
        if not args.components:
            for d in dicts:
                d.pop("breakdown", None)
        fields = list(dicts[0].keys()) if dicts else ["mutant", "score"]
        writer = csv.DictWriter(sys.stdout, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for d in dicts:
            writer.writerow({k: f"{v:.8f}" if isinstance(v, float) else v for k, v in d.items()})
        return 0

    # Clean table format
    header = f"{'Mutant':14s} {'Score':>10s} {'dPhi_mixB':>10s} {'dPhi_amphA':>11s} {'dNeg_elec':>10s} {'dCharge':>8s}"
    print(header)
    print("-" * len(header))
    for r in results:
        print(
            f"{r.mutant:14s} {r.score:+10.4f} {r.d_phi_mix_beta:+10.4f} "
            f"{r.d_phi_amph_alpha:+11.4f} {r.d_neg_core_elec:+10.4f} {r.breakdown.delta_charge:+8.2f}"
        )
    return 0


def _cmd_fuse(args: argparse.Namespace) -> int:
    in_path = Path(args.input_csv)
    with in_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = list(reader.fieldnames or [])
        rows = list(reader)

    if args.plm_col not in fields:
        raise SystemExit(f"Error: pLM column {args.plm_col!r} not found in {in_path}.")

    if args.thermo_col:
        if args.thermo_col not in fields:
            raise SystemExit(f"Error: ThermoIDP column {args.thermo_col!r} not found in {in_path}.")
        thermo_scores = [float(r[args.thermo_col]) for r in rows]
    else:
        wt_seq, preset_offset = _resolve_sequence(args.seq, args.fasta, args.preset)
        offset = args.offset if args.offset is not None else (preset_offset if preset_offset is not None else 1)
        if args.mutant_col not in fields:
            raise SystemExit(f"Error: mutant column {args.mutant_col!r} not found in {in_path}.")
        scored = score_mutations(
            wt_seq,
            [r[args.mutant_col] for r in rows],
            mode=args.mode,
            offset=offset,
            validate_wt=not args.no_validate_wt,
        )
        thermo_scores = [s.score for s in scored]

    plm_scores = [
        float(r[args.plm_col]) if (r[args.plm_col] is not None and r[args.plm_col].strip() != "") else float("nan")
        for r in rows
    ]

    if args.plddt_col:
        if args.plddt_col not in fields:
            raise SystemExit(f"Error: pLDDT column {args.plddt_col!r} not found in {in_path}.")
        plddt_scores = [
            float(r[args.plddt_col]) if (r[args.plddt_col] is not None and r[args.plddt_col].strip() != "") else None
            for r in rows
        ]
        res = fuse_af2_gated(
            plm_scores,
            thermo_scores,
            plddt_scores,
            alpha=args.alpha,
            plddt_cutoff=args.plddt_cutoff,
            plddt_scale=args.plddt_scale,
            sign_mode=args.sign_mode,
            gate_mode=args.gate_mode,
            return_details=True,
        )
    else:
        res = fuse_plm_scores(
            plm_scores,
            thermo_scores,
            weight=args.weight,
            standardize=args.standardize,
            sign_mode="fixed_pos" if args.sign_mode == "unsupervised_corr" and not args.plddt_col else args.sign_mode,
            return_details=True,
        )

    out_fields = list(fields)
    if not args.thermo_col and "thermoidp_score" not in out_fields:
        out_fields.append("thermoidp_score")
    if args.output_col not in out_fields:
        out_fields.append(args.output_col)

    out_rows = []
    for i, r in enumerate(rows):
        nr = dict(r)
        if not args.thermo_col:
            nr["thermoidp_score"] = f"{thermo_scores[i]:.8f}"
        nr[args.output_col] = f"{res.scores[i]:.8f}"  # type: ignore[union-attr]
        out_rows.append(nr)

    if args.output:
        out_path = Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=out_fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(out_rows)
        print(
            f"Fused {len(out_rows)} variants -> {out_path} "
            f"(r_bt={res.r_bt:+.4f}, mean_gate={res.mean_gate:.3f}, untouched={res.n_untouched_variants})"  # type: ignore[union-attr]
        )
    else:
        writer = csv.DictWriter(sys.stdout, fieldnames=out_fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)
    return 0


def _cmd_presets(args: argparse.Namespace) -> int:
    if args.format == "json":
        payload = {
            k: {
                "uniprot_id": p.uniprot_id,
                "name": p.name,
                "dms_id": p.dms_id,
                "length": len(p.sequence),
                "domain_range": p.domain_range,
                "uniprot_start": p.uniprot_start,
                "n_variants": p.n_variants,
                "zs_additive_spearman": p.zs_additive_spearman,
                "zs_3macro_cg_spearman": p.zs_3macro_cg_spearman,
                "example_mutations": list(p.example_mutations),
                "example_offset": p.example_offset,
                "sequence": p.sequence,
            }
            for k, p in PRESETS.items()
        }
        print(json.dumps(payload, indent=2))
        return 0

    header = f"{'Preset':13s} {'Length':>6s} {'Domain':>9s} {'ZS_Add rho':>11s} {'3Macro+CG':>10s}  Examples"
    print(header)
    print("-" * (len(header) + 22))
    for k, p in PRESETS.items():
        ex = ", ".join(p.example_mutations[:4])
        print(
            f"{k:13s} {len(p.sequence):6d} {p.domain_range:>9s} "
            f"{p.zs_additive_spearman:+11.4f} {p.zs_3macro_cg_spearman:+10.4f}  {ex}"
        )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="thermoidp",
        description="ThermoIDP: Zero-parameter biophysical scoring and zero-shot pLM fusion for IDPs.",
    )
    parser.add_argument("--version", action="version", version=f"thermoidp {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # thermoidp score
    p_score = sub.add_parser("score", help="Score single/multi-point mutations or a DMS CSV file.")
    p_score.add_argument("mutations", nargs="*", help="Mutations to score (e.g. E22G A21G E22G:D23N).")
    p_score.add_argument("--seq", type=str, default=None, help="Wild-type amino-acid sequence.")
    p_score.add_argument("--fasta", type=str, default=None, help="Path to wild-type FASTA file.")
    p_score.add_argument("--preset", type=str, default=None, help="Built-in preset (A4_HUMAN, TADBP_HUMAN, SYUA_HUMAN).")
    p_score.add_argument("--offset", type=int, default=None, help="1-based coordinate of first residue (default: 1 or preset default).")
    p_score.add_argument(
        "--mode",
        type=str,
        default="zs_additive",
        choices=["zs_additive", "zs_2macro", "zs_3macro"],
        help="Scoring mode (default: zs_additive).",
    )
    p_score.add_argument("--scan-all", action="store_true", help="Score all 19*L single substitutions.")
    p_score.add_argument("--input-csv", type=str, default=None, help="Input DMS CSV (or .csv.gz) to score.")
    p_score.add_argument("--mutant-col", type=str, default="mutant", help="Mutant column name in CSV (default: mutant).")
    p_score.add_argument("--score-col", type=str, default="thermoidp_score", help="Output score column name.")
    p_score.add_argument("--components", action="store_true", help="Include full biophysical scale breakdown columns.")
    p_score.add_argument("--no-validate-wt", action="store_true", help="Skip WT residue identity check.")
    p_score.add_argument("--backend", type=str, default="auto", choices=["auto", "pure", "numpy", "rust"])
    p_score.add_argument("--format", type=str, default="table", choices=["table", "csv", "json"])
    p_score.add_argument("-o", "--output", type=str, default=None, help="Optional output file path.")
    p_score.set_defaults(func=_cmd_score)

    # thermoidp fuse
    p_fuse = sub.add_parser("fuse", help="Zero-shot orthogonal fusion of pLM scores with ThermoIDP.")
    p_fuse.add_argument("input_csv", type=str, help="Input CSV containing pLM scores (and mutant or thermo column).")
    p_fuse.add_argument("--plm-col", type=str, required=True, help="Column name containing pLM/MSA scores.")
    p_fuse.add_argument("--thermo-col", type=str, default=None, help="Precomputed ThermoIDP column (or compute on the fly).")
    p_fuse.add_argument("--plddt-col", type=str, default=None, help="Optional AF2 pLDDT column for disorder-gated fusion.")
    p_fuse.add_argument("--seq", type=str, default=None, help="WT sequence (if computing ThermoIDP on the fly).")
    p_fuse.add_argument("--fasta", type=str, default=None, help="WT FASTA path (if computing ThermoIDP on the fly).")
    p_fuse.add_argument("--preset", type=str, default=None, help="Preset name (if computing ThermoIDP on the fly).")
    p_fuse.add_argument("--mutant-col", type=str, default="mutant", help="Mutant column name (default: mutant).")
    p_fuse.add_argument("--offset", type=int, default=None, help="1-based coordinate offset.")
    p_fuse.add_argument("--mode", type=str, default="zs_additive", choices=["zs_additive", "zs_2macro", "zs_3macro"])
    p_fuse.add_argument("--no-validate-wt", action="store_true")
    p_fuse.add_argument("--weight", type=float, default=0.20, help="Ungated fusion weight (default: 0.20).")
    p_fuse.add_argument("--standardize", type=str, default="zscore", choices=["zscore", "rank", "none"])
    p_fuse.add_argument("--alpha", type=float, default=0.70, help="AF2 disorder-gated coupling strength (default: 0.70).")
    p_fuse.add_argument("--plddt-cutoff", type=float, default=75.0, help="AF2 pLDDT cutoff above which gate=0 (default: 75.0).")
    p_fuse.add_argument("--plddt-scale", type=float, default=25.0, help="AF2 pLDDT transition width (default: 25.0).")
    p_fuse.add_argument(
        "--sign-mode",
        type=str,
        default="unsupervised_corr",
        choices=["unsupervised_corr", "unsupervised_sign", "fixed_pos"],
    )
    p_fuse.add_argument("--gate-mode", type=str, default="per_mutant", choices=["per_mutant", "assay"])
    p_fuse.add_argument("--output-col", type=str, default="thermoidp_fused_score", help="Output column name.")
    p_fuse.add_argument("-o", "--output", type=str, default=None, help="Optional output CSV path.")
    p_fuse.set_defaults(func=_cmd_fuse)

    # thermoidp presets
    p_pre = sub.add_parser("presets", help="List built-in amyloid / IDP preset sequences.")
    p_pre.add_argument("--format", type=str, default="table", choices=["table", "json"])
    p_pre.set_defaults(func=_cmd_presets)

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
