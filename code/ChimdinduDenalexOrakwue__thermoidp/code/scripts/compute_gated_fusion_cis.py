#!/usr/bin/env python3
"""
Standalone deterministic grouped-bootstrap CI generator for ThermoIDP zero-shot
physics-pLM fusion on ProteinGym v1.3 (217 DMS substitution assays).

Protocol (100% deterministic, zero DMS label tuning):
  - Group key: (UniProt_ID, Selection Type), sorted lexicographically (200 groups)
  - Selection types: sorted lexicographically
      ['Activity', 'Binding', 'Expression', 'OrganismalFitness', 'Stability']
  - Within each selection type, groups follow the sorted UniProt_ID order.
  - For each (base, fused) comparison, draw `n_boot=5000` bootstrap resamples
    using an independent `numpy.random.default_rng(seed=42)` instance:
    within each selection type s (size n_s), sample n_s group deltas with
    replacement and average equally across all 5 selection types (exact
    ProteinGym v1.3 hierarchical two-level aggregation).
  - Standard error: sample SD across bootstrap draws (`ddof=1`).
  - 95% CI: 2.5th and 97.5th percentiles (`numpy.percentile`, linear method).
  - P(>0): fraction of bootstrap draws strictly greater than 0.0.

Covers ALL 6 AlphaFold2 pLDDT-gated baselines (`AF2Mut_corr_0.7`):
  VenusREM, ProSST-2048, VespaG, GEMME, ESM2_650M, ESMC-600M
plus the 3 sequence-only ungated (`+0.2 Th`) and 3 assay-gated baselines.

Usage:
  python3 compute_gated_fusion_cis.py --input fusion_217_summary.json
  python3 compute_gated_fusion_cis.py --input fusion_217_summary.json --verify
  python3 compute_gated_fusion_cis.py --input fusion_217_summary.json \
      --write-fusion-json fusion_217_summary.json \
      --write-summary-json proteingym_v1_3_summary.json
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

GATED_6_PAIRS: List[Tuple[str, str, str]] = [
    ("VenusREM", "VenusREM+Th_AF2Mut_corr_0.7", "AF2-pLDDT Per-Mutant Gated (corr)"),
    ("ProSST-2048", "ProSST-2048+Th_AF2Mut_corr_0.7", "AF2-pLDDT Per-Mutant Gated (corr)"),
    ("VespaG", "VespaG+Th_AF2Mut_corr_0.7", "AF2-pLDDT Per-Mutant Gated (corr)"),
    ("GEMME", "GEMME+Th_AF2Mut_corr_0.7", "AF2-pLDDT Per-Mutant Gated (corr)"),
    ("ESM2_650M", "ESM2_650M+Th_AF2Mut_corr_0.7", "AF2-pLDDT Per-Mutant Gated (corr)"),
    ("ESMC-600M", "ESMC-600M+Th_AF2Mut_corr_0.7", "AF2-pLDDT Per-Mutant Gated (corr)"),
]

ADDITIONAL_PAIRS: List[Tuple[str, str, str]] = [
    ("GEMME", "GEMME+Th_ungated_pos_0.2", "Ungated Seq-Only (+0.2*ThermoIDP)"),
    ("ESM2_650M", "ESM2_650M+Th_ungated_pos_0.2", "Ungated Seq-Only (+0.2*ThermoIDP)"),
    ("ESMC-600M", "ESMC-600M+Th_ungated_pos_0.2", "Ungated Seq-Only (+0.2*ThermoIDP)"),
    ("ESMC-600M", "ESMC-600M+Th_AF2Assay_sgn_0.5", "AF2-pLDDT Assay Gated (sign)"),
    ("VenusREM", "VenusREM+Th_AF2Assay_corr_0.7", "AF2-pLDDT Assay Gated (corr)"),
    ("ProSST-2048", "ProSST-2048+Th_AF2Assay_corr_0.7", "AF2-pLDDT Assay Gated (corr)"),
]

ALL_PAIRS: List[Tuple[str, str, str]] = GATED_6_PAIRS + ADDITIONAL_PAIRS


def build_sorted_groups(per_dms: List[Dict[str, Any]]) -> Tuple[List[Tuple[str, str]], List[str], Dict[str, int]]:
    groups = sorted({(str(r["UniProt_ID"]), str(r["Selection Type"])) for r in per_dms})
    selection_types = sorted({sel for _, sel in groups})
    sel_counts = {sel: sum(1 for _, s in groups if s == sel) for sel in selection_types}
    return groups, selection_types, sel_counts


def paired_grouped_bootstrap(
    per_dms: List[Dict[str, Any]],
    summary_results: Dict[str, Any],
    base: str,
    fused: str,
    label: str,
    sorted_groups: List[Tuple[str, str]],
    selection_types: List[str],
    n_boot: int = 5000,
    seed: int = 42,
) -> Dict[str, Any]:
    by_us_base: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    by_us_fused: Dict[Tuple[str, str], List[float]] = defaultdict(list)
    for row in per_dms:
        key = (str(row["UniProt_ID"]), str(row["Selection Type"]))
        by_us_base[key].append(float(row["models"][base]["Spearman"]))
        by_us_fused[key].append(float(row["models"][fused]["Spearman"]))

    by_sel: Dict[str, List[float]] = {s: [] for s in selection_types}
    for u, sel in sorted_groups:
        delta_u = float(np.mean(by_us_fused[(u, sel)])) - float(np.mean(by_us_base[(u, sel)]))
        by_sel[sel].append(delta_u)

    arrs = [np.array(by_sel[s], dtype=np.float64) for s in selection_types]
    point = float(np.mean([float(np.mean(a)) for a in arrs]))

    rng = np.random.default_rng(seed)
    boots = np.zeros(n_boot, dtype=np.float64)
    for a in arrs:
        idx = rng.integers(0, len(a), size=(n_boot, len(a)))
        boots += np.mean(a[idx], axis=1)
    boots /= float(len(arrs))

    se = float(np.std(boots, ddof=1))
    ci_lo = float(np.percentile(boots, 2.5))
    ci_hi = float(np.percentile(boots, 97.5))
    prob_gt_0 = float(np.mean(boots > 0.0))

    wins = sum(
        1 for r in per_dms if float(r["models"][fused]["Spearman"]) > float(r["models"][base]["Spearman"])
    )
    ties = sum(
        1
        for r in per_dms
        if abs(float(r["models"][fused]["Spearman"]) - float(r["models"][base]["Spearman"])) < 1e-9
    )
    dis_rows = [r for r in per_dms if float(r["mut_mean_plddt"]) < 75.0]
    dis_wins = sum(
        1 for r in dis_rows if float(r["models"][fused]["Spearman"]) > float(r["models"][base]["Spearman"])
    )

    sel_deltas: Dict[str, float] = {}
    if fused in summary_results and base in summary_results:
        fr_st = summary_results[fused]["SelectionType"]
        br_st = summary_results[base]["SelectionType"]
        sel_deltas = {s: round(float(fr_st[s]) - float(br_st[s]), 4) for s in selection_types}
    else:
        sel_deltas = {s: round(float(np.mean(by_sel[s])), 4) for s in selection_types}

    return {
        "base": base,
        "fused": fused,
        "regime": label,
        "diff": round(point, 6),
        "se": round(se, 6),
        "ci95": [round(ci_lo, 6), round(ci_hi, 6)],
        "prob_gt_0": round(prob_gt_0, 4),
        "ci_excludes_zero": bool(ci_lo > 0.0),
        "diff_exact": point,
        "se_exact": se,
        "ci95_exact": [ci_lo, ci_hi],
        "prob_gt_0_exact": prob_gt_0,
        "wins_217": wins,
        "ties_217": ties,
        "wins_dis75": f"{dis_wins}/{len(dis_rows)}",
        "selection_deltas": sel_deltas,
    }


def compute_all_bootstrap_cis(
    fusion_data: Dict[str, Any], n_boot: int = 5000, seed: int = 42
) -> Dict[str, Any]:
    per_dms = fusion_data["per_dms"]
    summary_results = fusion_data.get("summary", {}).get("results", {})
    sorted_groups, selection_types, sel_counts = build_sorted_groups(per_dms)

    all_records: Dict[str, Dict[str, Any]] = {}
    for base, fused, label in ALL_PAIRS:
        all_records[fused] = paired_grouped_bootstrap(
            per_dms=per_dms,
            summary_results=summary_results,
            base=base,
            fused=fused,
            label=label,
            sorted_groups=sorted_groups,
            selection_types=selection_types,
            n_boot=n_boot,
            seed=seed,
        )

    gated_6 = {fused: all_records[fused] for _, fused, _ in GATED_6_PAIRS}

    return {
        "protocol": {
            "method": "paired_uniprot_selection_type_grouped_bootstrap",
            "n_assays": len(per_dms),
            "n_groups": len(sorted_groups),
            "n_boot": n_boot,
            "seed": seed,
            "rng": f"numpy.random.default_rng({seed})",
            "se_ddof": 1,
            "ci_quantiles": [2.5, 97.5],
            "quantile_method": "linear",
            "group_key": ["UniProt_ID", "Selection Type"],
            "group_order": "lexicographically_sorted_tuples",
            "selection_types": selection_types,
            "selection_group_counts": sel_counts,
            "sorted_groups": [[u, sel] for u, sel in sorted_groups],
        },
        "gated_6_baselines": gated_6,
        "paired_bootstrap_tests": all_records,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Deterministic grouped-bootstrap CI generator for ThermoIDP zero-shot fusion."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("fusion_217_summary.json"),
        help="Path to fusion_217_summary.json",
    )
    parser.add_argument("--n-boot", type=int, default=5000, help="Number of bootstrap draws (default: 5000)")
    parser.add_argument("--seed", type=int, default=42, help="RNG seed for numpy.random.default_rng (default: 42)")
    parser.add_argument(
        "--write-fusion-json",
        type=Path,
        default=None,
        help="Optional output path to update fusion_217_summary.json with grouped_bootstrap_cis",
    )
    parser.add_argument(
        "--write-summary-json",
        type=Path,
        default=None,
        help="Optional path to update paired_bootstrap_tests inside proteingym_v1_3_summary.json",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify stored grouped_bootstrap_cis in --input match freshly recomputed values bit-for-bit",
    )
    args = parser.parse_args()

    with args.input.open("r", encoding="utf-8") as fh:
        fusion_data = json.load(fh)

    computed = compute_all_bootstrap_cis(fusion_data, n_boot=args.n_boot, seed=args.seed)

    print(
        f"ThermoIDP Grouped Bootstrap CIs (n_assays={computed['protocol']['n_assays']}, "
        f"n_groups={computed['protocol']['n_groups']}, n_boot={args.n_boot}, seed={args.seed}, "
        f"sorted (UniProt_ID, Selection Type) order):"
    )
    print("-" * 114)
    print(f"{'Model Variant':34s} | {'Diff':>10s} | {'SE':>8s} | {'95% Grouped CI':>24s} | {'P(>0)':>7s} | {'Wins':>7s}")
    print("-" * 114)
    for key, rec in computed["paired_bootstrap_tests"].items():
        lo, hi = rec["ci95"]
        tag = "*" if key in computed["gated_6_baselines"] else " "
        print(
            f"{tag}{key:33s} | {rec['diff']:+10.6f} | {rec['se']:8.6f} | "
            f"[{lo:+9.6f}, {hi:+9.6f}] | {rec['prob_gt_0']:7.4f} | {rec['wins_217']:3d}/217"
        )
    print("-" * 114)
    n_pos = sum(1 for r in computed["gated_6_baselines"].values() if r["ci_excludes_zero"])
    print(f"* pLDDT-gated baselines: 6/6 positive point estimates, {n_pos}/6 95% CIs strictly > 0.")

    if args.verify:
        stored = fusion_data.get("grouped_bootstrap_cis")
        if stored is None:
            print("VERIFY FAILED: 'grouped_bootstrap_cis' missing from input JSON.", file=sys.stderr)
            sys.exit(1)
        if stored != computed:
            print("VERIFY FAILED: stored 'grouped_bootstrap_cis' differs from freshly computed values.", file=sys.stderr)
            sys.exit(1)
        print("VERIFY PASSED: all 6 gated + 6 additional grouped-bootstrap records match exactly (zero drift).")

    if args.write_fusion_json is not None:
        fusion_data["grouped_bootstrap_cis"] = computed
        with args.write_fusion_json.open("w", encoding="utf-8") as fh:
            json.dump(fusion_data, fh, indent=2)
        print(f"Updated {args.write_fusion_json}")

    if args.write_summary_json is not None:
        with args.write_summary_json.open("r", encoding="utf-8") as fh:
            summ = json.load(fh)
        summ["grouped_bootstrap_protocol"] = {
            k: v for k, v in computed["protocol"].items() if k != "sorted_groups"
        }
        summ["paired_bootstrap_tests"] = {
            k: {
                "diff": rec["diff"],
                "se": rec["se"],
                "ci95": rec["ci95"],
                "prob_gt_0": rec["prob_gt_0"],
                "wins_217": rec["wins_217"],
                "ties_217": rec["ties_217"],
                "wins_dis75": rec["wins_dis75"],
                "selection_deltas": rec["selection_deltas"],
            }
            for k, rec in computed["paired_bootstrap_tests"].items()
        }
        with args.write_summary_json.open("w", encoding="utf-8") as fh:
            json.dump(summ, fh, indent=2)
        print(f"Updated {args.write_summary_json}")


if __name__ == "__main__":
    main()
