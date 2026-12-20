#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


GO_NS = [
    ("go_bp", "GO_BP"),
    ("go_mf", "GO_MF"),
    ("go_cc", "GO_CC"),
]


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Build a writing-facing pIFC function summary from the formal "
            "stage08 promotion assessment and pIFC evidence profile."
        )
    )
    ap.add_argument("--promotion-tsv", required=True, type=Path, help="c_to_pifc_promotion_assessment.tsv")
    ap.add_argument("--pifc-profile-tsv", required=True, type=Path, help="promoted_pifc_evidence_profile.tsv")
    ap.add_argument("--output-dir", required=True, type=Path, help="Output directory")
    return ap.parse_args()


def convergent_terms(row: pd.Series) -> tuple[str, str]:
    parts = []
    ns_names = []
    for prefix, label in GO_NS:
        if bool(row.get(f"{prefix}_cladeaware_convergent", False)):
            term = str(row.get(f"top_{prefix}", "")).strip()
            if term:
                parts.append(f"{label}: {term}")
                ns_names.append(label)
    return "; ".join(ns_names), "; ".join(parts)


def theme_from_terms(row: pd.Series) -> tuple[str, str]:
    cid = str(row["community_id"])
    kegg_term = str(row.get("top_kegg", "")).strip()
    tied_kegg_terms = str(row.get("top_kegg_tied_base_terms", "")).strip()
    kegg_display = tied_kegg_terms or kegg_term
    if bool(row.get("kegg_cladeaware_convergent", False)) and kegg_term:
        kegg_note = f"Normalized KEGG provides clade-aware convergent support for {kegg_display}."
    elif bool(row.get("kegg_species_convergent", False)) and kegg_term:
        kegg_note = f"Normalized KEGG provides species-level support for {kegg_display}, but fine-clade support is below the convergence threshold."
    elif kegg_term:
        kegg_note = f"Normalized KEGG gives descriptive support for {kegg_display}, but it is below convergence thresholds."
    else:
        kegg_note = "KEGG does not provide a recurrent top term for this pIFC."
    themes = {
        "P17_cos09_res15_C013": (
            "nucleic-acid/chromatin-associated",
            "GO_BP and GO_MF converge on nucleobase-containing compound metabolism and chromatin binding.",
        ),
        "P17_cos09_res15_C012": (
            "transcription-regulatory",
            "The convergent GO evidence is primarily GO_MF transcription regulator activity.",
        ),
        "P17_cos09_res15_C010": (
            "DNA/chromatin-associated",
            "The convergent GO evidence is primarily GO_BP DNA metabolic process.",
        ),
        "P17_cos09_res15_C015": (
            "extracellular-region associated",
            "The convergent GO evidence is primarily GO_CC extracellular region; BP/MF signals are weak and should be treated as descriptive.",
        ),
        "P17_cos09_res15_C016": (
            "nucleic-acid-binding / mRNA-surveillance-associated",
            "The convergent GO evidence is primarily GO_MF nucleic acid binding; nucleolus is supportive but not clade-aware convergent.",
        ),
    }
    theme, note = themes.get(cid, ("", ""))
    return theme, f"{note} {kegg_note}".strip()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    promo = pd.read_csv(args.promotion_tsv, sep="\t")
    profile = pd.read_csv(args.pifc_profile_tsv, sep="\t")

    cols = [
        "community_id",
        "go_bp_cladeaware_convergent",
        "go_mf_cladeaware_convergent",
        "go_cc_cladeaware_convergent",
        "top_go_bp",
        "top_go_mf",
        "top_go_cc",
    ]
    merged = profile.merge(promo[cols], on="community_id", how="left", suffixes=("", "_promo"))
    rows = []
    for row in merged.itertuples(index=False):
        s = pd.Series(row._asdict())
        convergent_ns, convergent_go_terms = convergent_terms(s)
        theme, note = theme_from_terms(s)
        rows.append(
            {
                "pifc_id": s["pifc_id"],
                "community_id": s["community_id"],
                "evidence_tier": s["evidence_tier"],
                "functional_theme_summary": theme,
                "convergent_go_namespaces": convergent_ns,
                "convergent_go_terms": convergent_go_terms,
                "go_bp_top_term": s["top_go_bp"],
                "go_bp_species_support_n": s["go_bp_species_support_n"],
                "go_bp_fine_clade_support_n": s["go_bp_fine_clade_support_n"],
                "go_mf_top_term": s["top_go_mf"],
                "go_mf_species_support_n": s["go_mf_species_support_n"],
                "go_mf_fine_clade_support_n": s["go_mf_fine_clade_support_n"],
                "go_cc_top_term": s["top_go_cc"],
                "go_cc_species_support_n": s["go_cc_species_support_n"],
                "go_cc_fine_clade_support_n": s["go_cc_fine_clade_support_n"],
                "kegg_top_term": s["top_kegg"],
                "kegg_tied_base_terms": s.get("top_kegg_tied_base_terms", ""),
                "kegg_tied_base_term_n": s.get("top_kegg_tied_base_term_n", 0),
                "kegg_species_support_n": s["kegg_species_support_n"],
                "kegg_fine_clade_support_n": s["kegg_fine_clade_support_n"],
                "kegg_species_convergent": s.get("kegg_species_convergent", False),
                "kegg_cladeaware_convergent": s.get("kegg_cladeaware_convergent", False),
                "kegg_raw_description_examples": s.get("top_kegg_raw_description_examples", ""),
                "interpretation_note": note,
            }
        )

    out = pd.DataFrame(rows)
    out.to_csv(args.output_dir / "pifc_function_summary.tsv", sep="\t", index=False)

    md = ["# pIFC function summary", "", "Current graph-community mainline pIFC function readout.", ""]
    for r in out.itertuples(index=False):
        md.extend(
            [
                f"## {r.pifc_id}",
                "",
                f"- community: `{r.community_id}`",
                f"- evidence tier: `{r.evidence_tier}`",
                f"- functional theme: {r.functional_theme_summary}",
                f"- convergent GO namespaces: {r.convergent_go_namespaces}",
                f"- convergent GO terms: {r.convergent_go_terms}",
                f"- KEGG top term: {r.kegg_top_term}",
                f"- KEGG tied base terms: {r.kegg_tied_base_terms}",
                f"- KEGG clade-aware convergent: {r.kegg_cladeaware_convergent}",
                f"- interpretation: {r.interpretation_note}",
                "",
            ]
        )
    (args.output_dir / "pifc_function_summary.md").write_text("\n".join(md), encoding="utf-8")


if __name__ == "__main__":
    main()
