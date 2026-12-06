#!/usr/bin/env python3
"""
Statistics Block — Feature Matrix Assembly
=============================================
Assembles a per-sequence feature matrix for downstream statistical testing.

Features per sequence:
- APR count, total APR length, max APR length
- Mean/max consensus amyloidogenicity score
- Mean disorder score
- Gatekeeper density at APR flanks vs core
- Fraction of APRs in each classification category
- Taxonomic group assignment
- Sequence length, mean hydrophobicity, charge
"""

import logging
from collections import Counter

import numpy as np
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

KD_HYDROPHOBICITY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
POSITIVE = set("RKH")
NEGATIVE = set("DE")


def assign_taxonomic_group(species: str) -> str:
    """Rough taxonomic group assignment from species name.

    In production, this should use NCBI Taxonomy or EggNOG metadata.
    """
    species_lower = species.lower()
    mammals = [
        "homo", "mus", "rattus", "bos", "sus", "canis", "felis",
        "pan", "gorilla", "macaca", "oryctolagus", "equus",
    ]
    fish = ["danio", "takifugu", "oryzias", "gasterosteus", "salmo"]
    amphibians = ["xenopus"]
    birds = ["gallus", "taeniopygia", "meleagris"]
    reptiles = ["anolis", "chrysemys"]
    invertebrates = [
        "drosophila", "caenorhabditis", "ciona", "branchiostoma",
        "strongylocentrotus", "nematostella",
    ]
    fungi = [
        "saccharomyces", "schizosaccharomyces", "neurospora",
        "aspergillus", "candida",
    ]

    for m in mammals:
        if m in species_lower:
            return "Mammalia"
    for f in fish:
        if f in species_lower:
            return "Actinopterygii"
    for a in amphibians:
        if a in species_lower:
            return "Amphibia"
    for b in birds:
        if b in species_lower:
            return "Aves"
    for r in reptiles:
        if r in species_lower:
            return "Reptilia"
    for inv in invertebrates:
        if inv in species_lower:
            return "Invertebrata"
    for fu in fungi:
        if fu in species_lower:
            return "Fungi"

    return "Other"


def main():
    apr_df = pd.read_csv(snakemake.input.apr_regions, sep="\t")
    consensus_df = pd.read_csv(snakemake.input.consensus, sep="\t")
    disorder_df = pd.read_csv(snakemake.input.disorder, sep="\t")
    gatekeeper_df = pd.read_csv(snakemake.input.gatekeepers, sep="\t")
    annotated_df = pd.read_csv(snakemake.input.annotated, sep="\t")
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")

    # Build per-sequence features
    rows = []

    for _, seq_info in manifest.iterrows():
        seq_id = seq_info["seq_id"]
        seq_len = seq_info["length"]
        species = seq_info.get("species", "unknown")
        taxon_group = assign_taxonomic_group(species)

        # APR features
        seq_aprs = apr_df[apr_df["seq_id"] == seq_id]
        n_aprs = len(seq_aprs)
        total_apr_len = seq_aprs["length"].sum() if n_aprs > 0 else 0
        max_apr_len = seq_aprs["length"].max() if n_aprs > 0 else 0
        mean_apr_score = seq_aprs["mean_consensus"].mean() if n_aprs > 0 else 0
        apr_coverage = total_apr_len / seq_len if seq_len > 0 else 0

        # Consensus score features (whole protein)
        seq_cons = consensus_df[consensus_df["seq_id"] == seq_id]
        mean_consensus = seq_cons["consensus_score"].mean() if not seq_cons.empty else 0
        max_consensus = seq_cons["consensus_score"].max() if not seq_cons.empty else 0

        # Disorder features
        seq_dis = disorder_df[disorder_df["seq_id"] == seq_id] if "seq_id" in disorder_df.columns else pd.DataFrame()
        mean_disorder = seq_dis["score"].mean() if not seq_dis.empty and "score" in seq_dis.columns else np.nan

        # Gatekeeper features
        seq_gk = gatekeeper_df[gatekeeper_df["seq_id"] == seq_id]
        mean_flank_gk_density = (
            seq_gk[["n_gatekeeper_density", "c_gatekeeper_density"]]
            .mean(axis=1).mean()
            if not seq_gk.empty else np.nan
        )
        mean_core_gk_density = (
            seq_gk["core_gatekeeper_density"].mean()
            if not seq_gk.empty else np.nan
        )

        # Classification features
        seq_annot = annotated_df[annotated_df["seq_id"] == seq_id]
        if not seq_annot.empty:
            class_counts = seq_annot["primary_class"].value_counts()
            frac_functional = class_counts.get("FUNCTIONAL_DOMAIN", 0) / len(seq_annot)
            frac_idr = class_counts.get("IDR", 0) / len(seq_annot)
            frac_novel = class_counts.get("NOVEL_APR", 0) / len(seq_annot)
        else:
            frac_functional = frac_idr = frac_novel = 0.0

        rows.append({
            "seq_id": seq_id,
            "species": species,
            "taxon_group": taxon_group,
            "seq_length": seq_len,
            "n_aprs": n_aprs,
            "total_apr_length": total_apr_len,
            "max_apr_length": max_apr_len,
            "apr_coverage": round(apr_coverage, 4),
            "mean_apr_consensus": round(mean_apr_score, 4),
            "mean_protein_consensus": round(mean_consensus, 4),
            "max_protein_consensus": round(max_consensus, 4),
            "mean_disorder": round(mean_disorder, 4) if not np.isnan(mean_disorder) else np.nan,
            "mean_flank_gk_density": round(mean_flank_gk_density, 4) if not np.isnan(mean_flank_gk_density) else np.nan,
            "mean_core_gk_density": round(mean_core_gk_density, 4) if not np.isnan(mean_core_gk_density) else np.nan,
            "frac_functional_domain_aprs": round(frac_functional, 4),
            "frac_idr_aprs": round(frac_idr, 4),
            "frac_novel_aprs": round(frac_novel, 4),
        })

    df = pd.DataFrame(rows)
    df.to_csv(snakemake.output.matrix, sep="\t", index=False)
    logger.info(f"Feature matrix assembled: {len(df)} sequences × {len(df.columns)} features")
    logger.info(f"Taxonomic groups: {df['taxon_group'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
