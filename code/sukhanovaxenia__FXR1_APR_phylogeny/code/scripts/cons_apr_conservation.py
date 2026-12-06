#!/usr/bin/env python3
"""
Conservation Block — APR Conservation Mapping
===============================================
Maps per-column conservation scores onto identified APR regions.
For each APR, computes mean/median conservation, compares to flanking
regions, and generates a cross-taxonomic presence/absence matrix.

Biologically, an APR conserved across distant Opisthokonta lineages
(e.g., Fungi and Mammalia) is a strong candidate for functional
amyloidogenic potential — either as a structural core or as a region
maintaining the protein's phase-separation competence.
"""

import logging
import numpy as np
import pandas as pd
from Bio import AlignIO

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

# Taxonomic group assignment (simplified; production version uses NCBI Taxonomy)
TAXON_KEYWORDS = {
    "Mammalia": ["homo", "mus", "rattus", "bos", "canis", "pan", "macaca"],
    "Aves": ["gallus", "taeniopygia"],
    "Actinopterygii": ["danio", "takifugu", "oryzias"],
    "Amphibia": ["xenopus"],
    "Invertebrata": ["drosophila", "caenorhabditis", "ciona", "nematostella"],
    "Fungi": ["saccharomyces", "schizosaccharomyces", "neurospora", "aspergillus"],
}


def assign_group(species: str) -> str:
    sp_lower = species.lower()
    for group, keywords in TAXON_KEYWORDS.items():
        for kw in keywords:
            if kw in sp_lower:
                return group
    return "Other"


def map_ungapped_to_columns(alignment, seq_idx: int) -> dict:
    """Map 1-based ungapped positions to 0-based alignment columns."""
    seq_str = str(alignment[seq_idx].seq)
    mapping = {}
    ungapped = 0
    for col, char in enumerate(seq_str):
        if char not in "-.":
            ungapped += 1
            mapping[ungapped] = col
    return mapping


def main():
    positional = pd.read_csv(snakemake.input.positional, sep="\t")
    apr_df = pd.read_csv(snakemake.input.apr_regions, sep="\t")
    alignment = AlignIO.read(snakemake.input.alignment, "fasta")
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")

    # Column-indexed conservation lookup (1-based)
    col_conservation = dict(
        zip(positional["column"], positional["conservation_score"])
    )
    col_amyloid_frac = dict(
        zip(positional["column"], positional["amyloid_fraction"])
    )
    n_cols = alignment.get_alignment_length()

    # Build sequence index in alignment
    seq_idx_map = {alignment[i].id: i for i in range(len(alignment))}
    species_map = dict(zip(manifest["seq_id"], manifest["species"]))

    apr_conservation_rows = []
    cluster_presence_rows = []

    # Group APRs by approximate alignment position for cross-species comparison
    # This clusters APRs that occupy overlapping alignment columns
    apr_column_sets = []

    for _, apr in apr_df.iterrows():
        seq_id = apr["seq_id"]
        if seq_id not in seq_idx_map:
            continue

        pos_map = map_ungapped_to_columns(alignment, seq_idx_map[seq_id])
        start, end = int(apr["start"]), int(apr["end"])

        # Get alignment columns for this APR
        apr_cols = []
        for pos in range(start, end + 1):
            if pos in pos_map:
                apr_cols.append(pos_map[pos])

        if not apr_cols:
            continue

        # Conservation scores at APR columns (1-indexed in positional data)
        cons_scores = [col_conservation.get(c + 1, np.nan) for c in apr_cols]
        amyl_fracs = [col_amyloid_frac.get(c + 1, 0.0) for c in apr_cols]

        # Flanking conservation (±20 columns)
        flank_cols = []
        for offset in range(-20, 0):
            c = min(apr_cols) + offset
            if 0 <= c < n_cols and c not in apr_cols:
                flank_cols.append(c)
        for offset in range(1, 21):
            c = max(apr_cols) + offset
            if 0 <= c < n_cols and c not in apr_cols:
                flank_cols.append(c)

        flank_scores = [col_conservation.get(c + 1, np.nan) for c in flank_cols]

        mean_cons = np.nanmean(cons_scores) if cons_scores else np.nan
        mean_flank = np.nanmean(flank_scores) if flank_scores else np.nan
        mean_amyl = np.mean(amyl_fracs) if amyl_fracs else 0.0

        species = species_map.get(seq_id, "unknown")
        taxon = assign_group(species)

        apr_conservation_rows.append({
            "seq_id": seq_id,
            "species": species,
            "taxon_group": taxon,
            "apr_start": start,
            "apr_end": end,
            "apr_length": int(apr["length"]),
            "aln_col_start": min(apr_cols),
            "aln_col_end": max(apr_cols),
            "mean_conservation": round(float(mean_cons), 4),
            "median_conservation": round(float(np.nanmedian(cons_scores)), 4),
            "mean_flank_conservation": round(float(mean_flank), 4),
            "conservation_enrichment": round(
                float(mean_cons / mean_flank) if mean_flank > 0 else np.nan, 4
            ),
            "mean_amyloid_fraction": round(float(mean_amyl), 4),
            "composite_score": round(float(mean_cons * mean_amyl), 4),
        })

        apr_column_sets.append({
            "seq_id": seq_id,
            "taxon": taxon,
            "cols": set(apr_cols),
        })

    # Cross-taxonomic presence/absence for overlapping APR clusters
    # Two APRs "overlap" if they share ≥30% alignment columns
    clusters = []
    used = set()
    for i, a in enumerate(apr_column_sets):
        if i in used:
            continue
        cluster = [a]
        used.add(i)
        for j, b in enumerate(apr_column_sets):
            if j in used:
                continue
            overlap = len(a["cols"] & b["cols"])
            union = len(a["cols"] | b["cols"])
            if union > 0 and overlap / union >= 0.3:
                cluster.append(b)
                used.add(j)
        clusters.append(cluster)

    for ci, cluster in enumerate(clusters):
        taxa_present = set(m["taxon"] for m in cluster)
        cluster_presence_rows.append({
            "cluster_id": ci + 1,
            "n_sequences": len(cluster),
            "n_taxa": len(taxa_present),
            "taxa_present": ";".join(sorted(taxa_present)),
            "aln_col_center": int(np.mean([
                np.mean(list(m["cols"])) for m in cluster
            ])),
        })

    pd.DataFrame(apr_conservation_rows).to_csv(
        snakemake.output.apr_conservation, sep="\t", index=False
    )
    pd.DataFrame(cluster_presence_rows).to_csv(
        snakemake.output.cluster_presence, sep="\t", index=False
    )

    logger.info(
        f"APR conservation: {len(apr_conservation_rows)} APRs mapped, "
        f"{len(clusters)} cross-species clusters"
    )


if __name__ == "__main__":
    main()
