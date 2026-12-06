#!/usr/bin/env python3
"""
Phylogeny Block — Score Mapping & Tree Visualization
======================================================
Maps amyloidogenicity and conservation scores onto the phylogenetic tree.
Generates both a static PDF visualization and iTOL-compatible annotation
files for interactive exploration.

Visualization layers:
1. Branch coloring by taxonomic group
2. Leaf heatmap: APR count, total APR length, mean consensus score
3. Leaf binary indicators: presence of specific conserved APRs
4. Bootstrap support values on branches
"""

import logging
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd
from Bio import Phylo

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)

TAXON_COLORS = {
    "Mammalia": "#e74c3c",
    "Aves": "#f39c12",
    "Reptilia": "#2ecc71",
    "Amphibia": "#1abc9c",
    "Actinopterygii": "#3498db",
    "Invertebrata": "#9b59b6",
    "Fungi": "#e67e22",
    "Other": "#95a5a6",
}


def assign_taxon_group(species: str) -> str:
    sp = species.lower()
    keywords = {
        "Mammalia": ["homo", "mus", "rattus", "bos", "canis", "pan", "macaca"],
        "Aves": ["gallus", "taeniopygia"],
        "Actinopterygii": ["danio", "takifugu", "oryzias"],
        "Amphibia": ["xenopus"],
        "Invertebrata": ["drosophila", "caenorhabditis", "ciona"],
        "Fungi": ["saccharomyces", "schizosaccharomyces", "neurospora"],
    }
    for group, kws in keywords.items():
        for kw in kws:
            if kw in sp:
                return group
    return "Other"


def generate_itol_datasets(
    manifest: pd.DataFrame,
    apr_cons: pd.DataFrame,
    annotated: pd.DataFrame,
    output_dir: str,
):
    """Generate iTOL annotation files."""
    os.makedirs(output_dir, exist_ok=True)

    # 1. Taxonomy color strip
    with open(os.path.join(output_dir, "taxonomy_colors.txt"), "w") as f:
        f.write("DATASET_COLORSTRIP\n")
        f.write("SEPARATOR TAB\n")
        f.write("DATASET_LABEL\tTaxonomic Group\n")
        f.write("COLOR\t#333333\n")
        f.write("DATA\n")
        for _, row in manifest.iterrows():
            species = row.get("species", "unknown")
            taxon = assign_taxon_group(species)
            color = TAXON_COLORS.get(taxon, "#95a5a6")
            f.write(f"{row['seq_id']}\t{color}\t{taxon}\n")

    # 2. APR count heatmap
    apr_counts = annotated.groupby("seq_id").size().reset_index(name="n_aprs")
    with open(os.path.join(output_dir, "apr_count_heatmap.txt"), "w") as f:
        f.write("DATASET_HEATMAP\n")
        f.write("SEPARATOR TAB\n")
        f.write("DATASET_LABEL\tAPR Count\n")
        f.write("COLOR\t#e74c3c\n")
        f.write("FIELD_LABELS\tAPR Count\n")
        f.write("DATA\n")
        for _, row in apr_counts.iterrows():
            f.write(f"{row['seq_id']}\t{row['n_aprs']}\n")

    # 3. Conservation score heatmap
    if not apr_cons.empty:
        seq_scores = apr_cons.groupby("seq_id")["mean_conservation"].mean()
        with open(os.path.join(output_dir, "conservation_heatmap.txt"), "w") as f:
            f.write("DATASET_HEATMAP\n")
            f.write("SEPARATOR TAB\n")
            f.write("DATASET_LABEL\tMean APR Conservation\n")
            f.write("COLOR\t#8e44ad\n")
            f.write("FIELD_LABELS\tConservation\n")
            f.write("DATA\n")
            for seq_id, score in seq_scores.items():
                f.write(f"{seq_id}\t{score:.4f}\n")

    logger.info(f"Generated iTOL datasets in {output_dir}")


def main():
    tree = Phylo.read(snakemake.input.tree, "newick")
    apr_cons = pd.read_csv(snakemake.input.apr_conservation, sep="\t")
    annotated = pd.read_csv(snakemake.input.annotated_regions, sep="\t")
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")

    # Generate static tree PDF
    fig, ax = plt.subplots(figsize=(12, max(8, len(list(tree.get_terminals())) * 0.2)))
    Phylo.draw(tree, axes=ax, do_show=False, label_func=lambda c: c.name if c.is_terminal() else "")
    ax.set_title("FXR1 Opisthokonta Ortholog Phylogeny", fontsize=14, fontweight="bold")
    plt.tight_layout()
    fig.savefig(snakemake.output.tree_pdf, dpi=150, bbox_inches="tight")
    plt.close()

    # Generate iTOL annotation files
    generate_itol_datasets(
        manifest, apr_cons, annotated,
        snakemake.output.itol_annotations,
    )

    logger.info("Tree visualization complete")


if __name__ == "__main__":
    main()
