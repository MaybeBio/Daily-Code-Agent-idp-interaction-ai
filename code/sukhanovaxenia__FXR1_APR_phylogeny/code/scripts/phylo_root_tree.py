#!/usr/bin/env python3
"""
Phylogeny Block — Tree Rooting
================================
Roots the inferred ML tree using midpoint rooting or an outgroup taxon.

Midpoint rooting places the root at the midpoint of the longest path
in the tree — a reasonable default when no clear outgroup is available,
though it assumes approximately clock-like evolution.
"""

import logging

from Bio import Phylo

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def main():
    tree = Phylo.read(snakemake.input.tree, "newick")
    method = snakemake.params.method
    outgroup = snakemake.params.outgroup

    if method == "outgroup" and outgroup:
        # Find outgroup clade
        outgroup_clade = None
        for tip in tree.get_terminals():
            if outgroup in tip.name:
                outgroup_clade = tip
                break
        if outgroup_clade:
            tree.root_with_outgroup(outgroup_clade)
            logger.info(f"Rooted with outgroup: {outgroup_clade.name}")
        else:
            logger.warning(
                f"Outgroup '{outgroup}' not found; falling back to midpoint"
            )
            tree.root_at_midpoint()
    else:
        tree.root_at_midpoint()
        logger.info("Applied midpoint rooting")

    Phylo.write(tree, snakemake.output.rooted, "newick")


if __name__ == "__main__":
    main()
