#!/usr/bin/env python3
"""
Conservation Block — PAML Site-Model Selection Analysis
========================================================
Runs PAML's codeml under site models to detect selection on APR regions.

Model comparisons:
- M1a vs M2a: nearly neutral vs positive selection
  (LRT with 2 df; significant → sites under diversifying selection)
- M7 vs M8: beta vs beta+omega>1
  (LRT with 2 df; M8 allows a class of sites with omega>1)

For each model, BEB (Bayes Empirical Bayes) posterior probabilities
identify specific codon sites under positive selection. These are then
intersected with APR positions to determine whether aggregation-prone
regions experience selective pressure distinct from the rest of the protein.

Key biological question: Are APRs under stronger purifying selection
(omega << 1, consistent with functional constraint on aggregation
propensity) or under relaxed/positive selection (consistent with
neutral drift or adaptive changes)?
"""

import logging
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


# codeml control file template
CTL_TEMPLATE = """
      seqfile = {seqfile}
     treefile = {treefile}
      outfile = {outfile}
        noisy = 0
      verbose = 0
      runmode = 0
      seqtype = 1
    CodonFreq = 2
        clock = 0
        model = 0
      NSsites = {nssite}
        icode = 0
    fix_kappa = 0
        kappa = 2
    fix_omega = 0
        omega = 1
    fix_alpha = 1
        alpha = 0
       Malpha = 0
        ncatG = 10
        getSE = 0
 RateAncestor = 0
   Small_Diff = .5e-6
    cleandata = 1
  fix_blength = 0
       method = 0
"""

# NSsites codes
NSSITE_MAP = {"M0": 0, "M1a": 1, "M2a": 2, "M7": 7, "M8": 8}


def write_phylip_format(codon_aln_path: str, out_path: str) -> int:
    """Convert FASTA codon alignment to sequential PHYLIP for PAML."""
    from Bio import AlignIO
    aln = AlignIO.read(codon_aln_path, "fasta")
    n_seqs = len(aln)
    n_sites = aln.get_alignment_length()

    with open(out_path, "w") as f:
        f.write(f"  {n_seqs}  {n_sites}\n")
        for record in aln:
            # PAML needs short names (max 30 chars, no spaces)
            name = record.id[:30].replace(" ", "_")
            f.write(f"{name:<30}  {str(record.seq)}\n")

    return n_seqs


def run_codeml(seqfile: str, treefile: str, nssite: int, workdir: str) -> dict:
    """Run codeml with a specific NSsites model and parse key results."""
    outfile = os.path.join(workdir, f"mlc_ns{nssite}")
    ctlfile = os.path.join(workdir, f"codeml_ns{nssite}.ctl")

    ctl_content = CTL_TEMPLATE.format(
        seqfile=seqfile, treefile=treefile,
        outfile=outfile, nssite=nssite,
    )

    with open(ctlfile, "w") as f:
        f.write(ctl_content)

    try:
        result = subprocess.run(
            ["codeml", ctlfile],
            capture_output=True, text=True,
            timeout=3600, cwd=workdir,
        )
        if result.returncode != 0:
            logger.warning(f"codeml NSsites={nssite} returned {result.returncode}")
    except subprocess.TimeoutExpired:
        logger.warning(f"codeml NSsites={nssite} timed out")
        return {}

    # Parse results
    results = {"nssite": nssite, "lnL": None, "np": None, "omega_classes": []}

    if not os.path.exists(outfile):
        return results

    with open(outfile) as f:
        content = f.read()

    # Extract log-likelihood
    lnl_match = re.search(r"lnL.*?(-\d+\.\d+)", content)
    if lnl_match:
        results["lnL"] = float(lnl_match.group(1))

    # Extract number of parameters
    np_match = re.search(r"np:\s*(\d+)", content)
    if np_match:
        results["np"] = int(np_match.group(1))

    # Extract BEB results (for M2a and M8)
    beb_sites = []
    if nssite in (2, 8):
        beb_section = re.search(
            r"Bayes Empirical Bayes.*?(?=\n\n|\Z)", content, re.DOTALL
        )
        if beb_section:
            for line in beb_section.group().split("\n"):
                match = re.match(
                    r"\s*(\d+)\s+(\w)\s+([\d.]+)\s*\+", line
                )
                if match:
                    beb_sites.append({
                        "position": int(match.group(1)),
                        "residue": match.group(2),
                        "posterior_prob": float(match.group(3)),
                    })
    results["beb_sites"] = beb_sites

    return results


def lrt_test(lnl_null: float, lnl_alt: float, df: int) -> float:
    """Likelihood ratio test, returns p-value."""
    from scipy.stats import chi2
    lr_stat = 2 * (lnl_alt - lnl_null)
    if lr_stat < 0:
        return 1.0
    return chi2.sf(lr_stat, df)


def main():
    codon_aln = snakemake.input.codon_aln
    tree_path = snakemake.input.tree
    apr_df = pd.read_csv(snakemake.input.apr_regions, sep="\t")
    models = snakemake.params.models

    with tempfile.TemporaryDirectory() as workdir:
        # Convert to PHYLIP
        phylip_path = os.path.join(workdir, "alignment.phy")
        tree_copy = os.path.join(workdir, "tree.nwk")
        write_phylip_format(codon_aln, phylip_path)
        shutil.copy2(tree_path, tree_copy)

        # Run each model
        model_results = {}
        for model_name in models:
            nssite = NSSITE_MAP.get(model_name)
            if nssite is None:
                continue
            logger.info(f"Running codeml model {model_name} (NSsites={nssite})")
            res = run_codeml(phylip_path, tree_copy, nssite, workdir)
            model_results[model_name] = res

    # LRT comparisons
    lrt_results = []

    # M1a vs M2a
    if "M1a" in model_results and "M2a" in model_results:
        m1a = model_results["M1a"]
        m2a = model_results["M2a"]
        if m1a.get("lnL") and m2a.get("lnL"):
            p_val = lrt_test(m1a["lnL"], m2a["lnL"], df=2)
            lrt_results.append({
                "comparison": "M1a_vs_M2a",
                "lnL_null": m1a["lnL"],
                "lnL_alt": m2a["lnL"],
                "LRT_statistic": 2 * (m2a["lnL"] - m1a["lnL"]),
                "df": 2,
                "p_value": p_val,
                "significant_005": p_val < 0.05,
            })

    # M7 vs M8
    if "M7" in model_results and "M8" in model_results:
        m7 = model_results["M7"]
        m8 = model_results["M8"]
        if m7.get("lnL") and m8.get("lnL"):
            p_val = lrt_test(m7["lnL"], m8["lnL"], df=2)
            lrt_results.append({
                "comparison": "M7_vs_M8",
                "lnL_null": m7["lnL"],
                "lnL_alt": m8["lnL"],
                "LRT_statistic": 2 * (m8["lnL"] - m7["lnL"]),
                "df": 2,
                "p_value": p_val,
                "significant_005": p_val < 0.05,
            })

    pd.DataFrame(lrt_results).to_csv(
        snakemake.output.results, sep="\t", index=False
    )

    # Compile BEB site posteriors
    all_beb = []
    for model_name, res in model_results.items():
        for site in res.get("beb_sites", []):
            site["model"] = model_name
            # Check if site falls within any APR
            site["in_apr"] = any(
                (apr["start"] <= site["position"] <= apr["end"])
                for _, apr in apr_df.iterrows()
            )
            all_beb.append(site)

    pd.DataFrame(all_beb).to_csv(
        snakemake.output.site_scores, sep="\t", index=False
    )

    logger.info(
        f"PAML selection analysis complete: "
        f"{len(lrt_results)} LRT comparisons, {len(all_beb)} BEB sites"
    )


if __name__ == "__main__":
    main()
