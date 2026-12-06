#!/usr/bin/env python3
"""
Annotation Block — Region Classification
==========================================
Integrates InterPro/Pfam domains, disorder annotations (MobiDB, DisProt,
predicted), AlphaFold2 pLDDT, and amino acid properties to classify each
APR into a structural/functional category.

Classification hierarchy:
1. FUNCTIONAL_DOMAIN — APR overlaps ≥50% with a known InterPro/Pfam domain
2. IDR — APR overlaps with curated disorder (DisProt/MobiDB) or pLDDT < 50
3. AA property subclasses (can co-occur with IDR):
   - BETA_CORE: enriched in β-prone residues (V, I, L, F, Y, W)
   - HYDROPHOBIC: high mean Kyte-Doolittle hydrophobicity (>0.5)
   - GATEKEEPER_FLANKED: charged/proline residues at boundaries
   - ALIPHATIC: enriched in aliphatic residues (A, V, I, L)
4. NOVEL_APR — no domain overlap, not IDR; potentially novel amyloidogenic domain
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

# Kyte-Doolittle hydrophobicity scale
KD_HYDROPHOBICITY = {
    "A":  1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C":  2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I":  4.5,
    "L":  3.8, "K": -3.9, "M":  1.9, "F":  2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V":  4.2,
}

BETA_PRONE = set("VILFYW")
ALIPHATIC = set("AVIL")
GATEKEEPER = set("RKDEP")


def overlap_fraction(
    start1: int, end1: int, start2: int, end2: int
) -> float:
    """Compute fraction of interval [start1, end1] overlapping [start2, end2]."""
    overlap_start = max(start1, start2)
    overlap_end = min(end1, end2)
    overlap_len = max(0, overlap_end - overlap_start + 1)
    interval_len = end1 - start1 + 1
    return overlap_len / interval_len if interval_len > 0 else 0.0


def classify_aa_properties(apr_sequence: str) -> list[str]:
    """Classify APR by amino acid composition properties."""
    if not apr_sequence:
        return []

    classes = []
    seq = apr_sequence.upper()
    n = len(seq)

    # Beta-prone enrichment
    beta_frac = sum(1 for c in seq if c in BETA_PRONE) / n
    if beta_frac > 0.4:
        classes.append("BETA_CORE")

    # Hydrophobicity
    mean_kd = np.mean([KD_HYDROPHOBICITY.get(c, 0.0) for c in seq])
    if mean_kd > 0.5:
        classes.append("HYDROPHOBIC")

    # Aliphatic enrichment
    ali_frac = sum(1 for c in seq if c in ALIPHATIC) / n
    if ali_frac > 0.5:
        classes.append("ALIPHATIC")

    return classes


def main():
    apr_df = pd.read_csv(snakemake.input.apr_regions, sep="\t")
    manifest = pd.read_csv(snakemake.input.manifest, sep="\t")
    gatekeeper_df = pd.read_csv(snakemake.input.gatekeepers, sep="\t")
    disorder_pred = pd.read_csv(snakemake.input.disorder_pred, sep="\t")

    # Load optional annotation sources (may be empty)
    try:
        interpro_df = pd.read_csv(snakemake.input.interpro, sep="\t", comment="#")
    except Exception:
        interpro_df = pd.DataFrame()

    try:
        uniprot_df = pd.read_csv(snakemake.input.uniprot, sep="\t")
    except Exception:
        uniprot_df = pd.DataFrame()

    try:
        disorder_db = pd.read_csv(snakemake.input.disorder_db, sep="\t")
    except Exception:
        disorder_db = pd.DataFrame()

    try:
        plddt_df = pd.read_csv(snakemake.input.plddt, sep="\t")
    except Exception:
        plddt_df = pd.DataFrame()

    # Build sequence lookup
    from Bio import SeqIO
    seq_lookup = {}
    for _, row in manifest.iterrows():
        try:
            for record in SeqIO.parse(row["file_path"], "fasta"):
                seq_lookup[row["seq_id"]] = str(record.seq).replace("-", "")
                break
        except Exception:
            continue

    # Build gatekeeper lookup
    gk_lookup = {}
    for _, row in gatekeeper_df.iterrows():
        key = (row["seq_id"], int(row["apr_start"]), int(row["apr_end"]))
        gk_lookup[key] = row

    results = []

    for _, apr in apr_df.iterrows():
        seq_id = apr["seq_id"]
        start = int(apr["start"])
        end = int(apr["end"])
        apr_len = int(apr["length"])

        # Extract APR sequence
        apr_seq = ""
        if seq_id in seq_lookup:
            full_seq = seq_lookup[seq_id]
            apr_seq = full_seq[start - 1 : end]

        # ---- Classification ----
        primary_class = "NOVEL_APR"
        secondary_classes = []

        # 1. Check InterPro/Pfam domain overlap
        domain_overlap = False
        overlapping_domains = []
        if not interpro_df.empty and "seq_id" in interpro_df.columns:
            seq_domains = interpro_df[interpro_df.iloc[:, 0] == seq_id]
            for _, dom in seq_domains.iterrows():
                try:
                    dom_start = int(dom.iloc[6])  # InterProScan TSV column 7
                    dom_end = int(dom.iloc[7])    # column 8
                    frac = overlap_fraction(start, end, dom_start, dom_end)
                    if frac >= 0.5:
                        domain_overlap = True
                        overlapping_domains.append(str(dom.iloc[4]))  # domain accession
                except (ValueError, IndexError):
                    continue

        if domain_overlap:
            primary_class = "FUNCTIONAL_DOMAIN"

        # 2. Check disorder annotations
        is_disordered = False

        # From curated databases
        if not disorder_db.empty and "seq_id" in disorder_db.columns:
            seq_disorder = disorder_db[disorder_db["seq_id"] == seq_id]
            for _, dis in seq_disorder.iterrows():
                try:
                    frac = overlap_fraction(
                        start, end, int(dis["start"]), int(dis["end"])
                    )
                    if frac >= 0.5:
                        is_disordered = True
                        break
                except (ValueError, KeyError):
                    continue

        # From pLDDT
        if not plddt_df.empty and "seq_id" in plddt_df.columns:
            seq_plddt = plddt_df[
                (plddt_df["seq_id"] == seq_id)
                & (plddt_df["position"] >= start)
                & (plddt_df["position"] <= end)
            ]
            if not seq_plddt.empty:
                mean_plddt = seq_plddt["plddt"].mean()
                if mean_plddt < 50:
                    is_disordered = True

        # From predicted disorder scores
        if not disorder_pred.empty and "seq_id" in disorder_pred.columns:
            seq_dis_pred = disorder_pred[
                (disorder_pred["seq_id"] == seq_id)
                & (disorder_pred["position"] >= start)
                & (disorder_pred["position"] <= end)
            ]
            if not seq_dis_pred.empty and "score" in seq_dis_pred.columns:
                mean_disorder = seq_dis_pred["score"].mean()
                if mean_disorder > 0.5:
                    is_disordered = True

        if is_disordered and primary_class != "FUNCTIONAL_DOMAIN":
            primary_class = "IDR"

        # 3. AA property classification
        aa_classes = classify_aa_properties(apr_seq)
        secondary_classes.extend(aa_classes)

        # 4. Gatekeeper flanking check
        gk_key = (seq_id, start, end)
        gk_flanked = False
        if gk_key in gk_lookup:
            gk_row = gk_lookup[gk_key]
            if gk_row["total_flank_gk"] >= 2:
                gk_flanked = True
                secondary_classes.append("GATEKEEPER_FLANKED")

        # Compile result
        results.append({
            "seq_id": seq_id,
            "apr_start": start,
            "apr_end": end,
            "apr_length": apr_len,
            "apr_sequence": apr_seq,
            "primary_class": primary_class,
            "secondary_classes": ";".join(secondary_classes) if secondary_classes else "none",
            "overlapping_domains": ";".join(overlapping_domains) if overlapping_domains else "none",
            "is_disordered": is_disordered,
            "is_gatekeeper_flanked": gk_flanked,
            "mean_consensus": apr.get("mean_consensus", np.nan),
            "tool_agreement": apr.get("tool_agreement", np.nan),
            "mean_hydrophobicity": round(
                np.mean([KD_HYDROPHOBICITY.get(c, 0.0) for c in apr_seq])
                if apr_seq else 0.0, 3
            ),
        })

    result_df = pd.DataFrame(results)
    result_df.to_csv(snakemake.output.annotated, sep="\t", index=False)

    # Summary statistics
    if not result_df.empty:
        class_counts = result_df["primary_class"].value_counts()
        logger.info(f"Region classification summary:")
        for cls, count in class_counts.items():
            logger.info(f"  {cls}: {count}")
        logger.info(
            f"  Gatekeeper-flanked: {result_df['is_gatekeeper_flanked'].sum()}"
        )


if __name__ == "__main__":
    main()
