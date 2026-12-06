#!/usr/bin/env python3
"""
Conservation Block — Codon Back-translation
=============================================
Maps a protein alignment back to codons using CDS nucleotide sequences.
This codon-aware alignment is required for dN/dS analysis by PAML's codeml.

The approach:
1. Parse CDS nucleotide sequences, identify ORFs, map protein ID → codons
2. For each protein in the alignment, thread codons through the alignment
   (gaps in protein → '---' in codon alignment)
3. Validate reading frame consistency

This step is only needed if CDS sequences are available. If absent, the
PAML selection analysis is skipped automatically.
"""

import logging
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

logging.basicConfig(
    filename=snakemake.log[0], level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger(__name__)


def translate_cds(nt_seq: str) -> str:
    """Translate nucleotide CDS to protein, stripping stop codon."""
    seq = Seq(nt_seq)
    prot = str(seq.translate()).rstrip("*")
    return prot


def find_matching_cds(prot_seq: str, cds_records: dict) -> tuple[str, str] | None:
    """Find the CDS record whose translation matches the protein sequence.

    Tries direct match, then fuzzy match (≥95% identity) to handle
    minor sequence differences between EggNOG proteins and CDS source.
    """
    prot_clean = prot_seq.replace("-", "").replace(".", "")

    for cds_id, nt_seq in cds_records.items():
        # Try all three frames
        for frame in range(3):
            subseq = nt_seq[frame:]
            # Trim to multiple of 3
            subseq = subseq[: len(subseq) - len(subseq) % 3]
            if len(subseq) < 3:
                continue
            translated = translate_cds(subseq)
            if translated == prot_clean:
                return cds_id, subseq
            # Fuzzy match
            if len(translated) == len(prot_clean):
                matches = sum(a == b for a, b in zip(translated, prot_clean))
                if matches / len(prot_clean) >= 0.95:
                    return cds_id, subseq

    return None


def backtranslate_alignment(prot_aln_str: str, codon_seq: str) -> str:
    """Thread codons through a gapped protein alignment."""
    codon_aln = []
    codon_idx = 0
    for aa in prot_aln_str:
        if aa in "-." :
            codon_aln.append("---")
        else:
            if codon_idx + 3 <= len(codon_seq):
                codon_aln.append(codon_seq[codon_idx : codon_idx + 3])
                codon_idx += 3
            else:
                codon_aln.append("NNN")
    return "".join(codon_aln)


def main():
    from Bio import AlignIO

    prot_aln = AlignIO.read(snakemake.input.prot_aln, "fasta")
    cds_path = snakemake.input.cds_fasta

    # Load CDS sequences
    cds_records = {}
    for record in SeqIO.parse(cds_path, "fasta"):
        cds_records[record.id] = str(record.seq).upper().replace("U", "T")

    logger.info(f"Loaded {len(cds_records)} CDS sequences")

    codon_records = []
    matched = 0
    for record in prot_aln:
        prot_seq = str(record.seq)
        prot_clean = prot_seq.replace("-", "").replace(".", "")

        # Try to find matching CDS
        match = find_matching_cds(prot_clean, cds_records)
        if match is None:
            # Try matching by ID substring
            for cds_id in cds_records:
                if record.id in cds_id or cds_id in record.id:
                    nt_seq = cds_records[cds_id]
                    for frame in range(3):
                        subseq = nt_seq[frame:]
                        subseq = subseq[: len(subseq) - len(subseq) % 3]
                        translated = translate_cds(subseq)
                        if len(translated) == len(prot_clean):
                            match = (cds_id, subseq)
                            break
                    if match:
                        break

        if match is None:
            logger.warning(f"No CDS match for {record.id} — skipping")
            continue

        cds_id, codon_seq = match
        codon_aln_str = backtranslate_alignment(prot_seq, codon_seq)
        codon_records.append(f">{record.id}\n{codon_aln_str}")
        matched += 1

    # Write codon alignment
    with open(snakemake.output.codon_aln, "w") as f:
        f.write("\n".join(codon_records) + "\n")

    logger.info(f"Codon back-translation: {matched}/{len(prot_aln)} sequences matched")


if __name__ == "__main__":
    main()
