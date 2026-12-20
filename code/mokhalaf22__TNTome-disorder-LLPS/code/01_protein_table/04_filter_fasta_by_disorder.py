#!/usr/bin/env python3
"""
General FASTA Filter for Disorder Analysis
Filters a master FASTA file based on a summary TSV (like ridao_summary.tsv).
Creates both a filtered FASTA and a text file of IDs for downstream analysis.
"""

import sys
import pandas as pd
from Bio import SeqIO
import argparse
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO, format='%(message)s')
logger = logging.getLogger(__name__)

def main():
    parser = argparse.ArgumentParser(description="Filter a FASTA file based on disorder metrics.")
    parser.add_argument('tsv_file', help="The TSV summary file (e.g., ridao_summary.tsv)")
    parser.add_argument('fasta_file', help="The master FASTA file to filter (e.g., tnt_proteins.fasta)")
    
    # Filtering options
    parser.add_argument('--category', type=str, default="Highly Disordered", 
                        help="Filter by Disorder_Classification (default: 'Highly Disordered')")
    parser.add_argument('--min_disorder', type=float, 
                        help="Alternative: Filter by minimum Percent_Disordered (e.g., 40.0)")
    
    # Output options
    parser.add_argument('--out_fasta', type=str, default="top_disordered.fasta", 
                        help="Output FASTA file name")
    parser.add_argument('--out_ids', type=str, default="top_disordered_ids.txt", 
                        help="Output text file with just the IDs")

    args = parser.parse_args()

    # 1. Load the Data
    if not Path(args.tsv_file).exists() or not Path(args.fasta_file).exists():
        logger.error("Error: Input TSV or FASTA file not found.")
        sys.exit(1)

    logger.info(f"Loading data from {args.tsv_file}...")
    df = pd.read_csv(args.tsv_file, sep='\t')

    # 2. Apply Filters
    if args.min_disorder is not None:
        logger.info(f"Filtering for Percent_Disordered >= {args.min_disorder}%...")
        filtered_df = df[df['Percent_Disordered'] >= args.min_disorder]
    else:
        logger.info(f"Filtering for Classification == '{args.category}'...")
        filtered_df = df[df['Disorder_Classification'] == args.category]

    # Extract target IDs
    # Handle column naming variations safely
    id_col = 'Protein_ID' if 'Protein_ID' in df.columns else 'UniProt_ID'
    target_ids = set(filtered_df[id_col].astype(str).tolist())
    
    logger.info(f"Found {len(target_ids)} proteins matching the criteria.")

    if len(target_ids) == 0:
        logger.error("No proteins matched your filter. Exiting.")
        sys.exit(1)

    # 3. Save the IDs to a text file
    with open(args.out_ids, 'w') as f:
        for pid in sorted(target_ids):
            f.write(f"{pid}\n")
    logger.info(f"✓ Saved {len(target_ids)} IDs to {args.out_ids}")

    # 4. Filter the FASTA file
    logger.info(f"Scanning {args.fasta_file} to extract sequences...")
    kept_records = []
    
    for record in SeqIO.parse(args.fasta_file, "fasta"):
        # Handle format: sp|P04406|G3P_HUMAN
        uid = record.id.split("|")[1] if "|" in record.id else record.id
        
        if uid in target_ids:
            kept_records.append(record)

    # 5. Save the filtered FASTA
    SeqIO.write(kept_records, args.out_fasta, "fasta")
    logger.info(f"✓ Saved {len(kept_records)} sequences to {args.out_fasta}")
    print("\nNext step: Run FuzDrop on the new .fasta file and D2P2 on the new .txt file!")

if __name__ == "__main__":
    main()
