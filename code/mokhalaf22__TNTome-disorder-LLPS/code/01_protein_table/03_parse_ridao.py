#!/usr/bin/env python3
"""
Parser of RIDAO web-server output (MDP mode): per-protein disorder summary

Reads the folder of a RIDAO job that holds:
- Individual .dat files with per-residue predictions
- seq.dat mapping file (job_id -> uniprot_id)
- results.tab summary statistics
- fasta.dat (input sequences - skip this)

Usage (from inside 01_protein_table/):
    python3 03_parse_ridao.py <folder with the .dat files> <output_file>

As run for the manuscript (the raw RIDAO output is in the raw-output archive):
    python3 03_parse_ridao.py ridao_manual/MDP_MODE ridao_summary.tsv
"""

import sys
import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')


def load_seq_mapping(ridao_dir):
    """
    Load the seq.dat mapping file
    Maps RIDAO job IDs to UniProt IDs
    
    Returns:
        dict: {job_id: uniprot_id}
    """
    seq_file = ridao_dir / 'seq.dat'
    
    if not seq_file.exists():
        print("Warning: seq.dat not found. Using filename as protein ID.")
        return {}
    
    mapping = {}
    with open(seq_file, 'r') as f:
        for line in f:
            if line.strip():
                parts = line.strip().split()
                if len(parts) >= 2:
                    job_id = parts[0]
                    uniprot_id = parts[1]
                    mapping[job_id] = uniprot_id
    
    print(f"✓ Loaded {len(mapping)} protein ID mappings from seq.dat")
    return mapping


def load_results_tab(ridao_dir):
    """
    Load results.tab with pre-calculated summary statistics
    
    This file contains:
    - Percent disorder for each predictor
    - dCDF and dCH values (CH-CDF plot coordinates)
    - Sequence length
    
    Returns:
        DataFrame with summary statistics
    """
    results_file = ridao_dir / 'results.tab'
    
    if not results_file.exists():
        print("Warning: results.tab not found. Will calculate from .dat files.")
        return None
    
    try:
        # Read the tab file
        df = pd.read_csv(results_file, sep=',', skipinitialspace=True)
        
        # Clean column names (remove spaces)
        df.columns = df.columns.str.strip()
        
        # Rename for consistency
        df = df.rename(columns={
            'SEQ_ID': 'Protein_ID',
            'PER(MDP)': 'Percent_Disordered_MDP',
            'RNK(MDP)': 'Rank_MDP',
            'dCDF': 'dCDF',
            'dCH': 'dCH',
            'len(seq)': 'Length'
        })
        
        print(f"✓ Loaded summary statistics for {len(df)} proteins from results.tab")
        return df
        
    except Exception as e:
        print(f"Warning: Error reading results.tab: {e}")
        return None


def consensus_score(six):
    """Per-residue consensus disorder score: arithmetic mean of the six predictor scores, to four decimals.

    The MDP column that the server writes is not used. For part of the proteins it holds the sum of five
    predictors (without PONDR VL3) divided by six, which understates the consensus.
    """
    return np.round(np.asarray(six, dtype=float).mean(axis=1) + 1e-9, 4)


def parse_protein_dat_file(filepath, protein_id):
    """
    Parse individual protein .dat file with per-residue predictions
    
    Format (space-separated):
    #RESNUM RES VL-XT VSL2B VL3 IUPred-S IUPred-L PONDRFIT FITERROR MDP MDPERROR ANCHOR2
    
    The consensus score is computed here as the mean of the six predictor columns (see consensus_score);
    the MDP column of the file is read only for comparison.
    
    Returns:
        dict with detailed metrics or None if failed
    """
    try:
        # Read the file
        df = pd.read_csv(
            filepath,
            sep=r'\s+',  # BUG FIX: delim_whitespace removed in pandas 2.2+
            comment='#',
            header=None,
            names=['resnum', 'aa', 'vlxt', 'vsl2b', 'vl3', 
                   'iupred_short', 'iupred_long', 'pondrfit', 
                   'fiterror', 'mdp', 'mdperror', 'anchor2']
        )
        
        if df.empty:
            return None
        
        # Consensus score: the mean of the six predictors, computed here (see consensus_score)
        server_mdp = df['mdp'].values
        df['mdp'] = consensus_score(df[['vlxt', 'vsl2b', 'vl3', 'iupred_short', 'iupred_long', 'pondrfit']].values)
        mdp_scores = df['mdp'].values
        
        # Also get individual predictor scores for comparison
        vlxt_scores = df['vlxt'].values
        vsl2b_scores = df['vsl2b'].values
        
        # Calculate metrics using MDP (consensus)
        metrics = calculate_disorder_metrics_detailed(
            protein_id, 
            mdp_scores,
            vlxt_scores,
            vsl2b_scores,
            df
        )
        
        # the server's own MDP column, kept for comparison only
        metrics['Percent_Disordered_server_MDP'] = float((server_mdp >= 0.5).mean() * 100)
        metrics['Server_MDP_is_six_predictor_mean'] = bool(np.abs(server_mdp - mdp_scores).max() < 6e-4)
        return metrics
        
    except Exception as e:
        print(f"  Warning: Could not parse {filepath.name}: {str(e)[:80]}")
        return None


def calculate_disorder_metrics_detailed(protein_id, mdp_scores, vlxt_scores, vsl2b_scores, full_df):
    """
    Calculate comprehensive disorder metrics using MDP consensus predictor
    """
    threshold = 0.5
    length = len(mdp_scores)
    
    # Basic statistics (using MDP consensus)
    metrics = {
        'Protein_ID': protein_id,
        'Length': length,
        'Mean_Disorder_MDP': np.mean(mdp_scores),
        'Median_Disorder_MDP': np.median(mdp_scores),
        'Max_Disorder_MDP': np.max(mdp_scores),
        'StdDev_Disorder_MDP': np.std(mdp_scores),
        
        # Individual predictors (for comparison)
        'Mean_Disorder_VLXT': np.mean(vlxt_scores),
        'Mean_Disorder_VSL2B': np.mean(vsl2b_scores),
    }
    
    # Disordered residues (using MDP)
    disordered_mask = mdp_scores >= threshold
    n_disordered = np.sum(disordered_mask)
    
    metrics['N_Disordered_Residues'] = n_disordered
    metrics['Percent_Disordered'] = (n_disordered / length) * 100 if length > 0 else 0
    
    # Find IDRs (Intrinsically Disordered Regions)
    idrs = []
    in_idr = False
    idr_start = 0
    
    for i, is_disordered in enumerate(disordered_mask):
        if is_disordered:
            if not in_idr:
                in_idr = True
                idr_start = i
        else:
            if in_idr:
                idr_length = i - idr_start
                if idr_length >= 4:  # Minimum 4 residues
                    idrs.append((idr_start, i-1, idr_length))
                in_idr = False
    
    # Check if IDR extends to end
    if in_idr:
        idr_length = length - idr_start
        if idr_length >= 4:
            idrs.append((idr_start, length-1, idr_length))
    
    # IDR statistics
    if idrs:
        idr_lengths = [idr[2] for idr in idrs]
        metrics['N_IDRs'] = len(idrs)
        metrics['Longest_IDR_Length'] = max(idr_lengths)
        metrics['Mean_IDR_Length'] = np.mean(idr_lengths)
        metrics['Total_IDR_Residues'] = sum(idr_lengths)
        metrics['N_Long_IDRs'] = sum(1 for l in idr_lengths if l >= 30)
        
        # Store positions
        metrics['IDR_Positions'] = ';'.join([f"{s+1}-{e+1}" for s, e, _ in idrs])
    else:
        metrics['N_IDRs'] = 0
        metrics['Longest_IDR_Length'] = 0
        metrics['Mean_IDR_Length'] = 0
        metrics['Total_IDR_Residues'] = 0
        metrics['N_Long_IDRs'] = 0
        metrics['IDR_Positions'] = ''
    
    # Classification based on percent disorder
    pct = metrics['Percent_Disordered']
    
    if pct >= 50:
        disorder_class = 'Highly Disordered'
    elif pct >= 30:
        disorder_class = 'Moderately Disordered'
    elif pct >= 10:
        disorder_class = 'Partially Disordered'
    else:
        disorder_class = 'Mostly Ordered'
    
    metrics['Disorder_Classification'] = disorder_class
    
    return metrics


def main():
    """Main execution"""
    
    print("=" * 70)
    print("PERFECT RIDAO Parser - Designed for Your Output Format")
    print("=" * 70)
    print()
    
    if len(sys.argv) < 3:
        print("Usage: python3 03_parse_ridao.py <ridao_directory> <output_file>")
        print()
        print("Example:")
        print("  python3 03_parse_ridao.py ridao_output/ ridao_complete.tsv")
        print()
        sys.exit(1)
    
    ridao_dir = Path(sys.argv[1])
    output_file = Path(sys.argv[2])
    
    if not ridao_dir.exists():
        print(f"Error: Directory not found: {ridao_dir}")
        sys.exit(1)
    
    for sub in ('MDP_MODE', 'MDP-MODE'):
        if not (ridao_dir / 'seq.dat').exists() and (ridao_dir / sub / 'seq.dat').exists():
            print(f"Error: {ridao_dir} is the job folder. Pass the folder that holds the .dat files: {ridao_dir / sub}")
            sys.exit(1)
    print(f"Processing RIDAO output from: {ridao_dir}")
    print()
    
    # Load mapping file
    id_mapping = load_seq_mapping(ridao_dir)
    
    # Load summary statistics (if available)
    summary_df = load_results_tab(ridao_dir)
    
    print()
    print("Processing individual .dat files...")
    
    # Find all .dat files (excluding special files)
    all_dat_files = list(ridao_dir.glob("*.dat"))
    skip_files = ['fasta.dat', 'seq.dat']
    
    dat_files = [f for f in all_dat_files if f.name not in skip_files]
    
    print(f"Found {len(dat_files)} protein .dat files (excluding {len(skip_files)} special files)")
    print()
    
    # Process each protein file
    results = []
    failed = []
    
    for i, dat_file in enumerate(dat_files, 1):
        if i % 100 == 0:
            print(f"  Processed {i}/{len(dat_files)} files... ({len(results)} successful)")
        
        # Get protein ID from mapping or filename
        job_id = dat_file.stem
        protein_id = id_mapping.get(job_id, job_id)
        
        # Parse the file
        metrics = parse_protein_dat_file(dat_file, protein_id)
        
        if metrics:
            results.append(metrics)
        else:
            failed.append(dat_file.name)
    
    print(f"\n✓ Successfully processed {len(results)} proteins")
    
    if failed:
        print(f"✗ Failed to process {len(failed)} files")
        if len(failed) <= 10:
            print(f"  Failed: {', '.join(failed)}")
    
    if not results:
        print("\nERROR: No proteins were successfully parsed!")
        sys.exit(1)
    
    # Create DataFrame from detailed parsing
    df = pd.DataFrame(results)
    
    # Merge with summary statistics if available
    if summary_df is not None:
        print("\nMerging with results.tab summary statistics...")
        df = df.merge(
            summary_df[['Protein_ID', 'dCDF', 'dCH', 'Rank_MDP']], 
            on='Protein_ID', 
            how='left'
        )
    
    # Sort by disorder
    df = df.sort_values('Percent_Disordered', ascending=False)
    
    # Save results
    output_file.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_file, sep='\t', index=False)
    
    print(f"\n✓ Complete results saved to: {output_file}")
    print()
    
    # Print comprehensive summary
    print("=" * 70)
    print("COMPREHENSIVE SUMMARY STATISTICS")
    print("=" * 70)
    print(f"Total proteins analyzed:      {len(df)}")
    print(f"Mean disorder (MDP):          {df['Percent_Disordered'].mean():.2f}%")
    print(f"Median disorder (MDP):        {df['Percent_Disordered'].median():.2f}%")
    print()
    
    print("Disorder Classification:")
    for cls in ['Mostly Ordered', 'Partially Disordered', 'Moderately Disordered', 'Highly Disordered']:
        count = (df['Disorder_Classification'] == cls).sum()
        pct = (count / len(df)) * 100
        print(f"  {cls:25s} {count:4d} ({pct:5.1f}%)")
    print()
    
    print(f"Proteins with >50% disorder:  {(df['Percent_Disordered'] > 50).sum()}")
    print(f"Proteins with long IDRs:      {(df['N_Long_IDRs'] > 0).sum()}")
    print(f"Mean IDRs per protein:        {df['N_IDRs'].mean():.2f}")
    print()
    
    print("Top 10 Most Disordered Proteins:")
    top_cols = ['Protein_ID', 'Percent_Disordered', 'N_Long_IDRs', 'Disorder_Classification']
    print(df[top_cols].head(10).to_string(index=False))
    print()
    
    print("Top 10 Most Ordered Proteins:")
    print(df[top_cols].tail(10).to_string(index=False))
    print()
    
    # Additional statistics
    print("Additional Metrics:")
    print(f"  Average protein length:       {df['Length'].mean():.0f} aa")
    print(f"  Proteins with any IDRs:       {(df['N_IDRs'] > 0).sum()}")
    print(f"  Max IDRs in one protein:      {df['N_IDRs'].max()}")
    print(f"  Longest single IDR:           {df['Longest_IDR_Length'].max()} aa")
    print()
    
    if 'dCDF' in df.columns:
        print("CH-CDF Analysis (from results.tab):")
        print(f"  Mean dCDF:  {df['dCDF'].mean():.4f}")
        print(f"  Mean dCH:   {df['dCH'].mean():.4f}")
        print()
    
    print("=" * 70)
    print("✓ Analysis complete!")
    print("=" * 70)
    print()
    print("Output columns include:")
    print("  - Basic stats: Protein_ID, Length, Percent_Disordered")
    print("  - IDR details: N_IDRs, Longest_IDR_Length, N_Long_IDRs")
    print("  - Classification: Disorder_Classification")
    print("  - Predictors: Mean_Disorder_MDP, VLXT, VSL2B")
    if 'dCDF' in df.columns:
        print("  - CH-CDF: dCDF, dCH values")


if __name__ == "__main__":
    main()
