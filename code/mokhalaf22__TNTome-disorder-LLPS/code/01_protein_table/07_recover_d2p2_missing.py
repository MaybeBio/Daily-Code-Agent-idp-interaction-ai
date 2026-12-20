#!/usr/bin/env python3
"""
D2P2 Recovery Script - Query by FASTA Sequence

Some proteins may not be found in D2P2 by UniProt ID because:
- Obsolete or secondary accessions
- ID changes after D2P2 database build
- Isoform variants

Solution: Query D2P2 using the actual protein SEQUENCE instead of ID.

Usage:
    python3 07_recover_d2p2_missing.py <d2p2_summary.tsv> <fasta_file> <output_dir>

Example:
    python3 07_recover_d2p2_missing.py d2p2_results/d2p2_summary.tsv tnt_proteins.fasta d2p2_recovery/
"""

import sys
import requests
import json
import pandas as pd
from pathlib import Path
from Bio import SeqIO
import time
import logging

logging.basicConfig(level=logging.INFO, format='%(message)s')
logger = logging.getLogger(__name__)


class D2P2Recovery:
    """Recover D2P2 results for proteins not found by ID using sequence search"""
    
    def __init__(self, output_dir):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.api_url = "http://d2p2.pro/api/seqid"
    
    def load_missing_proteins(self, summary_file):
        """Load proteins that were not found in D2P2"""
        df = pd.read_csv(summary_file, sep='\t')
        
        # Find proteins with Found_in_D2P2 = False
        missing = df[df['Found_in_D2P2'] == False]['UniProt_ID'].tolist()
        
        logger.info(f"Found {len(missing)} proteins not in D2P2 by ID")
        return missing
    
    def get_sequences(self, fasta_file, missing_ids):
        """Extract sequences for missing proteins from FASTA file"""
        
        logger.info(f"Reading sequences from: {fasta_file}")
        
        sequences = {}
        
        for record in SeqIO.parse(fasta_file, "fasta"):
            # FASTA header might be: >sp|P62861|RS30_HUMAN or just >P62861
            # Extract the UniProt ID
            header = record.id
            
            # Try different header formats
            uniprot_id = None
            
            if '|' in header:
                # Format: sp|P62861|RS30_HUMAN
                parts = header.split('|')
                if len(parts) >= 2:
                    uniprot_id = parts[1]
            else:
                # Format: P62861
                uniprot_id = header
            
            # Check if this is one of our missing proteins
            if uniprot_id in missing_ids:
                sequences[uniprot_id] = str(record.seq)
        
        logger.info(f"Found sequences for {len(sequences)}/{len(missing_ids)} missing proteins")
        
        # Report any proteins we couldn't find sequences for
        not_found = set(missing_ids) - set(sequences.keys())
        if not_found:
            logger.warning(f"Could not find sequences for: {', '.join(not_found)}")
        
        return sequences
    
    def query_by_sequence(self, protein_id, sequence):
        """
        Query D2P2 using protein sequence instead of ID
        
        D2P2 accepts sequences in the same parameter as IDs
        """
        try:
            # Query with sequence
            # Note: For sequence queries, D2P2 will return results keyed by the sequence
            seqids_json = json.dumps([sequence])
            url_with_params = f"{self.api_url}?seqids={seqids_json}"
            
            response = requests.get(url_with_params, timeout=30)
            
            if response.status_code == 200:
                data = response.json()
                
                # Check for error
                if 'error' in data and len(data) == 1:
                    return None
                
                # D2P2 returns results keyed by the sequence itself (not the ID)
                # So we need to look for any key that matches our sequence
                for key, value in data.items():
                    if key == sequence or key == 'error':
                        if key == 'error':
                            return None
                        # Found it!
                        if isinstance(value, list) and len(value) > 0:
                            first_entry = value[0]
                            if isinstance(first_entry, list) and len(first_entry) >= 3:
                                return first_entry[2]  # Assignment object
                
                return None
            else:
                return None
                
        except Exception as e:
            logger.error(f"Error querying {protein_id}: {str(e)[:50]}")
            return None
    
    def parse_d2p2_assignment(self, assignment_data):
        """Parse D2P2 assignment object (same as main script)"""
        if assignment_data is None or not isinstance(assignment_data, dict):
            return None
        
        parsed = {'in_d2p2': True}
        
        try:
            if 'disorder' in assignment_data:
                disorder = assignment_data['disorder']
                
                # Consensus disorder ranges
                if 'consranges' in disorder:
                    consranges = disorder['consranges']
                    parsed['n_consensus_disorder_regions'] = len(consranges)
                    
                    total_disordered = 0
                    max_position = 0
                    for region in consranges:
                        if len(region) >= 2:
                            try:
                                start = int(region[0])
                                end = int(region[1])
                                total_disordered += (end - start + 1)
                                max_position = max(max_position, end)
                            except (ValueError, IndexError):
                                continue
                    
                    parsed['total_disordered_residues'] = total_disordered
                    parsed['protein_length_estimated'] = max_position
                    
                    if max_position > 0:
                        parsed['percent_disordered'] = (total_disordered / max_position) * 100
                
                # Individual predictor ranges
                if 'disranges' in disorder:
                    disranges = disorder['disranges']
                    parsed['n_predictor_disorder_regions'] = len(disranges)
                
                # Per-residue consensus scores
                if 'consensus' in disorder:
                    consensus_scores = disorder['consensus']
                    if isinstance(consensus_scores, list):
                        high_consensus = sum(1 for score in consensus_scores if score >= 5)
                        parsed['protein_length'] = len(consensus_scores)
                        parsed['residues_high_consensus_disorder'] = high_consensus
                        parsed['mean_consensus_score'] = sum(consensus_scores) / len(consensus_scores)
                
                # Conflict scores
                if 'conflict' in disorder:
                    conflict_scores = disorder['conflict']
                    if isinstance(conflict_scores, list):
                        parsed['mean_conflict_score'] = sum(conflict_scores) / len(conflict_scores)
            
        except Exception as e:
            logger.warning(f"Error parsing: {str(e)[:50]}")
            return None
        
        return parsed
    
    def recover_missing_proteins(self, missing_ids, sequences):
        """Query D2P2 for missing proteins using their sequences"""
        
        print("\n" + "="*70)
        print("RECOVERING MISSING PROTEINS FROM D2P2")
        print("="*70)
        print(f"\nAttempting to recover {len(sequences)} proteins by sequence...\n")
        
        recovered = {}
        
        for i, (protein_id, sequence) in enumerate(sequences.items(), 1):
            print(f"Progress: {i}/{len(sequences)} - {protein_id}", end='')
            
            # Query D2P2
            assignment_data = self.query_by_sequence(protein_id, sequence)
            
            if assignment_data:
                # Parse the data
                parsed = self.parse_d2p2_assignment(assignment_data)
                if parsed:
                    recovered[protein_id] = parsed
                    print(" ✓ RECOVERED")
                else:
                    recovered[protein_id] = None
                    print(" ✗ Parse failed")
            else:
                recovered[protein_id] = None
                print(" ✗ Not found")
            
            # Rate limiting
            time.sleep(2)
        
        print(f"\n✓ Successfully recovered: {sum(1 for v in recovered.values() if v is not None)}/{len(sequences)}")
        
        return recovered
    
    def update_summary(self, original_summary, recovered):
        """Update the original summary with recovered results"""
        
        df = pd.read_csv(original_summary, sep='\t')
        
        logger.info("\nUpdating summary table...")
        
        for protein_id, parsed_data in recovered.items():
            if parsed_data:
                # Find the row for this protein
                idx = df[df['Protein_ID'] == protein_id].index
                
                if len(idx) > 0:
                    # Update Found_in_D2P2
                    df.loc[idx, 'Found_in_D2P2'] = True
                    
                    # Update all disorder metrics
                    for key, value in parsed_data.items():
                        if key in df.columns:
                            df.loc[idx, key] = value
        
        # Save updated summary
        output_file = self.output_dir / 'd2p2_summary_updated.tsv'
        df.to_csv(output_file, sep='\t', index=False)
        
        logger.info(f"✓ Saved updated summary: {output_file}")
        
        return df
    
    def generate_report(self, original_df, updated_df, recovered):
        """Generate recovery report"""
        
        report_file = self.output_dir / 'd2p2_recovery_report.txt'
        
        with open(report_file, 'w') as f:
            f.write("="*70 + "\n")
            f.write("D2P2 RECOVERY REPORT\n")
            f.write("="*70 + "\n\n")
            
            original_found = original_df['Found_in_D2P2'].sum()
            updated_found = updated_df['Found_in_D2P2'].sum()
            
            f.write("ORIGINAL RESULTS\n")
            f.write("-"*70 + "\n")
            f.write(f"Total proteins:     {len(original_df)}\n")
            f.write(f"Found in D2P2:      {original_found}\n")
            f.write(f"Not found:          {len(original_df) - original_found}\n")
            f.write(f"Coverage:           {original_found/len(original_df)*100:.1f}%\n\n")
            
            f.write("RECOVERY RESULTS\n")
            f.write("-"*70 + "\n")
            f.write(f"Proteins attempted: {len(recovered)}\n")
            f.write(f"Successfully recovered: {sum(1 for v in recovered.values() if v is not None)}\n")
            f.write(f"Still not found:    {sum(1 for v in recovered.values() if v is None)}\n\n")
            
            f.write("FINAL RESULTS\n")
            f.write("-"*70 + "\n")
            f.write(f"Total found:        {updated_found}\n")
            f.write(f"Final coverage:     {updated_found/len(updated_df)*100:.1f}%\n\n")
            
            # List successfully recovered proteins
            recovered_list = [pid for pid, data in recovered.items() if data is not None]
            if recovered_list:
                f.write("SUCCESSFULLY RECOVERED PROTEINS\n")
                f.write("-"*70 + "\n")
                for pid in recovered_list:
                    f.write(f"  - {pid}\n")
                f.write("\n")
            
            # List still missing
            still_missing = [pid for pid, data in recovered.items() if data is None]
            if still_missing:
                f.write("STILL NOT FOUND (may need manual check)\n")
                f.write("-"*70 + "\n")
                for pid in still_missing:
                    f.write(f"  - {pid}\n")
                f.write("\n")
        
        logger.info(f"✓ Generated report: {report_file}")
        
        # Print summary
        print("\n" + "="*70)
        print("RECOVERY COMPLETE")
        print("="*70)
        print(f"Original coverage:  {original_found}/{len(original_df)} ({original_found/len(original_df)*100:.1f}%)")
        print(f"Recovered:          {sum(1 for v in recovered.values() if v is not None)}")
        print(f"Final coverage:     {updated_found}/{len(updated_df)} ({updated_found/len(updated_df)*100:.1f}%)")
        print(f"\nUpdated summary saved to: {self.output_dir}/d2p2_summary_updated.tsv")
        print("="*70 + "\n")


def check_server():
    """Stop before anything is written if the D2P2 server does not answer."""
    try:
        ok = requests.get('http://d2p2.pro/api/seqid?seqids=%5B%22P06454%22%5D', timeout=60).status_code == 200
    except requests.exceptions.RequestException:
        ok = False
    if not ok:
        raise SystemExit("The D2P2 server (d2p2.pro) did not answer. Nothing was written: an unanswered request\n"
                         "would otherwise be recorded as 'protein not in D2P2'. Try again later.")


def main():
    if len(sys.argv) < 4:
        print("="*70)
        print("D2P2 RECOVERY TOOL - Query Missing Proteins by Sequence")
        print("="*70)
        print()
        print("Usage:")
        print("  python3 07_recover_d2p2_missing.py <d2p2_summary.tsv> <fasta_file> <output_dir>")
        print()
        print("Example:")
        print("  python3 07_recover_d2p2_missing.py d2p2_results/d2p2_summary.tsv tnt_proteins.fasta d2p2_recovery/")
        print()
        print("This script:")
        print("  1. Identifies proteins not found in D2P2 by UniProt ID")
        print("  2. Extracts their sequences from your FASTA file")
        print("  3. Queries D2P2 using the protein sequence")
        print("  4. Updates the summary with recovered results")
        print()
        sys.exit(1)
    
    summary_file = sys.argv[1]
    fasta_file = sys.argv[2]
    output_dir = sys.argv[3]
    
    # Check files exist
    for filepath in [summary_file, fasta_file]:
        if not Path(filepath).exists():
            print(f"Error: File not found: {filepath}")
            sys.exit(1)
    
    check_server()

    # Initialize recovery
    recovery = D2P2Recovery(output_dir)
    
    # Load missing proteins
    missing_ids = recovery.load_missing_proteins(summary_file)
    
    if not missing_ids:
        print("✓ No missing proteins! All proteins were found in D2P2.")
        sys.exit(0)
    
    # Get sequences
    sequences = recovery.get_sequences(fasta_file, missing_ids)
    
    if not sequences:
        print("Error: Could not find sequences for any missing proteins")
        print("Check that FASTA file contains these protein IDs")
        sys.exit(1)
    
    # Recover missing proteins
    recovered = recovery.recover_missing_proteins(missing_ids, sequences)
    
    # Update summary
    original_df = pd.read_csv(summary_file, sep='\t')
    updated_df = recovery.update_summary(summary_file, recovered)
    
    # Generate report
    recovery.generate_report(original_df, updated_df, recovered)


if __name__ == "__main__":
    main()
