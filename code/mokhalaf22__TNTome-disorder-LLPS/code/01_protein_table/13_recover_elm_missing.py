#!/usr/bin/env python3
"""
ELM Recovery Script
Detects missing proteins from the ELM summary and fetches ONLY the missing ones,
appending the new data to your existing files.
"""

import os
import sys
import pandas as pd
import requests
import time
import io

def check_server(headers):
    """Stop at once if the ELM server does not answer, instead of waiting for every protein to time out."""
    try:
        requests.get('http://elm.eu.org/', headers=headers, timeout=30)
    except requests.exceptions.RequestException:
        raise SystemExit("The ELM server (elm.eu.org) did not answer. Nothing was written. Try again later.")


def main():
    input_csv = 'tnt_disorder_extremes.csv'
    output_dir = 'elm_results'
    summary_file = os.path.join(output_dir, 'elm_summary_counts.tsv')
    detailed_file = os.path.join(output_dir, 'elm_detailed_motifs.tsv')
    
    # 1. Load the targets
    df = pd.read_csv(input_csv)
    if 'Category' in df.columns:
        disordered_df = df[df['Category'] == 'Most_Disordered']
    else:
        sys.exit('tnt_disorder_extremes.csv has no Category column; run 05_extract_extremes.py again')

    id_col = 'Protein_ID' if 'Protein_ID' in disordered_df.columns else 'UniProt_ID'
    target_ids = set(disordered_df[id_col].tolist())
    
    # 2. Check what we already have
    if os.path.exists(summary_file):
        summary_df = pd.read_csv(summary_file, sep='\t')
        completed_ids = set(summary_df['UniProt_ID'].tolist())
    else:
        completed_ids = set()
        
    missing_ids = list(target_ids - completed_ids)
    
    if not missing_ids:
        print(f"All {len(target_ids)} proteins are already in the summary file. Nothing to recover.")
        sys.exit(0)
        
    print(f"Found {len(missing_ids)} missing protein(s): {missing_ids}")
    print("Attempting recovery with extended timeout (60s)...\n")
    
    all_motifs = []
    summary_data = []
    headers = {'User-Agent': 'Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7)'}
    
    check_server(headers)
    for uid in missing_ids:
        print(f"Querying ELM for {uid}...")
        url = f"http://elm.eu.org/start_search/{uid}.tsv"
        
        try:
            # INCREASED TIMEOUT TO 60 SECONDS
            response = requests.get(url, headers=headers, timeout=60)
            
            if response.status_code == 200:
                if response.text.startswith('<html'):
                    print("  ✗ ELM returned HTML instead of data.")
                    continue
                
                motif_df = pd.read_csv(io.StringIO(response.text), sep='\t', comment='#', on_bad_lines='skip')
                
                if not motif_df.empty:
                    motif_df.columns = [str(c).replace('"', '').strip() for c in motif_df.columns]
                    motif_df['UniProt_ID'] = uid
                    
                    elm_col = None
                    for col in motif_df.columns:
                        if 'ELM' in col.upper() and ('IDENT' in col.upper() or 'NAME' in col.upper()):
                            elm_col = col
                            break
                    
                    if elm_col:
                        all_motifs.append(motif_df)
                        lig_count = motif_df[elm_col].astype(str).str.startswith('LIG').sum()
                        mod_count = motif_df[elm_col].astype(str).str.startswith('MOD').sum()
                        trg_count = motif_df[elm_col].astype(str).str.startswith('TRG').sum()
                        doc_count = motif_df[elm_col].astype(str).str.startswith('DOC').sum()
                        
                        summary_data.append({
                            'UniProt_ID': uid,
                            'Total_Motifs': len(motif_df),
                            'Ligand_Binding (LIG)': lig_count,
                            'Modification (MOD)': mod_count,
                            'Targeting (TRG)': trg_count,
                            'Docking (DOC)': doc_count
                        })
                        print(f"  ✓ Success! Found {len(motif_df)} motifs.")
                    else:
                        print("  ⚠ Could not identify ELM column.")
                else:
                    print("  ⚠ No motifs found.")
            else:
                print(f"  ✗ HTTP Error {response.status_code}")
                
        except requests.exceptions.Timeout:
            print(f"  ✗ Still timing out after 60 seconds! This protein might be too large for the ELM API.")
        except Exception as e:
            print(f"  ✗ Error: {e}")

    # 3. Append the recovered data to the existing files
    if all_motifs:
        print("\nAppending recovered data to existing files...")
        
        # Append Detailed Motifs
        new_motifs_df = pd.concat(all_motifs, ignore_index=True)
        if os.path.exists(detailed_file):
            existing_motifs = pd.read_csv(detailed_file, sep='\t')
            combined_motifs = pd.concat([existing_motifs, new_motifs_df], ignore_index=True)
        else:
            combined_motifs = new_motifs_df
        combined_motifs.to_csv(detailed_file, sep='\t', index=False)
        
        # Append Summary Data
        new_summary_df = pd.DataFrame(summary_data)
        if os.path.exists(summary_file):
            existing_summary = pd.read_csv(summary_file, sep='\t')
            combined_summary = pd.concat([existing_summary, new_summary_df], ignore_index=True)
        else:
            combined_summary = new_summary_df
        combined_summary.to_csv(summary_file, sep='\t', index=False)
        
        print("✓ Recovery Complete! Your ELM tables are now fully updated.")
    else:
        print("\nNo new data was recovered. Q02952 might require manual downloading from the ELM website.")

if __name__ == "__main__":
    main()
