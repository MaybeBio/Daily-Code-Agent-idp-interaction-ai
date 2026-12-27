#!/usr/bin/env python3
"""
ELM (Eukaryotic Linear Motif) Automated Analyzer - Resilient Version
Handles rate limits (HTTP 429) and flexible TSV column formatting.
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
    
    if not os.path.exists(input_csv):
        print(f"Error: {input_csv} not found.")
        sys.exit(1)
        
    os.makedirs(output_dir, exist_ok=True)
    df = pd.read_csv(input_csv)
    
    if 'Category' in df.columns:
        disordered_df = df[df['Category'] == 'Most_Disordered']
    else:
        sys.exit('tnt_disorder_extremes.csv has no Category column; run 05_extract_extremes.py again')

    id_col = 'Protein_ID' if 'Protein_ID' in disordered_df.columns else 'UniProt_ID'
    target_ids = disordered_df[id_col].tolist()
    
    print(f"Found {len(target_ids)} highly disordered proteins.")
    print("Starting ELM SLiM/MoRF extraction (Running slowly to respect server limits)...\n")
    
    all_motifs = []
    summary_data = []
    
    headers = {'User-Agent': 'Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7)'}
    
    check_server(headers)
    for uid in target_ids:
        print(f"Querying ELM for {uid}...")
        url = f"http://elm.eu.org/start_search/{uid}.tsv"
        
        max_retries = 3
        for attempt in range(max_retries):
            try:
                response = requests.get(url, headers=headers, timeout=30)
                
                # Handle Rate Limiting (Too Many Requests)
                if response.status_code == 429:
                    print(f"  ⚠ Rate limited (429). Cooling down for 60 seconds... (Attempt {attempt+1}/{max_retries})")
                    time.sleep(60)
                    continue
                
                if response.status_code == 200:
                    if response.text.startswith('<html') or response.text.startswith('<!DOCTYPE'):
                        print("  ✗ ELM returned an HTML page instead of data. Skipping.")
                        break
                    
                    # Read TSV safely, skipping bad lines and comments
                    motif_df = pd.read_csv(
                        io.StringIO(response.text), 
                        sep='\t', 
                        comment='#', 
                        on_bad_lines='skip'
                    )
                    
                    if not motif_df.empty:
                        # Clean column headers (remove quotes and spaces)
                        motif_df.columns = [str(c).replace('"', '').strip() for c in motif_df.columns]
                        motif_df['UniProt_ID'] = uid
                        
                        # Dynamically find the identifier column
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
                            print(f"  ✓ Found {len(motif_df)} motifs (LIG: {lig_count}, MOD: {mod_count})")
                        else:
                            print(f"  ⚠ Could not identify ELM column. Columns found: {list(motif_df.columns)}")
                    else:
                        print(f"  ⚠ No motifs found for {uid}.")
                    
                    break # Success! Break out of the retry loop
                        
                elif response.status_code == 404:
                    print(f"  ✗ Protein not found in ELM database.")
                    break
                else:
                    print(f"  ✗ HTTP Error {response.status_code}")
                    break
                    
            except Exception as e:
                print(f"  ✗ Network error: {e}")
                if attempt == max_retries - 1:
                    break
                time.sleep(10)
        
        # Be a good internet citizen: wait 15 seconds between proteins
        print("  Waiting 15s to respect academic server limits...")
        time.sleep(15)

    print("\n" + "="*50)
    if all_motifs:
        final_motifs_df = pd.concat(all_motifs, ignore_index=True)
        detailed_out = os.path.join(output_dir, 'elm_detailed_motifs.tsv')
        final_motifs_df.to_csv(detailed_out, sep='\t', index=False)
        
        summary_df = pd.DataFrame(summary_data)
        summary_out = os.path.join(output_dir, 'elm_summary_counts.tsv')
        summary_df.to_csv(summary_out, sep='\t', index=False)
        
        print(f"ELM Analysis Complete!")
        print(f"1. Detailed motif list saved to: {detailed_out}")
        print(f"2. Summary counts saved to: {summary_out}")
    else:
        print("No motif data was retrieved.")
    print("="*50)

if __name__ == "__main__":
    main()
