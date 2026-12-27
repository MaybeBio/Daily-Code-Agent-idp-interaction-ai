#!/usr/bin/env python3
"""
AlphaFold Structure Downloader (Ordered Proteins)
Reads the extremes CSV, extracts the highly ORDERED proteins,
and downloads their 3D structure (.pdb) files.
"""

import os
import sys
import pandas as pd
import requests
import time

def main():
    input_csv = 'tnt_disorder_extremes.csv'
    output_dir = 'alphafold_ordered'
    
    if not os.path.exists(input_csv):
        print(f"Error: {input_csv} not found.")
        sys.exit(1)
        
    os.makedirs(output_dir, exist_ok=True)
    df = pd.read_csv(input_csv)
    
    # the most ordered proteins (PPIDR < 0.5%)
    if 'Category' in df.columns:
        ordered_df = df[df['Category'] == 'Most_Ordered']
    else:
        sys.exit('tnt_disorder_extremes.csv has no Category column; run 05_extract_extremes.py again')

    id_col = 'Protein_ID' if 'Protein_ID' in ordered_df.columns else 'UniProt_ID'
    target_ids = ordered_df[id_col].tolist()
    
    print(f"Found {len(target_ids)} highly ordered proteins. Starting download...\n")
    
    success_count = 0
    headers = {'User-Agent': 'Mozilla/5.0'}
    
    for uid in target_ids:
        output_file = os.path.join(output_dir, f"{uid}_ordered_alphafold.pdb")
        if os.path.exists(output_file) and os.path.getsize(output_file) > 0:
            print(f"{uid}: model already stored, not downloaded again")
            success_count += 1
            continue
        print(f"Fetching {uid}...")
        
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uid}"
        
        try:
            api_response = requests.get(api_url, headers=headers, timeout=15)
            
            if api_response.status_code == 200:
                data = api_response.json()
                if data and len(data) > 0:
                    pdb_url = data[0].get('pdbUrl')
                    
                    if pdb_url:
                        pdb_response = requests.get(pdb_url, headers=headers, timeout=15)
                        if pdb_response.status_code == 200:
                            with open(output_file, 'w') as f:
                                f.write(pdb_response.text)
                            print(f"  ✓ Saved to {output_file}")
                            success_count += 1
                        else:
                            print(f"  ✗ Failed to download PDB")
                    else:
                        print("  ✗ No PDB link found.")
                else:
                    print("  ✗ No prediction found.")
            elif api_response.status_code == 404:
                print("  ✗ Not found in AlphaFold database.")
            else:
                print(f"  ✗ API request failed (HTTP {api_response.status_code})")
                
        except Exception as e:
            print(f"  ✗ Error: {e}")
            
        time.sleep(1.5)

    print("\n" + "="*50)
    print(f"Download Complete! Successfully retrieved {success_count}/{len(target_ids)} structures.")
    print(f"Files are saved in the '{output_dir}/' folder.")
    print("="*50)

if __name__ == "__main__":
    main()
