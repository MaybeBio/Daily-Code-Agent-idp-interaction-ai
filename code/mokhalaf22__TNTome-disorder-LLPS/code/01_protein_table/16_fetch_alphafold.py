#!/usr/bin/env python3
"""
AlphaFold Structure Downloader (API Version)
Reads the extremes CSV, queries the AlphaFold API for the correct URL,
and downloads their 3D structure (.pdb) files.
"""

import os
import sys
import pandas as pd
import requests
import time

def main():
    input_csv = 'tnt_disorder_extremes.csv'
    output_dir = 'alphafold_structures'
    
    if not os.path.exists(input_csv):
        print(f"Error: {input_csv} not found. Please run 05_extract_extremes.py first.")
        sys.exit(1)
        
    os.makedirs(output_dir, exist_ok=True)
    df = pd.read_csv(input_csv)
    
    # the most disordered proteins (PPIDR > 97%)
    if 'Category' in df.columns:
        disordered_df = df[df['Category'] == 'Most_Disordered']
    else:
        sys.exit('tnt_disorder_extremes.csv has no Category column; run 05_extract_extremes.py again')

    id_col = 'Protein_ID' if 'Protein_ID' in disordered_df.columns else 'UniProt_ID'
    target_ids = disordered_df[id_col].tolist()
    
    print(f"Found {len(target_ids)} highly disordered proteins. Starting download...\n")
    
    success_count = 0
    headers = {'User-Agent': 'Mozilla/5.0'} # Helps prevent connection resets
    
    for uid in target_ids:
        output_file = os.path.join(output_dir, f"{uid}_alphafold.pdb")
        if os.path.exists(output_file) and os.path.getsize(output_file) > 0:
            print(f"{uid}: model already stored, not downloaded again")
            success_count += 1
            continue
        print(f"Fetching {uid}...")
        
        # Step 1: Query the official API to get the correct download link
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uid}"
        
        try:
            api_response = requests.get(api_url, headers=headers, timeout=15)
            
            if api_response.status_code == 200:
                data = api_response.json()
                if data and len(data) > 0:
                    # Grab the PDB url from the API response
                    pdb_url = data[0].get('pdbUrl')
                    
                    if pdb_url:
                        # Step 2: Download the actual PDB file
                        pdb_response = requests.get(pdb_url, headers=headers, timeout=15)
                        if pdb_response.status_code == 200:
                            with open(output_file, 'w') as f:
                                f.write(pdb_response.text)
                            print(f"  ✓ Saved to {output_file}")
                            success_count += 1
                        else:
                            print(f"  ✗ Failed to download PDB (HTTP {pdb_response.status_code})")
                    else:
                        print("  ✗ API responded, but no PDB link was found.")
                else:
                    print("  ✗ No prediction found in the database.")
                    
            elif api_response.status_code == 404:
                print("  ✗ Not found in AlphaFold database (No 3D model exists).")
            else:
                print(f"  ✗ API request failed (HTTP {api_response.status_code})")
                
        except requests.exceptions.ConnectionError:
            print("  ✗ Connection error. Your internet may have briefly dropped.")
        except Exception as e:
            print(f"  ✗ Unexpected error: {e}")
            
        # Politeness delay to avoid overwhelming the EBI servers
        time.sleep(1.5)

    print("\n" + "="*50)
    print(f"Download Complete! Successfully retrieved {success_count}/{len(target_ids)} structures.")
    print(f"Files are saved in the '{output_dir}/' folder.")
    print("="*50)

if __name__ == "__main__":
    main()
