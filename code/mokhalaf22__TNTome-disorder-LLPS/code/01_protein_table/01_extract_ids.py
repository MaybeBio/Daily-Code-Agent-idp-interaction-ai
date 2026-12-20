"""Extract the UniProt accessions of the TNTome from eLife supplementary file 1.

Run from inside 01_protein_table/:   python3 01_extract_ids.py
Reads:   elife99172supp1v1.xlsx (supplementary file 1 of Notario Manzano et al., eLife 2024;13:RP99172)
Writes:  protein_ids.txt (one accession per line), protein_summary.csv
"""
import pandas as pd
import re

# Load the Excel file
print("Loading Excel file...")
df = pd.read_excel('elife99172supp1v1.xlsx', sheet_name=0)

print(f"Found {len(df)} proteins in the dataset")

# Method 1: Use the 'Entry' column (cleanest)
if 'Entry' in df.columns:
    protein_ids = df['Entry'].dropna().astype(str).unique().tolist()
    print(f"\n✓ Extracted {len(protein_ids)} unique IDs from 'Entry' column")
else:
    # Method 2: Parse 'Majority protein IDs' column
    print("\nParsing 'Majority protein IDs' column...")
    protein_ids = []
    
    for entry in df['Majority protein IDs'].dropna():
        # Handle format: sp|P04406|G3P_HUMAN or multiple IDs separated by ;
        entry = str(entry)
        for part in entry.split(';'):
            part = part.strip()
            if '|' in part:
                # Extract UniProt ID from sp|P04406|G3P_HUMAN format
                uniprot_id = part.split('|')[1]
                protein_ids.append(uniprot_id)
            else:
                protein_ids.append(part)
    
    # Remove duplicates
    protein_ids = list(set(protein_ids))
    protein_ids.sort()
    print(f"✓ Extracted {len(protein_ids)} unique protein IDs")

# Show first 10 IDs
print("\nFirst 10 UniProt IDs:")
for i, pid in enumerate(protein_ids[:10], 1):
    print(f"  {i}. {pid}")

# Save to file
output_file = 'protein_ids.txt'
with open(output_file, 'w') as f:
    for pid in protein_ids:
        f.write(f"{pid}\n")

print(f"\n✓ Saved {len(protein_ids)} IDs to: {output_file}")

# Also save with additional info for reference
print("\nCreating summary file...")
summary_df = df[['Entry', 'Protein names', 'Mean iBAC']].copy()
summary_df = summary_df.rename(columns={'Entry': 'UniProt_ID', 'Mean iBAC': 'Mean_iBAQ'})
summary_df.to_csv('protein_summary.csv', index=False)
print("✓ Saved protein summary to: protein_summary.csv")

print("\n" + "="*60)
print("EXTRACTION COMPLETE!")
print("="*60)
print(f"Total proteins: {len(protein_ids)}")
print(f"\nFiles created:")
print(f"  1. protein_ids.txt        - List of UniProt IDs (one per line)")
print(f"  2. protein_summary.csv    - Full summary with names and iBAQ values")
print("="*60)
