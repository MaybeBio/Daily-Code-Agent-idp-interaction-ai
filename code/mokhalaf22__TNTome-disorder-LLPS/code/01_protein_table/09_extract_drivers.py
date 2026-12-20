#!/usr/bin/env python3
"""
FuzDrop Driver Extractor
Automatically filters the FuzDrop CSV results and extracts the UniProt IDs
of proteins classified as True LLPS drivers (score >= 0.60).
"""

import pandas as pd
import argparse
from pathlib import Path
import sys

def main():
    parser = argparse.ArgumentParser(description="Extract true LLPS driver IDs from FuzDrop results.")
    parser.add_argument('--input', default='fuzdrop_drivers.csv', help='Input FuzDrop CSV file')
    parser.add_argument('--output', default='driver_ids.txt', help='Output text file for STRING')
    args = parser.parse_args()

    input_file = Path(args.input)
    if not input_file.exists():
        print(f"Error: Could not find {args.input}")
        sys.exit(1)

    print(f"Reading {args.input}...")
    
    # Read the CSV
    df = pd.read_csv(input_file)
    
    # Ensure the column exists
    if 'is_LLPS_driver' not in df.columns or 'UniProt_ID' not in df.columns:
        print("Error: CSV is missing required columns ('UniProt_ID' or 'is_LLPS_driver').")
        sys.exit(1)

    # Filter for True drivers (handles both boolean True and string "True")
    drivers_df = df[df['is_LLPS_driver'].astype(str).str.strip().str.lower() == 'true']
    
    # Extract the IDs and remove duplicates just in case
    driver_ids = drivers_df['UniProt_ID'].unique().tolist()
    
    if len(driver_ids) == 0:
        print("No proteins scored >= 0.60. No drivers found.")
        sys.exit(0)

    # Save to text file
    with open(args.output, 'w') as f:
        for uid in sorted(driver_ids):
            f.write(f"{uid}\n")
            
    print(f"✓ Successfully extracted {len(driver_ids)} droplet drivers!")
    print(f"✓ Saved IDs to: {args.output}")
    print(f"\nNext step: python3 10_run_string_analysis.py {args.output} string_results/")

if __name__ == "__main__":
    main()
