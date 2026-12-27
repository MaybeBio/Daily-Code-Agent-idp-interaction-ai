#!/usr/bin/env python3
"""
Predicted LLPS drivers among the highly disordered proteins (pLLPS >= 0.60).

Run from inside 01_protein_table/:   python3 09_extract_drivers.py

Reads:   top_disordered_ids.txt   the highly disordered proteins (written by 04_filter_fasta_by_disorder.py)
         fuzdrop_drivers.csv      the FuzDrop run on the highly disordered set (written by 08_run_fuzdrop.py)
         ../external_data/fuzdrop_first188_2026-01/fuzdrop_pllps_results.csv and
         ../02_analyses/results/fuzdrop_remaining.csv
                                  the other stored FuzDrop runs. They supply the score of a highly disordered
                                  protein that has no row in fuzdrop_drivers.csv: five proteins entered the class
                                  when the consensus disorder score was computed as the mean of all six predictors
                                  (see 03_parse_ridao.py), after that run.
Writes:  fuzdrop_highly_disordered.csv   one row per highly disordered protein: score, driver call, status, source run
         driver_ids.txt                  accessions of the predicted drivers, the input of the STRING scripts
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

OTHER_RUNS = [('January 2026 run', Path('../external_data/fuzdrop_first188_2026-01/fuzdrop_pllps_results.csv')),
              ('revision run', Path('../02_analyses/results/fuzdrop_remaining.csv'))]


def main():
    parser = argparse.ArgumentParser(description="Predicted LLPS drivers among the highly disordered proteins.")
    parser.add_argument('--input', default='fuzdrop_drivers.csv', help='FuzDrop table of the highly disordered set')
    parser.add_argument('--ids', default='top_disordered_ids.txt', help='Accessions of the highly disordered proteins')
    parser.add_argument('--table', default='fuzdrop_highly_disordered.csv', help='Output table, one row per highly disordered protein')
    parser.add_argument('--output', default='driver_ids.txt', help='Output text file for STRING')
    args = parser.parse_args()

    for f in (args.input, args.ids):
        if not Path(f).exists():
            print(f"Error: Could not find {f}")
            sys.exit(1)

    ids = [l.strip() for l in open(args.ids) if l.strip()]
    df = pd.read_csv(args.input)
    if 'is_LLPS_driver' not in df.columns or 'UniProt_ID' not in df.columns:
        print("Error: CSV is missing required columns ('UniProt_ID' or 'is_LLPS_driver').")
        sys.exit(1)
    df = df[df.UniProt_ID.isin(ids)].drop_duplicates('UniProt_ID').copy()
    df['Source_run'] = 'final run (highly disordered set)'

    missing = [i for i in ids if i not in set(df.UniProt_ID)]
    added = []
    for acc in missing:
        for label, path in OTHER_RUNS:
            if not path.exists():
                continue
            o = pd.read_csv(path)
            o = o.rename(columns={o.columns[0]: 'UniProt_ID'})
            hit = o[(o.UniProt_ID == acc) & (o.Status == 'Success')]
            if len(hit):
                p = float(hit.pLLPS_Score.iloc[0])
                added.append(dict(UniProt_ID=acc, pLLPS_Score=p, is_LLPS_driver=p >= 0.60, Status='Success', Source_run=label))
                break
        else:
            added.append(dict(UniProt_ID=acc, pLLPS_Score=None, is_LLPS_driver=False, Status='No score in any stored run', Source_run='none'))
    if added:
        df = pd.concat([df, pd.DataFrame(added)], ignore_index=True)
    df.to_csv(args.table, index=False)
    print(f"{len(df)} highly disordered proteins; {len(added)} scores taken from the other stored runs: "
          f"{', '.join(a['UniProt_ID'] for a in added) if added else 'none'}")

    drivers_df = df[df['is_LLPS_driver'].astype(str).str.strip().str.lower() == 'true']
    driver_ids = sorted(drivers_df['UniProt_ID'].unique().tolist())
    if len(driver_ids) == 0:
        print("No proteins scored >= 0.60. No drivers found.")
        sys.exit(0)
    with open(args.output, 'w') as f:
        for uid in driver_ids:
            f.write(f"{uid}\n")
    print(f"✓ {len(driver_ids)} predicted drivers written to {args.output}; table: {args.table}")


if __name__ == "__main__":
    main()
