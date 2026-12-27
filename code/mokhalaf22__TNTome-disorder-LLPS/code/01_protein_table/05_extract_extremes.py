#!/usr/bin/env python3
"""List the proteins at the two ends of the disorder range of the TNTome (Table 4 of the paper).

  most disordered: every protein with more than 97% of its residues predicted to be disordered (16 proteins)
  most ordered:    every protein with less than 0.5% of its residues predicted to be disordered (17 proteins)

The two lists are defined by a threshold and not by a fixed number of proteins, so that no choice has to be made
between proteins with the same value (nine proteins have no residue predicted to be disordered).

Run from inside 01_protein_table/:   python3 05_extract_extremes.py
Reads:   ridao_summary.tsv (written by 03_parse_ridao.py)
Writes:  tnt_disorder_extremes.csv
"""
import pandas as pd

MOST_DISORDERED_ABOVE = 97.0   # percent of disordered residues
MOST_ORDERED_BELOW = 0.5

df = pd.read_csv('ridao_summary.tsv', sep='\t')
df_sorted = df.sort_values(by=['Percent_Disordered', 'Mean_Disorder_MDP'], ascending=False)

top = df_sorted[df_sorted['Percent_Disordered'] > MOST_DISORDERED_ABOVE].copy()
top['Category'] = 'Most_Disordered'

bottom = df_sorted[df_sorted['Percent_Disordered'] < MOST_ORDERED_BELOW].copy()
bottom['Category'] = 'Most_Ordered'

extremes_df = pd.concat([top, bottom])
extremes_df.to_csv('tnt_disorder_extremes.csv', index=False)
print(f"✓ Saved the {len(top)} most disordered (PPIDR > {MOST_DISORDERED_ABOVE}%) and the {len(bottom)} most ordered "
      f"(PPIDR < {MOST_ORDERED_BELOW}%) proteins to tnt_disorder_extremes.csv")
