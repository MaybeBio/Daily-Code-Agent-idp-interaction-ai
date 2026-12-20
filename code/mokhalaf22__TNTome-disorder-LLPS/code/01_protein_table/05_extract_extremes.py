#!/usr/bin/env python3
"""List the 15 most disordered and the 15 most ordered TNTome proteins by percent of disordered residues.

Run from inside 01_protein_table/:   python3 05_extract_extremes.py
Reads:   ridao_summary.tsv (written by 03_parse_ridao.py)
Writes:  tnt_15_extremes.csv
"""
import pandas as pd

# Load your RIDAO summary
df = pd.read_csv('ridao_summary.tsv', sep='\t')

# Sort by Percent_Disordered
df_sorted = df.sort_values(by='Percent_Disordered', ascending=False)

# Get Top 15 (Highly Disordered) and Bottom 15 (Highly Ordered)
top_15 = df_sorted.head(15).copy()
top_15['Category'] = 'Top_15_Disordered'

bottom_15 = df_sorted.tail(15).copy()
bottom_15['Category'] = 'Top_15_Ordered'

# Combine and save
extremes_df = pd.concat([top_15, bottom_15])
extremes_df.to_csv('tnt_15_extremes.csv', index=False)
print("✓ Saved top 15 and bottom 15 to tnt_15_extremes.csv")
