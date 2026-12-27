#!/usr/bin/env python3
"""Annotated list of the proteins at the two ends of the disorder range (Table 4 of the paper).

Adds to tnt_disorder_extremes.csv (05_extract_extremes.py) the gene and protein names, the CH-CDF distances, the
FuzDrop score of the highly disordered proteins, the ELM motif counts of the most disordered proteins and the first
sentence of the UniProt function annotation.

Run from inside 01_protein_table/:   python3 14b_annotate_extremes.py
Reads:   tnt_disorder_extremes.csv, tables_results/master_integration_table.tsv, elm_results/elm_summary_counts.tsv,
         ../external_data/uniprot_annotations_2026-01/tnt_proteome_complete_analysis.tsv
Writes:  extremes_annotated.csv
"""
import re
import pandas as pd

ext = pd.read_csv('tnt_disorder_extremes.csv')[['Protein_ID', 'Category']].rename(columns={'Protein_ID': 'UniProt_ID'})
master = pd.read_csv('tables_results/master_integration_table.tsv', sep='\t', low_memory=False)
elm = pd.read_csv('elm_results/elm_summary_counts.tsv', sep='\t').rename(columns={
    'Total_Motifs': 'Total_ELM_Motifs', 'Ligand_Binding (LIG)': 'LIG_Motifs', 'Modification (MOD)': 'MOD_Motifs',
    'Targeting (TRG)': 'TRG_Motifs', 'Docking (DOC)': 'DOC_Motifs'})
uni = pd.read_csv('../external_data/uniprot_annotations_2026-01/tnt_proteome_complete_analysis.tsv', sep='\t', low_memory=False)


def first_sentence(text):
    if not isinstance(text, str):
        return ''
    text = re.sub(r'^FUNCTION:\s*', '', text.strip())
    m = re.search(r'\.(?=\s+[A-Z(])', text)
    return (text[:m.end()] if m else text).strip()


function = dict(zip(uni['From'], uni['Function [CC]'].map(first_sentence)))
t = ext.merge(master[['UniProt_ID', 'Gene_Name_Primary', 'Protein_Name', 'Percent_Disordered', 'Mean_Disorder_MDP', 'dCH', 'dCDF',
                      'Disorder_Classification', 'pLLPS_Score']], on='UniProt_ID', how='left', validate='one_to_one')
t = t.rename(columns={'Gene_Name_Primary': 'Gene_Name', 'pLLPS_Score': 'pLLPS'})
t['Protein_Name'] = t.Protein_Name.map(lambda s: re.split(r' \(| \[', s)[0] if isinstance(s, str) else s)   # recommended name only
t = t.merge(elm[['UniProt_ID', 'Total_ELM_Motifs', 'LIG_Motifs', 'MOD_Motifs', 'TRG_Motifs', 'DOC_Motifs']], on='UniProt_ID', how='left')
t['Function'] = t.UniProt_ID.map(function)

dis = t[t.Category == 'Most_Disordered'].sort_values(['Percent_Disordered', 'Mean_Disorder_MDP'], ascending=False)
ordd = t[t.Category == 'Most_Ordered'].sort_values(['Percent_Disordered', 'Mean_Disorder_MDP'], ascending=True)
assert dis.Total_ELM_Motifs.notna().all(), 'ELM results are missing for: ' + ', '.join(dis[dis.Total_ELM_Motifs.isna()].UniProt_ID)
out = pd.concat([dis, ordd], ignore_index=True)
out.insert(0, 'Rank', range(1, len(out) + 1))
out = out[['Rank', 'UniProt_ID', 'Gene_Name', 'Protein_Name', 'Percent_Disordered', 'Mean_Disorder_MDP', 'dCH', 'dCDF', 'Disorder_Classification',
           'pLLPS', 'Total_ELM_Motifs', 'LIG_Motifs', 'MOD_Motifs', 'TRG_Motifs', 'DOC_Motifs', 'Category', 'Function']]
out.to_csv('extremes_annotated.csv', index=False)
print(f'wrote extremes_annotated.csv: {len(dis)} most disordered and {len(ordd)} most ordered proteins')
