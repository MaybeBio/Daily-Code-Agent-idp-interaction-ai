#!/usr/bin/env python3
"""One row per TNTome protein with every score used in the paper, plus the fields needed for the
stratified analyses (sheet S1_TNTome_proteins of Supplementary Data 1).

The column pLLPS_source names the FuzDrop run a score comes from: "final run (highly disordered set)", the run on
the highly disordered proteins; "January 2026 run"; and "revision run", the run of December 2026 on the proteins
that had no score (the sequence file written by 03_make_server_inputs.py). Run this script again after that run.
Output: results/S1_protein_table.tsv
"""
import re, glob, os
import numpy as np, pandas as pd
from common import PART1, EXTERNAL, RES, classify, consensus, master, uniprot_primary, need

need(PART1 / 'ridao_manual' / 'MDP_MODE', 'Per-residue RIDAO output of the TNTome')

m = master()
src = pd.read_excel(PART1 / 'elife99172supp1v1.xlsx')
src = src.rename(columns={'Nb >0': 'N_preps_detected', 'Gene Ontology (cellular component)': 'GO_CC_src',
                          'Gene Ontology (biological process)': 'GO_BP_src',
                          'Gene Ontology (molecular function)': 'GO_MF_src'})
t = m[['UniProt_ID', 'Gene_Name_Primary', 'Protein_Name', 'Seq_Length', 'Mean_iBAQ', 'Log10_iBAQ',
       'Percent_Disordered', 'Disorder_Classification', 'Mean_Disorder_MDP', 'N_IDRs', 'Longest_IDR_Length',
       'dCDF', 'dCH', 'CH_CDF_Quadrant', 'D2P2_Disorder_Pct', 'pLLPS_Score', 'is_LLPS_driver',
       'STRING_Degree', 'STRING_Is_Hub', 'Is_Membrane', 'Is_Nuclear', 'Is_Cytoskeletal', 'Is_Exosome',
       'Is_Ribosomal', 'Is_Mitochondrial']].copy()
t = t.rename(columns={'Percent_Disordered': 'PPIDR_MDP', 'Gene_Name_Primary': 'Gene', 'Seq_Length': 'Length'})
t = t.merge(src[['Entry', 'N_preps_detected', 'GO_CC_src', 'GO_BP_src', 'GO_MF_src']].drop_duplicates('Entry'),
            left_on='UniProt_ID', right_on='Entry', how='left').drop(columns='Entry')
t['iBAQ_percentile'] = t.Mean_iBAQ.rank(pct=True) * 100

# ---- per-predictor PPIDR from the RIDAO per-residue files -------------------
cols = ['VLXT', 'VSL2B', 'VL3', 'IUPred_S', 'IUPred_L', 'PONDR_FIT', 'MDP']
idx = [2, 3, 4, 5, 6, 7, 9]
rows = {}
for f in glob.glob(str(PART1 / 'ridao_manual' / 'MDP_MODE' / '*.dat')):
    acc = os.path.basename(f)[:-4].split('-')[-1]
    try:
        a = np.loadtxt(f, comments='#', usecols=idx, ndmin=2)
    except Exception:
        continue
    if a.size == 0:
        continue
    rows[acc] = dict(zip([f'PPIDR_{c}' for c in cols], (a >= 0.5).mean(axis=0) * 100))
    rows[acc]['PPIDR_server_MDP_column'] = rows[acc]['PPIDR_MDP']     # the server's own consensus column, for comparison only
    rows[acc]['Server_MDP_is_six_predictor_mean'] = bool(np.abs(a[:, 6] - consensus(a[:, :6])).max() < 6e-4)
pp = pd.DataFrame.from_dict(rows, orient='index')
t = t.merge(pp.drop(columns='PPIDR_MDP'), left_on='UniProt_ID', right_index=True, how='left')

# ---- FuzDrop: final run + the 152 older scores (same server, Jan 2026) --------
old = pd.read_csv(EXTERNAL / 'fuzdrop_first188_2026-01' / 'fuzdrop_pllps_results.csv')
old = old.rename(columns={old.columns[0]: 'UniProt_ID'})
sc = [c for c in old.columns if 'pllps' in c.lower() or 'score' in c.lower()][0]
old['p_old'] = pd.to_numeric(old[sc], errors='coerce')
t = t.merge(old[['UniProt_ID', 'p_old']].drop_duplicates('UniProt_ID'), on='UniProt_ID', how='left')
_fin = pd.read_csv(PART1 / 'fuzdrop_drivers.csv')
_fin = set(_fin[(_fin.Status == 'Success') & _fin.pLLPS_Score.notna()].UniProt_ID)
t['pLLPS_source'] = np.where(t.UniProt_ID.isin(_fin) & t.pLLPS_Score.notna(), 'final run (highly disordered set)',
                             np.where(t.p_old.notna(), 'January 2026 run', 'not scored'))
t['pLLPS'] = t.pLLPS_Score.fillna(t.p_old)
new = RES / 'fuzdrop_remaining.csv'
if new.exists():
    nw = pd.read_csv(new)
    nw['p_new'] = pd.to_numeric(nw.pLLPS_Score, errors='coerce')
    t = t.merge(nw[['UniProt_ID', 'p_new']].dropna().drop_duplicates('UniProt_ID'), on='UniProt_ID', how='left')
    t.loc[(t.pLLPS_source == 'not scored') & t.p_new.notna(), 'pLLPS_source'] = 'revision run'
    t['pLLPS'] = t.pLLPS.fillna(t.p_new)
    t = t.drop(columns='p_new')
t['LLPS_driver'] = np.where(t.pLLPS.isna(), None, t.pLLPS >= 0.60)
t = t.drop(columns=['pLLPS_Score', 'is_LLPS_driver', 'p_old'])

# ---- localization from the source GO cellular-component text ------------------
cc = t.GO_CC_src.fillna('').str.lower()
has = lambda pat: cc.str.contains(pat, regex=True)
t['loc_nucleus_any'] = has(r'nucle(?:us|ar|ol|oplasm)|chromatin|chromosome|spliceosom')
t['loc_cytoplasm_any'] = has(r'cytoplasm|cytosol')
t['loc_membrane_any'] = has(r'plasma membrane|cell surface|membrane raft|focal adhesion|cell junction|integral component of membrane|^membrane|; membrane')
t['loc_cytoskeleton_any'] = has(r'cytoskelet|actin|microtubule|filament|stress fiber|lamellipod|filopod')
t['loc_mitochondrion_any'] = has(r'mitochondri')
t['loc_er_golgi_any'] = has(r'endoplasmic reticulum|golgi')
t['loc_ribosome_any'] = has(r'ribosom')
t['loc_exosome_any'] = has(r'extracellular exosome|extracellular vesicle')


def primary(r):
    """One exclusive label per protein, by a fixed priority, for stratified tables."""
    if r.GO_CC_src is None or (isinstance(r.GO_CC_src, float)):
        return 'No annotation'
    if r.loc_ribosome_any:
        return 'Ribosome'
    if r.loc_mitochondrion_any:
        return 'Mitochondrion'
    if r.loc_nucleus_any and not r.loc_cytoplasm_any and not r.loc_membrane_any:
        return 'Nucleus only'
    if r.loc_cytoskeleton_any:
        return 'Cytoskeleton'
    if r.loc_membrane_any:
        return 'Plasma membrane / adhesion'
    if r.loc_er_golgi_any:
        return 'ER / Golgi'
    if r.loc_nucleus_any and r.loc_cytoplasm_any:
        return 'Nucleus and cytoplasm'
    if r.loc_cytoplasm_any:
        return 'Cytoplasm'
    return 'Other'


t['Localization_GO_keyword'] = t.apply(primary, axis=1)

# UniProt curated subcellular location (downloaded January 2026): the "known location" used for stratification
o = pd.read_csv(EXTERNAL / 'uniprot_annotations_2026-01' / 'tnt_proteome_complete_analysis.tsv', sep='\t', low_memory=False)
key = 'protein_id' if o.protein_id.isin(t.UniProt_ID).mean() > 0.5 else 'From'
o = o[[key, 'Subcellular location [CC]']].drop_duplicates(key)
o['UniProt_subcellular_location'] = (o['Subcellular location [CC]'].astype(str).str.replace('SUBCELLULAR LOCATION: ', '', regex=False)
                                     .str.replace(r'\s*\{[^}]*\}', '', regex=True).replace('nan', np.nan))
t = t.merge(o[[key, 'UniProt_subcellular_location']], left_on='UniProt_ID', right_on=key, how='left')
if key != 'UniProt_ID':
    t = t.drop(columns=key)

# the rule itself is in common.py (uniprot_primary), shared with the control (20_location_role_table.py)
t['Localization_primary'] = t.UniProt_subcellular_location.map(uniprot_primary)

# ---- TNT versus extracellular-vesicle fraction (source paper, Supp. files 5-6) ----
name2acc = dict(zip(src['Majority protein IDs.1'].astype(str), src['Entry']))
x5 = pd.read_excel(EXTERNAL / 'elife_99172_supp_files' / 'elife-99172-supp5-v1.xlsx', sheet_name=None)
x6 = pd.read_excel(EXTERNAL / 'elife_99172_supp_files' / 'elife-99172-supp6-v1.xlsx', sheet_name=None)
frac = {}
for sh, lab in [('TOT EVP>TNT', 'Vesicles > TNT'), ('TOT TNT=EVP', 'TNT = vesicles'), ('TOT TNT>EVP', 'TNT > vesicles')]:
    for a in x6[sh].iloc[:, 0].astype(str).str.split(';').str[0].str.strip():
        frac[a] = lab
for v in x5['total'].iloc[:, 0]:
    a = name2acc.get(str(v).strip())
    if a:
        frac[a] = 'TNT only'
t['Vesicle_comparison'] = t.UniProt_ID.map(frac).fillna('Not in comparison')
cons = set(name2acc.get(str(v).strip()) for v in x5['constitutive'].iloc[:, 0])
t['TNT_only_constitutive'] = t.UniProt_ID.isin(cons)
sub = {}
for sh in ['TNT>EVP', 'TNT=EVP', 'EVP>TNT']:
    for a in x6[sh].iloc[:, 0].astype(str).str.split(';').str[0].str.strip():
        sub[a] = True
t['Vesicle_comparison_filtered_list'] = t.UniProt_ID.isin(sub)

# ---- U2OS whole-cell abundance and expression ---------------------------------
bk = RES / 'beck2011_copies_per_cell.tsv'
if bk.exists():
    b = pd.read_csv(bk, sep='\t')
    t = t.merge(b[['acc', 'copies_per_cell']].rename(columns={'copies_per_cell': 'U2OS_copies_per_cell_Beck2011'}),
                left_on='UniProt_ID', right_on='acc', how='left').drop(columns='acc')
u = pd.read_csv(EXTERNAL / 'hpa_cell_line_rna' / 'rna_celline_U2OS_only.tsv', sep='\t')
t['U2OS_RNA_nTPM_HPA'] = t.Gene.map(dict(zip(u['Gene name'], u['nTPM'])))
t['Gene'] = t.Gene.str.rstrip(';')   # P69905: the gene field reads 'HBA1;'; the name is cleaned after the RNA lookup, so that no value changes

# ---- ELM (the most disordered proteins) -------------------------------------------------------
e = pd.read_csv(PART1 / 'elm_results' / 'elm_detailed_motifs.tsv', sep='\t')
t['ELM_motif_matches'] = t.UniProt_ID.map(e.groupby('UniProt_ID').size())

ann = pd.read_csv(PART1 / 'results' / 'uniprot' / 'annotations.tsv', sep='\t')
ann['unrev'] = [str(n).startswith(str(a) + '_') for a, n in zip(ann['Entry'], ann['Entry Name'])]   # TrEMBL entry names repeat the accession
t['Is_TrEMBL_entry'] = t.UniProt_ID.map(dict(zip(ann['From'], ann['unrev']))).fillna(False).astype(bool)
first = ['UniProt_ID', 'Gene', 'Protein_Name', 'Length', 'PPIDR_MDP', 'Disorder_Classification', 'pLLPS', 'LLPS_driver',
         'pLLPS_source', 'dCDF', 'dCH', 'CH_CDF_Quadrant', 'Localization_primary']
t = t[first + [c for c in t.columns if c not in first]]
t.to_csv(RES / 'S1_protein_table.tsv', sep='\t', index=False)
print('rows', len(t), '| columns', t.shape[1])
print('per-predictor PPIDR available for', int(t.PPIDR_VSL2B.notna().sum()))
print('pLLPS by source:', t.pLLPS_source.value_counts().to_dict())
print('localization:', t.Localization_primary.value_counts().to_dict())
print('vesicle comparison:', t.Vesicle_comparison.value_counts().to_dict(), '| constitutive TNT-only', int(t.TNT_only_constitutive.sum()))
print('UniProt location text for', int(t.UniProt_subcellular_location.notna().sum()) if 'UniProt_subcellular_location' in t else 'n/a')
print('checks: class counts', t.Disorder_Classification.value_counts().to_dict(), '| drivers', int((t.LLPS_driver == True).sum()))
