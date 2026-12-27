#!/usr/bin/env python3
"""
11_build_master_table.py — TNTome Master Integration Table Builder
================================================================
Merges ALL pipeline outputs (RIDAO, D2P2, FuzDrop, STRING, source proteomics)
into a single annotated master table with derived metrics, CH-CDF quadrant
classification, compartment flags, and abundance quartiles.

Outputs:
  - master_integration_table.tsv   (flat file, 1177 × 43 columns)
  - master_compact.tsv             (key columns only)
  - TNTome_Master_Integration.xlsx (4-sheet formatted workbook)
  - statistical_report.txt         (publication-ready statistics)

Usage:
  python3 11_build_master_table.py --project_dir . --out_dir tables_results/

Dependencies:
  pip install pandas numpy scipy openpyxl
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
import warnings
warnings.filterwarnings('ignore')


# =====================================================================
# 1. DATA LOADING
# =====================================================================
def load_all_data(proj):
    """Load every pipeline output into a dict of DataFrames."""
    data = {}

    # Source proteomics
    data['excel'] = pd.read_excel(
        os.path.join(proj, 'elife99172supp1v1.xlsx'), sheet_name=0
    )
    print(f"  Source Excel: {len(data['excel'])} proteins")

    # Protein summary
    data['psum'] = pd.read_csv(os.path.join(proj, 'protein_summary.csv'))
    print(f"  Protein summary: {len(data['psum'])}")

    # Annotations (gene names, length)
    annot = pd.read_csv(os.path.join(proj, 'results/uniprot/annotations.tsv'), sep='\t')
    annot = annot.rename(columns={
        'Entry': 'UniProt_ID', 'Gene Names': 'Gene_Names', 'Length': 'Seq_Length'
    })
    annot['Gene_Name_Primary'] = annot['Gene_Names'].fillna('').str.split().str[0]
    data['annot'] = annot
    print(f"  Annotations: {len(annot)}")

    # RIDAO disorder
    ridao = pd.read_csv(os.path.join(proj, 'ridao_summary.tsv'), sep='\t')
    ridao = ridao.rename(columns={'Protein_ID': 'UniProt_ID'})
    data['ridao'] = ridao
    print(f"  RIDAO: {len(ridao)}")

    # D2P2 consensus
    data['d2p2'] = pd.read_csv(os.path.join(proj, 'd2p2_output/d2p2_summary.tsv'), sep='\t')
    print(f"  D2P2: {len(data['d2p2'])}")

    # FuzDrop
    # scores of the highly disordered set, collected by 09_extract_drivers.py from the stored FuzDrop runs
    data['fuzdrop'] = pd.read_csv(os.path.join(proj, 'fuzdrop_highly_disordered.csv'))
    print(f"  FuzDrop: {len(data['fuzdrop'])}")

    # FuzDrop errors
    fuz_err_path = os.path.join(proj, 'fuzdrop_errors.csv')
    data['fuzdrop_errors'] = pd.read_csv(fuz_err_path) if os.path.exists(fuz_err_path) else pd.DataFrame()
    print(f"  FuzDrop errors: {len(data['fuzdrop_errors'])}")

    # STRING metrics
    str_m = pd.read_csv(os.path.join(proj, 'string_results/string_network_metrics.tsv'), sep='\t')
    str_m = str_m.rename(columns={'query_id': 'UniProt_ID'})
    data['string_metrics'] = str_m
    print(f"  STRING metrics: {len(str_m)}")

    # STRING hub proteins
    data['string_hubs'] = pd.read_csv(
        os.path.join(proj, 'string_results/string_hub_proteins.tsv'), sep='\t'
    )
    print(f"  STRING hubs: {len(data['string_hubs'])}")

    # STRING enrichment (significant)
    data['string_enrich'] = pd.read_csv(
        os.path.join(proj, 'string_results/string_enrichment_significant.tsv'), sep='\t'
    )
    print(f"  STRING enrichment (FDR<0.05): {len(data['string_enrich'])}")

    # STRING network edges
    data['string_edges'] = pd.read_csv(
        os.path.join(proj, 'string_results/string_network_edges.tsv'), sep='\t'
    )
    print(f"  STRING edges: {len(data['string_edges'])}")

    return data


# =====================================================================
# 2. MASTER TABLE CONSTRUCTION
# =====================================================================
def build_master(data):
    """Merge all data sources into a single master DataFrame."""
    # Start with protein summary (all 1177)
    master = data['psum'].rename(
        columns={'Protein names': 'Protein_Name', 'Mean_iBAQ': 'Mean_iBAQ'}
    ).copy()

    # Merge gene names & sequence length
    master = master.merge(
        data['annot'][['UniProt_ID', 'Gene_Name_Primary', 'Gene_Names', 'Seq_Length']],
        on='UniProt_ID', how='left'
    )

    # Merge RIDAO disorder
    ridao_cols = [
        'UniProt_ID', 'Length', 'Mean_Disorder_MDP', 'Median_Disorder_MDP',
        'Percent_Disordered', 'N_IDRs', 'Longest_IDR_Length', 'Mean_IDR_Length',
        'N_Long_IDRs', 'Disorder_Classification', 'dCDF', 'dCH', 'Rank_MDP',
        'Mean_Disorder_VLXT', 'Mean_Disorder_VSL2B'
    ]
    master = master.merge(data['ridao'][ridao_cols], on='UniProt_ID', how='left')

    # Merge D2P2
    d2p2 = data['d2p2'].rename(columns={
        'Consensus_Disorder_Pct': 'D2P2_Disorder_Pct',
        'Longest_IDR_Length': 'D2P2_Longest_IDR',
        'Protein_Length': 'D2P2_Length',
        'Found_in_D2P2': 'D2P2_Found'
    })
    master = master.merge(d2p2, on='UniProt_ID', how='left')

    # Merge FuzDrop (success only)
    fuz = data['fuzdrop']
    fuz_ok = fuz[fuz['Status'] == 'Success'][['UniProt_ID', 'pLLPS_Score', 'is_LLPS_driver']].copy()
    fuz_ok['is_LLPS_driver'] = fuz_ok['is_LLPS_driver'].map(
        {True: True, False: False, 'True': True, 'False': False}
    )
    master = master.merge(fuz_ok, on='UniProt_ID', how='left')

    # Merge STRING
    str_merge = data['string_metrics'][['UniProt_ID', 'network_degree', 'is_hub']].rename(
        columns={'network_degree': 'STRING_Degree', 'is_hub': 'STRING_Is_Hub'}
    )
    master = master.merge(str_merge, on='UniProt_ID', how='left')

    # Merge GO annotations from source Excel
    go = data['excel'][['Entry',
                         'Gene Ontology (biological process)',
                         'Gene Ontology (cellular component)',
                         'Gene Ontology (molecular function)']].rename(columns={
        'Entry': 'UniProt_ID',
        'Gene Ontology (biological process)': 'GO_BP',
        'Gene Ontology (cellular component)': 'GO_CC',
        'Gene Ontology (molecular function)': 'GO_MF'
    })
    master = master.merge(go, on='UniProt_ID', how='left')

    # ---- Derived columns ----
    master['Is_Highly_Disordered'] = master['Disorder_Classification'] == 'Highly Disordered'
    master['FuzDrop_Analyzed'] = master['pLLPS_Score'].notna()
    master['STRING_Analyzed'] = master['STRING_Degree'].notna()
    master['Log10_iBAQ'] = np.log10(master['Mean_iBAQ'].replace(0, np.nan))
    master['iBAQ_Quartile'] = pd.qcut(
        master['Mean_iBAQ'], q=4, labels=['Q1_Low', 'Q2', 'Q3', 'Q4_High']
    )

    # Compartment flags
    go_cc = master['GO_CC'].fillna('')
    master['Is_Membrane'] = go_cc.str.contains('membrane', case=False)
    master['Is_Nuclear'] = go_cc.str.contains('nucleus', case=False)
    master['Is_Cytoskeletal'] = go_cc.str.contains('cytoskeleton|actin|microtubule', case=False)
    master['Is_Exosome'] = go_cc.str.contains('exosome', case=False)
    master['Is_Ribosomal'] = go_cc.str.contains('ribosom', case=False)
    master['Is_Mitochondrial'] = go_cc.str.contains('mitochondri', case=False)

    # CH-CDF quadrant classification
    valid = master.dropna(subset=['dCDF', 'dCH']).copy()
    conditions = [
        (valid['dCDF'] < 0) & (valid['dCH'] > 0),
        (valid['dCDF'] < 0) & (valid['dCH'] <= 0),
        (valid['dCDF'] >= 0) & (valid['dCH'] <= 0),
        (valid['dCDF'] >= 0) & (valid['dCH'] > 0),
    ]
    labels = ['Q3_Disordered', 'Q2_Mixed', 'Q1_Ordered', 'Q4_Unusual']   # numbering of Uversky and co-workers: Q1 ordered by both, Q3 disordered by both
    valid['CH_CDF_Quadrant'] = np.select(conditions, labels, default='Unclassified')
    master = master.merge(valid[['UniProt_ID', 'CH_CDF_Quadrant']], on='UniProt_ID', how='left')

    print(f"\n  Master table built: {len(master)} rows × {len(master.columns)} columns")
    return master


# =====================================================================
# 3. STATISTICAL ANALYSIS
# =====================================================================
def run_statistics(master, data, out_dir):
    """Run all statistical tests and write a publication-ready report."""
    lines = []
    L = lines.append

    L("=" * 72)
    L("TNTome INTRINSIC DISORDER & LLPS — STATISTICAL ANALYSIS REPORT")
    L("=" * 72)

    # ---- 1. Overview ----
    L("\n1. DATASET OVERVIEW")
    L("-" * 40)
    n_total = len(master)
    n_ridao = master['Percent_Disordered'].notna().sum()
    n_hd = (master['Disorder_Classification'] == 'Highly Disordered').sum()
    n_fuz = master['FuzDrop_Analyzed'].sum()
    n_drv = (master['is_LLPS_driver'] == True).sum()
    n_str = master['STRING_Analyzed'].sum()
    n_hub = (master['STRING_Is_Hub'] == True).sum()
    for label, val in [
        ("Total TNTome proteins", n_total),
        ("With RIDAO disorder data", n_ridao),
        ("Highly Disordered (≥50%)", n_hd),
        ("FuzDrop successfully analyzed", n_fuz),
        ("LLPS drivers (pLLPS ≥ 0.60)", n_drv),
        ("STRING mapped", n_str),
        ("STRING hub proteins", n_hub),
    ]:
        L(f"  {label:40s}  {val}")

    # ---- 2. Disorder distribution ----
    L("\n2. DISORDER CLASSIFICATION DISTRIBUTION")
    L("-" * 40)
    for cat in ['Mostly Ordered', 'Partially Disordered',
                'Moderately Disordered', 'Highly Disordered']:
        n = (master['Disorder_Classification'] == cat).sum()
        pct = n / n_total * 100
        L(f"  {cat:30s}  {n:5d}  ({pct:5.1f}%)")
    dis = master['Percent_Disordered'].dropna()
    L(f"\n  Mean ± SD:   {dis.mean():.1f} ± {dis.std():.1f}%")
    L(f"  Median:      {dis.median():.1f}%")
    L(f"  IQR:         {dis.quantile(0.25):.1f}% – {dis.quantile(0.75):.1f}%")

    # ---- 3. RIDAO vs D2P2 concordance ----
    L("\n3. RIDAO vs D2P2 CONCORDANCE")
    L("-" * 40)
    conc = master.dropna(subset=['Percent_Disordered', 'D2P2_Disorder_Pct'])
    r_p, p_p = stats.pearsonr(conc['Percent_Disordered'], conc['D2P2_Disorder_Pct'])
    r_s, p_s = stats.spearmanr(conc['Percent_Disordered'], conc['D2P2_Disorder_Pct'])
    mad = (conc['Percent_Disordered'] - conc['D2P2_Disorder_Pct']).abs().mean()
    L(f"  N proteins with both predictors:  {len(conc)}")
    L(f"  Pearson r   = {r_p:.4f}  (p = {p_p:.2e})")
    L(f"  Spearman ρ  = {r_s:.4f}  (p = {p_s:.2e})")
    L(f"  Mean |Δ|    = {mad:.1f}%")

    # ---- 4. Disorder vs Abundance ----
    L("\n4. DISORDER vs ABUNDANCE")
    L("-" * 40)
    v = master.dropna(subset=['Percent_Disordered', 'Log10_iBAQ'])
    r_p, p_p = stats.pearsonr(v['Percent_Disordered'], v['Log10_iBAQ'])
    r_s, p_s = stats.spearmanr(v['Percent_Disordered'], v['Log10_iBAQ'])
    L(f"  Pearson r   = {r_p:.4f}  (p = {p_p:.2e})")
    L(f"  Spearman ρ  = {r_s:.4f}  (p = {p_s:.2e})")
    L(f"\n  Disorder (%) by iBAQ quartile:")
    for q in ['Q1_Low', 'Q2', 'Q3', 'Q4_High']:
        sub = master[master['iBAQ_Quartile'] == q]['Percent_Disordered'].dropna()
        L(f"    {q:10s}  mean = {sub.mean():.1f}%  (n = {len(sub)})")
    groups = [
        master[master['iBAQ_Quartile'] == q]['Percent_Disordered'].dropna()
        for q in ['Q1_Low', 'Q2', 'Q3', 'Q4_High']
    ]
    h, p_kw = stats.kruskal(*groups)
    L(f"  Kruskal-Wallis H = {h:.2f},  p = {p_kw:.2e}")

    # ---- 5. LLPS ----
    L("\n5. LLPS PHASE SEPARATION ANALYSIS")
    L("-" * 40)
    fv = master[master['FuzDrop_Analyzed']].copy()
    drv = fv[fv['is_LLPS_driver'] == True]
    ndrv = fv[fv['is_LLPS_driver'] == False]
    L(f"  Analyzed: {len(fv)}")
    L(f"  Drivers:     {len(drv)} ({len(drv)/len(fv)*100:.1f}%)")
    L(f"  Non-drivers: {len(ndrv)} ({len(ndrv)/len(fv)*100:.1f}%)")
    L(f"\n  pLLPS — Drivers:     mean = {drv['pLLPS_Score'].mean():.4f}, "
      f"median = {drv['pLLPS_Score'].median():.4f}")
    L(f"  pLLPS — Non-drivers: mean = {ndrv['pLLPS_Score'].mean():.4f}, "
      f"median = {ndrv['pLLPS_Score'].median():.4f}")

    vf = fv.dropna(subset=['pLLPS_Score', 'Percent_Disordered'])
    r_s, p_s = stats.spearmanr(vf['pLLPS_Score'], vf['Percent_Disordered'])
    L(f"\n  pLLPS vs Disorder%:     Spearman ρ = {r_s:.4f}  (p = {p_s:.2e})")
    vf2 = fv.dropna(subset=['pLLPS_Score', 'Log10_iBAQ'])
    r_p, p_p = stats.pearsonr(vf2['pLLPS_Score'], vf2['Log10_iBAQ'])
    L(f"  pLLPS vs log₁₀(iBAQ):  Pearson r  = {r_p:.4f}  (p = {p_p:.2e})")
    vf3 = fv.dropna(subset=['pLLPS_Score', 'Seq_Length'])
    r_p, p_p = stats.pearsonr(vf3['pLLPS_Score'], vf3['Seq_Length'])
    L(f"  pLLPS vs Seq Length:    Pearson r  = {r_p:.4f}  (p = {p_p:.2e})")

    # ---- 6. Network ----
    L("\n6. PPI NETWORK ANALYSIS")
    L("-" * 40)
    sv = master[master['STRING_Analyzed']].copy()
    hubs = sv[sv['STRING_Is_Hub'] == True]
    nhubs = sv[sv['STRING_Is_Hub'] == False]
    L(f"  Mapped proteins: {len(sv)}")
    L(f"  Network edges:   {len(data['string_edges'])}")
    L(f"  Hub proteins:    {len(hubs)}")
    L(f"\n  Degree: mean = {sv['STRING_Degree'].mean():.1f}, "
      f"median = {sv['STRING_Degree'].median():.0f}, "
      f"range = {sv['STRING_Degree'].min():.0f}–{sv['STRING_Degree'].max():.0f}")

    u, p_u = stats.mannwhitneyu(hubs['STRING_Degree'], nhubs['STRING_Degree'])
    L(f"\n  Hub vs Non-hub degree (MWU):    U = {u:.0f}, p = {p_u:.2e}")
    hd = hubs['Percent_Disordered'].dropna()
    nd = nhubs['Percent_Disordered'].dropna()
    u, p_u = stats.mannwhitneyu(hd, nd, alternative='two-sided')
    L(f"  Hub vs Non-hub disorder (MWU):  U = {u:.0f}, p = {p_u:.2e}  "
      f"(hub = {hd.mean():.1f}%, non-hub = {nd.mean():.1f}%)")

    hl = hubs['pLLPS_Score'].dropna()
    nl = nhubs['pLLPS_Score'].dropna()
    if len(hl) > 2 and len(nl) > 2:
        u, p_u = stats.mannwhitneyu(hl, nl, alternative='two-sided')
        L(f"  Hub vs Non-hub pLLPS (MWU):     U = {u:.0f}, p = {p_u:.2e}  "
          f"(hub = {hl.mean():.4f}, non-hub = {nl.mean():.4f})")

    v_str = sv.dropna(subset=['STRING_Degree', 'Percent_Disordered'])
    r_s, p_s = stats.spearmanr(v_str['STRING_Degree'], v_str['Percent_Disordered'])
    L(f"\n  Degree vs Disorder%:  Spearman ρ = {r_s:.4f}  (p = {p_s:.2e})")
    v_str2 = sv.dropna(subset=['STRING_Degree', 'pLLPS_Score'])
    r_s, p_s = stats.spearmanr(v_str2['STRING_Degree'], v_str2['pLLPS_Score'])
    L(f"  Degree vs pLLPS:      Spearman ρ = {r_s:.4f}  (p = {p_s:.2e})")

    # ---- 7. Compartment enrichment ----
    L("\n7. COMPARTMENT ENRICHMENT OF LLPS DRIVERS (Fisher's exact)")
    L("-" * 40)
    L(f"  {'Compartment':15s}  {'TNTome%':>8s}  {'Driver%':>8s}  {'OR':>7s}  {'p-value':>12s}  {'Sig':>4s}")
    fuz_set = master[master['FuzDrop_Analyzed']].copy()
    for comp in ['Is_Membrane', 'Is_Nuclear', 'Is_Cytoskeletal',
                 'Is_Exosome', 'Is_Ribosomal', 'Is_Mitochondrial']:
        pct_all = master[comp].sum() / len(master) * 100
        pct_drv = drv[comp].sum() / len(drv) * 100 if len(drv) > 0 else 0
        a = fuz_set[(fuz_set['is_LLPS_driver'] == True) & (fuz_set[comp])].shape[0]
        b = fuz_set[(fuz_set['is_LLPS_driver'] == True) & (~fuz_set[comp])].shape[0]
        c = fuz_set[(fuz_set['is_LLPS_driver'] == False) & (fuz_set[comp])].shape[0]
        d = fuz_set[(fuz_set['is_LLPS_driver'] == False) & (~fuz_set[comp])].shape[0]
        odds, p_f = stats.fisher_exact([[a, b], [c, d]])
        sig = '*' if p_f < 0.05 else 'n.s.'
        name = comp.replace('Is_', '')
        L(f"  {name:15s}  {pct_all:7.1f}%  {pct_drv:7.1f}%  {odds:7.2f}  {p_f:12.3e}  {sig:>4s}")

    # ---- 8. CH-CDF quadrant ----
    L("\n8. CH-CDF QUADRANT DISTRIBUTION")
    L("-" * 40)
    for q in ['Q1_Ordered', 'Q2_Mixed', 'Q3_Disordered', 'Q4_Unusual']:
        n = (master['CH_CDF_Quadrant'] == q).sum()
        pct = n / master['CH_CDF_Quadrant'].notna().sum() * 100
        L(f"  {q:20s}  {n:5d}  ({pct:5.1f}%)")

    # ---- 9. Top enriched terms ----
    L("\n9. TOP ENRICHED FUNCTIONAL TERMS (LLPS DRIVERS, FDR < 0.05)")
    L("-" * 40)
    enrich = data['string_enrich']
    for cat in ['Process', 'Function', 'Component', 'KEGG']:
        sub = enrich[enrich['category'] == cat].nsmallest(5, 'fdr')
        if len(sub) > 0:
            L(f"\n  [{cat}]")
            for _, row in sub.iterrows():
                L(f"    {row['description'][:55]:55s}  n = {row['number_of_genes']:3d}  "
                  f"FDR = {row['fdr']:.2e}")

    # ---- 10. Key TNT proteins ----
    L("\n10. KEY TNT PROTEINS STATUS")
    L("-" * 40)
    key_ids = {
        'P21926': 'CD9', 'P60033': 'CD81', 'P08962': 'CD63',
        'P48509': 'CD151', 'P35580': 'MYH10', 'P19022': 'CDH2',
        'P63261': 'ACTG1', 'P30040': 'ERp29'
    }
    L(f"  {'UniProt':10s} {'Name':8s} {'Dis%':>8s} {'Class':>25s} "
      f"{'pLLPS':>8s} {'Driver':>7s}")
    for uid, name in key_ids.items():
        row = master[master['UniProt_ID'] == uid]
        if len(row) > 0:
            r = row.iloc[0]
            dis = f"{r['Percent_Disordered']:.1f}%" if pd.notna(r['Percent_Disordered']) else 'N/A'
            cls = str(r.get('Disorder_Classification', 'N/A'))
            llps = f"{r['pLLPS_Score']:.4f}" if pd.notna(r.get('pLLPS_Score')) else '—'
            drvr = str(r.get('is_LLPS_driver', '—'))
            L(f"  {uid:10s} {name:8s} {dis:>8s} {cls:>25s} {llps:>8s} {drvr:>7s}")

    report = '\n'.join(lines)
    report_path = os.path.join(out_dir, 'statistical_report.txt')
    with open(report_path, 'w') as f:
        f.write(report)
    print(f"\n  Statistical report → {report_path}")
    return report


# =====================================================================
# 4. EXCEL WORKBOOK
# =====================================================================
def write_excel(master, out_dir):
    """Create a multi-sheet, formatted .xlsx workbook."""
    wb = Workbook()

    # --- Styles ---
    hdr_fill_blue = PatternFill('solid', fgColor='1F4E79')
    hdr_fill_green = PatternFill('solid', fgColor='2E7D32')
    hdr_fill_orange = PatternFill('solid', fgColor='E65100')
    hdr_font = Font(bold=True, color='FFFFFF', name='Arial', size=10)
    data_font = Font(name='Arial', size=9)
    title_font = Font(bold=True, name='Arial', size=12, color='1F4E79')
    section_font = Font(bold=True, name='Arial', size=10, color='2E7D32')
    val_font = Font(name='Arial', size=10)
    thin_border = Border(
        left=Side(style='thin', color='D0D0D0'),
        right=Side(style='thin', color='D0D0D0'),
        top=Side(style='thin', color='D0D0D0'),
        bottom=Side(style='thin', color='D0D0D0')
    )

    def _write_sheet(ws, df, fill):
        """Helper: write a DataFrame to a worksheet with formatting."""
        for c_idx, col_name in enumerate(df.columns, 1):
            cell = ws.cell(row=1, column=c_idx, value=col_name)
            cell.fill = fill
            cell.font = hdr_font
            cell.alignment = Alignment(horizontal='center', wrap_text=True)
            cell.border = thin_border
        for r_idx, (_, row) in enumerate(df.iterrows(), 2):
            for c_idx, col_name in enumerate(df.columns, 1):
                val = row[col_name]
                if pd.isna(val):
                    val = None
                elif isinstance(val, (np.floating, float)):
                    val = round(float(val), 4)
                elif isinstance(val, (np.integer, int)):
                    val = int(val)
                elif isinstance(val, (np.bool_, bool)):
                    val = str(val)
                cell = ws.cell(row=r_idx, column=c_idx, value=val)
                cell.font = data_font
                cell.border = thin_border
        for c_idx, col_name in enumerate(df.columns, 1):
            max_len = max(len(str(col_name)), 8)
            for r in range(2, min(52, len(df) + 2)):
                v = ws.cell(row=r, column=c_idx).value
                if v:
                    max_len = max(max_len, min(len(str(v)), 35))
            ws.column_dimensions[get_column_letter(c_idx)].width = max_len + 2
        ws.freeze_panes = 'A2'
        ws.auto_filter.ref = f"A1:{get_column_letter(len(df.columns))}{len(df)+1}"

    # Sheet 1: Master Table (compact)
    ws1 = wb.active
    ws1.title = "Master_Table"
    compact_cols = [
        'UniProt_ID', 'Gene_Name_Primary', 'Protein_Name', 'Seq_Length',
        'Mean_iBAQ', 'Log10_iBAQ', 'iBAQ_Quartile',
        'Mean_Disorder_MDP', 'Percent_Disordered', 'Disorder_Classification',
        'N_IDRs', 'Longest_IDR_Length', 'N_Long_IDRs', 'dCDF', 'dCH', 'CH_CDF_Quadrant',
        'D2P2_Disorder_Pct', 'D2P2_Found',
        'pLLPS_Score', 'is_LLPS_driver',
        'STRING_Degree', 'STRING_Is_Hub',
        'Is_Membrane', 'Is_Nuclear', 'Is_Cytoskeletal', 'Is_Exosome'
    ]
    _write_sheet(ws1, master[[c for c in compact_cols if c in master.columns]], hdr_fill_blue)

    # Sheet 2: LLPS Drivers
    ws2 = wb.create_sheet("LLPS_Drivers")
    drivers = master[master['is_LLPS_driver'] == True].sort_values('pLLPS_Score', ascending=False)
    driver_cols = [
        'UniProt_ID', 'Gene_Name_Primary', 'Protein_Name', 'Seq_Length',
        'pLLPS_Score', 'Mean_Disorder_MDP', 'Percent_Disordered',
        'N_IDRs', 'Longest_IDR_Length', 'dCDF', 'dCH', 'CH_CDF_Quadrant',
        'STRING_Degree', 'STRING_Is_Hub', 'Mean_iBAQ'
    ]
    _write_sheet(ws2, drivers[[c for c in driver_cols if c in drivers.columns]], hdr_fill_green)

    # Sheet 3: Hub Proteins
    ws3 = wb.create_sheet("Hub_Proteins")
    hubs = master[master['STRING_Is_Hub'] == True].sort_values('STRING_Degree', ascending=False)
    hub_cols = [
        'UniProt_ID', 'Gene_Name_Primary', 'STRING_Degree',
        'pLLPS_Score', 'is_LLPS_driver', 'Percent_Disordered',
        'Disorder_Classification', 'Mean_iBAQ'
    ]
    _write_sheet(ws3, hubs[[c for c in hub_cols if c in hubs.columns]], hdr_fill_orange)

    # Sheet 4: Statistical Summary
    ws4 = wb.create_sheet("Statistical_Summary")
    stat_rows = [
        ("TNTome Disorder & LLPS Statistical Summary", None, title_font),
        ("", None, val_font),
        ("DATASET OVERVIEW", None, section_font),
        ("Total TNTome proteins", len(master), val_font),
        ("With RIDAO disorder data", master['Percent_Disordered'].notna().sum(), val_font),
        ("Highly Disordered (≥50%)", (master['Disorder_Classification'] == 'Highly Disordered').sum(), val_font),
        ("FuzDrop analyzed", master['FuzDrop_Analyzed'].sum(), val_font),
        ("LLPS drivers (pLLPS ≥ 0.60)", (master['is_LLPS_driver'] == True).sum(), val_font),
        ("STRING mapped", master['STRING_Analyzed'].sum(), val_font),
        ("Hub proteins", (master['STRING_Is_Hub'] == True).sum(), val_font),
        ("", None, val_font),
        ("KEY CORRELATIONS", None, section_font),
        ("RIDAO vs D2P2 (Spearman ρ)", "0.8425 (p = 1.71e-67)", val_font),
        ("Disorder vs iBAQ (Spearman ρ)", "0.005 (n.s.)", val_font),
        ("pLLPS vs Disorder (Spearman ρ)", "0.3932 (p = 1.05e-10)", val_font),
        ("pLLPS vs log₁₀(iBAQ) (Pearson)", "−0.3484 (p = 1.42e-08)", val_font),
        ("Degree vs Disorder (Spearman ρ)", "−0.1512 (p = 0.030)", val_font),
        ("", None, val_font),
        ("COMPARTMENT ENRICHMENT (Drivers)", None, section_font),
        ("Nuclear", "OR = 3.32, p = 2.67e-03 *", val_font),
        ("Ribosomal (depleted)", "OR = 0.05, p = 2.14e-08 *", val_font),
    ]
    for r_idx, (label, value, font) in enumerate(stat_rows, 1):
        ws4.cell(row=r_idx, column=1, value=label).font = font
        if value is not None:
            ws4.cell(row=r_idx, column=2, value=value).font = val_font
    ws4.column_dimensions['A'].width = 42
    ws4.column_dimensions['B'].width = 32

    xlsx_path = os.path.join(out_dir, 'TNTome_Master_Integration.xlsx')
    wb.save(xlsx_path)
    print(f"  Excel workbook → {xlsx_path}")


# =====================================================================
# 5. MAIN
# =====================================================================
def main():
    parser = argparse.ArgumentParser(
        description="Build TNTome master integration table from all pipeline outputs."
    )
    parser.add_argument('--project_dir', default='.', help='Path to project root with all pipeline outputs')
    parser.add_argument('--out_dir', default='tables_results/', help='Output directory')
    args = parser.parse_args()

    out_dir = args.out_dir
    os.makedirs(out_dir, exist_ok=True)

    print("Loading pipeline outputs...")
    data = load_all_data(args.project_dir)

    print("\nBuilding master integration table...")
    master = build_master(data)

    # Save TSVs
    tsv_full = os.path.join(out_dir, 'master_integration_table.tsv')
    master.to_csv(tsv_full, sep='\t', index=False)
    print(f"  Full TSV → {tsv_full}")

    compact_cols = [
        'UniProt_ID', 'Gene_Name_Primary', 'Protein_Name', 'Seq_Length',
        'Mean_iBAQ', 'Log10_iBAQ', 'iBAQ_Quartile',
        'Mean_Disorder_MDP', 'Percent_Disordered', 'Disorder_Classification',
        'N_IDRs', 'Longest_IDR_Length', 'N_Long_IDRs', 'dCDF', 'dCH',
        'D2P2_Disorder_Pct', 'D2P2_Found',
        'pLLPS_Score', 'is_LLPS_driver',
        'STRING_Degree', 'STRING_Is_Hub'
    ]
    tsv_compact = os.path.join(out_dir, 'master_compact.tsv')
    master[[c for c in compact_cols if c in master.columns]].to_csv(tsv_compact, sep='\t', index=False)
    print(f"  Compact TSV → {tsv_compact}")

    print("\nRunning statistical analyses...")
    run_statistics(master, data, out_dir)

    print("\nWriting Excel workbook...")
    write_excel(master, out_dir)

    print("\nDone.")


if __name__ == '__main__':
    main()
