#!/usr/bin/env python3
"""U2OS and osteosarcoma context from Human Protein Atlas cell-line RNA data:
how strongly is each TNTome gene expressed in U2OS relative to the other cell lines?
Outputs: results/u2os_expression_*.tsv, results/u2os_expression_report.txt
"""
import zipfile, io, csv
import numpy as np, pandas as pd
from scipy import stats
from common import EXTERNAL, RES, protein_table

t = protein_table()
role = pd.read_csv(RES / 'role_class_per_protein.tsv', sep='\t')
t = t.merge(role, on='UniProt_ID', how='left')
genes = set(t.Gene.dropna())
OS_LINES = ['U2OS', 'SaOS-2', 'MG-63', 'HOS', '143B', 'SJSA-1', 'G-292, clone A141B1', 'G-292 clone A141B1']
cache = RES / 'u2os_expression_matrix_tntome.tsv'
if cache.exists():
    M = pd.read_csv(cache, sep='\t', index_col=0)
else:
    z = zipfile.ZipFile(EXTERNAL / 'hpa_cell_line_rna' / 'rna_celline.tsv.zip')
    d = {}
    with z.open(z.infolist()[0].filename) as fh:
        rd = csv.reader(io.TextIOWrapper(fh, encoding='utf8'), delimiter='\t')
        h = next(rd)
        gi, ci, vi = h.index('Gene name'), h.index('Cell line'), h.index('nTPM')
        for r in rd:
            if r[gi] in genes:
                d.setdefault(r[gi], {})[r[ci]] = float(r[vi])
    M = pd.DataFrame(d).T
    M.to_csv(cache, sep='\t')
print(f'TNTome genes found: {len(M)} of {len(genes)}; cell lines: {M.shape[1]}')
os_present = [c for c in OS_LINES if c in M.columns]
print('osteosarcoma lines used:', os_present)
lg = np.log2(M + 1)
out = pd.DataFrame({'Gene': M.index, 'nTPM_U2OS': M['U2OS'].values, 'median_nTPM_all_lines': M.median(axis=1).values,
                    'U2OS_percentile_among_lines': (M.lt(M['U2OS'], axis=0).mean(axis=1) * 100).values,
                    'log2_U2OS_over_median': (lg['U2OS'] - lg.median(axis=1)).values,
                    'log2_osteosarcoma_panel_over_median': (lg[os_present].mean(axis=1) - lg.median(axis=1)).values})
x = t.merge(out, on='Gene', how='left')
x['DRV'] = (x.Disorder_Classification == 'Highly Disordered') & (x.LLPS_driver == True)
x[['UniProt_ID', 'Gene', 'nTPM_U2OS', 'median_nTPM_all_lines', 'U2OS_percentile_among_lines', 'log2_U2OS_over_median', 'log2_osteosarcoma_panel_over_median']].to_csv(RES / 'u2os_expression_per_protein.tsv', sep='\t', index=False)
rows = []
groups = [('All TNTome', x), ('Predicted drivers', x[x.DRV]), ('Other proteins', x[~x.DRV]), ('Driver-network hubs', x[x.STRING_Is_Hub == True]),
          ('Highly disordered', x[x.Disorder_Classification == 'Highly Disordered']), ('Mostly ordered', x[x.Disorder_Classification == 'Mostly Ordered'])] + [(f'Role: {r}', d) for r, d in x.groupby('Role_class')]
for lab, d in groups:
    d = d.dropna(subset=['log2_U2OS_over_median'])
    rows.append(dict(group=lab, n=len(d), median_nTPM_U2OS=d.nTPM_U2OS.median(), median_U2OS_percentile=d.U2OS_percentile_among_lines.median(),
                     median_log2_U2OS_over_median=d.log2_U2OS_over_median.median(), pct_U2OS_in_top_quarter_of_lines=(d.U2OS_percentile_among_lines >= 75).mean() * 100,
                     median_log2_osteosarcoma_over_median=d.log2_osteosarcoma_panel_over_median.median(),
                     wilcoxon_p_vs_zero=stats.wilcoxon(d.log2_U2OS_over_median).pvalue))
G = pd.DataFrame(rows)
G.to_csv(RES / 'u2os_expression_by_group.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
print(G.round(3).to_string(index=False))
a, b = x[x.DRV].log2_U2OS_over_median.dropna(), x[~x.DRV].log2_U2OS_over_median.dropna()
print(f'drivers vs other TNTome proteins, U2OS relative expression: Mann-Whitney p = {stats.mannwhitneyu(a, b).pvalue:.2e}')
r = stats.spearmanr(x.PPIDR_MDP, x.log2_U2OS_over_median, nan_policy='omit')
print(f'PPIDR vs U2OS relative expression: Spearman rho = {r[0]:.3f}, p = {r[1]:.2e}')
top = x[x.DRV].dropna(subset=['log2_U2OS_over_median']).sort_values('log2_U2OS_over_median', ascending=False)
print('drivers most elevated in U2OS relative to other lines:', ', '.join(f'{g} ({v:+.1f})' for g, v in zip(top.Gene.head(15), top.log2_U2OS_over_median.head(15))))
print('driver-network hubs:', ', '.join(f'{g} ({v:+.1f}; pct {p:.0f})' for g, v, p in zip(x[x.STRING_Is_Hub == True].Gene, x[x.STRING_Is_Hub == True].log2_U2OS_over_median, x[x.STRING_Is_Hub == True].U2OS_percentile_among_lines)))


# ---------------------------------------------------------------- summary used in the manuscript
L = []
def say(*a):
    s_ = ' '.join(str(v) for v in a); print(s_); L.append(s_)
say('\n=== U2OS and osteosarcoma expression of the TNTome genes (Human Protein Atlas cell-line RNA, nTPM) ===')
others = [c for c in os_present if c != 'U2OS']
ratio6 = pd.Series((lg[others].mean(axis=1) - lg.median(axis=1)).values, index=M.index, name='log2_other_osteosarcoma_over_median')
x = x.merge(ratio6, left_on='Gene', right_index=True, how='left')
d = x.dropna(subset=['log2_U2OS_over_median'])
say(f'cell lines: {M.shape[1]}; osteosarcoma lines: {len(os_present)} ({", ".join(os_present)}); TNTome proteins with expression data: {len(d)}')
say(f'expressed in U2OS (nTPM >= 1): {int((d.nTPM_U2OS >= 1).sum())} of {len(d)}; median percentile of U2OS among the lines: {d.U2OS_percentile_among_lines.median():.1f}')
say(f'U2OS against the median of all lines: median log2 ratio {d.log2_U2OS_over_median.median():+.3f}, Wilcoxon signed-rank p = {stats.wilcoxon(d.log2_U2OS_over_median).pvalue:.3g}')
say(f'within twofold of the median line: {(d.log2_U2OS_over_median.abs() <= 1).mean() * 100:.1f}%; more than twofold higher in U2OS: {(d.log2_U2OS_over_median > 1).mean() * 100:.1f}%; '
    f'more than twofold lower: {(d.log2_U2OS_over_median < -1).mean() * 100:.1f}%')
for lab, mask in (('all predicted drivers (pLLPS >= 0.60)', d.pLLPS >= 0.6), ('scored non-drivers', d.pLLPS < 0.6), ('highly disordered', d.PPIDR_MDP >= 50),
                  ('highly disordered predicted drivers', d.DRV), ('hubs', d.STRING_Is_Hub == True)):
    v = d[mask].log2_U2OS_over_median
    say(f'  {lab}: n = {len(v)}, median log2 ratio {v.median():+.3f} (x{2 ** v.median():.2f}), Wilcoxon p = {stats.wilcoxon(v).pvalue:.3g}')
a, b = d[d.pLLPS >= 0.6].log2_U2OS_over_median, d[d.pLLPS < 0.6].log2_U2OS_over_median
say(f'  predicted drivers against scored non-drivers: Mann-Whitney p = {stats.mannwhitneyu(a, b).pvalue:.3g}')
for lab, col in ((f'the {len(os_present)} osteosarcoma lines', 'log2_osteosarcoma_panel_over_median'), (f'the {len(others)} osteosarcoma lines other than U2OS', 'log2_other_osteosarcoma_over_median')):
    v = d[col].dropna(); w = d[d.pLLPS >= 0.6][col].dropna()
    say(f'{lab} against the median of all lines: all TNTome median log2 ratio {v.median():+.3f} (x{2 ** v.median():.2f}), Wilcoxon p = {stats.wilcoxon(v).pvalue:.3g}; '
        f'predicted drivers {w.median():+.3f} (x{2 ** w.median():.2f}), p = {stats.wilcoxon(w).pvalue:.3g}')
top = d.sort_values('log2_U2OS_over_median', ascending=False).reset_index(drop=True)
say('proteins most specific to U2OS (fold over the median line; rank):')
say('  ' + '; '.join(f'{i + 1}. {r.Gene} ({2 ** r.log2_U2OS_over_median:.0f}x; PPIDR {r.PPIDR_MDP:.0f}%, pLLPS {r.pLLPS:.2f})' for i, r in top.head(12).iterrows()))
for g in ('SPARC', 'COL1A1', 'EZR', 'FUS', 'EWSR1', 'TAF15'):
    r = top[top.Gene == g].iloc[0]
    say(f'  {g}: rank {top.index[top.Gene == g][0] + 1}, {2 ** r.log2_U2OS_over_median:.1f}x the median line, U2OS percentile {r.U2OS_percentile_among_lines:.0f}, PPIDR {r.PPIDR_MDP:.1f}%, pLLPS {r.pLLPS:.3f}, {r.Disorder_Classification}')
say('genes frequently altered in osteosarcoma that encode a TNTome protein:', sorted(set(t.Gene) & {'TP53', 'RB1', 'ATRX', 'DLG2', 'CDKN2A', 'MDM2', 'CDK4', 'MYC', 'PTEN'}) or 'none of TP53, RB1, ATRX, DLG2, CDKN2A, MDM2, CDK4, MYC, PTEN')
x[['UniProt_ID', 'Gene', 'nTPM_U2OS', 'median_nTPM_all_lines', 'U2OS_percentile_among_lines', 'log2_U2OS_over_median', 'log2_osteosarcoma_panel_over_median',
   'log2_other_osteosarcoma_over_median']].to_csv(RES / 'u2os_expression_per_protein.tsv', sep='\t', index=False)
(RES / 'u2os_expression_report.txt').write_text('\n'.join(L) + '\n')
