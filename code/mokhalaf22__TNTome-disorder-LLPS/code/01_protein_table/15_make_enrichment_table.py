#!/usr/bin/env python3
"""STRING functional-enrichment table (top-N terms per category) from the driver enrichment file
(Table 9 of the paper; the same terms as Figure 14)."""
import ast
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

SRC = 'string_results/string_enrichment_significant.tsv'
N   = 8
CATS = [('Process','GO Biological Process'), ('Function','GO Molecular Function'),
        ('Component','GO Cellular Component'), ('KEGG','KEGG Pathway')]
OUT_TSV  = 'tables_results/STRING_enrichment_table.tsv'
OUT_XLSX = 'tables_results/STRING_enrichment_table.xlsx'

def genes(raw):
    raw = str(raw)
    try:
        g = ast.literal_eval(raw) if raw.strip().startswith('[') else raw.split(',')
    except Exception:
        g = raw.replace('[','').replace(']','').replace("'",'').split(',')
    return [str(x).strip().strip("'\"") for x in g if str(x).strip()]

e = pd.read_csv(SRC, sep='\t')
rows = []
for key, label in CATS:
    for _, r in e[e['category'] == key].nsmallest(N, 'fdr').iterrows():
        gl = genes(r.get('preferredNames', ''))
        rows.append({'Category': label, 'Term': r['description'],
                     'Gene count': int(r['number_of_genes']),
                     'Background': int(r['number_of_genes_in_background']),
                     'FDR': f"{r['fdr']:.2e}",
                     'Example genes': ', '.join(gl[:8]) + (' …' if len(gl) > 8 else '')})
df = pd.DataFrame(rows)
df.to_csv(OUT_TSV, sep='\t', index=False)

wb = Workbook(); ws = wb.active; ws.title = 'STRING_enrichment'
hdr_fill = PatternFill('solid', fgColor='1F4E79'); hdr_font = Font(bold=True, color='FFFFFF', size=10)
cat_fill = PatternFill('solid', fgColor='DDEBF7')
thin = Side(style='thin', color='D0D0D0'); border = Border(thin, thin, thin, thin)
cols = list(df.columns)
for j, c in enumerate(cols, 1):
    cell = ws.cell(1, j, c); cell.fill = hdr_fill; cell.font = hdr_font
    cell.alignment = Alignment(horizontal='center', wrap_text=True); cell.border = border
for i, (_, r) in enumerate(df.iterrows(), 2):
    for j, c in enumerate(cols, 1):
        cell = ws.cell(i, j, r[c]); cell.border = border; cell.font = Font(size=10)
        if c == 'Category': cell.fill = cat_fill; cell.font = Font(size=10, bold=True)
        if c in ('Gene count', 'Background', 'FDR'): cell.alignment = Alignment(horizontal='center')
widths = {'Category': 24, 'Term': 44, 'Gene count': 11, 'Background': 12, 'FDR': 12, 'Example genes': 50}
for j, c in enumerate(cols, 1):
    ws.column_dimensions[get_column_letter(j)].width = widths[c]
ws.freeze_panes = 'A2'; ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(df)+1}"
wb.save(OUT_XLSX)
print(f"wrote {OUT_TSV} and {OUT_XLSX} ({len(df)} rows: top {N} per category)")
