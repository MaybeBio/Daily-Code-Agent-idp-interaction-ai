#!/usr/bin/env python3
"""Compartment contingency tables, localization-stratified disorder and LLPS, and functional
enrichment with the TNTome as background (Sections 3.5 and 3.7 of the paper; Figure 15, Supplementary Table S3).
Outputs: results/compartment_*.tsv, results/enrichment_*.tsv, results/localization_*.tsv
"""
import itertools
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
from common import PART1, RES, CLASS_ORDER, protein_table, bh

t = protein_table()
t['HD'] = t.Disorder_Classification == 'Highly Disordered'
t['DRV'] = t.HD & (t.LLPS_driver == True)
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


flags = {'Nuclear': 'Is_Nuclear', 'Cytoskeletal': 'Is_Cytoskeletal', 'Membrane': 'Is_Membrane', 'Exosome': 'Is_Exosome',
         'Ribosomal': 'Is_Ribosomal', 'Mitochondrial': 'Is_Mitochondrial'}


def table(group, rest, label):
    rows = []
    for name, col in flags.items():
        a, b = int(group[col].sum()), int((~group[col].astype(bool)).sum())
        c, d = int(rest[col].sum()), int((~rest[col].astype(bool)).sum())
        o = odds_ratio([[a, b], [c, d]])
        ci = o.confidence_interval(0.95)
        rows.append(dict(comparison=label, compartment=name, group_in=a, group_out=b, rest_in=c, rest_out=d,
                         group_pct=a / (a + b) * 100, rest_pct=c / (c + d) * 100, all_TNTome_pct=t[col].mean() * 100,
                         odds_ratio=(a * d) / (b * c) if b * c else np.inf, ci95_low=ci.low, ci95_high=ci.high,
                         fisher_p=stats.fisher_exact([[a, b], [c, d]])[1]))
    o = pd.DataFrame(rows)
    o['fdr'] = bh(o.fisher_p.values)
    return o


say('=== Figure 15 contingency tables (2 x 2, Fisher exact, BH-adjusted over six compartments) ===')
T = pd.concat([table(t[t.DRV], t[~t.DRV], f'Predicted drivers ({int(t.DRV.sum())}) vs all other TNTome proteins ({int((~t.DRV).sum())})'),
               table(t[t.HD], t[~t.HD], f'Highly disordered ({int(t.HD.sum())}) vs all other TNTome proteins ({int((~t.HD).sum())})'),
               table(t[t.DRV], t[t.HD & ~t.DRV], f'Drivers ({int(t.DRV.sum())}) vs highly disordered non-drivers ({int((t.HD & ~t.DRV).sum())})')])
T.to_csv(RES / 'compartment_contingency_tables.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
for lab, d in T.groupby('comparison', sort=False):
    say(lab)
    say(d.drop(columns='comparison').round(3).to_string(index=False))

# ------------------------------------------------------------------ localization strata
say('\n=== Disorder and LLPS by curated UniProt localization (one label per protein) ===')
rows = []
for loc, d in t.groupby('Localization_primary'):
    s = d[d.pLLPS.notna()]
    rows.append(dict(localization=loc, n=len(d), median_PPIDR=d.PPIDR_MDP.median(), mean_PPIDR=d.PPIDR_MDP.mean(),
                     **{f'pct_{c}': (d.Disorder_Classification == c).mean() * 100 for c in CLASS_ORDER},
                     n_pLLPS_scored=len(s), median_pLLPS=s.pLLPS.median(), n_drivers=int((s.pLLPS >= 0.6).sum()),
                     drivers_pct_of_all=(d.pLLPS >= 0.6).sum() / len(d) * 100, n_driver_hubs=int((d.STRING_Is_Hub == True).sum()),
                     median_iBAQ_percentile=d.iBAQ_percentile.median(), pct_in_all_12_preps=(d.N_preps_detected == 12).mean() * 100))
S = pd.DataFrame(rows).sort_values('median_PPIDR', ascending=False)
S.to_csv(RES / 'localization_stratified.tsv', sep='\t', index=False)
say(S.rename(columns={f'pct_{c}': c.split()[0][:4] + c.split()[1][:3] for c in CLASS_ORDER}).round(1).to_string(index=False))
kw = stats.kruskal(*[d.PPIDR_MDP.dropna() for _, d in t.groupby('Localization_primary') if len(d) >= 10])
chi = stats.chi2_contingency(pd.crosstab(t.Localization_primary, t.HD))
say(f'PPIDR differs by localization: Kruskal-Wallis p = {kw.pvalue:.1e}; highly disordered share: chi-square p = {chi[1]:.1e}')

say('\n=== Overlapping GO cellular-component terms (a protein can carry several) ===')
rows = []
for name in ['nucleus', 'cytoplasm', 'membrane', 'cytoskeleton', 'mitochondrion', 'er_golgi', 'ribosome', 'exosome']:
    d = t[t[f'loc_{name}_any']]
    rows.append(dict(term=name, n=len(d), pct_of_TNTome=len(d) / len(t) * 100, median_PPIDR=d.PPIDR_MDP.median(), pct_HD=d.HD.mean() * 100,
                     n_drivers=int(d.DRV.sum()), pct_drivers=d.DRV.mean() * 100))
O = pd.DataFrame(rows)
O.to_csv(RES / 'localization_overlapping_terms.tsv', sep='\t', index=False)
say(O.round(1).to_string(index=False))
nuc = t[t.loc_nucleus_any]
say(f'nuclear annotation of any kind: {len(nuc)}; of these also cytoplasm/cytosol: {int(nuc.loc_cytoplasm_any.sum())}; nucleus without cytoplasm, membrane or exosome term: '
    f'{int((nuc.loc_nucleus_any & ~nuc.loc_cytoplasm_any & ~nuc.loc_membrane_any & ~nuc.loc_exosome_any).sum())}')
d = t[t.DRV]
say(f'predicted drivers ({len(d)}): any nuclear term {int(d.loc_nucleus_any.sum())}; nuclear and cytoplasmic {int((d.loc_nucleus_any & d.loc_cytoplasm_any).sum())}; nucleus only {int((d.Localization_primary == "Nucleus only").sum())}; no nuclear term {int((~d.loc_nucleus_any).sum())}')

# ------------------------------------------------------------------ functional role classes
say('\n=== Heuristic role classes (structural machinery versus candidate cargo) ===')
mf, bp = t.GO_MF_src.fillna('').str.lower(), t.GO_BP_src.fillna('').str.lower()
rna = mf.str.contains('rna binding') | bp.str.contains('mrna splicing|mrna processing|rna processing')
role = np.select([t.Localization_primary.isin(['Cytoskeleton', 'Cell membrane / junction']) & ~rna,
                  t.loc_ribosome_any | bp.str.contains('translation'),
                  rna,
                  t.Localization_primary.isin(['Mitochondrion', 'ER / Golgi / endo-lysosomal'])],
                 ['Structural: membrane, adhesion, cytoskeleton', 'Translation machinery', 'RNA-binding / RNA processing', 'Organelle (mitochondrion, ER, Golgi, endo-lysosomal)'],
                 default='Other cytosolic and nuclear')
t['Role_class'] = role
rows = []
for r, d in t.groupby('Role_class'):
    s = d[d.pLLPS.notna()]
    rows.append(dict(role=r, n=len(d), median_PPIDR=d.PPIDR_MDP.median(), pct_HD=d.HD.mean() * 100, pct_MO=(d.Disorder_Classification == 'Mostly Ordered').mean() * 100,
                     n_drivers=int(d.DRV.sum()), pct_drivers=d.DRV.mean() * 100, n_driver_hubs=int((d.STRING_Is_Hub == True).sum()),
                     median_iBAQ_percentile=d.iBAQ_percentile.median(),
                     pct_TNT_only_or_enriched=d.Vesicle_comparison.isin(['TNT only', 'TNT > vesicles']).sum() / max(d.Vesicle_comparison.ne('Not in comparison').sum(), 1) * 100))
Rr = pd.DataFrame(rows).sort_values('pct_HD', ascending=False)
Rr.to_csv(RES / 'role_classes.tsv', sep='\t', index=False)
say(Rr.round(1).to_string(index=False))
t[['UniProt_ID', 'Role_class']].to_csv(RES / 'role_class_per_protein.tsv', sep='\t', index=False)

# ------------------------------------------------------------------ GO enrichment, TNTome background (own Fisher test)
say('\n=== GO enrichment of the predicted drivers with the TNTome as background (Fisher exact, BH) ===')
rows = []
for ont, col in [('Biological process', 'GO_BP_src'), ('Cellular component', 'GO_CC_src'), ('Molecular function', 'GO_MF_src')]:
    sets = t[col].fillna('').map(lambda s: {x.strip() for x in s.split(';') if x.strip()})
    cnt = pd.Series(list(itertools.chain.from_iterable(sets))).value_counts()
    for term, tot in cnt[cnt >= 10].items():
        has = sets.map(lambda s: term in s)
        a, c = int((has & t.DRV).sum()), int((has & ~t.DRV).sum())
        b, d = int(t.DRV.sum()) - a, int((~t.DRV).sum()) - c
        rows.append(dict(ontology=ont, term=term, drivers_with_term=a, drivers_total=a + b, others_with_term=c, others_total=c + d,
                         odds_ratio=(a * d) / (b * c) if b * c else np.inf, p=stats.fisher_exact([[a, b], [c, d]])[1]))
E = pd.DataFrame(rows)
E['fdr'] = bh(E.p.values)
E = E.sort_values(['p', 'ontology', 'term'], kind='mergesort')      # fixed order for equal p-values
E.to_csv(RES / 'enrichment_GO_drivers_vs_tntome.tsv', sep='\t', index=False)
sig = E[E.fdr < 0.05]
say(f'terms tested (10 or more TNTome proteins): {len(E)}; significant at FDR < 0.05: {len(sig)} ({int((sig.odds_ratio > 1).sum())} enriched, {int((sig.odds_ratio < 1).sum())} depleted)')
for lab, d in [('enriched', sig[sig.odds_ratio > 1].head(14)), ('depleted', sig[sig.odds_ratio < 1].head(8))]:
    say(f'  top {lab}:')
    for _, r in d.iterrows():
        say(f'     {r.term.split(" [GO")[0][:58]:58s} {r.drivers_with_term:3d}/{r.drivers_total} vs {r.others_with_term:3d}/{r.others_total}  OR {r.odds_ratio:5.2f}  FDR {r.fdr:.1e}')

# ------------------------------------------------------------------ STRING enrichment, TNTome background
say('\n=== STRING enrichment (v12.0) of the drivers: genome background (manuscript) versus TNTome background ===')
new = pd.read_csv(RES / 'string_enrichment_drivers_vs_tntome_v12_0.tsv', sep='\t')
old = pd.read_csv(PART1 / 'string_results' / 'string_enrichment_significant.tsv', sep='\t')
rows = []
for cat in ['Process', 'Function', 'Component', 'KEGG', 'RCTM', 'WikiPathways', 'COMPARTMENTS', 'Keyword', 'InterPro', 'SMART']:
    o, n = old[old.category == cat], new[(new.category == cat) & (new.fdr < 0.05)]
    rows.append(dict(category=cat, significant_genome_background=len(o), significant_TNTome_background=len(n), retained=len(set(o.term) & set(n.term))))
C = pd.DataFrame(rows)
C.to_csv(RES / 'enrichment_STRING_background_comparison.tsv', sep='\t', index=False)
say(C.to_string(index=False))
for cat in ['KEGG', 'RCTM', 'WikiPathways', 'Process', 'Function', 'Component']:
    n = new[(new.category == cat) & (new.fdr < 0.05)].sort_values('fdr').head(8)
    say(f'  {cat}: ' + ('; '.join(f'{r.description} ({r.number_of_genes}/{r.number_of_genes_in_background}, FDR {r.fdr:.1e})' for _, r in n.iterrows()) or 'none'))
say('  KEGG terms significant against the genome:', '; '.join(f'{r.description} ({r.number_of_genes}, FDR {r.fdr:.1e})' for _, r in old[old.category == 'KEGG'].sort_values('fdr').head(8).iterrows()))
(RES / 'compartment_enrichment_report.txt').write_text('\n'.join(L) + '\n')
