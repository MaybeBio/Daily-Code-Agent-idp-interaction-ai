#!/usr/bin/env python3
"""Reference-set controls that need no new predictions (Section 3.1 of the paper).
A. TNT fraction versus extracellular-vesicle fraction of the same cultures (source paper, Supp. files 5-6).
B. Membrane reference set, restricted in several ways (U2OS-expressed, plasma-membrane only, TNTome removed).
C. TNTome versus the whole-proteome baseline quoted in the manuscript.
Outputs: results/control_*.tsv
"""
import glob, os
import numpy as np, pandas as pd
from scipy import stats
from common import PART1, EXTERNAL, RES, CLASS_ORDER, classify, protein_table

t = protein_table()
out = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    out.append(s)


def trend(k, n, w=None):
    """Cochran-Armitage test for trend in proportions k/n over ordered groups."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    w = np.arange(len(k)) if w is None else np.asarray(w, float)
    N, p = n.sum(), k.sum() / n.sum()
    num = (w * (k - n * p)).sum()
    den = np.sqrt(p * (1 - p) * ((n * w ** 2).sum() - (n * w).sum() ** 2 / N))
    z = num / den
    return z, 2 * stats.norm.sf(abs(z))


# ------------------------------------------------------------------ A. vesicle comparison
say('=== A. TNT fraction versus vesicle fraction ===')
order = ['TNT only', 'TNT > vesicles', 'TNT = vesicles', 'Vesicles > TNT']
rows = []
for lab, d in [(o, t[t.Vesicle_comparison == o]) for o in order] + [('Not in comparison', t[t.Vesicle_comparison == 'Not in comparison']), ('All TNTome', t)]:
    sc = d[d.pLLPS.notna()]
    rows.append(dict(group=lab, n=len(d), mean_PPIDR=d.PPIDR_MDP.mean(), median_PPIDR=d.PPIDR_MDP.median(),
                     n_highly_disordered=int((d.Disorder_Classification == 'Highly Disordered').sum()),
                     pct_highly_disordered=(d.Disorder_Classification == 'Highly Disordered').mean() * 100,
                     pct_mostly_ordered=(d.Disorder_Classification == 'Mostly Ordered').mean() * 100,
                     pct_HD_VSL2B=(d.PPIDR_VSL2B >= 50).mean() * 100,
                     n_pLLPS_scored=len(sc), n_drivers=int((sc.pLLPS >= 0.6).sum()),
                     pct_drivers_of_all=(d.pLLPS >= 0.6).sum() / len(d) * 100,
                     n_hubs=int((d.STRING_Is_Hub == True).sum())))
A = pd.DataFrame(rows)
A.to_csv(RES / 'control_vesicle_fractions.tsv', sep='\t', index=False)
say(A.round(1).to_string(index=False))
g = A.iloc[:4]
chi = stats.chi2_contingency([g.n_highly_disordered, g.n - g.n_highly_disordered])
z, pz = trend(g.n_highly_disordered, g.n)
say(f'highly disordered share across the four fractions: chi-square = {chi[0]:.1f}, df = 3, p = {chi[1]:.2e}; Cochran-Armitage trend z = {z:.2f}, p = {pz:.2e}')
chi = stats.chi2_contingency([g.n_drivers, g.n - g.n_drivers])
z, pz = trend(g.n_drivers, g.n)
say(f'predicted drivers (share of all proteins in the fraction; all but three TNTome proteins are scored): chi-square p = {chi[1]:.2e}; trend p = {pz:.2e}')
kw = stats.kruskal(*[t[t.Vesicle_comparison == o].PPIDR_MDP.dropna() for o in order])
rho = stats.spearmanr(t[t.Vesicle_comparison.isin(order)].Vesicle_comparison.map({o: i for i, o in enumerate(order)}), t[t.Vesicle_comparison.isin(order)].PPIDR_MDP, nan_policy='omit')
say(f'PPIDR as a continuous value: Kruskal-Wallis p = {kw.pvalue:.3f}; Spearman rho with fraction rank = {rho[0]:.3f}, p = {rho[1]:.3f}')
# robustness: drop classes the source authors flagged as probable cell-body carry-over
for lab, keep in [('without mitochondrial and ribosomal proteins', ~(t.loc_mitochondrion_any | t.loc_ribosome_any)),
                  ('without nucleus-only proteins', t.Localization_primary != 'Nucleus only'),
                  ('non-nuclear proteins only', ~t.loc_nucleus_any)]:
    d = t[keep & t.Vesicle_comparison.isin(order)]
    k = [int(((d.Vesicle_comparison == o) & (d.Disorder_Classification == 'Highly Disordered')).sum()) for o in order]
    n = [int((d.Vesicle_comparison == o).sum()) for o in order]
    z, pz = trend(k, n)
    say(f'   {lab}: highly disordered {[f"{a}/{b} ({a/b*100:.1f}%)" for a, b in zip(k, n)]}; trend p = {pz:.2e}')
c = t[t.TNT_only_constitutive]
r = t[t.Vesicle_comparison.isin(['TNT = vesicles', 'Vesicles > TNT'])]
ct = [[int((c.Disorder_Classification == 'Highly Disordered').sum()), int((c.Disorder_Classification != 'Highly Disordered').sum())],
      [int((r.Disorder_Classification == 'Highly Disordered').sum()), int((r.Disorder_Classification != 'Highly Disordered').sum())]]
say(f'curated "constitutive" TNT-only list ({len(c)}): highly disordered {ct[0][0]} ({ct[0][0]/len(c)*100:.1f}%), median PPIDR {c.PPIDR_MDP.median():.1f}; '
    f'shared or vesicle-enriched ({len(r)}): {ct[1][0]} ({ct[1][0]/len(r)*100:.1f}%), median {r.PPIDR_MDP.median():.1f}; '
    f'Fisher OR = {stats.fisher_exact(ct)[0]:.2f}, p = {stats.fisher_exact(ct)[1]:.2e}; Mann-Whitney p = {stats.mannwhitneyu(c.PPIDR_MDP.dropna(), r.PPIDR_MDP.dropna()).pvalue:.2e}')

# ------------------------------------------------------------------ B. membrane reference set
say('\n=== B. Membrane reference set variants (RIDAO, same predictors as the TNTome) ===')
cache = RES / 'membrane_control_ppidr.tsv'
if cache.exists():
    mem = pd.read_csv(cache, sep='\t')
else:
    rows = []
    for f in glob.glob(str(PART1 / 'membrane_control' / 'membrane_control_ridao' / 'MDP-MODE' / '*.dat')):
        acc = os.path.basename(f)[:-4].split('-')[-1]
        try:
            a = np.loadtxt(f, comments='#', usecols=[3, 6, 9], ndmin=2)
        except Exception:
            continue
        if a.size:
            v = (a >= 0.5).mean(axis=0) * 100
            rows.append((acc, len(a), v[0], v[1], v[2]))
    mem = pd.DataFrame(rows, columns=['acc', 'Length', 'PPIDR_VSL2B', 'PPIDR_IUPred_L', 'PPIDR_MDP'])
    mem.to_csv(cache, sep='\t', index=False)
ids = pd.read_csv(PART1 / 'membrane_control' / 'membrane_ids.tsv', sep='\t')
atl = pd.read_csv(PART1 / 'atlas' / 'atlas.tsv', sep='\t', dtype=str, keep_default_na=False)
ids = ids.merge(atl[['Ensembl', 'Subcellular main location', 'Subcellular location', 'Protein class']], on='Ensembl', how='left')
mem = mem.merge(ids, on='acc', how='left')
# all RIDAO-scored proteins are kept, as in the manuscript (its 'full' membrane set, n = 2,789)
u = pd.read_csv(EXTERNAL / 'hpa_cell_line_rna' / 'rna_celline_U2OS_only.tsv', sep='\t')
mem['nTPM_U2OS'] = mem.Ensembl.map(dict(zip(u.Gene, u.nTPM)))
beck = pd.read_csv(RES / 'beck2011_copies_per_cell.tsv', sep='\t')
mem['in_Beck_U2OS'] = mem.acc.isin(set(beck.acc))
mem['in_TNTome'] = mem.acc.isin(set(t.UniProt_ID))
mem['HPA_plasma_membrane'] = mem['Subcellular location'].fillna('').str.contains('Plasma membrane')
mem['HPA_predicted_membrane'] = mem['Protein class'].fillna('').str.contains('Predicted membrane proteins')
mem.to_csv(RES / 'control_membrane_set_annotated.tsv', sep='\t', index=False)
say(f'membrane set scored: {len(mem)} | expressed in U2OS (nTPM >= 1): {int((mem.nTPM_U2OS >= 1).sum())} | detected in the U2OS proteome (Beck): {int(mem.in_Beck_U2OS.sum())} | '
    f'also in the TNTome: {int(mem.in_TNTome.sum())} | HPA plasma-membrane location: {int(mem.HPA_plasma_membrane.sum())} | HPA predicted membrane protein: {int(mem.HPA_predicted_membrane.sum())}')


def dist(v):
    c = v.map(classify).value_counts()
    return np.array([int(c.get(k, 0)) for k in CLASS_ORDER])


rows = []
variants = [('All (as in the manuscript)', mem),
            ('TNTome proteins removed', mem[~mem.in_TNTome]),
            ('Expressed in U2OS (nTPM >= 1)', mem[mem.nTPM_U2OS >= 1]),
            ('Expressed in U2OS, TNTome removed', mem[(mem.nTPM_U2OS >= 1) & ~mem.in_TNTome]),
            ('Detected in U2OS proteome (Beck), TNTome removed', mem[mem.in_Beck_U2OS & ~mem.in_TNTome]),
            ('HPA plasma-membrane location', mem[mem.HPA_plasma_membrane]),
            ('HPA plasma-membrane location, expressed in U2OS, TNTome removed', mem[mem.HPA_plasma_membrane & (mem.nTPM_U2OS >= 1) & ~mem.in_TNTome]),
            ('HPA predicted membrane proteins', mem[mem.HPA_predicted_membrane]),
            ('HPA predicted membrane proteins, expressed in U2OS', mem[mem.HPA_predicted_membrane & (mem.nTPM_U2OS >= 1)]),
            ('Not HPA predicted membrane proteins', mem[~mem.HPA_predicted_membrane])]
for pred, tcol in [('MDP', 'PPIDR_MDP'), ('VSL2B', 'PPIDR_VSL2B'), ('IUPred_L', 'PPIDR_IUPred_L')]:
    td = dist(t[tcol].dropna())
    rows.append(dict(predictor=pred, set='TNTome', n=td.sum(), **{f'pct_{c}': x for c, x in zip(CLASS_ORDER, td / td.sum() * 100)}, median_PPIDR=t[tcol].median()))
    for lab, d in variants:
        md = dist(d[tcol].dropna())
        chi = stats.chi2_contingency([td, md])
        mw = stats.mannwhitneyu(t[tcol].dropna(), d[tcol].dropna())
        # the highly disordered share alone (TNTome against the variant), 2 x 2
        fo, fp = stats.fisher_exact([[td[-1], td.sum() - td[-1]], [md[-1], md.sum() - md[-1]]])
        rows.append(dict(predictor=pred, set=lab, n=md.sum(), **{f'pct_{c}': x for c, x in zip(CLASS_ORDER, md / md.sum() * 100)},
                         median_PPIDR=d[tcol].median(), chi2=chi[0], chi2_p=chi[1], mannwhitney_p=mw.pvalue, high_dis_OR_TNTome=fo, high_dis_fisher_p=fp))
B = pd.DataFrame(rows)
assert CLASS_ORDER[-1] == 'Highly Disordered'
B.to_csv(RES / 'control_membrane_variants.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
say(B.rename(columns={f'pct_{c}': c.split()[0][:4] + '_' + c.split()[1][:3] for c in CLASS_ORDER}).round(2).to_string(index=False))
say('\nexact p values, consensus (MDP):')
for _, r in B[(B.predictor == 'MDP') & B.chi2_p.notna()].iterrows():
    say(f'   {r["set"]:66s} n = {int(r.n):5d} | chi-square p = {r.chi2_p:.2e} | Mann-Whitney p = {r.mannwhitney_p:.2e} | highly disordered: OR (TNTome) = {r.high_dis_OR_TNTome:.2f}, Fisher p = {r.high_dis_fisher_p:.2e}')
# what the keyword search returned: composition of the scored set by the annotation of the Human Protein Atlas
ex = mem.nTPM_U2OS >= 1
say(f'\ncomposition of the {len(mem)} scored proteins: predicted membrane proteins {int(mem.HPA_predicted_membrane.sum())} ({mem.HPA_predicted_membrane.mean() * 100:.1f}%) | '
    f'plasma-membrane location {int(mem.HPA_plasma_membrane.sum())} ({mem.HPA_plasma_membrane.mean() * 100:.1f}%) | either {int((mem.HPA_predicted_membrane | mem.HPA_plasma_membrane).sum())} | '
    f'with any "membrane" in the subcellular location {int(mem["Subcellular location"].fillna("").str.contains("membrane", case=False).sum())}')
say(f'RNA data for {int(mem.nTPM_U2OS.notna().sum())}; expressed in U2OS (nTPM >= 1): {int(ex.sum())} ({ex.mean() * 100:.1f}%); nTPM = 0: {int((mem.nTPM_U2OS == 0).sum())}; '
    f'detected in the U2OS proteome (Beck): {int(mem.in_Beck_U2OS.sum())} ({mem.in_Beck_U2OS.mean() * 100:.1f}%); expressed or detected: {int((ex | mem.in_Beck_U2OS).sum())}; '
    f'in the TNTome: {int(mem.in_TNTome.sum())} ({mem.in_TNTome.mean() * 100:.1f}%); of the TNTome proteins in the set, expressed: {int((ex & mem.in_TNTome).sum())}')
main = mem['Subcellular main location'].fillna('').replace('', 'no location in the Atlas').str.split(',').explode().str.strip().value_counts()
say('main subcellular location in the Atlas (a protein can have several):', main.head(8).to_dict())

# ------------------------------------------------------------------ C. whole proteome
say('\n=== C. TNTome versus the whole-proteome figures quoted in the manuscript (VSL2B) ===')
base_pct = np.array([5.5, 33.7, 23.5, 37.4]); N = 20317
base = np.round(base_pct / 100 * N)
td = dist(t.PPIDR_VSL2B.dropna())
chi = stats.chi2_contingency([td, base])
say('TNTome VSL2B classes:', dict(zip(CLASS_ORDER, td)), '=', np.round(td / td.sum() * 100, 1).tolist(), '%')
say(f'whole proteome (source not verified): {base_pct.tolist()} % of {N}; chi-square = {chi[0]:.1f}, p = {chi[1]:.2e}')
hd = [[td[3], td.sum() - td[3]], [base[3], N - base[3]]]
say(f'highly disordered only: {td[3]/td.sum()*100:.1f}% vs {base_pct[3]}%, odds ratio = {stats.fisher_exact(hd)[0]:.2f}, p = {stats.fisher_exact(hd)[1]:.2e}')
(RES / 'control_report.txt').write_text('\n'.join(out) + '\n')
