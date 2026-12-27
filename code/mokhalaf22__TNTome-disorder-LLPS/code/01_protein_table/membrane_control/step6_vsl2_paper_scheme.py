#!/usr/bin/env python3
"""Membrane reference set, step 6: TNTome, membrane reference set and whole human proteome on one PONDR VSL2 scheme.

The whole-proteome values (20,317 proteins) are read from Figure 8A of Mohammed & Uversky, Biology 2022, 11, 1704.
That figure does not use the four PPIDR groups of this study: each protein is placed by its PPIDR (% residues with a
VSL2 score >= 0.5) AND its mean VSL2 disorder score (MDS), in five regions:
  dark blue   PPIDR < 10% and MDS < 0.15                         (proteome  0.4%)
  light blue  ordered by one criterion only (PPIDR < 10% or MDS < 0.15)   (proteome  5.1%)
  dark pink   10% <= PPIDR < 30% and 0.15 <= MDS < 0.5           (proteome 33.7%)
  light pink  moderately disordered by one criterion only        (proteome 21.0%)
  red         PPIDR >= 30% and MDS >= 0.5                        (proteome 39.8%)
The TNTome and the membrane reference set are classified here with the same rules, so that the three sets are
compared like for like. The two blue regions are shown together (ordered), as in the text of that paper (5.5%).

  python3 membrane_control/step6_vsl2_paper_scheme.py      (run from inside 01_protein_table/)

Inputs : ridao_summary.tsv (TNTome; Mean_Disorder_VSL2B), membrane_control/membrane_control_ridao/MDP-MODE/*.dat
Outputs: vsl2_paper_scheme_comparison.tsv, vsl2_paper_scheme_tests.tsv
         (the subset of the reference set expressed in U2OS is read from ../02_analyses/results/control_membrane_set_annotated.tsv,
          written by ../02_analyses/scripts/05_controls.py)
"""
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats

THRESH = 0.5
RCOLS = ['resnum', 'aa', 'vlxt', 'vsl2b', 'vl3', 'iupred_s', 'iupred_l', 'pondrfit', 'fiterror', 'mdp', 'mdperror', 'anchor2']
GROUPS = ['Ordered (PPIDR < 10% or MDS < 0.15)',
          'Moderately disordered by both criteria',
          'Moderately disordered by one criterion',
          'Highly disordered (PPIDR >= 30% and MDS >= 0.5)']
PROTEOME = np.array([0.4 + 5.1, 33.7, 21.0, 39.8]); N_PROT = 20317   # Figure 8A of Mohammed & Uversky 2022


def region(ppidr, mds):
    if ppidr < 10 or mds < 0.15:
        return 0
    if ppidr < 30 and mds < 0.5:
        return 1
    if ppidr >= 30 and mds >= 0.5:
        return 3
    return 2


def counts(df):
    r = [region(p, m) for p, m in zip(df.PPIDR_VSL2B, df.MDS_VSL2B)]
    return np.bincount(r, minlength=4)


folder = Path('membrane_control/membrane_control_ridao/MDP-MODE')
if not (folder / 'seq.dat').exists():
    raise SystemExit(f'Missing input: {folder}/seq.dat (run this script from inside 01_protein_table/)\n'
                     '  The per-residue RIDAO output of the membrane reference set is part of the raw-output archive of the '
                     'Zenodo record: unpack that archive over this folder (see README.md).\n  Nothing was written.')
rows = []
for fp in folder.glob('*.dat'):
    if fp.name in ('seq.dat', 'fasta.dat'):
        continue
    try:
        d = pd.read_csv(fp, sep=r'\s+', comment='#', header=None, names=RCOLS)
    except Exception:
        continue
    if d.empty:
        continue
    rows.append({'acc': fp.stem.split('-')[-1], 'PPIDR_VSL2B': (d.vsl2b >= THRESH).mean() * 100, 'MDS_VSL2B': d.vsl2b.mean()})
mem = pd.DataFrame(rows)
assert len(mem) == 2789, len(mem)

tnt = pd.read_csv('ridao_summary.tsv', sep='\t')
pp = pd.read_csv('membrane_control/tntome_ppidr_by_predictor.tsv', sep='\t')
tnt = pp[['UniProt_ID', 'PPIDR_VSL2B']].merge(tnt[['Protein_ID', 'Mean_Disorder_VSL2B']].rename(
    columns={'Protein_ID': 'UniProt_ID', 'Mean_Disorder_VSL2B': 'MDS_VSL2B'}), on='UniProt_ID')
assert len(tnt) == 1176, len(tnt)

ct, cm = counts(tnt), counts(mem)
cp = np.round(PROTEOME / 100 * N_PROT).astype(int)
pc = lambda c: c / c.sum() * 100
table = pd.DataFrame({'Group': GROUPS,
                      'TNTome_n': ct, 'TNTome_pct': pc(ct).round(1),
                      'WholeProteome_pct (Mohammed & Uversky 2022, Fig. 8A)': PROTEOME,
                      'Membrane_n': cm, 'Membrane_pct': pc(cm).round(1)})
table.to_csv('vsl2_paper_scheme_comparison.tsv', sep='\t', index=False)
print(table.to_string(index=False))

ann = pd.read_csv('../02_analyses/results/control_membrane_set_annotated.tsv', sep='\t')
expressed = set(ann.loc[ann.nTPM_U2OS >= 1, 'acc'])
ce = counts(mem[mem.acc.isin(expressed)])
assert ce.sum() == 1984, ce.sum()
tests = []
for name, other, n_other in (('TNTome vs whole proteome', cp, N_PROT), ('TNTome vs membrane reference set', cm, cm.sum()),
                             ('TNTome vs reference set, expressed in U2OS (nTPM >= 1)', ce, ce.sum())):
    chi = stats.chi2_contingency([ct, other])
    hd = [[ct[3], ct.sum() - ct[3]], [other[3], n_other - other[3]]]
    orr, pf = stats.fisher_exact(hd)
    tests.append({'comparison': name, 'chi2_four_groups': round(chi[0], 1), 'p_four_groups': f'{chi[1]:.2e}',
                  'highly_TNTome_pct': round(ct[3] / ct.sum() * 100, 1), 'highly_other_pct': round(other[3] / n_other * 100, 1),
                  'odds_ratio_highly': round(orr, 2), 'p_highly_fisher': f'{pf:.2e}'})
tests = pd.DataFrame(tests)
tests.to_csv('vsl2_paper_scheme_tests.tsv', sep='\t', index=False)
print(tests.to_string(index=False))
