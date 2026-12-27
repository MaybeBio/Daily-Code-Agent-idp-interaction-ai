#!/usr/bin/env python3
"""Short linear motifs: length-normalised density, overlaps, ELM filters, accessibility and a
composition-matched shuffled-sequence control (Section 3.6 of the paper; Supplementary Table S1).
Inputs: the ELM server output used in the manuscript (01_protein_table/elm_results) and the ELM class
definitions (regular expressions) downloaded from elm.eu.org.
Outputs: results/motif_*.tsv, results/motif_report.txt
"""
import re, glob, os
import numpy as np, pandas as pd
from scipy import stats
from Bio import SeqIO
from common import PART1, EXTERNAL, RES, CLASS_ORDER, consensus, protein_table, need

need(PART1 / 'ridao_manual' / 'MDP_MODE', 'Per-residue RIDAO output of the TNTome')
need(EXTERNAL / 'elm_class_definitions' / 'elms_index.tsv', 'ELM class definitions',
     'Download the file from http://elm.eu.org/elms/elms_index.tsv into that folder (see DATA_SOURCES.md).')

t = protein_table().set_index('UniProt_ID')
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


seqs = {}
for r in SeqIO.parse(PART1 / 'sequences' / 'tnt_proteins.fasta', 'fasta'):
    acc = r.id.split('|')[1] if '|' in r.id else r.id
    seqs[acc] = str(r.seq)
e = pd.read_csv(PART1 / 'elm_results' / 'elm_detailed_motifs.tsv', sep='\t')
e['type'] = e.elm_identifier.str.split('_').str[0]
prot = list(dict.fromkeys(e.UniProt_ID))
mdp = {}
for f in glob.glob(str(PART1 / 'ridao_manual' / 'MDP_MODE' / '*.dat')):
    acc = os.path.basename(f)[:-4].split('-')[-1]
    if acc in prot:
        mdp[acc] = consensus(np.loadtxt(f, comments='#', usecols=[2, 3, 4, 5, 6, 7], ndmin=2))   # mean of the six predictors

say('=== ELM server output for the most disordered proteins (PPIDR > 97%) ===')
flagcols = ['is_annotated', 'is_phiblastmatch', 'is_filtered', 'phiblast', 'topodomfilter', 'taxonfilter', 'structure']
say('instances:', len(e), '| distinct motif classes:', e.elm_identifier.nunique(), '| by type:', e.type.value_counts().to_dict())
say('ELM flags set to True:', {c: int((e[c].astype(str) == 'True').sum()) for c in flagcols})
rows = []
for acc in prot:
    d = e[e.UniProt_ID == acc]
    Ln = len(seqs[acc])
    cov = np.zeros(Ln, int)
    for s0, s1 in zip(d.start, d.stop):
        cov[s0 - 1:s1] += 1
    iv = sorted(zip(d.start, d.stop))
    overl = sum(any(a <= y and x <= b for j, (x, y) in enumerate(iv) if j != i) for i, (a, b) in enumerate(iv))
    dis = mdp[acc] >= 0.5 if acc in mdp and len(mdp[acc]) == Ln else np.ones(Ln, bool)
    inside = sum(dis[a - 1:b].all() for a, b in iv)
    rows.append(dict(UniProt_ID=acc, Gene=t.Gene.get(acc), Length=Ln, PPIDR=t.PPIDR_MDP.get(acc), motif_instances=len(d),
                     instances_after_taxon_filter=int((d.is_filtered.astype(str) != 'True').sum()),
                     distinct_classes=d.elm_identifier.nunique(), instances_per_100_residues=len(d) / Ln * 100,
                     classes_per_100_residues=d.elm_identifier.nunique() / Ln * 100,
                     **{f'n_{k}': int((d.type == k).sum()) for k in ['CLV', 'DEG', 'DOC', 'LIG', 'MOD', 'TRG']},
                     residues_covered_pct=(cov > 0).mean() * 100, mean_depth_on_covered=cov[cov > 0].mean(), max_depth=cov.max(),
                     instances_overlapping_another_pct=overl / len(d) * 100,
                     instances_fully_in_disorder_pct=inside / len(d) * 100,
                     experimentally_annotated=int((d.is_annotated.astype(str) == 'True').sum())))
M = pd.DataFrame(rows).sort_values('instances_per_100_residues', ascending=False)
M.to_csv(RES / 'motif_density_most_disordered.tsv', sep='\t', index=False)
pd.set_option('display.width', 260)
say(M[['Gene', 'Length', 'PPIDR', 'motif_instances', 'instances_after_taxon_filter', 'distinct_classes', 'instances_per_100_residues', 'classes_per_100_residues', 'residues_covered_pct',
       'mean_depth_on_covered', 'instances_overlapping_another_pct', 'instances_fully_in_disorder_pct', 'experimentally_annotated']].round(1).to_string(index=False))
r = stats.spearmanr(M.Length, M.motif_instances)
r2 = stats.spearmanr(M.Length, M.instances_per_100_residues)
say(f'instances vs length: Spearman rho = {r[0]:.2f} (p = {r[1]:.1e}); linear fit explains R2 = {stats.pearsonr(M.Length, M.motif_instances)[0] ** 2:.3f} of the variance')
say(f'density vs length: Spearman rho = {r2[0]:.2f} (p = {r2[1]:.2f}); density range {M.instances_per_100_residues.min():.1f}-{M.instances_per_100_residues.max():.1f} per 100 residues; AKAP12 rank by density: {list(M.Gene).index("AKAP12") + 1} of {len(M)}')
say(f'distinct classes per protein: {M.distinct_classes.min()}-{M.distinct_classes.max()}; AKAP12 {int(M[M.Gene == "AKAP12"].distinct_classes.iloc[0])} classes for {int(M[M.Gene == "AKAP12"].motif_instances.iloc[0])} instances')
tot = M[[f'n_{k}' for k in ['CLV', 'DEG', 'DOC', 'LIG', 'MOD', 'TRG']]].sum()
say('type totals:', tot.to_dict(), '| AKAP12:', M[M.Gene == 'AKAP12'][[f'n_{k}' for k in ['CLV', 'DEG', 'DOC', 'LIG', 'MOD', 'TRG']]].iloc[0].to_dict())

# ------------------------------------------------------------------ regular-expression scan with shuffled controls
cl = pd.read_csv(EXTERNAL / 'elm_class_definitions' / 'elms_index.tsv', sep='\t', comment='#')
cl.columns = [c.strip('"') for c in cl.columns]
rx = []
for _, r in cl.iterrows():
    try:
        rx.append((r.ELMIdentifier, re.compile(r.Regex), float(r.Probability)))
    except re.error:
        pass
say(f'\n=== Regular-expression scan with {len(rx)} ELM classes (all taxa, no filters) and shuffled controls ===')
used = set(e.elm_identifier)


def scan(seq, classes=rx):
    return sum(sum(1 for _ in p.finditer(seq)) for _, p, _ in classes)


rng = np.random.default_rng(3)


def shuffled(seq, n):
    a = np.array(list(seq))
    return [''.join(rng.permutation(a)) for _ in range(n)]


rx_used = [x for x in rx if x[0] in used]
rows = []
for acc in prot:
    s = seqs[acc]
    obs_all, obs_used = scan(s), scan(s, rx_used)
    sh = np.array([scan(x) for x in shuffled(s, 200)])
    rows.append(dict(Gene=t.Gene.get(acc), Length=len(s), ELM_server_instances=int((e.UniProt_ID == acc).sum()), regex_matches=obs_all,
                     regex_matches_classes_reported_by_server=obs_used, shuffled_mean=sh.mean(), shuffled_sd=sh.std(),
                     observed_over_shuffled=obs_all / sh.mean(), z=(obs_all - sh.mean()) / sh.std(),
                     empirical_p=(np.sum(sh >= obs_all) + 1) / (len(sh) + 1)))
Sx = pd.DataFrame(rows).sort_values('observed_over_shuffled', ascending=False)
Sx.to_csv(RES / 'motif_shuffled_control_most_disordered.tsv', sep='\t', index=False)
say(Sx.round(2).to_string(index=False))
say(f'server count vs own scan across the {len(Sx)} proteins: Pearson r = {stats.pearsonr(Sx.ELM_server_instances, Sx.regex_matches)[0]:.3f}')
say(f'pooled over the {len(Sx)} proteins: observed {Sx.regex_matches.sum()} matches, shuffled expectation {Sx.shuffled_mean.sum():.0f}; ratio {Sx.regex_matches.sum() / Sx.shuffled_mean.sum():.2f}; proteins with more matches than 95% of their shuffles: {int((Sx.empirical_p < 0.05).sum())} of {len(Sx)}')

# same scan for every TNTome protein (20 shuffles each)
rows = []
for acc, s in seqs.items():
    if acc not in t.index or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+', s):
        continue
    sh = np.mean([scan(x) for x in shuffled(s, 20)])
    rows.append((acc, len(s), scan(s), sh))
A = pd.DataFrame(rows, columns=['UniProt_ID', 'Length', 'regex_matches', 'shuffled_mean'])
A['density_per_100'] = A.regex_matches / A.Length * 100
A['shuffled_density_per_100'] = A.shuffled_mean / A.Length * 100
A['ratio'] = A.regex_matches / A.shuffled_mean
A['Disorder_Classification'] = A.UniProt_ID.map(t.Disorder_Classification)
A['PPIDR'] = A.UniProt_ID.map(t.PPIDR_MDP)
A['Gene'] = A.UniProt_ID.map(t.Gene)
A.to_csv(RES / 'motif_scan_all_tntome.tsv', sep='\t', index=False)
g = A.groupby('Disorder_Classification').agg(n=('ratio', 'size'), median_density=('density_per_100', 'median'), median_shuffled_density=('shuffled_density_per_100', 'median'),
                                             median_ratio=('ratio', 'median')).reindex(CLASS_ORDER)
g.to_csv(RES / 'motif_scan_by_disorder_class.tsv', sep='\t')
say('\nall TNTome proteins, raw regular-expression matches per 100 residues:')
say(g.round(2).to_string())
say(f'density vs PPIDR: Spearman rho = {stats.spearmanr(A.density_per_100, A.PPIDR, nan_policy="omit")[0]:.3f}; shuffled density vs PPIDR: rho = {stats.spearmanr(A.shuffled_density_per_100, A.PPIDR, nan_policy="omit")[0]:.3f}; '
    f'observed/shuffled ratio vs PPIDR: rho = {stats.spearmanr(A.ratio, A.PPIDR, nan_policy="omit")[0]:.3f} (p = {stats.spearmanr(A.ratio, A.PPIDR, nan_policy="omit")[1]:.1e})')
top = A[A.UniProt_ID.isin(prot)]
say(f'the {len(top)} proteins: median density {top.density_per_100.median():.1f} vs {A[A.Disorder_Classification == "Mostly Ordered"].density_per_100.median():.1f} for mostly ordered proteins and {A.density_per_100.median():.1f} for the whole TNTome; '
    f'percentile of AKAP12 density within the TNTome: {(A.density_per_100 < A[A.Gene == "AKAP12"].density_per_100.iloc[0]).mean() * 100:.0f}')
(RES / 'motif_report.txt').write_text('\n'.join(L) + '\n')
