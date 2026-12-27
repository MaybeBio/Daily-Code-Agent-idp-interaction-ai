#!/usr/bin/env python3
"""Parse the two RIDAO jobs of December 2026 (MDP mode), with exactly the rules
used for the TNTome (01_protein_table/03_parse_ridao.py): PPIDR = % residues with score >= 0.5,
disordered regions = runs of MDP >= 0.5 at least 4 residues long, CH-CDF quadrants by the signs of
dCDF and dCH.

  job "u2os_control"  U2OS proteins of Beck et al. 2011 that are not in the TNTome (6,182 sequences)
  job "remaining"     771 TNTome proteins submitted a second time: a repeatability check of RIDAO

Outputs: results/u2os_control_ridao.tsv, results/ridao_rerun_tntome.tsv, results/ridao_rerun_report.txt
"""
import os
import numpy as np, pandas as pd
from common import PART2, RES, classify, consensus, master, need

need(PART2 / 'RIDAO', 'The two RIDAO jobs of December 2026 (U2OS control and the repeat run of 771 TNTome proteins)')

COLS = ['VLXT', 'VSL2B', 'VL3', 'IUPred_S', 'IUPred_L', 'PONDR_FIT', 'MDP']
IDX = [2, 3, 4, 5, 6, 7, 9]


def jobs():
    out = {}
    for d in sorted((PART2 / 'RIDAO').iterdir()):
        if (d / 'job.dat').exists() and (d / 'MDP-MODE').is_dir():
            out[(d / 'job.dat').read_text().strip()] = d / 'MDP-MODE'
    return out


def quadrant(dcdf, dch):
    if pd.isna(dcdf) or pd.isna(dch):
        return None
    if dcdf < 0:
        return 'Q3_Disordered' if dch > 0 else 'Q2_Mixed'
    return 'Q4_Unusual' if dch > 0 else 'Q1_Ordered'


def parse(folder):
    summ = pd.read_csv(folder / 'results.tab', sep=',', skipinitialspace=True)
    summ.columns = [c.strip() for c in summ.columns]
    summ['SEQ_ID'] = summ.SEQ_ID.astype(str).str.strip()
    rows = []
    for f in sorted(os.listdir(folder)):
        if not f.endswith('.dat') or f in ('fasta.dat', 'seq.dat'):
            continue
        acc = f[:-4].split('-')[-1]
        a = np.loadtxt(folder / f, comments='#', usecols=IDX, ndmin=2)
        if a.size == 0:
            continue
        server_mdp = a[:, 6].copy()
        a[:, 6] = consensus(a[:, :6])        # mean of the six predictors; the server's MDP column is not used
        mdp = a[:, 6]
        r = dict(acc=acc, Length=len(mdp), Mean_Disorder_MDP=mdp.mean(), PPIDR_server_MDP_column=(server_mdp >= 0.5).mean() * 100,
                 Server_MDP_is_six_predictor_mean=bool(np.abs(server_mdp - mdp).max() < 6e-4))
        r.update({f'PPIDR_{c}': v for c, v in zip(COLS, (a >= 0.5).mean(axis=0) * 100)})
        runs, n = [], 0
        for v in mdp >= 0.5:
            if v:
                n += 1
            else:
                if n >= 4:
                    runs.append(n)
                n = 0
        if n >= 4:
            runs.append(n)
        r.update(N_IDRs=len(runs), Longest_IDR_Length=max(runs) if runs else 0)
        rows.append(r)
    d = pd.DataFrame(rows).merge(summ[['SEQ_ID', 'PER(MDP)', 'PER(VSL2B)', 'dCDF', 'dCH', 'len(seq)']].rename(
        columns={'SEQ_ID': 'acc', 'PER(MDP)': 'RIDAO_summary_PER_MDP', 'PER(VSL2B)': 'RIDAO_summary_PER_VSL2B', 'len(seq)': 'RIDAO_summary_length'}), on='acc', how='left')
    d['Disorder_Classification'] = d.PPIDR_MDP.map(classify)
    d['CH_CDF_Quadrant'] = [quadrant(x, y) for x, y in zip(d.dCDF, d.dCH)]
    return d


J = jobs()
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


c = parse(J['u2os_control'])
c.to_csv(RES / 'u2os_control_ridao.tsv', sep='\t', index=False)
say(f'U2OS control: {len(c)} proteins parsed; length check against RIDAO summary: {int((c.Length == c.RIDAO_summary_length).sum())} identical')
say(f'   PPIDR computed here (>= 0.5) vs RIDAO summary column: identical to 0.01 for {int((abs(c.PPIDR_MDP - c.RIDAO_summary_PER_MDP) < 0.01).sum())}, '
    f'different for {int((abs(c.PPIDR_MDP - c.RIDAO_summary_PER_MDP) >= 0.01).sum())}; class changes: {int((c.PPIDR_MDP.map(classify) != c.RIDAO_summary_PER_MDP.map(classify)).sum())}')
say('   classes:', c.Disorder_Classification.value_counts().to_dict())

r = parse(J['remaining'])
m = master()[['UniProt_ID', 'Percent_Disordered', 'Mean_Disorder_MDP', 'N_IDRs', 'Longest_IDR_Length', 'dCDF', 'dCH', 'Disorder_Classification', 'CH_CDF_Quadrant', 'Seq_Length']]
x = r.merge(m, left_on='acc', right_on='UniProt_ID', suffixes=('_rerun', '_final'))
x['PPIDR_difference'] = x.PPIDR_MDP - x.Percent_Disordered
x.to_csv(RES / 'ridao_rerun_tntome.tsv', sep='\t', index=False)
say(f'\nRepeatability: {len(x)} TNTome proteins scored again in December 2026 and compared with the final-run values')
say(f'   same length: {int((x.Length == x.Seq_Length).sum())}; PPIDR identical to 0.01: {int((x.PPIDR_difference.abs() < 0.01).sum())}; '
    f'largest absolute difference: {x.PPIDR_difference.abs().max():.3f}; Pearson r = {x[["PPIDR_MDP", "Percent_Disordered"]].corr().iloc[0, 1]:.6f}')
say(f'   same disorder class: {int((x.Disorder_Classification_rerun == x.Disorder_Classification_final).sum())}; same CH-CDF quadrant: {int((x.CH_CDF_Quadrant_rerun == x.CH_CDF_Quadrant_final).sum())}; '
    f'largest |dCDF| difference {abs(x.dCDF_rerun - x.dCDF_final).max():.5f}; largest |dCH| difference {abs(x.dCH_rerun - x.dCH_final).max():.5f}')
say(f'   same number of disordered regions: {int((x.N_IDRs_rerun == x.N_IDRs_final).sum())}; same longest region: {int((x.Longest_IDR_Length_rerun == x.Longest_IDR_Length_final).sum())}')
# ---- cross-check: IUPred-long inside RIDAO against the public IUPred2A server (partial cache) ----
cache = RES / 'iupred_cache_u2os'
if cache.is_dir():
    api = {}
    for f in cache.glob('*.txt'):
        v = []
        for line in f.read_text().splitlines():
            if line.startswith('#') or line.startswith('<') or not line.strip():
                continue
            q = line.split()
            try:
                v.append(float(q[2]))
            except (IndexError, ValueError):
                pass
        if v:
            api[f.stem] = (sum(z >= 0.5 for z in v) / len(v) * 100, len(v))
    a = c[c.acc.isin(api)].copy()
    a['api'] = a.acc.map(lambda k: api[k][0]); a['api_len'] = a.acc.map(lambda k: api[k][1])
    same = a[a.api_len == a.Length]
    say(f'\nIUPred-long cross-check: {len(a)} control proteins also scored through the public IUPred2A server; same sequence length for {len(same)}; '
        f'Pearson r of PPIDR = {same[["api", "PPIDR_IUPred_L"]].corr().iloc[0, 1]:.4f}; mean absolute difference {abs(same.api - same.PPIDR_IUPred_L).mean():.2f} percentage points; '
        f'highly disordered by both or neither: {((same.api >= 50) == (same.PPIDR_IUPred_L >= 50)).mean() * 100:.1f}%')
(RES / 'ridao_rerun_report.txt').write_text('\n'.join(L) + '\n')
