#!/usr/bin/env python3
"""Phase-separation control (Table 5 of the paper): FuzDrop on U2OS proteins that
are not in the TNTome.

  python3 07_fuzdrop_control.py make      writes server_inputs/fuzdrop_u2os_control_sample.fasta
  python3 07_fuzdrop_control.py analyse   needs results/fuzdrop_u2os_control.csv (the FuzDrop scores of that file, see README)

Sample design. FuzDrop takes about 5 s per protein, so the 6,182 control proteins are sampled.
Strata are the whole-cell abundance strata of 06_u2os_control_analysis.py (deciles of the TNTome
copy numbers). Every control protein of the sparse high-abundance strata (4-10) is taken, 200 at
random from strata 2 and 3, and 400 from stratum 1, which holds most of the proteome. Known sampling
fractions give both an abundance-matched comparison (within strata) and a weighted estimate for the
whole control. Thirty TNTome proteins scored earlier are appended to check that FuzDrop still
returns the same values. The file is in random order, so a partial run stays usable.
"""
import sys, random
import numpy as np, pandas as pd
from scipy import stats
from Bio import SeqIO
from common import PART1, RES, SERVER, CLASS_ORDER, protein_table

mode = sys.argv[1] if len(sys.argv) > 1 else 'make'
t = protein_table()
st = pd.read_csv(RES / 'u2os_control_strata_membership.tsv', sep='\t')
c = pd.read_csv(RES / 'u2os_control_ridao.tsv', sep='\t')
TAKE = {1: 400, 2: 200, 3: 200}

if mode == 'make':
    seqs = {r.id.split('|')[1]: str(r.seq) for r in SeqIO.parse(SERVER / 'u2os_control_beck2011.fasta', 'fasta')}
    ctrl = st[(st.set == 'control') & st.acc.isin(seqs)]
    ctrl = ctrl[ctrl.acc.map(lambda a: 50 <= len(seqs[a]))]
    rng = random.Random(42)
    pick, rows = [], []
    for s, d in ctrl.groupby('stratum'):
        accs = sorted(d.acc)
        k = min(TAKE.get(s, len(accs)), len(accs))
        chosen = rng.sample(accs, k)
        pick += chosen
        rows.append(dict(stratum=s, control_proteins=len(accs), sampled=k, sampling_fraction=k / len(accs)))
    D = pd.DataFrame(rows)
    D.to_csv(SERVER / 'fuzdrop_u2os_control_sample_design.tsv', sep='\t', index=False)
    # repeatability set: 15 from the final run and 15 from the January run, spread over the score range
    tn = {(r.id.split('|')[1] if '|' in r.id else r.id): str(r.seq) for r in SeqIO.parse(PART1 / 'sequences' / 'tnt_proteins.fasta', 'fasta')}
    rep = []
    for src in ['final run (highly disordered set)', 'January 2026 run']:
        d = t[(t.pLLPS_source == src) & (t.Length >= 50) & (t.Length <= 1500)].sort_values('pLLPS')
        rep += d.iloc[np.linspace(0, len(d) - 1, 15).round().astype(int)].UniProt_ID.tolist()
    order = pick + rep
    rng.shuffle(order)
    with open(SERVER / 'fuzdrop_u2os_control_sample.fasta', 'w') as f:
        for a in order:
            f.write(f'>{a}\n{seqs.get(a) or tn[a]}\n')
    pd.DataFrame({'UniProt_ID': rep}).merge(t[['UniProt_ID', 'Gene', 'pLLPS', 'pLLPS_source']]).to_csv(SERVER / 'fuzdrop_repeatability_set.tsv', sep='\t', index=False)
    Ls = pd.Series([len(seqs.get(a) or tn[a]) for a in order])
    print(D.round(3).to_string(index=False))
    print(f'written: {len(order)} sequences ({len(pick)} control + {len(rep)} repeats); length {Ls.min()}-{Ls.max()}, median {Ls.median():.0f}; at about 5 s each: {len(order) * 4.9 / 60:.0f} minutes')
    sys.exit()

# ------------------------------------------------------------------ analyse
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


f = pd.read_csv(RES / 'fuzdrop_u2os_control.csv')
f['p'] = pd.to_numeric(f.pLLPS_Score, errors='coerce')
f = f.dropna(subset=['p']).drop_duplicates('UniProt_ID')
rep = pd.read_csv(SERVER / 'fuzdrop_repeatability_set.tsv', sep='\t').merge(f[['UniProt_ID', 'p']], on='UniProt_ID')
if len(rep):
    say(f'repeatability: {len(rep)} TNTome proteins scored again; identical to 0.001: {int((abs(rep.p - rep.pLLPS) < 0.0011).sum())}; largest difference {abs(rep.p - rep.pLLPS).max():.4f}; '
        f'driver call changed for {int(((rep.p >= 0.6) != (rep.pLLPS >= 0.6)).sum())}')
design = pd.read_csv(SERVER / 'fuzdrop_u2os_control_sample_design.tsv', sep='\t').set_index('stratum')
cs = st[st.set == 'control'].merge(f[['UniProt_ID', 'p']], left_on='acc', right_on='UniProt_ID').merge(c[['acc', 'Disorder_Classification', 'Longest_IDR_Length']], on='acc')
cs['drv'] = cs.p >= 0.6
got = cs.groupby('stratum').size()
cs['w'] = cs.stratum.map(design.control_proteins / got)
tn = st[st.set == 'TNTome'].merge(t[['UniProt_ID', 'pLLPS', 'Disorder_Classification']], left_on='acc', right_on='UniProt_ID').dropna(subset=['pLLPS'])
tn['drv'] = tn.pLLPS >= 0.6
say(f'control proteins scored: {len(cs)} of {int(design.sampled.sum())} sampled; TNTome proteins with abundance and a score: {len(tn)}')
west = np.average(cs.drv, weights=cs.w)
boot = []
rng = np.random.default_rng(3)
for _ in range(4000):
    b = cs.groupby('stratum', group_keys=False).sample(frac=1, replace=True, random_state=int(rng.integers(1e9)))
    boot.append(np.average(b.drv, weights=b.w))
say(f'predicted drivers, unmatched: TNTome {tn.drv.mean() * 100:.1f}% (all scored TNTome proteins {(t.pLLPS >= 0.6).sum() / t.pLLPS.notna().sum() * 100:.1f}%) vs '
    f'whole control, weighted by sampling fraction {west * 100:.1f}% (95% interval {np.percentile(boot, 2.5) * 100:.1f}-{np.percentile(boot, 97.5) * 100:.1f})')
say(f'   median pLLPS: TNTome {tn.pLLPS.median():.3f}; control (weighted) {np.sort(cs.p.values)[np.searchsorted(np.cumsum(cs.w.values[np.argsort(cs.p.values)]) / cs.w.sum(), 0.5)]:.3f}')
rows, num, den, e, v, a_sum = [], 0.0, 0.0, 0.0, 0.0, 0.0
for s in sorted(set(tn.stratum) | set(cs.stratum)):
    a_, b_ = tn[tn.stratum == s], cs[cs.stratum == s]
    rows.append(dict(stratum=s, n_TNTome=len(a_), drivers_TNTome=int(a_.drv.sum()), pct_TNTome=a_.drv.mean() * 100, n_control=len(b_), drivers_control=int(b_.drv.sum()), pct_control=b_.drv.mean() * 100 if len(b_) else np.nan))
    a, bb, cc, dd = a_.drv.sum(), (~a_.drv).sum(), b_.drv.sum(), (~b_.drv).sum()
    n = a + bb + cc + dd
    if min(a + bb, cc + dd) == 0:
        continue
    num += a * dd / n; den += bb * cc / n; a_sum += a; e += (a + bb) * (a + cc) / n
    v += (a + bb) * (cc + dd) * (a + cc) * (bb + dd) / (n ** 2 * (n - 1))
S = pd.DataFrame(rows)
S.to_csv(RES / 'fuzdrop_control_by_abundance_stratum.tsv', sep='\t', index=False)
say('\nby whole-cell abundance stratum (1 = least abundant):'); say(S.round(1).to_string(index=False))
x2 = (abs(a_sum - e) - 0.5) ** 2 / v
say(f'abundance-matched (Cochran-Mantel-Haenszel across strata): odds ratio for being a predicted driver, TNTome vs control = {num / den:.2f}; chi-square {x2:.1f}, p = {stats.chi2.sf(x2, 1):.2e}')
std = sum(S.n_TNTome * S.pct_control.fillna(0)) / S.n_TNTome[S.pct_control.notna()].sum()
say(f'   control driver share standardized to the TNTome abundance profile: {std:.1f}% vs TNTome {tn.drv.mean() * 100:.1f}%')
rows = []
for k in CLASS_ORDER:
    a_, b_ = tn[tn.Disorder_Classification == k], cs[cs.Disorder_Classification == k]
    fe = stats.fisher_exact([[a_.drv.sum(), (~a_.drv).sum()], [b_.drv.sum(), (~b_.drv).sum()]]) if len(a_) and len(b_) else (np.nan, np.nan)
    rows.append(dict(disorder_class=k, n_TNTome=len(a_), pct_drivers_TNTome=a_.drv.mean() * 100, median_pLLPS_TNTome=a_.pLLPS.median(), n_control=len(b_), pct_drivers_control=b_.drv.mean() * 100,
                     median_pLLPS_control=b_.p.median(), odds_ratio=fe[0], fisher_p=fe[1]))
K = pd.DataFrame(rows)
K.to_csv(RES / 'fuzdrop_control_by_disorder_class.tsv', sep='\t', index=False)
say('\nwithin each disorder class (is LLPS propensity higher in the TNTome at equal disorder?):'); say(K.round(3).to_string(index=False))
# weighted control share within each class (estimate for the whole control, not only the sample)
K['pct_drivers_control_weighted'] = [np.average(cs[cs.Disorder_Classification == k].drv, weights=cs[cs.Disorder_Classification == k].w) * 100 for k in CLASS_ORDER]
K.to_csv(RES / 'fuzdrop_control_by_disorder_class.tsv', sep='\t', index=False)
say('   control share weighted to the whole control, by class: ' + '; '.join(f'{k} {v:.1f}%' for k, v in zip(K.disorder_class, K.pct_drivers_control_weighted)))

# ---- adjusted comparisons and sensitivity (same checks as 06_u2os_control_analysis.py) ---------------


def cmh(d, flag, strat):
    num = den = e = v = a_sum = 0.0
    for _, g in d.groupby(strat):
        a = ((g.set == 'TNTome') & g[flag]).sum(); bb = ((g.set == 'TNTome') & ~g[flag]).sum()
        cc = ((g.set == 'control') & g[flag]).sum(); dd = ((g.set == 'control') & ~g[flag]).sum()
        n = a + bb + cc + dd
        if min(a + bb, cc + dd) == 0 or n < 2:
            continue
        num += a * dd / n; den += bb * cc / n
        a_sum += a; e += (a + bb) * (a + cc) / n
        v += (a + bb) * (cc + dd) * (a + cc) * (bb + dd) / (n ** 2 * (n - 1))
    x2 = (abs(a_sum - e) - 0.5) ** 2 / v
    return num / den, x2, stats.chi2.sf(x2, 1)


def van_elteren(d, col, strat):
    num = var = 0.0
    for _, g in d.groupby(strat):
        m = (g.set == 'TNTome').sum(); n = len(g)
        if m == 0 or m == n:
            continue
        r = stats.rankdata(g[col]); w = 1.0 / (n + 1)
        ties = np.unique(g[col], return_counts=True)[1]
        tc = (ties ** 3 - ties).sum() / (n * (n - 1)) if n > 1 else 0
        num += w * (r[(g.set == 'TNTome').values].sum() - m * (n + 1) / 2)
        var += w ** 2 * m * (n - m) / 12 * ((n + 1) - tc)
    z = num / np.sqrt(var)
    return z, 2 * stats.norm.sf(abs(z))


def woolf(d, flag, strat):
    """Woolf test that the odds ratio is the same in every stratum (0.5 added to each cell)."""
    lo, w = [], []
    for _, g in d.groupby(strat):
        a = ((g.set == 'TNTome') & g[flag]).sum() + .5; bb = ((g.set == 'TNTome') & ~g[flag]).sum() + .5
        cc = ((g.set == 'control') & g[flag]).sum() + .5; dd = ((g.set == 'control') & ~g[flag]).sum() + .5
        if min(a + bb, cc + dd) < 2:
            continue
        lo.append(np.log(a * dd / (bb * cc))); w.append(1 / (1 / a + 1 / bb + 1 / cc + 1 / dd))
    lo, w = np.array(lo), np.array(w)
    x2 = (w * (lo - (w * lo).sum() / w.sum()) ** 2).sum()
    return x2, len(lo) - 1, stats.chi2.sf(x2, len(lo) - 1)


st['len_bin'] = pd.qcut(st.Length, 3, labels=False)          # tertiles over all quantified proteins, as in 06_u2os_control_analysis.py
both = pd.concat([tn.assign(score=tn.pLLPS)[['acc', 'set', 'stratum', 'copies', 'Length', 'Disorder_Classification', 'drv', 'score']],
                  cs.assign(score=cs.p)[['acc', 'set', 'stratum', 'copies', 'Length', 'Disorder_Classification', 'drv', 'score']]]).reset_index(drop=True)
both = both.merge(st[['acc', 'len_bin']], on='acc')
both['ab_len'] = both.stratum.astype(str) + '_' + both.len_bin.astype(str)
both['ab_cls'] = both.stratum.astype(str) + '_' + both.Disorder_Classification
both['hi'] = both.score >= 0.6
A = []


def row(label, d, strat):
    o, x2, p_ = cmh(d, 'drv', strat)
    z, pz = van_elteren(d, 'score', strat)
    A.append(dict(analysis=label, n_TNTome=int((d.set == 'TNTome').sum()), n_control=int((d.set == 'control').sum()), pct_drivers_TNTome=d[d.set == 'TNTome'].drv.mean() * 100,
                  CMH_odds_ratio=o, CMH_chi2=x2, CMH_p=p_, van_Elteren_z=z, van_Elteren_p=pz))


row('abundance strata (10)', both, 'stratum')
big = [s for s in sorted(both.stratum.unique()) if (both[both.stratum == s].set == 'control').sum() >= 20]
row(f'strata with at least 20 scored control proteins ({min(big)}-{max(big)})', both[both.stratum.isin(big)], 'stratum')
d = both[both.copies >= both[both.set == 'TNTome'].copies.min()].copy()
e20 = np.quantile(d[d.set == 'TNTome'].copies, np.linspace(0, 1, 21)); e20[0], e20[-1] = -np.inf, np.inf
d['s20'] = np.searchsorted(e20, d.copies, side='right').clip(1, 20)
row('20 finer abundance strata (TNTome ventiles)', d, 's20')
row('abundance stratum x length tertile', both, 'ab_len')
row('abundance stratum x disorder class', both, 'ab_cls')
row('disorder class only', both, 'Disorder_Classification')
AD = pd.DataFrame(A)
AD.to_csv(RES / 'fuzdrop_control_adjusted.tsv', sep='\t', index=False)
say('\nadjusted comparisons (odds ratio for being a predicted driver, TNTome vs control; van Elteren on the pLLPS score, positive z = TNTome higher):')
say(AD.round(4).to_string(index=False))
hx, hdf, hp = woolf(both, 'drv', 'stratum')
say(f'is the odds ratio the same in every abundance stratum? Woolf chi-square {hx:.1f} on {hdf} df, p = {hp:.2e}')
for lab, m in [('strata 1-2 (below 29,000 copies)', both.stratum <= 2), ('strata 3-10', both.stratum >= 3)]:
    o, x2, p_ = cmh(both[m], 'drv', 'stratum')
    say(f'   {lab}: TNTome {both[m & (both.set == "TNTome")].drv.mean() * 100:.1f}% of {int((m & (both.set == "TNTome")).sum())}; odds ratio {o:.2f}, p = {p_:.2e}')
lm = both.groupby('set').Length.median()
say(f'median length of the compared proteins: TNTome {lm["TNTome"]:.0f}, control sample {lm["control"]:.0f}; Spearman pLLPS vs length in the control sample {stats.spearmanr(cs.p, cs.Length)[0]:.2f}')
cs[['acc', 'stratum', 'copies', 'Length', 'PPIDR_MDP', 'Disorder_Classification', 'p', 'drv', 'w']].rename(columns={'p': 'pLLPS', 'drv': 'LLPS_driver', 'w': 'sampling_weight'}).to_csv(
    RES / 'fuzdrop_control_per_protein.tsv', sep='\t', index=False)
(RES / 'fuzdrop_control_report.txt').write_text('\n'.join(L) + '\n')
