#!/usr/bin/env python3
"""Network robustness, non-randomness, communities and the full-TNTome network
(Section 3.7 of the paper; Supplementary Table S2). Uses the STRING v12.0 tables written by 11_string_api.py.
Outputs: results/network_*.tsv, results/network_report.txt
"""
import sys, itertools
import numpy as np, pandas as pd, networkx as nx
from networkx.algorithms.community import louvain_communities, modularity
from scipy import stats
from scipy.special import comb
from common import RES, protein_table, bh

TAG = sys.argv[1] if len(sys.argv) > 1 else 'v12_0'
t = protein_table()
mp = pd.read_csv(RES / f'string_mapping_full_tntome_{TAG}.tsv', sep='\t')
t = t.merge(mp[['UniProt_ID', 'stringId', 'preferredName']], on='UniProt_ID', how='left')
by_sid = t.dropna(subset=['stringId']).sort_values('Mean_iBAQ', ascending=False).drop_duplicates('stringId').set_index('stringId')
full_e = pd.read_csv(RES / f'string_edges_full_tntome_{TAG}.tsv', sep='\t')
drv_e = pd.read_csv(RES / f'string_edges_drivers_{TAG}.tsv', sep='\t')
is_drv = (by_sid.Disorder_Classification == 'Highly Disordered') & (by_sid.LLPS_driver == True)
dids = set(by_sid.index[is_drv])
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


def graph(e, nodes=None):
    g = nx.Graph()
    if nodes is not None:
        g.add_nodes_from(nodes)
    g.add_weighted_edges_from(zip(e.stringId_A, e.stringId_B, e.score))
    return g


def hubs(g):
    d = pd.Series(dict(g.degree()))
    d = d[d > 0]
    return set(d[d >= d.quantile(0.9)].index), d


say(f'=== STRING {TAG}: driver network at different evidence thresholds ===')
G = graph(drv_e, sorted(dids))      # sorted: the node order must not depend on set iteration, which differs between runs
h0, d0 = hubs(G)
rows = []
for lab, e in [('combined >= 0.4 (manuscript)', drv_e), ('combined >= 0.7', drv_e[drv_e.score >= 0.7]), ('combined >= 0.9', drv_e[drv_e.score >= 0.9]),
               ('experimental channel >= 0.4', drv_e[drv_e.escore >= 0.4]), ('experimental channel >= 0.7', drv_e[drv_e.escore >= 0.7]),
               ('experimental or curated database >= 0.4', drv_e[(drv_e.escore >= 0.4) | (drv_e.dscore >= 0.4)]),
               ('without text mining (other channels combined >= 0.4)', drv_e[1 - (1 - drv_e.escore) * (1 - drv_e.dscore) * (1 - drv_e.ascore) * (1 - drv_e.nscore) * (1 - drv_e.fscore) * (1 - drv_e.pscore) >= 0.4])]:
    g = graph(e)
    h, d = hubs(g)
    common = d.index.intersection(d0.index)
    rows.append(dict(network=lab, nodes=g.number_of_nodes(), edges=g.number_of_edges(), mean_degree=d.mean(), n_hubs=len(h),
                     original_hubs_retained=len(h & h0), top21_overlap=len(set(d.nlargest(21).index) & set(d0.nlargest(21).index)),
                     degree_rank_correlation=stats.spearmanr(d[common], d0[common])[0],
                     largest_component=len(max(nx.connected_components(g), key=len)) if g.number_of_nodes() else 0))
T = pd.DataFrame(rows)
T.to_csv(RES / f'network_thresholds_{TAG}.tsv', sep='\t', index=False)
say(T.round(3).to_string(index=False))
say('hubs (top decile by degree):', ', '.join(f'{g} {v}' for v, g in sorted(((int(d0[i]), str(by_sid.Gene.get(i, i))) for i in h0), key=lambda x: (-x[0], x[1]))))

# ------------------------------------------------------------------ non-randomness
say('\n=== Is the driver network denser than chance? ===')
pe = pd.read_csv(RES / f'string_ppi_enrichment_drivers_{TAG}.tsv', sep='\t')
say(pe[['background', 'required_score', 'number_of_nodes', 'number_of_edges', 'expected_number_of_edges', 'p_value']].to_string(index=False))
F = graph(full_e, by_sid.index)
A = nx.to_scipy_sparse_array(F, nodelist=list(F.nodes()), weight=None, format='csr')
nodes = np.array(F.nodes())
pos = {n: i for i, n in enumerate(nodes)}
didx = np.array(sorted(pos[n] for n in dids if n in pos))
obs = int(A[didx][:, didx].sum() / 2)
rng = np.random.default_rng(7)
deg = np.asarray(A.sum(axis=1)).ravel()
rand = np.array([A[s][:, s].sum() / 2 for s in (rng.choice(len(nodes), len(didx), replace=False) for _ in range(5000))])
say(f'edges among the {len(didx)} mapped drivers inside the full TNTome network: {obs}; random sets of the same size from the TNTome: mean {rand.mean():.0f}, sd {rand.std():.0f}, 99th percentile {np.percentile(rand, 99):.0f}, maximum {rand.max():.0f}; z = {(obs - rand.mean()) / rand.std():.1f}; sets reaching the observed count: {int((rand >= obs).sum())} of {len(rand)}')
# degree-matched random sets (same number of proteins from each full-network degree decile)
dec = pd.qcut(pd.Series(deg).rank(method='first'), 10, labels=False).values
need = pd.Series(dec[didx]).value_counts()
pool = {k: np.where(dec == k)[0] for k in need.index}
randm = []
for _ in range(5000):
    s = np.concatenate([rng.choice(pool[k], v, replace=False) for k, v in need.items()])
    randm.append(A[s][:, s].sum() / 2)
randm = np.array(randm)
say(f'degree-matched random sets (same spread of overall connectivity): mean {randm.mean():.0f}, sd {randm.std():.0f}; z = {(obs - randm.mean()) / randm.std():.1f}; sets reaching the observed count: {int((randm >= obs).sum())} of {len(randm)}')
gc = G.subgraph(max(nx.connected_components(G), key=len)).copy()
cl_obs = nx.average_clustering(gc)
comm = louvain_communities(gc, weight='weight', seed=11)
q_obs = modularity(gc, comm, weight='weight')
cl_r, q_r = [], []
for s in range(100):
    r = gc.copy()
    nx.double_edge_swap(r, nswap=5 * r.number_of_edges(), max_tries=200 * r.number_of_edges(), seed=s)
    cl_r.append(nx.average_clustering(r))
    q_r.append(modularity(r, louvain_communities(r, seed=11)))
# the rewired networks carry no edge weights, so the observed network is scored the same way: partition and modularity without weights
q_unw = modularity(gc, louvain_communities(gc, weight=None, seed=11), weight=None)
say(f'against 100 degree-preserving rewirings: clustering coefficient {cl_obs:.3f} vs {np.mean(cl_r):.3f} +/- {np.std(cl_r):.3f} (z = {(cl_obs - np.mean(cl_r)) / np.std(cl_r):.1f}); '
    f'modularity {q_unw:.3f} (unweighted) vs {np.mean(q_r):.3f} +/- {np.std(q_r):.3f} (z = {(q_unw - np.mean(q_r)) / np.std(q_r):.1f})')

# ------------------------------------------------------------------ GO helper


def terms(col):
    return col.fillna('').map(lambda s: {x.strip() for x in s.split(';') if x.strip()})


go = {k: terms(by_sid[k]) for k in ('GO_BP_src', 'GO_CC_src', 'GO_MF_src')}


def top_terms(members, universe, k=4):
    out = []
    for col in go:
        g = go[col]
        cnt = pd.Series(list(itertools.chain.from_iterable(g[list(universe)]))).value_counts()
        for term, tot in cnt[cnt >= 5].items():
            a = sum(term in g[m] for m in members)
            if a < 3:
                continue
            b, c = len(members) - a, tot - a
            d = len(universe) - a - b - c
            out.append((term.split(' [GO')[0], a, tot, stats.fisher_exact([[a, b], [c, d]], alternative='greater')[1]))
    if not out:
        return ''
    o = pd.DataFrame(out, columns=['term', 'in', 'tot', 'p'])
    o['fdr'] = bh(o.p.values)
    o = o.sort_values(['p', 'term']).head(k)             # ties are ordered by name, so the output does not vary between runs
    return '; '.join(f'{r.term} ({r["in"]}/{len(members)}, FDR {r.fdr:.1e})' for _, r in o.iterrows())


def describe(comms, universe, label, fname):
    rows = []
    for i, c in enumerate(sorted(comms, key=len, reverse=True), 1):
        d = by_sid.loc[sorted(c)]
        rows.append(dict(community=f'{label}{i}', size=len(c), mean_PPIDR=d.PPIDR_MDP.mean(),
                         pct_highly_disordered=(d.Disorder_Classification == 'Highly Disordered').mean() * 100,
                         n_drivers=int(((d.Disorder_Classification == 'Highly Disordered') & (d.LLPS_driver == True)).sum()),
                         n_driver_hubs=int((d.STRING_Is_Hub == True).sum()),
                         top_localization='; '.join(sorted(d.Localization_primary.value_counts()[lambda v: v == v.max()].index)),      # all locations tied for the first place
                         enriched_GO_terms=top_terms(list(c), list(universe)) if len(c) >= 5 else '',
                         members=', '.join(sorted(d.Gene.fillna(d.index.to_series()).astype(str)))))
    o = pd.DataFrame(rows)
    o.to_csv(RES / fname, sep='\t', index=False)
    return o


say('\n=== Communities in the driver network (Louvain, edge weight = combined score) ===')
qs, ns, ari, moved = [], [], [], []
ref = {n_: i for i, c in enumerate(comm) for n_ in c}
for s in range(50):
    cs = louvain_communities(gc, weight='weight', seed=s)
    qs.append(modularity(gc, cs, weight='weight'))
    ns.append(sum(len(c) >= 5 for c in cs))
    lab = {n_: i for i, c in enumerate(cs) for n_ in c}
    ct = pd.crosstab(pd.Series(ref), pd.Series(lab)).values
    a_, b_, n_tot = comb(ct, 2).sum(), comb(ct.sum(1), 2).sum() * comb(ct.sum(0), 2).sum() / comb(ct.sum(), 2), ct.sum()
    ari.append((a_ - b_) / ((comb(ct.sum(1), 2).sum() + comb(ct.sum(0), 2).sum()) / 2 - b_))
    moved.append(int(n_tot - ct.max(axis=1).sum()))       # proteins outside the best-matching community of the reported partition
say(f'largest component: {gc.number_of_nodes()} proteins, {gc.number_of_edges()} edges; over 50 runs modularity = {np.mean(qs):.3f} +/- {np.std(qs):.3f}, communities of 5 or more proteins: {min(ns)}-{max(ns)}')
say(f'   agreement of the 50 runs with the reported partition (seed 11): adjusted Rand index mean {np.mean(ari):.3f}, minimum {np.min(ari):.3f}; proteins assigned differently: median {np.median(moved):.0f}, maximum {max(moved)} of {gc.number_of_nodes()}')
dc = describe(comm, gc.nodes(), 'D', f'network_communities_drivers_{TAG}.tsv')
cidD = {n_: f'D{i}' for i, c in enumerate(sorted(comm, key=len, reverse=True), 1) for n_ in c}
pd.DataFrame({'stringId': list(cidD), 'UniProt_ID': [by_sid.UniProt_ID[n_] for n_ in cidD], 'Gene': [by_sid.Gene[n_] for n_ in cidD], 'Community_driver_network': list(cidD.values())}) \
    .sort_values(['Community_driver_network', 'Gene']).to_csv(RES / f'network_driver_communities_per_protein_{TAG}.tsv', sep='\t', index=False)
for _, r in dc.iterrows():
    if r['size'] >= 5:
        say(f'  {r.community} (n = {r["size"]}, hubs {r.n_driver_hubs}): {r.enriched_GO_terms}')
        say(f'       members: {r.members[:230]}')

say('\n=== Full TNTome network ===')
Fc = F.subgraph(max(nx.connected_components(F), key=len)).copy()
dF = pd.Series(dict(F.degree()))
say(f'proteins mapped {F.number_of_nodes()}, connected {int((dF > 0).sum())}, edges {F.number_of_edges()}, mean degree {dF.mean():.1f}, median {dF.median():.0f}, density {nx.density(F):.4f}, largest component {Fc.number_of_nodes()}')
by_sid['Degree_full_network'] = dF
for lab, m in [('predicted drivers', is_drv), ('all other proteins', ~is_drv)]:
    say(f'   degree in the full network, {lab}: median {dF[by_sid.index[m]].median():.0f}, mean {dF[by_sid.index[m]].mean():.1f}')
say(f'   Mann-Whitney p = {stats.mannwhitneyu(dF[by_sid.index[is_drv]], dF[by_sid.index[~is_drv]]).pvalue:.2e}; degree vs PPIDR over all proteins: Spearman rho = {stats.spearmanr(dF[by_sid.index], by_sid.PPIDR_MDP, nan_policy="omit")[0]:.3f}')
say('   median full-network degree by disorder class:', by_sid.groupby('Disorder_Classification').Degree_full_network.median().round(0).to_dict())
ed = full_e.assign(a=full_e.stringId_A.isin(dids), b=full_e.stringId_B.isin(dids))
say(f'   edges driver-driver {int((ed.a & ed.b).sum())}, driver-other {int((ed.a ^ ed.b).sum())}, other-other {int((~ed.a & ~ed.b).sum())}')
topF = dF.nlargest(25)
say('   25 most connected proteins of the full network:', ', '.join(f'{by_sid.Gene[i]} {int(v)}' for i, v in topF.items()))
say(f'   of these, highly disordered: {int((by_sid.loc[topF.index].Disorder_Classification == "Highly Disordered").sum())}; driver-network hubs among them: {int((by_sid.loc[topF.index].STRING_Is_Hub == True).sum())}')
commF = louvain_communities(Fc, weight='weight', seed=11)
say(f'   Louvain communities (5 or more proteins): {sum(len(c) >= 5 for c in commF)}; modularity = {modularity(Fc, commF, weight="weight"):.3f}')
fc = describe(commF, Fc.nodes(), 'F', f'network_communities_full_{TAG}.tsv')
for _, r in fc.iterrows():
    if r['size'] >= 10:
        say(f'  {r.community} (n = {r["size"]}; highly disordered {r.pct_highly_disordered:.0f}%; drivers {r.n_drivers}; driver hubs {r.n_driver_hubs}; mostly {r.top_localization}): {r.enriched_GO_terms[:260]}')
cid = {n: f'F{i}' for i, c in enumerate(sorted(commF, key=len, reverse=True), 1) for n in c}

say('\n=== TNT regulators (tetraspanins, integrins and partners) in the full network ===')
reg = by_sid[by_sid.Gene.fillna('').str.match(r'^(CD9|CD81|CD63|CD151|CD82|TSPAN\d+|PTGFRN|IGSF8|CD44|ITGB\d+|ITGA\d+|MYO10|TNFAIP2|RALA|CDC42|RAC1|LST1|EZR|MSN|RDX|GJA1|CTNNB1|CDH2|EPS8|BAIAP2|FSCN1|VASP)$')]
rows = []
for sidx, r in reg.iterrows():
    nb = list(F.neighbors(sidx)) if sidx in F else []
    d = by_sid.loc[nb]
    dn = d[(d.Disorder_Classification == 'Highly Disordered') & (d.LLPS_driver == True)]
    rows.append(dict(Gene=r.Gene, UniProt_ID=r.UniProt_ID, PPIDR=r.PPIDR_MDP, disorder_class=r.Disorder_Classification, vesicle_comparison=r.Vesicle_comparison,
                     community=cid.get(sidx, ''), degree=len(nb), neighbours_highly_disordered=int((d.Disorder_Classification == 'Highly Disordered').sum()),
                     neighbours_predicted_drivers=len(dn), neighbours_driver_hubs=int((d.STRING_Is_Hub == True).sum()),
                     driver_neighbours=', '.join(sorted(dn.Gene.astype(str)))))
R = pd.DataFrame(rows).sort_values('degree', ascending=False)
R.to_csv(RES / f'network_tnt_regulators_{TAG}.tsv', sep='\t', index=False)
say(R.drop(columns=['driver_neighbours', 'UniProt_ID']).round(1).to_string(index=False))
tet = [s for s, r in reg.iterrows() if r.Gene in ('CD9', 'CD81', 'CD63', 'CD151')]
core = set(tet) | set().union(*[set(F.neighbors(s)) for s in tet])
d = by_sid.loc[sorted(core)]
say(f'tetraspanin neighbourhood (CD9, CD81, CD63, CD151 and direct partners): {len(core)} proteins; highly disordered {int((d.Disorder_Classification == "Highly Disordered").sum())} ({(d.Disorder_Classification == "Highly Disordered").mean() * 100:.1f}%); predicted drivers {int(((d.Disorder_Classification == "Highly Disordered") & (d.LLPS_driver == True)).sum())}; median PPIDR {d.PPIDR_MDP.median():.1f}; communities {dict(sorted(d.index.map(cid).value_counts().items()))}')
exp_hd = (by_sid.Disorder_Classification == 'Highly Disordered').mean()
k = int((d.Disorder_Classification == 'Highly Disordered').sum())
say(f'   expected share of highly disordered proteins = {exp_hd * 100:.1f}%; binomial p = {stats.binomtest(k, len(d), exp_hd).pvalue:.2e}')
sp = [nx.shortest_path_length(F, a, b) for a in tet for b in h0 if a in F and b in F and nx.has_path(F, a, b)]
say(f'   shortest path from a tetraspanin to a driver hub: median {np.median(sp):.0f} steps (range {min(sp)}-{max(sp)}); direct tetraspanin-hub edges: {sum(v == 1 for v in sp)}')

say('\n=== Degree versus disorder inside the driver network (no hub/non-hub split) ===')
dd = by_sid.loc[d0.index]
for lab, col in [('PPIDR', 'PPIDR_MDP'), ('pLLPS', 'pLLPS'), ('log10 iBAQ', 'Log10_iBAQ'), ('length', 'Length')]:
    r = stats.spearmanr(d0, dd[col], nan_policy='omit')
    say(f'   degree vs {lab}: Spearman rho = {r[0]:.3f}, p = {r[1]:.3g}')

# ------------------------------------------------------------------ edge tables for the supplement
for e, name in [(drv_e, f'S_edges_driver_network_{TAG}.tsv'), (full_e, f'S_edges_full_tntome_network_{TAG}.tsv')]:
    o = e.assign(UniProt_A=e.stringId_A.map(by_sid.UniProt_ID), UniProt_B=e.stringId_B.map(by_sid.UniProt_ID))
    o = o[['UniProt_A', 'UniProt_B', 'preferredName_A', 'preferredName_B', 'score', 'escore', 'dscore', 'tscore', 'ascore', 'nscore', 'fscore', 'pscore']]
    o.columns = ['UniProt_A', 'UniProt_B', 'Gene_A', 'Gene_B', 'combined_score', 'experimental', 'database', 'textmining', 'coexpression', 'neighborhood', 'fusion', 'cooccurrence']
    o.to_csv(RES / name, sep='\t', index=False)
by_sid[['UniProt_ID', 'Gene', 'Degree_full_network']].assign(Community_full_network=by_sid.index.map(cid)).to_csv(RES / f'network_full_degree_{TAG}.tsv', sep='\t')
(RES / f'network_report_{TAG}.txt').write_text('\n'.join(L) + '\n')
