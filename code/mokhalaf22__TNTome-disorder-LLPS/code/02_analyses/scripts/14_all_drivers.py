#!/usr/bin/env python3
"""What changes when predicted LLPS drivers are called over the whole TNTome instead of only inside
the highly disordered class (Sections 3.4 and 3.7 of the paper).

  D219 = drivers inside the highly disordered class (the set of the network analysis, Section 3.7)
  D330 = every TNTome protein with pLLPS >= 0.60
  D111 = the drivers outside the highly disordered class

Compartments, GO enrichment against the TNTome, localization, role classes and the interaction
network (STRING v12.0 edges of the full TNTome, written by 11_string_api.py) are repeated for D330.
Outputs: results/alldrivers_*.tsv, results/alldrivers_report.txt
"""
import itertools
import numpy as np, pandas as pd, networkx as nx
from networkx.algorithms.community import louvain_communities, modularity
from scipy import stats
from common import RES, CLASS_ORDER, protein_table, bh

TAG = 'v12_0'
t = protein_table()
t = t.merge(pd.read_csv(RES / 'role_class_per_protein.tsv', sep='\t'), on='UniProt_ID', how='left')
t['HD'] = t.Disorder_Classification == 'Highly Disordered'
t['SC'] = t.pLLPS.notna()
t['D330'] = t.pLLPS >= 0.6
t['D219'] = t.HD & t.D330
t['D111'] = ~t.HD & t.D330
L = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    L.append(s)


say(f'drivers over the whole TNTome: {int(t.D330.sum())} of {int(t.SC.sum())} scored; inside the highly disordered class {int(t.D219.sum())}; outside {int(t.D111.sum())}')

# ---------------------------------------------------------------- compartments
flags = {'Nuclear': 'Is_Nuclear', 'Cytoskeletal': 'Is_Cytoskeletal', 'Membrane': 'Is_Membrane', 'Exosome': 'Is_Exosome', 'Ribosomal': 'Is_Ribosomal', 'Mitochondrial': 'Is_Mitochondrial'}


def table(g, r, label):
    rows = []
    for name, col in flags.items():
        a, b = int(g[col].sum()), int((~g[col].astype(bool)).sum())
        c, d = int(r[col].sum()), int((~r[col].astype(bool)).sum())
        rows.append(dict(comparison=label, compartment=name, group_in=a, group_out=b, rest_in=c, rest_out=d, group_pct=a / (a + b) * 100, rest_pct=c / (c + d) * 100,
                         odds_ratio=(a * d) / (b * c) if b * c else np.inf, fisher_p=stats.fisher_exact([[a, b], [c, d]])[1]))
    o = pd.DataFrame(rows)
    o['fdr'] = bh(o.fisher_p.values)
    return o


s = t[t.SC]
T = pd.concat([table(s[s.D219], t[~t.D219], f'D219: drivers in the highly disordered class ({int(t.D219.sum())}) vs all other TNTome proteins ({int((~t.D219).sum())})'),
               table(s[s.D330], s[~s.D330], f'D330: all drivers ({int(s.D330.sum())}) vs all scored non-drivers ({int((~s.D330).sum())})'),
               table(s[s.D111], s[~s.HD & ~s.D330], f'D111: drivers outside the highly disordered class ({int(s.D111.sum())}) vs non-drivers outside it ({int((~s.HD & ~s.D330).sum())})')])
T.to_csv(RES / 'alldrivers_compartments.tsv', sep='\t', index=False)
say('\n=== Compartment tables (Fisher exact, BH over six compartments) ===')
for lab, d in T.groupby('comparison', sort=False):
    say(lab)
    say(d.drop(columns='comparison').round(3).to_string(index=False))

# ---------------------------------------------------------------- localization and role
say('\n=== Drivers by curated location and by role class ===')
rows = []
for col in ['Localization_primary', 'Role_class']:
    for k, d in s.groupby(col):
        rows.append(dict(grouping=col, group=k, n_scored=len(d), drivers_all=int(d.D330.sum()), pct_drivers_all=d.D330.mean() * 100,
                         drivers_in_HD_class=int(d.D219.sum()), drivers_outside_HD_class=int(d.D111.sum()), median_pLLPS=d.pLLPS.median(), median_PPIDR=d.PPIDR_MDP.median()))
G = pd.DataFrame(rows)
G.to_csv(RES / 'alldrivers_by_location_and_role.tsv', sep='\t', index=False)
say(G.round(1).to_string(index=False))
for col in ['Localization_primary', 'Role_class']:
    chi = stats.chi2_contingency(pd.crosstab(s[col], s.D330))
    say(f'driver share differs by {col}: chi-square p = {chi[1]:.1e}')

# ---------------------------------------------------------------- GO enrichment against the TNTome
say('\n=== GO enrichment against the TNTome background: D219 versus D330 ===')


def go(mask, universe):
    rows = []
    u = t[universe]
    m = mask[universe]
    for ont, col in [('Biological process', 'GO_BP_src'), ('Cellular component', 'GO_CC_src'), ('Molecular function', 'GO_MF_src')]:
        sets = u[col].fillna('').map(lambda x: {y.strip() for y in x.split(';') if y.strip()})
        cnt = pd.Series(list(itertools.chain.from_iterable(sets))).value_counts()
        for term, tot in cnt[cnt >= 10].items():
            has = sets.map(lambda x: term in x)
            a, c = int((has & m).sum()), int((has & ~m).sum())
            b, d = int(m.sum()) - a, int((~m).sum()) - c
            rows.append(dict(ontology=ont, term=term, group_with_term=a, group_total=a + b, others_with_term=c, others_total=c + d,
                             odds_ratio=(a * d) / (b * c) if b * c else np.inf, p=stats.fisher_exact([[a, b], [c, d]])[1]))
    e = pd.DataFrame(rows)
    e['fdr'] = bh(e.p.values)
    return e.sort_values(['p', 'ontology', 'term'])          # ties ordered by name, so the table does not vary between runs


E219 = go(t.D219, pd.Series(True, index=t.index))
E330 = go(t.D330, t.SC)
E111 = go(t.D111, t.SC & ~t.HD)
E330.to_csv(RES / 'alldrivers_GO_D330_vs_tntome.tsv', sep='\t', index=False)
E111.to_csv(RES / 'alldrivers_GO_D111_vs_non_HD.tsv', sep='\t', index=False)
s219, s330 = E219[(E219.fdr < 0.05) & (E219.odds_ratio > 1)], E330[(E330.fdr < 0.05) & (E330.odds_ratio > 1)]
say(f'enriched terms (FDR < 0.05): D219 {len(s219)}; D330 {len(s330)}; shared {len(set(s219.term) & set(s330.term))}; '
    f'depleted: D219 {int(((E219.fdr < 0.05) & (E219.odds_ratio < 1)).sum())}; D330 {int(((E330.fdr < 0.05) & (E330.odds_ratio < 1)).sum())}')
say('  top enriched for D330:')
for _, r in s330.head(16).iterrows():
    say(f'     {r.term.split(" [GO")[0][:58]:58s} {r.group_with_term:3d}/{r.group_total} vs {r.others_with_term:3d}/{r.others_total}  OR {r.odds_ratio:5.2f}  FDR {r.fdr:.1e}')
say('  enriched for D219 but not for D330: ' + ('; '.join(x.split(' [GO')[0] for x in s219[~s219.term.isin(s330.term)].term.head(12)) or 'none'))
say('  enriched for D330 but not for D219: ' + ('; '.join(x.split(' [GO')[0] for x in s330[~s330.term.isin(s219.term)].term.head(12)) or 'none'))
s111 = E111[E111.fdr < 0.05]
say(f'  drivers outside the highly disordered class against the other proteins outside it: {len(s111)} significant terms; '
    + '; '.join(f'{r.term.split(" [GO")[0]} (OR {r.odds_ratio:.1f}, FDR {r.fdr:.1e})' for _, r in s111.head(10).iterrows()))

# ---------------------------------------------------------------- network
say(f'\n=== Interaction network of all drivers (STRING {TAG.replace("_", ".")}, combined score >= 0.4) ===')
mp = pd.read_csv(RES / f'string_mapping_full_tntome_{TAG}.tsv', sep='\t')
x = t.merge(mp[['UniProt_ID', 'stringId']], on='UniProt_ID', how='left').dropna(subset=['stringId']).sort_values('Mean_iBAQ', ascending=False).drop_duplicates('stringId').set_index('stringId')
fe = pd.read_csv(RES / f'string_edges_full_tntome_{TAG}.tsv', sep='\t')
F = nx.Graph()
F.add_nodes_from(x.index)
F.add_weighted_edges_from(zip(fe.stringId_A, fe.stringId_B, fe.score))


def sub(G, nodes):
    """Subgraph with a fixed node order. G.subgraph() iterates a small node set in set order, which changes from run to run and changes the result of the Louvain algorithm."""
    nodes = sorted(nodes)
    keep = set(nodes)
    H = nx.Graph()
    H.add_nodes_from(nodes)
    H.add_weighted_edges_from((a, b, d['weight']) for a, b, d in G.edges(data=True) if a in keep and b in keep)
    return H


def describe(mask, label):
    ids = [i for i in x.index[mask]]
    g = sub(F, ids)
    d = pd.Series(dict(g.degree()))
    con = d[d > 0]
    h = set(con[con >= con.quantile(0.9)].index)
    return g, con, h, dict(network=label, proteins_mapped=len(ids), connected=len(con), edges=g.number_of_edges(), mean_degree=con.mean(), density=nx.density(g.subgraph(con.index)),
                           largest_component=len(max(nx.connected_components(g), key=len)), clustering=nx.average_clustering(g.subgraph(con.index)), n_hubs=len(h))


g219, d219, h219, r219 = describe(x.D219, 'D219')
g330, d330, h330, r330 = describe(x.D330, 'D330')
N = pd.DataFrame([r219, r330])
ms_hubs = set(x.index[x.STRING_Is_Hub == True])
N['manuscript_hubs_among_hubs'] = [len(h219 & ms_hubs), len(h330 & ms_hubs)]
N.to_csv(RES / 'alldrivers_network_summary.tsv', sep='\t', index=False)
say(N.round(3).to_string(index=False))
say('hubs of the all-driver network (top decile by degree; * = not a hub of the submitted network; + = outside the highly disordered class): '
    + ', '.join(f'{x.Gene[i]}{"" if i in ms_hubs else "*"}{"+" if not x.HD[i] else ""} {int(d330[i])}' for i in sorted(h330, key=lambda i: (-d330[i], x.Gene[i]))))
say(f'manuscript hubs: {len(ms_hubs)}; still in the top decile of the all-driver network: {len(ms_hubs & h330)}; lost: {", ".join(sorted(x.Gene[i] for i in ms_hubs - h330)) or "none"}')
common = d219.index.intersection(d330.index)
say(f'degree of the D219 proteins in the two networks: Spearman rho = {stats.spearmanr(d219[common], d330[common])[0]:.3f}')

# density against chance: same-size and degree-matched random sets from the TNTome
A = nx.to_scipy_sparse_array(F, nodelist=list(F.nodes()), weight=None, format='csr')
nodes = list(F.nodes())
pos = {n: i for i, n in enumerate(nodes)}
deg = np.asarray(A.sum(axis=1)).ravel()
dec = pd.qcut(pd.Series(deg).rank(method='first'), 10, labels=False).values
rng = np.random.default_rng(7)
rows = []
for lab, mask in [('D219', x.D219), ('D330', x.D330), ('D111', x.D111)]:
    idx = np.array([pos[i] for i in x.index[mask]])
    obs = int(A[idx][:, idx].sum() / 2)
    r1 = np.array([A[q][:, q].sum() / 2 for q in (rng.choice(len(nodes), len(idx), replace=False) for _ in range(2000))])
    need = pd.Series(dec[idx]).value_counts()
    byd = {k: np.where(dec == k)[0] for k in range(10)}
    r2 = np.array([A[q][:, q].sum() / 2 for q in (np.concatenate([rng.choice(byd[k], n, replace=False) for k, n in need.items()]) for _ in range(2000))])
    rows.append(dict(set=lab, proteins=len(idx), edges_observed=obs, random_mean=r1.mean(), random_sd=r1.std(), z_random=(obs - r1.mean()) / r1.std(), random_sets_reaching=int((r1 >= obs).sum()),
                     degree_matched_mean=r2.mean(), degree_matched_sd=r2.std(), z_degree_matched=(obs - r2.mean()) / r2.std(), degree_matched_sets_reaching=int((r2 >= obs).sum())))
R = pd.DataFrame(rows)
R.to_csv(RES / 'alldrivers_network_vs_random.tsv', sep='\t', index=False)
say('\nedges inside each set compared with 2,000 random TNTome sets of the same size (and of the same degree profile):')
say(R.round(1).to_string(index=False))
# do the drivers outside the highly disordered class attach to the D219 network?
i111, i219 = [pos[i] for i in x.index[x.D111]], np.array([pos[i] for i in x.index[x.D219]])
k = np.asarray(A[i111][:, i219].sum(axis=1)).ravel()
oth = [pos[i] for i in x.index[~x.D330 & x.SC]]
k0 = np.asarray(A[oth][:, i219].sum(axis=1)).ravel()
say(f'edges from each driver outside the highly disordered class to the D219 proteins: median {np.median(k):.0f} (mean {k.mean():.1f}); for non-driver proteins: median {np.median(k0):.0f} (mean {k0.mean():.1f}); '
    f'Mann-Whitney p = {stats.mannwhitneyu(k, k0).pvalue:.1e}; as a share of own degree: {np.nanmean(k / np.maximum(deg[i111], 1)) * 100:.1f}% vs {np.nanmean(k0 / np.maximum(deg[oth], 1)) * 100:.1f}%')

# communities of the all-driver network
con = sub(g330, d330.index)
parts = [louvain_communities(con, weight='weight', seed=sd, resolution=1.0) for sd in range(25)]
q = [modularity(con, p_, weight='weight') for p_ in parts]
best = parts[int(np.argmax(q))]
say(f'\ncommunities of the all-driver network (Louvain, 25 seeds): modularity {np.mean(q):.3f} +/- {np.std(q):.3f}; {len([c for c in best if len(c) >= 5])} communities of 5 or more proteins')
rows, member = [], {}
for n_, c_ in enumerate(sorted(best, key=len, reverse=True), 1):
    for i in c_:
        member[i] = n_
    if len(c_) < 5:
        continue
    d = x.loc[sorted(c_)]
    top = sorted(c_, key=lambda i: (-d330[i], x.Gene[i]))[:10]
    rows.append(dict(community=n_, size=len(c_), from_D219=int(d.D219.sum()), from_D111=int(d.D111.sum()), manuscript_hubs=int((d.STRING_Is_Hub == True).sum()),
                     top_role=d.Role_class.value_counts().index[0], top_location=d.Localization_primary.value_counts().index[0], most_connected=', '.join(x.Gene[i] for i in top)))
C = pd.DataFrame(rows)
C.to_csv(RES / 'alldrivers_network_communities.tsv', sep='\t', index=False)
say(C.to_string(index=False))
x.assign(community_all_driver_network=x.index.map(member))[x.D330][['UniProt_ID', 'Gene', 'PPIDR_MDP', 'Disorder_Classification', 'pLLPS', 'D219', 'community_all_driver_network']].assign(
    degree_all_driver_network=lambda v: v.index.map(d330).fillna(0).astype(int)).to_csv(RES / 'alldrivers_network_nodes.tsv', sep='\t', index=False)
e = fe[fe.stringId_A.isin(set(g330.nodes())) & fe.stringId_B.isin(set(g330.nodes()))].copy()
e.insert(0, 'Gene_A', e.stringId_A.map(x.Gene)); e.insert(1, 'Gene_B', e.stringId_B.map(x.Gene))
e.to_csv(RES / f'S_edges_all_driver_network_{TAG}.tsv', sep='\t', index=False)
say(f'edge table of the all-driver network written: {len(e)} edges')
(RES / 'alldrivers_report.txt').write_text('\n'.join(L) + '\n')
