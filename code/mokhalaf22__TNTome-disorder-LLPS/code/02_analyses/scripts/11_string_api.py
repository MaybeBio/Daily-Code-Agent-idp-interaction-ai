#!/usr/bin/env python3
"""STRING networks and enrichment at a fixed database version (default 12.0, the version of the paper; pass "current" for the live one).
These tables are behind Section 3.7, Supplementary Tables S2 and S3 and Supplementary Figure S6.
1. Full TNTome network (all 1,177 proteins) with per-channel scores.
2. Driver network (the 220 predicted LLPS drivers of the highly disordered class) at the same version.
3. PPI-enrichment tests: is the driver network denser than expected, against the genome and against the TNTome?
4. Functional enrichment of the drivers with the mapped TNTome as statistical background (GO, KEGG, Reactome ...).
Outputs: results/string_*.tsv
"""
import sys, time, json
import pandas as pd, requests
from common import RES, protein_table

VERSION = sys.argv[1] if len(sys.argv) > 1 else '12.0'      # '12.0' (manuscript) or 'current'
API = 'https://string-db.org/api' if VERSION == 'current' else f"https://version-{VERSION.replace('.', '-')}.string-db.org/api"
TAG = 'current' if VERSION == 'current' else 'v' + VERSION.replace('.', '_')
ID = 'academic_analysis'
t = protein_table()
allp = t.UniProt_ID.tolist()
drv = t[(t.Disorder_Classification == 'Highly Disordered') & (t.LLPS_driver == True)].UniProt_ID.tolist()


def post(method, fmt='json', **data):
    data.update(species=9606, caller_identity=ID)
    for att in range(4):
        try:
            r = requests.post(f'{API}/{fmt}/{method}', data=data, timeout=300)
            if r.status_code == 200:
                time.sleep(1)
                return r.json() if fmt == 'json' else r.text
            print('  status', r.status_code, r.text[:200], flush=True)
        except Exception as e:
            print('  retry', method, str(e)[:80], flush=True)
        time.sleep(5 * (att + 1))
    raise SystemExit(f'STRING call failed: {method}')


ver = requests.get(f'{API}/json/version', timeout=60).json()
print('STRING version:', ver, flush=True)
(RES / f'string_version_{TAG}.json').write_text(json.dumps(ver))

mp = []
for i in range(0, len(allp), 400):
    mp += post('get_string_ids', identifiers='\r'.join(allp[i:i + 400]), limit=1, echo_query=1)
mp = pd.DataFrame(mp)[['queryItem', 'stringId', 'preferredName', 'annotation']].rename(columns={'queryItem': 'UniProt_ID'})
mp = mp.drop_duplicates('UniProt_ID')
mp.to_csv(RES / f'string_mapping_full_tntome_{TAG}.tsv', sep='\t', index=False)
print(f'mapped {len(mp)} of {len(allp)} proteins to {mp.stringId.nunique()} STRING identifiers; unmapped: {sorted(set(allp) - set(mp.UniProt_ID))}', flush=True)
sid = dict(zip(mp.UniProt_ID, mp.stringId))
bg = sorted(set(sid.values()))
dids = sorted({sid[a] for a in drv if a in sid})
print(f'drivers: {len(drv)}; mapped drivers: {len(dids)}', flush=True)

full = pd.DataFrame(post('network', identifiers='\r'.join(bg), required_score=400, network_type='functional'))
full = full.drop_duplicates(['stringId_A', 'stringId_B'])
full.to_csv(RES / f'string_edges_full_tntome_{TAG}.tsv', sep='\t', index=False)
print(f'full TNTome network: {len(full)} edges, {len(set(full.stringId_A) | set(full.stringId_B))} connected proteins', flush=True)

de = pd.DataFrame(post('network', identifiers='\r'.join(dids), required_score=400, network_type='functional'))
de = de.drop_duplicates(['stringId_A', 'stringId_B'])
de.to_csv(RES / f'string_edges_drivers_{TAG}.tsv', sep='\t', index=False)
print(f'driver network ({VERSION}): {len(de)} edges, {len(set(de.stringId_A) | set(de.stringId_B))} connected proteins', flush=True)

rows = []
for lab, kw in [('genome background', {}), ('TNTome background', {'background_string_identifiers': '\r'.join(bg)})]:
    for score in (400, 700):
        r = post('ppi_enrichment', identifiers='\r'.join(dids), required_score=score, **kw)[0]
        r.update(background=lab, required_score=score)
        rows.append(r)
pe = pd.DataFrame(rows)
pe.to_csv(RES / f'string_ppi_enrichment_drivers_{TAG}.tsv', sep='\t', index=False)
print(pe.to_string(index=False), flush=True)

en = pd.DataFrame(post('enrichment', identifiers='\r'.join(dids), background_string_identifiers='\r'.join(bg)))
for c in ('inputGenes', 'preferredNames'):
    if c in en:
        en[c] = en[c].map(lambda v: ','.join(v) if isinstance(v, list) else v)
en.to_csv(RES / f'string_enrichment_drivers_vs_tntome_{TAG}.tsv', sep='\t', index=False)
print(f'enrichment against the TNTome background: {len(en)} terms; by category:', en.category.value_counts().to_dict() if len(en) else {}, flush=True)
