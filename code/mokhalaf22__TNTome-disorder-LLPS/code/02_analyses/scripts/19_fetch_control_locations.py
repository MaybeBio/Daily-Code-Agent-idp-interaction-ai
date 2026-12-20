"""Downloads the curated UniProt subcellular location of the U2OS control proteins (the 6,182 proteins of
Beck et al. 2011 outside the TNTome that have disorder predictions), for the comparison by cellular
location (Table 6 of the paper).

Output: external_data/uniprot_location_u2os_control_2026-12/uniprot_location_u2os_control.tsv
"""
import io, time, urllib.parse, urllib.request
import pandas as pd
from common import EXTERNAL, RES

OUT = EXTERNAL / 'uniprot_location_u2os_control_2026-12'
OUT.mkdir(parents=True, exist_ok=True)
UA = {'User-Agent': 'python-urllib (academic batch client)'}
FIELDS = 'accession,reviewed,gene_primary,length,cc_subcellular_location'

accs = pd.read_csv(RES / 'u2os_control_ridao.tsv', sep='\t').acc.tolist()
parts = []
for i in range(0, len(accs), 100):
    q = ' OR '.join(f'accession:{a}' for a in accs[i:i + 100])
    url = 'https://rest.uniprot.org/uniprotkb/search?' + urllib.parse.urlencode({'query': q, 'fields': FIELDS, 'format': 'tsv', 'size': 500})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
                parts.append(pd.read_csv(io.StringIO(r.read().decode('utf-8')), sep='\t'))
            break
        except Exception as e:
            print('retry', i, type(e).__name__)
            time.sleep(5 * (attempt + 1))
    else:
        raise SystemExit(f'failed at {i}')
    time.sleep(0.3)
t = pd.concat(parts).drop_duplicates('Entry')
t = t[t.Entry.isin(accs)]
t.to_csv(OUT / 'uniprot_location_u2os_control.tsv', sep='\t', index=False)
print('requested', len(accs), '| returned', len(t), '| with a curated location', int(t['Subcellular location [CC]'].notna().sum()),
      '| reviewed', int((t.Reviewed == 'reviewed').sum()), '| not returned', len(set(accs) - set(t.Entry)))
