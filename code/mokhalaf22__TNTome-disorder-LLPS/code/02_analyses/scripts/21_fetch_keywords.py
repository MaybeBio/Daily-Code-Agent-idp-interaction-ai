"""Downloads the UniProt keywords of all TNTome proteins and of the U2OS control proteins, so that RNA-binding
proteins are defined in the same way in both sets (keyword "RNA-binding").
Run once.

Output: external_data/uniprot_keywords_tntome_and_control_<year>-<month>/uniprot_keywords_tntome_and_control.tsv
"""
import datetime, io, time, urllib.parse, urllib.request
import pandas as pd
from common import EXTERNAL, RES, protein_table

OUT = EXTERNAL / f'uniprot_keywords_tntome_and_control_{datetime.date.today():%Y-%m}'
OUT.mkdir(parents=True, exist_ok=True)
UA = {'User-Agent': 'python-urllib (academic batch client)'}
FIELDS = 'accession,reviewed,gene_primary,keyword'

tnt = protein_table().UniProt_ID.tolist()
ctl = pd.read_csv(RES / 'u2os_control_ridao.tsv', sep='\t').acc.tolist()
accs = list(dict.fromkeys(tnt + ctl))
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
t.to_csv(OUT / 'uniprot_keywords_tntome_and_control.tsv', sep='\t', index=False)
missing = sorted(set(accs) - set(t.Entry))
print('requested', len(accs), f'(TNTome {len(tnt)}, control {len(ctl)}) | returned', len(t), '| with keywords', int(t['Keywords'].notna().sum()),
      '| reviewed', int((t.Reviewed == 'reviewed').sum()), '| not returned', len(missing), missing[:15])
print('written to', OUT, '| accessed', datetime.date.today().isoformat())
