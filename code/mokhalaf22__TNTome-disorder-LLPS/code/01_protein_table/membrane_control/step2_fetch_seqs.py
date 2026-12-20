#!/usr/bin/env python3
"""Membrane reference set, step 2: fetch UniProt canonical FASTA for membrane accessions (batched)."""
import pandas as pd, urllib.request, urllib.parse, time, sys
ids = pd.read_csv('membrane_control/membrane_ids.tsv', sep='\t')['acc'].tolist()
print(f"accessions to fetch: {len(ids)}")
seqs={}
def fetch_batch(accs):
    q=' OR '.join(f'accession:{a}' for a in accs)
    url='https://rest.uniprot.org/uniprotkb/stream?query='+urllib.parse.quote(q)+'&format=fasta'
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return r.read().decode()
        except Exception as e:
            time.sleep(2*(attempt+1))
    return ''
def parse_fasta(txt):
    out={}; acc=None; buf=[]
    for line in txt.splitlines():
        if line.startswith('>'):
            if acc: out[acc]=''.join(buf)
            # header: sp|ACC|NAME ...
            parts=line[1:].split('|'); acc=parts[1] if len(parts)>=2 else parts[0].split()[0]; buf=[]
        else: buf.append(line.strip())
    if acc: out[acc]=''.join(buf)
    return out
B=100
for i in range(0,len(ids),B):
    chunk=ids[i:i+B]
    txt=fetch_batch(chunk)
    got=parse_fasta(txt)
    seqs.update(got)
    print(f"  {i+len(chunk)}/{len(ids)} fetched (cumulative unique seqs: {len(seqs)})")
    time.sleep(0.2)
# write fasta + report
with open('membrane_control/membrane.fasta','w') as f:
    for a in ids:
        if a in seqs and seqs[a]:
            f.write(f">{a}\n{seqs[a]}\n")
missing=[a for a in ids if a not in seqs or not seqs[a]]
print(f"\nFETCHED: {len(ids)-len(missing)}/{len(ids)}  |  FAILED: {len(missing)}")
if missing: print("  failed accessions:", missing[:50])
pd.DataFrame({'acc':list(seqs.keys()),'length':[len(s) for s in seqs.values()]}).to_csv(
    'membrane_control/membrane_seq_lengths.tsv', sep='\t', index=False)
