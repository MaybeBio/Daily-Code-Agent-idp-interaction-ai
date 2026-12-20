#!/usr/bin/env python3
"""Membrane reference set, step 4 (a cross-check of the RIDAO values): score accessions with IUPred2A-long via the
ELTE REST API, cached + concurrent.
Usage (from inside 01_protein_table/): python3 membrane_control/step4_iupred_score.py <accession_list.txt> <out.tsv>
PPIDR = % residues with IUPred-long score >= 0.5."""
import sys, os, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
CACHE='membrane_control/iupred_cache'; os.makedirs(CACHE, exist_ok=True)
THRESH=0.5; WORKERS=8

def fetch(acc):
    cp=os.path.join(CACHE, acc+'.txt')
    if os.path.exists(cp) and os.path.getsize(cp)>0:
        return open(cp).read()
    url=f'https://iupred2a.elte.hu/iupred2a/long/{acc}'
    for att in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                txt=r.read().decode()
            if '# POS' in txt or 'IUPRED SCORE' in txt:
                open(cp,'w').write(txt); return txt
        except Exception:
            pass
        time.sleep(1.5*(att+1))
    return ''

def ppidr(txt):
    scores=[]
    for line in txt.splitlines():
        if line.startswith('#') or line.startswith('<') or not line.strip(): continue
        p=line.split('\t')
        if len(p)<3: p=line.split()
        try: scores.append(float(p[2]))
        except: continue
    if not scores: return (None,0)
    n=sum(1 for s in scores if s>=THRESH)
    return (n/len(scores)*100, len(scores))

accs=[l.strip() for l in open(sys.argv[1]) if l.strip()]
out=sys.argv[2]
rows=[]; ok=0; fail=[]
def work(a):
    t=fetch(a); pct,L=ppidr(t); return (a,pct,L)
with ThreadPoolExecutor(max_workers=WORKERS) as ex:
    futs={ex.submit(work,a):a for a in accs}
    for i,f in enumerate(as_completed(futs),1):
        a,pct,L=f.result()
        if pct is None: fail.append(a)
        else: ok+=1
        rows.append((a,pct,L))
        if i%200==0: print(f"  {i}/{len(accs)} done ({ok} ok, {len(fail)} fail)", flush=True)
import pandas as pd
pd.DataFrame(rows, columns=['acc','PPIDR_IUPL_api','length_api']).to_csv(out, sep='\t', index=False)
print(f"DONE {out}: {ok}/{len(accs)} scored, {len(fail)} failed")
if fail: print("  failed:", fail[:50])
