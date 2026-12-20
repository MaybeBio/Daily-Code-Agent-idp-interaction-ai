#!/usr/bin/env python3
"""U2OS control set: the proteins of the U2OS proteome outside the TNTome, the reference of Tables 2 and 5 of the paper.

Control = proteins quantified in the U2OS whole-cell proteome of Beck et al. 2011
(Mol Syst Biol 7:549, Table S1 'Copies per cell') that are NOT in the TNTome.
Step 1: write the accession list.
Step 2: fetch current UniProt sequences (for the RIDAO upload).
Step 3 (optional, only with --iupred): score every control accession with IUPred2A-long through
        the ELTE REST API. Superseded by the RIDAO run of the control (04_parse_ridao_jobs.py),
        which contains IUPred-long as one of its predictors; the partial cache in
        results/iupred_cache_u2os is used only as a cross-check of that run.
Outputs: server_inputs/u2os_control_*.{txt,fasta}, results/beck2011_copies_per_cell.tsv
"""
import sys, os, re, time, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd, xlrd
from common import PART1, EXTERNAL, RES, SERVER, master, need

need(EXTERNAL / 'beck_2011_u2os_proteome' / 'extracted' / 'msb201182-s2.xls', 'Supplementary Table S2 of Beck et al. 2011',
     'Download it as described in DATA_SOURCES.md.')

UA = {'User-Agent': 'python-urllib (academic batch client)'}
tn = set(master().UniProt_ID)
wb = xlrd.open_workbook(EXTERNAL / 'beck_2011_u2os_proteome' / 'extracted' / 'msb201182-s2.xls')
sh = wb.sheet_by_name('Copies per cell')
rows = [(str(sh.cell_value(r, 0)).strip(), str(sh.cell_value(r, 1)).strip(), str(sh.cell_value(r, 2)).strip())
        for r in range(2, sh.nrows)]
beck = pd.DataFrame(rows, columns=['acc', 'description', 'copies_per_cell_raw'])


def copies(v):
    v = v.replace(',', '')
    try:
        return float(v.lstrip('<>'))
    except ValueError:
        return float('nan')


beck['copies_per_cell'] = beck.copies_per_cell_raw.map(copies)
beck['in_TNTome'] = beck.acc.isin(tn)
beck.to_csv(RES / 'beck2011_copies_per_cell.tsv', sep='\t', index=False)
ctrl = beck[~beck.in_TNTome].acc.tolist()
(SERVER / 'u2os_control_accessions.txt').write_text('\n'.join(ctrl) + '\n')
print(f'Beck et al. table: {len(beck)} proteins, {int(beck.in_TNTome.sum())} in the TNTome, control = {len(ctrl)}', flush=True)

# ---- step 2: sequences -------------------------------------------------
fa = SERVER / 'u2os_control_beck2011.fasta'
if not fa.exists():
    out = []
    for i in range(0, len(ctrl), 100):
        chunk = ctrl[i:i + 100]
        q = ' OR '.join(f'accession:{a}' for a in chunk)
        url = 'https://rest.uniprot.org/uniprotkb/search?format=fasta&size=500&query=' + urllib.parse.quote(q)
        for att in range(5):
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
                    out.append(r.read().decode())
                break
            except Exception as e:
                time.sleep(3 * (att + 1))
        else:
            print('  sequence chunk failed at', i, flush=True)
        if (i // 100) % 10 == 0:
            print(f'  sequences {i + len(chunk)}/{len(ctrl)}', flush=True)
        time.sleep(0.3)
    fa.write_text(''.join(out))
got = set(re.findall(r'^>(?:sp|tr)\|([^|]+)\|', fa.read_text(), flags=re.M))
missing = [a for a in ctrl if a not in got]
(SERVER / 'u2os_control_not_in_current_uniprot.txt').write_text('\n'.join(missing) + '\n')
print(f'sequences retrieved: {len(got)} of {len(ctrl)}; no longer under that accession: {len(missing)}', flush=True)

if '--iupred' not in sys.argv:
    sys.exit()

# ---- step 3: IUPred2A-long by accession ---------------------------------
OLD = PART1 / 'membrane_control' / 'iupred_cache'
CACHE = RES / 'iupred_cache_u2os'
CACHE.mkdir(exist_ok=True)


def fetch(acc):
    for cp in (CACHE / f'{acc}.txt', OLD / f'{acc}.txt'):
        if cp.exists() and cp.stat().st_size > 0:
            return cp.read_text()
    url = f'https://iupred2a.elte.hu/iupred2a/long/{acc}'
    for att in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                txt = r.read().decode()
            if '# POS' in txt or 'IUPRED SCORE' in txt:
                (CACHE / f'{acc}.txt').write_text(txt)
                return txt
        except Exception:
            pass
        time.sleep(2 * (att + 1))
    return ''


def ppidr(txt):
    s = []
    for line in txt.splitlines():
        if line.startswith('#') or line.startswith('<') or not line.strip():
            continue
        p = line.split('\t') if '\t' in line else line.split()
        try:
            s.append(float(p[2]))
        except (IndexError, ValueError):
            continue
    if not s:
        return None, 0
    return sum(v >= 0.5 for v in s) / len(s) * 100, len(s)


res = []
with ThreadPoolExecutor(max_workers=4) as ex:
    futs = {ex.submit(lambda a: (a, *ppidr(fetch(a))), a): a for a in ctrl}
    for i, f in enumerate(as_completed(futs), 1):
        res.append(f.result())
        if i % 500 == 0:
            print(f'  IUPred {i}/{len(ctrl)}', flush=True)
df = pd.DataFrame(res, columns=['acc', 'PPIDR_IUPL_api', 'length_api'])
df.to_csv(RES / 'u2os_control_iupred.tsv', sep='\t', index=False)
print(f'IUPred2A scored: {int(df.PPIDR_IUPL_api.notna().sum())} of {len(ctrl)}', flush=True)
