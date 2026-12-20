#!/usr/bin/env python3
"""Does appending one C-terminal glycine change the FuzDrop score?

  python3 09_glycine_check.py make      writes server_inputs/fuzdrop_glycine_check.fasta
  python3 09_glycine_check.py analyse   needs results/fuzdrop_glycine_check.csv (the FuzDrop scores of that file, see README)

PTMA and MARCKSL1 returned no FuzDrop score in the original run and were scored after one glycine was
appended. The file holds (1) their native sequences, to see whether they are scored now, (2) the two
extended sequences, to see whether the reported scores are reproduced, and (3) 20 highly disordered
TNTome proteins of similar length that were scored natively, each with one glycine appended, to measure
what the extension does to a score that is known. The 20 are spread evenly over the range of pLLPS.
"""
import sys
import numpy as np, pandas as pd
from Bio import SeqIO
from common import PART1, RES, SERVER

GLY = {'P06454': 'PTMA', 'P49006': 'MARCKSL1'}
t = pd.read_csv(RES / 'S1_protein_table.tsv', sep='\t').set_index('UniProt_ID')
seqs = {}
for r in SeqIO.parse(PART1 / 'sequences' / 'tnt_proteins.fasta', 'fasta'):
    seqs[r.id.split('|')[1] if '|' in r.id else r.id] = str(r.seq)
pool = t[(t.Disorder_Classification == 'Highly Disordered') & t.pLLPS.notna() & t.Length.between(80, 300) & ~t.index.isin(GLY)
         & (t.pLLPS_source == 'final run (highly disordered set)')].sort_values(['pLLPS', 'Length'])
ctrl = list(pool.index[np.linspace(0, len(pool) - 1, 20).round().astype(int)])
fasta, out = SERVER / 'fuzdrop_glycine_check.fasta', RES / 'fuzdrop_glycine_check.csv'

if sys.argv[1:] == ['make']:
    with open(fasta, 'w') as f:
        for a in GLY:
            f.write(f'>{a}\n{seqs[a]}\n>{a}_G\n{seqs[a]}G\n')
        for a in ctrl:
            f.write(f'>{a}_G\n{seqs[a]}G\n')
    print(f'{fasta}: {2 * len(GLY) + len(ctrl)} sequences; control pool {len(pool)} proteins of 80-300 residues; controls span pLLPS '
          f'{t.pLLPS[ctrl].min():.3f}-{t.pLLPS[ctrl].max():.3f}, of which below 0.60: {int((t.pLLPS[ctrl] < 0.6).sum())}')
elif sys.argv[1:] == ['analyse']:
    r = pd.read_csv(out).drop_duplicates('UniProt_ID', keep='last').set_index('UniProt_ID')
    r['score'] = pd.to_numeric(r.pLLPS_Score, errors='coerce')
    L = []

    def say(*a):
        s = ' '.join(str(x) for x in a)
        print(s)
        L.append(s)
    say('=== PTMA and MARCKSL1 ===')
    for a, g in GLY.items():
        nat, ext = r.score.get(a), r.score.get(a + '_G')
        say(f'{g} ({a}, {len(seqs[a])} residues): native sequence -> {"no score (" + str(r.Status.get(a)) + ")" if pd.isna(nat) else f"{nat:.4f}"}; '
            f'with one glycine -> {"no score (" + str(r.Status.get(a + "_G")) + ")" if pd.isna(ext) else f"{ext:.4f}"}; value in the manuscript {t.pLLPS[a]:.4f}')
    c = pd.DataFrame(dict(Gene=t.Gene[ctrl], Length=t.Length[ctrl], pLLPS_native=t.pLLPS[ctrl], pLLPS_with_G=[r.score.get(a + '_G') for a in ctrl]))
    c['difference'] = c.pLLPS_with_G - c.pLLPS_native
    c['driver_native'], c['driver_with_G'] = c.pLLPS_native >= 0.6, c.pLLPS_with_G >= 0.6
    c.to_csv(RES / 'glycine_check_controls.tsv', sep='\t')
    ok = c.dropna(subset=['pLLPS_with_G'])
    say(f'\n=== {len(ctrl)} control proteins scored natively, rescored with one glycine appended ===')
    say(c.round(4).to_string())
    say(f'scored: {len(ok)} of {len(c)}; absolute difference: median {ok.difference.abs().median():.4f}, maximum {ok.difference.abs().max():.4f}; '
        f'driver call changed for {int((ok.driver_native != ok.driver_with_G).sum())}')
    (RES / 'glycine_check_report.txt').write_text('\n'.join(L) + '\n')
else:
    sys.exit(__doc__)
