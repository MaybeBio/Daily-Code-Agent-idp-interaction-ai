#!/usr/bin/env python3
"""Input files for two web servers: FuzDrop (submitted with 01_protein_table/08_run_fuzdrop.py) and RIDAO (uploaded on its site).

FuzDrop  (https://fuzdrop.bio.unipd.it): every TNTome protein that has no pLLPS score yet,
          in random order so that a partial run is still an unbiased sample. The file is the
          record of what was submitted, so it is not overwritten when it exists;
          --force rebuilds it with only the proteins still missing (resume).
RIDAO    (https://ridao.app, needs a login): the U2OS control proteome, split into parts.

Needs 02_build_protein_table.py (which proteins have no score yet) and 01_u2os_control_fetch.py (control sequences).
"""
import re, random, sys
import pandas as pd
from Bio import SeqIO
from common import PART1, RES, SERVER, protein_table

t = protein_table()
seqs = {(r.id.split('|')[1] if '|' in r.id else r.id): str(r.seq) for r in SeqIO.parse(PART1 / 'sequences' / 'tnt_proteins.fasta', 'fasta')}
todo = t[t.pLLPS.isna()].UniProt_ID.tolist()
random.Random(42).shuffle(todo)
std = re.compile('[ACDEFGHIKLMNPQRSTVWY]+')
skipped = [(a, len(seqs.get(a, '')), 'non-standard residue' if a in seqs else 'no sequence') for a in todo if a not in seqs or not std.fullmatch(seqs[a])]
keep = [a for a in todo if a in seqs and std.fullmatch(seqs[a])]
fuz = SERVER / 'fuzdrop_remaining.fasta'
if fuz.exists() and '--force' not in sys.argv:
    n_rec = sum(1 for line in open(fuz) if line.startswith('>'))
    print(f'FuzDrop: {fuz.name} is kept as it is: it is the record of the {n_rec} sequences that were submitted. '
          f'{len(keep)} proteins have no score now; use --force to rebuild the file with only those.')
else:
    with open(fuz, 'w') as f:
        for a in keep:
            f.write(f'>{a}\n{seqs[a]}\n')
    pd.DataFrame(skipped, columns=['UniProt_ID', 'Length', 'reason']).to_csv(SERVER / 'fuzdrop_not_submittable.tsv', sep='\t', index=False)
    L = pd.Series([len(seqs[a]) for a in keep])
    print(f'FuzDrop: {len(keep)} sequences written (length {L.min()}-{L.max()}, median {L.median():.0f}); under 50 residues: {int((L < 50).sum())}; over 3000: {int((L > 3000).sum())}; not submittable: {skipped}')
    print('   by class:', t[t.UniProt_ID.isin(keep)].Disorder_Classification.value_counts().to_dict())

fa = SERVER / 'u2os_control_beck2011.fasta'
if fa.exists():
    recs = list(SeqIO.parse(fa, 'fasta'))
    ok, bad = [], []
    seen = set()
    for r in recs:
        acc = r.id.split('|')[1]
        if acc in seen:
            continue
        seen.add(acc)
        (ok if std.fullmatch(str(r.seq)) else bad).append((acc, r.id.split('|')[0], str(r.seq)))
    pd.DataFrame([(a, d, len(s)) for a, d, s in bad], columns=['acc', 'db', 'length']).to_csv(SERVER / 'u2os_control_non_standard_residues.tsv', sep='\t', index=False)
    part = 2000
    for i in range(0, len(ok), part):
        with open(SERVER / f'u2os_control_ridao_part{i // part + 1}.fasta', 'w') as f:
            for a, d, s in ok[i:i + part]:
                f.write(f'>{a}\n{s}\n')
    print(f'RIDAO: {len(ok)} control sequences in {-(-len(ok) // part)} files of up to {part}; left out for non-standard residues: {len(bad)}; reviewed entries: {sum(d == "sp" for _, d, _ in ok)}')
else:
    print('RIDAO: control sequences not downloaded yet (run 01_u2os_control_fetch.py first)')
