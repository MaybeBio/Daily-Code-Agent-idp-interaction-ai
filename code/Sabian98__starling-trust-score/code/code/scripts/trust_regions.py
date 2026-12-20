"""
KDD 2027 trust score, milestone 2: human disordered regions for proteome-scale scoring.

  --predict  (metapredict env) metapredict V3 (default settings) on every sequence of the UniProt human reference proteome
             UP000005640 (one canonical sequence per gene); writes every predicted IDR to <out>/idrs_all.tsv
  --flag     (md env) keeps IDRs of 30 to 380 residues (STARLING's limit) made of the 20 standard amino acids, marks
             identical sequences (sampled once, under the first name), and flags overlap with STARLING's training data
             (lower bound, the public ALBATROSS library, as scripts/overlap_albatross.py) and with our own M3 / held-out
             chains (sresp.overlap levels: exact, contained, near identity); writes <out>/regions.tsv and REPORT.md

Names are <accession>_<start>_<end>, 1-based and inclusive.

    ~/miniforge3/envs/metapredict/bin/python scripts/trust_regions.py --predict --fasta <proteome.fasta.gz> --out <dir>
      (the metapredict env has no PyYAML, so --predict takes its two paths directly: proteome_fasta and
       <results_root>/<out_dir> of configs/kdd27/regions.yaml)
    python scripts/trust_regions.py --config configs/kdd27/regions.yaml --flag [--workers 8]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'src'))
STANDARD = set('ACDEFGHIKLMNPQRSTVWY')
# metapredict accepts only the 20 standard letters; for prediction only, map the rest to the nearest standard residue
# (regions that contain any of them are dropped in --flag)
PREDICT_SUB = str.maketrans({'U': 'C', 'O': 'K', 'B': 'N', 'Z': 'Q', 'J': 'L', 'X': 'G'})


def read_fasta_gz(path):
    name, seq = None, []
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if name:
                    yield name, ''.join(seq)
                name, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if name:
        yield name, ''.join(seq)


def predict(fasta, out):
    import metapredict as meta
    rows, t0, n_sub = [], time.time(), 0
    proteins = list(read_fasta_gz(fasta))
    for k, (header, seq) in enumerate(proteins):
        acc = header.split('|')[1] if header.count('|') >= 2 else header.split()[0]
        gene = next((w[3:] for w in header.split() if w.startswith('GN=')), '')
        sub = seq.translate(PREDICT_SUB)
        n_sub += sub != seq
        d = meta.predict_disorder_domains(sub)
        for s, e in d.disordered_domain_boundaries:
            rows.append((acc, gene, len(seq), s + 1, e, e - s, seq[s:e]))
        if (k + 1) % 1000 == 0:
            print(f'{k + 1}/{len(proteins)} proteins, {len(rows)} IDRs, {time.time() - t0:.0f}s', flush=True)
    with open(os.path.join(out, 'idrs_all.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['accession', 'gene', 'protein_length', 'start', 'end', 'n_residues', 'sequence'])
        w.writerows(rows)
    open(os.path.join(out, 'predict_info.txt'), 'w').write(
        f'metapredict {meta.__version__}, predict_disorder_domains defaults (V3), {len(proteins)} proteins, '
        f'{len(rows)} IDRs ({n_sub} proteins with non-standard letters, mapped for prediction only), '
        f'{time.time() - t0:.0f} s\n')
    print(f'{len(proteins)} proteins, {len(rows)} IDRs')


_REFS = {}
_COVER = [0.7]


def _init(refs, cover):
    _REFS.update(refs)
    _COVER[0] = cover


def _flag_one(job):
    name, acc, seq = job
    out = {}
    for key, ref in _REFS.items():
        b = ref.best(acc, seq)
        out[key] = ('exact' if b['exact'] else 'contained' if b['contained'] else
                    'near_identity' if b['best_cover'] >= _COVER[0] else '')
        out[f'{key}_best_cover'] = round(b['best_cover'], 3)
    return name, out


def flag(cfg, paths, out, workers):
    import pandas as pd
    from overlap_albatross import read_albatross
    from sresp.overlap import Reference
    allr = pd.read_csv(os.path.join(out, 'idrs_all.tsv'), sep='\t')
    n_all = len(allr)
    std = allr.sequence.map(lambda s: set(s) <= STANDARD)
    inlen = allr.n_residues.between(cfg['min_length'], cfg['max_length'])
    keep = allr[std & inlen].copy()
    keep['name'] = keep.accession + '_' + keep.start.astype(str) + '_' + keep.end.astype(str)
    first = keep.groupby('sequence').name.transform('first')
    keep['duplicate_of'] = (first.where(first != keep.name, ''))
    # references: ALBATROSS library (lower bound on STARLING training data) and our own M3 chains (held-out set inside)
    ids, seqs = [], []
    for nm, f in cfg['albatross_files'].items():
        i, s = read_albatross(os.path.join(cfg['albatross_dir'], f))
        ids += [f'{nm}:{x}' for x in i]
        seqs += s
    m3 = pd.read_csv(os.path.join(paths['project_root'], 'gaivi', 'GAIVI_M3_STARLING', 'chains.tsv'),
                     sep='\t').drop_duplicates('name')
    refs = {'albatross': Reference(ids, seqs, k=cfg['k']), 'm3': Reference(list(m3.name), list(m3.sequence), k=cfg['k'])}
    uniq = keep[keep.duplicate_of == '']
    jobs = list(zip(uniq.name, uniq.accession, uniq.sequence))
    res, t0 = {}, time.time()
    with ProcessPoolExecutor(max_workers=workers, initializer=_init, initargs=(refs, float(cfg['near_identity_cover']))) as ex:
        for k, (nm, o) in enumerate(ex.map(_flag_one, jobs, chunksize=64)):
            res[nm] = o
            if (k + 1) % 2000 == 0:
                print(f'{k + 1}/{len(jobs)} flagged, {time.time() - t0:.0f}s', flush=True)
    fl = pd.DataFrame.from_dict(res, orient='index')
    keep = keep.join(fl, on=keep.duplicate_of.where(keep.duplicate_of != '', keep.name))
    keep['training_overlap'] = keep.albatross != ''
    keep['heldout_overlap'] = keep.m3 != ''
    cols = ['name', 'accession', 'gene', 'protein_length', 'start', 'end', 'n_residues', 'duplicate_of',
            'training_overlap', 'albatross', 'albatross_best_cover', 'heldout_overlap', 'm3', 'm3_best_cover', 'sequence']
    keep[cols].to_csv(os.path.join(out, 'regions.tsv'), sep='\t', index=False)
    u = keep[keep.duplicate_of == '']
    L = ['# Human disordered regions for the trust score (generated by scripts/trust_regions.py)', '',
         open(os.path.join(out, 'predict_info.txt')).read().strip(), '',
         f'- IDRs predicted: {n_all}',
         f'- with non-standard residues: {int((~std).sum())}',
         f'- shorter than {cfg["min_length"]}: {int((std & (allr.n_residues < cfg["min_length"])).sum())}, longer than '
         f'{cfg["max_length"]} (beyond STARLING): {int((std & (allr.n_residues > cfg["max_length"])).sum())}',
         f'- kept ({cfg["min_length"]} to {cfg["max_length"]} residues): {len(keep)} from {keep.accession.nunique()} '
         f'proteins, {len(u)} unique sequences, median length {int(u.n_residues.median())}, '
         f'{int(u.n_residues.sum()):,} residues',
         f'- overlap with the ALBATROSS library (lower bound on STARLING training data): '
         f'{int(u.training_overlap.sum())} unique regions ({100 * u.training_overlap.mean():.0f} percent); by level '
         + ', '.join(f'{k} {v}' for k, v in u.albatross.value_counts().items() if k),
         f'- overlap with our M3 chains: {int(u.heldout_overlap.sum())} unique regions; by level '
         + ', '.join(f'{k} {v}' for k, v in u.m3.value_counts().items() if k)]
    open(os.path.join(out, 'REPORT.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config')
    ap.add_argument('--predict', action='store_true')
    ap.add_argument('--fasta', help='--predict: the proteome FASTA (.gz)')
    ap.add_argument('--out', help='--predict: output folder')
    ap.add_argument('--flag', action='store_true')
    ap.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    if a.predict:
        os.makedirs(a.out, exist_ok=True)
        predict(a.fasta, a.out)
    if a.flag:
        import yaml
        cfg = yaml.safe_load(open(os.path.join(ROOT, a.config)))
        paths = yaml.safe_load(open(os.path.join(ROOT, cfg['paths'])))
        out = os.path.join(paths['results_root'], cfg['out_dir'])
        sys.path.insert(0, os.path.join(ROOT, 'scripts'))
        flag(cfg, paths, out, a.workers)


if __name__ == '__main__':
    main()
