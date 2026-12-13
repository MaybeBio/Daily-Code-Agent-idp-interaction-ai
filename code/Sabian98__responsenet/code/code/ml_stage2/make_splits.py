"""
make_splits.py — homology groups for ML stage 2 cross-validation: MMseqs2 easy-cluster of every chain in labels.csv at
30 percent identity with 80 percent coverage of both sequences, low-complexity masking off (disordered regions are
mostly low complexity, and masking would hide homology and make the splits look easier than they are), sensitivity 7.5.
The cluster representative becomes the 'group' column of labels.csv (the previous column is kept as 'group_bio').
    python make_splits.py            (needs the conda env 'mmseqs')
"""
import os
import subprocess
import sys
import tempfile

import pandas as pd

sys.dont_write_bytecode = True
DATA = os.path.join(os.environ['BENDER_MT_ROOT'], 'analysis/ml_stage2')
MMSEQS = os.path.expanduser('~/miniforge3/envs/mmseqs/bin/mmseqs')
ARGS = ['--min-seq-id', '0.3', '-c', '0.8', '--cov-mode', '0', '--mask', '0', '-s', '7.5', '--threads', '8']


def main():
    L = pd.read_csv(f'{DATA}/labels.csv')
    seqs = L.drop_duplicates('id').set_index('id').sequence
    with tempfile.TemporaryDirectory() as tmp:
        fa = os.path.join(tmp, 'chains.fasta')
        with open(fa, 'w') as fh:
            for k, s in seqs.items():
                fh.write(f'>{k}\n{s}\n')
        subprocess.run([MMSEQS, 'easy-cluster', fa, os.path.join(tmp, 'clu'), os.path.join(tmp, 'work')] + ARGS,
                       check=True, stdout=subprocess.DEVNULL)
        clu = pd.read_csv(os.path.join(tmp, 'clu_cluster.tsv'), sep='\t', header=None, names=['rep', 'member'])
    rep = clu.set_index('member').rep
    codes = {r: i for i, r in enumerate(sorted(rep.unique()))}
    if 'group_bio' not in L:
        L['group_bio'] = L.group
    L['group'] = L.id.map(rep).map(codes)
    assert L.group.notna().all()
    L['group'] = L.group.astype(int)
    L.to_csv(f'{DATA}/labels.csv', index=False)
    sizes = rep.value_counts()
    print(f'{len(seqs)} chains -> {len(sizes)} clusters at 30% identity; singletons {int((sizes == 1).sum())}, '
          f'largest {int(sizes.max())}, chains in clusters of 2+ {int(sizes[sizes > 1].sum())}')
    clu.to_csv(f'{DATA}/mmseqs_clusters_30.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
