"""
build_descriptors.py — the 37 sequence descriptors of the stage 1 baseline (thermal_predict.FEATS: log length, residue
fractions, FCR, NCPR, |NCPR|, hydropathy, CALVADOS-2 stickiness, aromatic and pi fractions, kappa, SCD, SHD) for every
chain in labels.csv, for the hybrid ResponseNet (--descriptors), which adds them to the pooled sequence features.
BENDER chains reuse the stage 1 cache (analysis/ml_stage1/descriptors_bender.csv); the rest are computed here.
    python build_descriptors.py
Output: analysis/ml_stage2/descriptors.csv (id + 37 columns, raw values; train.py standardises them)
"""
import os
import sys

import pandas as pd

sys.dont_write_bytecode = True
ROOT = os.environ['BENDER_MT_ROOT']
sys.path.insert(0, f'{ROOT}/code')
import thermal_predict as TP  # noqa: E402

DATA = f'{ROOT}/analysis/ml_stage2'


def main():
    L = pd.read_csv(f'{DATA}/labels.csv', usecols=['id', 'sequence']).drop_duplicates('id').set_index('id')
    cache = pd.read_csv(f'{ROOT}/analysis/ml_stage1/descriptors_bender.csv', index_col=0)
    have = cache.reindex(L.index)[TP.FEATS]
    miss = have.isna().any(axis=1)
    if miss.any():
        X = TP.descriptors(L.sequence[miss].tolist())
        X.index = L.index[miss]
        have.loc[miss] = X[TP.FEATS].values
    assert have.notna().all().all()
    have.index.name = 'id'
    have.to_csv(f'{DATA}/descriptors.csv')
    print(f'{len(have)} chains, {int(miss.sum())} computed here, {len(TP.FEATS)} descriptors')


if __name__ == '__main__':
    main()
