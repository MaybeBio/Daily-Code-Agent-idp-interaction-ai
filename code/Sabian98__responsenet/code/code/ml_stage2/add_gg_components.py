"""
add_gg_components.py — labels_v2.csv: labels.csv plus the 300 K forcing covariances of the Mpipi-GG chains and their
calibrated total. Mpipi-GG strengths come from capped_300K/strengths.csv (row M: gamma_h 0.734, gamma_tea 0.369 from the
SD-ratio rule; they were not fitted to temperature series, unlike CALVADOS-2 and Mpipi-Recharged), so the GG total is the
least well founded of the three. labels.csv is left unchanged, so runs already defined on it are not affected.
    python add_gg_components.py
"""
import os
import sys

import pandas as pd

sys.dont_write_bytecode = True
ROOT = os.environ['BENDER_MT_ROOT']
DATA = f'{ROOT}/analysis/ml_stage2'
CAP = f'{ROOT}/analysis/Traj Level Analysis/Analysis_FDT/capped_300K'


def main():
    L = pd.read_csv(f'{DATA}/labels.csv')
    g = pd.read_csv(f'{CAP}/capped_dchi_gg_300K.csv', usecols=['UniProt_ID', 'dchi_rg_rel_chg_cap', 'dchi_rg_rel_tea_cap'])
    g = g.set_index('UniProt_ID').rename(columns={'dchi_rg_rel_chg_cap': 'hyd', 'dchi_rg_rel_tea_cap': 'tea'})
    s = pd.read_csv(f'{CAP}/strengths.csv').set_index('model').loc['M']
    G = L.ff == 'G'
    assert L.loc[G, 'hyd'].isna().all()
    L.loc[G, 'hyd'] = L.loc[G, 'id'].map(g.hyd).values
    L.loc[G, 'tea'] = L.loc[G, 'id'].map(g.tea).values
    L.loc[G, 'total'] = L.loc[G, 'chi_300'] + s.gamma_tea * L.loc[G, 'tea'] + s.gamma_h * L.loc[G, 'hyd']
    L.to_csv(f'{DATA}/labels_v2.csv', index=False)
    print(f'GG rows {int(G.sum())}: components for {int(L.loc[G, "hyd"].notna().sum())}, total for '
          f'{int(L.loc[G, "total"].notna().sum())}; gamma_h {s.gamma_h:.3f}, gamma_tea {s.gamma_tea:.3f}')


if __name__ == '__main__':
    main()
