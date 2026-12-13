"""
build_aux.py — auxiliary multi-task targets for ResponseNet (--aux), after GeoGraph (arXiv 2510.00774), where graph and
shape targets lifted derived properties: the 300 K ensemble means of ln Ree, asphericity delta and four contact-graph
metrics (global efficiency, average clustering, transitivity, fragmentation index), per force field, from the same FDT
files as the main labels. train.py z-scores each column.
    python build_aux.py
Output: analysis/ml_stage2/aux_targets.csv (ff, id, aux_lnRee, aux_delta, aux_geff, aux_clust, aux_trans, aux_frag)
"""
import os
import sys

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
ROOT = os.environ['BENDER_MT_ROOT']
TLA = f'{ROOT}/analysis/Traj Level Analysis'
SRC = {'C': f'{TLA}/Analysis_FDT/fdt_results_300K.csv', 'R': f'{TLA}/Analysis_FDT_RECHARGED/recharged_fdt_300K.csv',
       'G': f'{TLA}/Analysis_FDT_MPIPI/mpipi_300K_fdt.csv'}
MET = {'ree': 'aux_lnRee', 'delta': 'aux_delta', 'global_efficiency': 'aux_geff', 'avg_clustering': 'aux_clust',
       'transitivity': 'aux_trans', 'fragmentation_index': 'aux_frag'}


def main():
    out = []
    for ff, path in SRC.items():
        d = pd.read_csv(path)
        if 'max_bond_nm' in d:
            d = d[d.max_bond_nm <= 1]
        w = d[d.metric.isin(MET)].pivot_table(index='UniProt_ID', columns='metric', values='A_mean').rename(columns=MET)
        w['aux_lnRee'] = np.log(w.aux_lnRee)
        w['ff'] = ff
        out.append(w.reset_index().rename(columns={'UniProt_ID': 'id'}))
    A = pd.concat(out)[['ff', 'id'] + list(MET.values())]
    A.to_csv(f'{ROOT}/analysis/ml_stage2/aux_targets.csv', index=False)
    print(A.groupby('ff').size().to_dict(), A.iloc[:, 2:].describe().loc[['mean', 'std']].round(3).to_string())


if __name__ == '__main__':
    main()
