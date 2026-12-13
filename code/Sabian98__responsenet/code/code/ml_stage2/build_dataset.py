"""
build_dataset.py — ML stage 2 (option A): one long table of training labels for the physics-structured sequence model.

One row per (force field, chain). Columns:
  ff            C (CALVADOS-2), R (Mpipi-Recharged), G (Mpipi-GG)
  id, sequence, group (BENDER_BIO cluster_id; unclustered chains and GG-only chains are their own group)
  lnRg_<T>      ln <Rg> in nm at T = 278, 288, 300, 310, 320 K (NaN where not simulated)
  chi_<T>       plain-model susceptibility, 100 chi_total / <Rg> in % per K (energy fluctuation-response)
  chise_<T>     its standard error, same units
  hyd, tea      300 K per-unit-strength covariance terms of the saturating charged-group and TEA forcings (C and R only)
  total         the calibrated 300 K slope, chi_300 + gamma_tea tea + gamma_h hyd (C and R only)
Sources: Analysis_FDT/fdt_results_<T>K.csv (C), Analysis_FDT_RECHARGED/recharged_fdt_300K.csv (R, max_bond_nm <= 1),
Analysis_FDT_MPIPI/mpipi_<T>K_fdt.csv (G), capped_300K/capped_dchi_{calvados,recharged}_300K.csv, capped_model_params.csv.
    python build_dataset.py
Output: analysis/ml_stage2/labels.csv
"""
import sys

sys.dont_write_bytecode = True

import os  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.environ['BENDER_MT_ROOT']
TLA = f'{ROOT}/analysis/Traj Level Analysis'
BIO = os.environ['BENDER_BIO_CSV']
PARAMS = f'{ROOT}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv'
OUT = f'{ROOT}/analysis/ml_stage2'
TEMPS = [278, 288, 300, 310, 320]
AA = set('ACDEFGHIKLMNPQRSTVWY')


def fdt(path, extra_filter=None):
    d = pd.read_csv(path)
    d = d[d.metric == 'rg']
    if extra_filter is not None:
        d = d[extra_filter(d)]
    d = d.set_index('UniProt_ID')
    return pd.DataFrame({'lnRg': np.log(d.A_mean), 'chi': 100 * d.chi_total / d.A_mean,
                         'chise': 100 * d.chi_total_se / d.A_mean})


def components(tag):
    c = pd.read_csv(f'{TLA}/Analysis_FDT/capped_300K/capped_dchi_{tag}_300K.csv',
                    usecols=['UniProt_ID', 'dchi_rg_rel_chg_cap', 'dchi_rg_rel_tea_cap']).set_index('UniProt_ID')
    return c.rename(columns={'dchi_rg_rel_chg_cap': 'hyd', 'dchi_rg_rel_tea_cap': 'tea'})


def wide(per_t):
    parts = []
    for T, d in per_t.items():
        parts.append(d.add_suffix(f'_{T}'))
    return pd.concat(parts, axis=1)


def main():
    os.makedirs(OUT, exist_ok=True)
    bio = pd.read_csv(BIO, usecols=['UniProt_ID', 'sequence', 'cluster_id'], low_memory=False).set_index('UniProt_ID')
    par = pd.read_csv(PARAMS).set_index('name')
    frames = []

    C = wide({T: fdt(f'{TLA}/Analysis_FDT/fdt_results_{T}K.csv') for T in TEMPS}).join(components('calvados'))
    C['ff'] = 'C'
    R = wide({300: fdt(f'{TLA}/Analysis_FDT_RECHARGED/recharged_fdt_300K.csv', lambda d: d.max_bond_nm <= 1)})
    R = R.join(components('recharged'), how='inner')
    R['ff'] = 'R'
    G = wide({T: fdt(f'{TLA}/Analysis_FDT_MPIPI/mpipi_{T}K_fdt.csv') for T in TEMPS})
    G['ff'] = 'G'
    gseq = pd.read_csv(f'{TLA}/Analysis_FDT_MPIPI/mpipi_300K.csv', usecols=['UniProt_ID', 'sequence']).set_index('UniProt_ID')

    for key, d, name in (('C', C, 'calvados'), ('R', R, 'recharged'), ('G', G, None)):
        if name:
            g_t, g_h = float(par.loc[name, 'gamma_tea']), float(par.loc[name, 'gamma_h'])
            d['total'] = d.chi_300 + g_t * d.tea + g_h * d.hyd
        seqs = bio.sequence.reindex(d.index)
        if key == 'G':
            seqs = seqs.fillna(gseq.sequence.reindex(d.index))
        d['sequence'] = seqs
        frames.append(d)

    L = pd.concat(frames)
    L.index.name = 'id'
    L = L.reset_index()
    L = L[L.sequence.notna()]
    L['sequence'] = L.sequence.map(lambda s: ''.join(c for c in s if c in AA))
    cl = bio.cluster_id.reindex(L.id).to_numpy(dtype=float, copy=True)
    miss = np.isnan(cl)
    # unclustered chains get a unique negative group per id, shared across force fields
    uid = {k: -(i + 1) for i, k in enumerate(sorted(set(L.id[miss])))}
    cl[miss] = [uid[k] for k in L.id[miss]]
    L['group'] = cl.astype(int)
    L['kingdom'] = L.id.map(pd.read_csv(BIO, usecols=['UniProt_ID', 'kingdom'], low_memory=False).set_index('UniProt_ID').kingdom)
    # group is replaced by the 30 percent identity clusters of make_splits.py, which must be rerun after this script
    cols = ['ff', 'id', 'group', 'kingdom', 'sequence'] + [f'{v}_{T}' for v in ('lnRg', 'chi', 'chise') for T in TEMPS] + ['hyd', 'tea', 'total']
    L = L.reindex(columns=cols)
    L.to_csv(f'{OUT}/labels.csv', index=False)
    print(L.groupby('ff').agg(n=('id', 'size'), with_5T=('chi_278', lambda x: int(x.notna().sum())),
                              with_comp=('hyd', lambda x: int(x.notna().sum())),
                              median_len=('sequence', lambda s: int(s.str.len().median())),
                              max_len=('sequence', lambda s: int(s.str.len().max()))).to_string())
    print(f'groups: {L.group.nunique()}')


if __name__ == '__main__':
    main()
