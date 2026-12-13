"""
residue_attribution.py — per-residue attribution of ResponseNet's outputs for one chain (default retro-nuclease,
CALVADOS-2 head): gradient x input at the residue features (interpret.attribute), mean over the five core models of
GAIVI_ML2 (runs_gaivi/core_tie_s0..4). Columns: fixed-solvent term (chi at 300 K) and solvation terms
(gamma_h C_hyd + gamma_TEA C_TEA), both in % per K, so each column sums to roughly that term's prediction.
Run in the env with PyTorch.
    python residue_attribution.py [chain]
Output: analysis/ml_stage2/interpret/attribution_<chain>.csv
"""
import os
import sys

import numpy as np
import pandas as pd
import torch

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)
import model as M  # noqa: E402
from interpret import attribute  # noqa: E402

BM = os.environ['BENDER_MT_ROOT']
D2 = f'{BM}/analysis/ml_stage2'


def main(chain='retro'):
    fasta, k = {}, None
    for line in open(f'{BM}/gaivi_staging/GAIVI_AMEND5S/calvados/forms.fasta'):
        line = line.strip()
        if line.startswith('>'):
            k = line[1:]
            fasta[k] = ''
        elif k:
            fasta[k] += line
    seq = fasta[chain]
    lam = pd.read_csv(os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv')).set_index('one').lambdas.to_dict()
    par = pd.read_csv(f'{BM}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv').set_index('name')
    g_t, g_h = float(par.loc['calvados', 'gamma_tea']), float(par.loc['calvados', 'gamma_h'])
    chi, solv, pred = [], [], []
    for s in range(5):
        net = M.ResponseNet(lam)
        net.load_state_dict(torch.load(f'{D2}/runs_gaivi/core_tie_s{s}/fold_0.pt', map_location='cpu'))
        net.eval()
        A = attribute(net, M.encode(seq), M.FFS['C'], torch.device('cpu'))
        chi.append(A['chi'])
        solv.append(g_h * A['hyd'] + g_t * A['tea'])
        pred.append((A['pred']['chi'], g_h * A['pred']['hyd'] + g_t * A['pred']['tea']))
    out = pd.DataFrame({'pos': np.arange(1, len(seq) + 1), 'aa': list(seq), 'fixed_solvent': np.mean(chi, 0),
                        'solvation': np.mean(solv, 0)})
    out.to_csv(f'{D2}/interpret/attribution_{chain}.csv', index=False)
    p = np.mean(pred, 0)
    print(f'{chain}: {len(seq)} residues; sums {out.fixed_solvent.sum():.3f} / {out.solvation.sum():.3f} '
          f'against predictions {p[0]:.3f} / {p[1]:.3f}')
    print(out.groupby('aa')[['fixed_solvent', 'solvation']].mean().round(4).sort_values('solvation').to_string())


if __name__ == '__main__':
    main(*(sys.argv[1:] or ['retro']))
