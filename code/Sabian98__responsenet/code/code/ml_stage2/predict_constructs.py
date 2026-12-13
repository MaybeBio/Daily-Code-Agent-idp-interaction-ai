"""
predict_constructs.py — ResponseNet predictions for the Amendment 5 constructs (primary and secondary series), from
sequence alone, before any measured value of the secondary series is read: mean over the three viral-holdout models
(runs/main_viral_s0..2/fold_0.pt, trained without viral chains), at 300 K and BENDER conditions (150 mM), for
CALVADOS-2 and Mpipi-Recharged: chi, gamma_h C_hyd, gamma_tea C_tea, the assembled total and the curve slope at
278 and 320 K.
    python predict_constructs.py
Output: analysis/ml_stage2/construct_predictions.csv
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

ROOT = os.environ['BENDER_MT_ROOT']
DATA = f'{ROOT}/analysis/ml_stage2'
RES = os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv')
PARAMS = f'{ROOT}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv'
FASTAS = {'primary': f'{ROOT}/gaivi_staging/GAIVI_AMEND5/calvados/forms.fasta',
          'secondary': f'{ROOT}/gaivi_staging/GAIVI_AMEND5S/calvados/forms.fasta'}
TAGS = ['main_viral_s0', 'main_viral_s1', 'main_viral_s2']


def read_fasta(p):
    out, k = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith('>'):
            k = line[1:]
            out[k] = ''
        elif k:
            out[k] += line
    return out


def main():
    lam = pd.read_csv(RES).set_index('one').lambdas.to_dict()
    par = pd.read_csv(PARAMS).set_index('name')
    nets = []
    for t in TAGS:
        net = M.ResponseNet(lam)
        net.load_state_dict(torch.load(f'{DATA}/runs/{t}/fold_0.pt', map_location='cpu'))
        net.eval()
        nets.append(net)
    rows = []
    for role, f in FASTAS.items():
        for name, seq in read_fasta(f).items():
            for ff, pname in (('C', 'calvados'), ('R', 'recharged')):
                g_t, g_h = float(par.loc[pname, 'gamma_tea']), float(par.loc[pname, 'gamma_h'])
                outs = []
                with torch.no_grad():
                    for net in nets:
                        o = net(M.encode(seq).unsqueeze(0), torch.tensor([M.FFS[ff]]))
                        outs.append([o['chi'][0, 2].item(), o['hyd'][0].item(), o['tea'][0].item(),
                                     o['chi'][0, 0].item(), o['chi'][0, 4].item()])
                o = np.array(outs)
                m, s = o.mean(0), o.std(0)
                tot = o[:, 0] + g_t * o[:, 2] + g_h * o[:, 1]
                rows.append({'set': name, 'role': role, 'ff': ff, 'length': len(seq),
                             'chi300': m[0], 'solv_hyd': g_h * m[1], 'solv_tea': g_t * m[2],
                             'total': tot.mean(), 'total_sd_seeds': tot.std(), 'chi278': m[3], 'chi320': m[4]})
    P = pd.DataFrame(rows)
    P.to_csv(f'{DATA}/construct_predictions.csv', index=False)
    pd.set_option('display.width', 200)
    print(P.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
