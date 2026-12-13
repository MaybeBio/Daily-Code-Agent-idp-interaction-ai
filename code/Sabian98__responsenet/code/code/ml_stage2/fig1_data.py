"""
fig1_data.py — ResponseNet outputs for the two worked examples of Fig. 1 (retro-nuclease, minielastin 4), mean over the
five core models of GAIVI_ML2 (runs_gaivi/core_tie_s0..4), CALVADOS-2 head: ln Rg at the five temperatures, chi at the
five temperatures, C_hyd and C_TEA. Run in the env with PyTorch; fig_ismb.py reads the result.
    python fig1_data.py
Output: analysis/ml_stage2/fig1_data.csv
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

BM = os.environ['BENDER_MT_ROOT']
D2 = f'{BM}/analysis/ml_stage2'
lam = pd.read_csv(os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv')).set_index('one').lambdas.to_dict()
fasta, k = {}, None
for line in open(f'{BM}/gaivi_staging/GAIVI_AMEND5S/calvados/forms.fasta'):
    line = line.strip()
    if line.startswith('>'):
        k = line[1:]
        fasta[k] = ''
    elif k:
        fasta[k] += line
nets = []
for s in range(5):
    n = M.ResponseNet(lam)
    n.load_state_dict(torch.load(f'{D2}/runs_gaivi/core_tie_s{s}/fold_0.pt', map_location='cpu'))
    n.eval()
    nets.append(n)
rows = []
with torch.no_grad():
    for name in ('retro', 'mini4'):
        outs = [n(M.encode(fasta[name]).unsqueeze(0), torch.tensor([M.FFS['C']])) for n in nets]
        lnrg = np.mean([o['lnRg'][0].numpy() for o in outs], 0)
        chi = np.mean([o['chi'][0].numpy() for o in outs], 0)
        hyd = float(np.mean([o['hyd'][0].item() for o in outs]))
        tea = float(np.mean([o['tea'][0].item() for o in outs]))
        for i, T in enumerate(M.TEMPS):
            rows.append({'set': name, 'T': T, 'lnRg': lnrg[i], 'chi': chi[i], 'hyd': hyd, 'tea': tea})
pd.DataFrame(rows).to_csv(f'{D2}/fig1_data.csv', index=False)
print(pd.DataFrame(rows).round(4).to_string(index=False))
