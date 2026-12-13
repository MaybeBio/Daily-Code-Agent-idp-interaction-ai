"""
fig4_render.py — ChimeraX render for Fig. 4c: the typical retro-nuclease conformer of Fig. 1b (278 K) drawn twice as a
smooth tube, coloured by each residue's attribution to the fixed-solvent term and to the solvation terms
(residue_attribution.py), blue for compaction and red for expansion, each on a symmetric scale set by the 95th
percentile of its absolute values. Rendering happens in the scratchpad (ChimeraX fails on paths with spaces).
    python fig4_render.py
Output: manuscript_ml/ISMB2027/latex/figures/renders/retro_attr_{fixed,solv}.png and attr_scale.json
"""
import json
import os
import shutil
import subprocess
import time

import numpy as np
import pandas as pd

BM = os.environ['BENDER_MT_ROOT']
OUT = f'{BM}/manuscript_ml/ISMB2027/latex/figures/renders'
WORK = os.environ.get('CX_WORK', '/tmp/chimerax_work')
CHIMERAX = '/Applications/ChimeraX-1.12.app'
BLUE, RED = '#2E6FA3', '#CA534E'


def main():
    os.makedirs(WORK, exist_ok=True)
    A = pd.read_csv(f'{BM}/analysis/ml_stage2/interpret/attribution_retro.csv')
    base = open(f'{OUT}/retro_278K_0.pdb').read().splitlines()
    scale, cxc = {}, ['set bgColor white', 'lighting soft', 'graphics quality 5', 'graphics silhouettes true width 1.2',
                      'camera ortho']
    for term, col in (('fixed', 'fixed_solvent'), ('solv', 'solvation')):
        v = A[col].values
        vmax = float(np.percentile(np.abs(v), 95))
        scale[term] = vmax
        lines = []
        for ln in base:
            if ln.startswith('ATOM'):
                i = int(ln[22:26]) - 1
                ln = ln[:60] + f'{v[i] * 1000:6.2f}' + ln[66:]       # B-factor holds attribution x 1000
            lines.append(ln)
        pdb = f'{WORK}/retro_attr_{term}.pdb'
        open(pdb, 'w').write('\n'.join(lines) + '\n')
        m = vmax * 1000
        png = f'{WORK}/retro_attr_{term}.png'
        cxc += ['close', f'open {pdb}', 'hide atoms', 'cartoon', 'cartoon style xsection round width 6 thick 6 sides 24',
                f'color bfactor palette {-m:.3f},{BLUE}:0,white:{m:.3f},{RED} target c',
                'view', 'zoom pixelSize 0.22', f'save {png} width 900 height 700 supersample 3 transparentBackground true']
    cxc.append('exit')
    script = f'{WORK}/render_attr.cxc'
    open(script, 'w').write('\n'.join(cxc) + '\n')
    for t in ('fixed', 'solv'):
        p = f'{WORK}/retro_attr_{t}.png'
        if os.path.exists(p):
            os.remove(p)
    subprocess.run(['open', '-n', '-a', CHIMERAX, script], check=True)
    time.sleep(5)
    for _ in range(150):
        running = subprocess.run(['pgrep', '-x', 'ChimeraX'], capture_output=True).returncode == 0
        if not running:
            break
        time.sleep(2)
    for t in ('fixed', 'solv'):
        shutil.copy2(f'{WORK}/retro_attr_{t}.png', OUT)
    json.dump(scale, open(f'{OUT}/attr_scale.json', 'w'), indent=1)
    print('renders done, scales (% per K per residue):', {k: round(v, 4) for k, v in scale.items()})


if __name__ == '__main__':
    main()
