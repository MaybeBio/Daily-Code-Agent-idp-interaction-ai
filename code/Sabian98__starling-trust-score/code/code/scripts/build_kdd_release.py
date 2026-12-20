"""
Assemble the public release of the KDD 2027 trust-score work in a local folder (nothing is uploaded).

Writes <project_root>/release/kdd27-trust/:
  README.md                         what each file is, columns, how it maps to the paper
  human_regions.csv                 21,826 unique human disordered regions: sequence, cap and relaxation scores and labels
  human_regions_features.csv        the 39 sequence features of those regions
  heldout_validation.csv            the 1,007 labeled regions: simulated and generated responses, scores, labels
  code/                             the scripts, configs and the sresp modules as used (cluster and NAS paths unchanged)

The Mpipi-GG parameter file is not copied (it belongs to its authors); the README says where to get it.

    python scripts/build_kdd_release.py
"""
from __future__ import annotations

import os
import re
import shutil
import sys

import numpy as np
import pandas as pd
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = yaml.safe_load(open(os.path.join(ROOT, 'configs', 'paths.yaml')))
R = P['results_root']
K = os.path.join(R, 'kdd27')
OUT = os.path.join(P['project_root'], 'release', 'kdd27-trust')
SCRIPTS = ['trust_cap.py', 'trust_regions.py', 'trust_gaivi.py', 'trust_relax_score.py', 'trust_features.py',
           'trust_observables.py', 'figures_kdd27.py', 'gaivi_trust_sample.py', 'gaivi_trust_relax.py', 'trust_stage.py',
           'trust_stage_relax.py', 'build_kdd_release.py']
SRC = ['__init__.py', 'io.py', 'starling_runner.py', 'mpipi_system.py', 'trust.py', 'observables.py',
       'forcefield/__init__.py', 'forcefield/mpipi_gg.py']
LICENSE = '''MIT License

Copyright (c) 2026 Taseef Rahman

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
'''
lab3 = lambda m: np.where(m < -2, 'trusted', np.where(m > 2, 'distrusted', 'uncertain'))  # noqa: E731


def main():
    os.makedirs(OUT, exist_ok=True)
    reg = pd.read_csv(os.path.join(K, 'regions', 'regions.tsv'), sep='\t', keep_default_na=False)
    reg = reg[reg.duplicate_of == ''][['name', 'accession', 'gene', 'protein_length', 'start', 'end', 'n_residues',
                                       'training_overlap', 'albatross', 'sequence']]
    reg = reg.rename(columns={'training_overlap': 'albatross_overlap', 'albatross': 'albatross_overlap_level'})
    g = pd.read_csv(os.path.join(K, 'trust_gaivi', 'proteome_regions.csv'))[['name', 'raw', 'cap', 'margin', 'flip']]
    g = g.rename(columns={'raw': 'response_raw_pct_per_K', 'cap': 'response_capped_pct_per_K',
                          'margin': 'crossing_margin_cap', 'flip': 'sign_flip_cap'})
    x = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v2_merged.csv'))
    x = x[x.set == 'proteome'][['name', 'relax', 'margin_relax', 'flip_relax']].rename(
        columns={'relax': 'response_relaxed_pct_per_K', 'margin_relax': 'crossing_margin_relaxation',
                 'flip_relax': 'sign_flip_relaxation'})
    d = reg.merge(g, on='name').merge(x, on='name', how='left')
    d['label_cap'] = lab3(d.crossing_margin_cap.to_numpy())
    d['label_relaxation'] = np.where(d.crossing_margin_relaxation.isna(), '', lab3(d.crossing_margin_relaxation.fillna(0).to_numpy()))
    ob = os.path.join(K, 'trust_observables', 'proteome.csv')
    if os.path.exists(ob):
        o = pd.read_csv(ob)[['name', 'ree_margin', 'ree_margin_relax', 'delta_margin', 'delta_margin_relax']].rename(
            columns={'ree_margin': 'crossing_margin_cap_ree', 'ree_margin_relax': 'crossing_margin_relaxation_ree',
                     'delta_margin': 'crossing_margin_cap_asphericity',
                     'delta_margin_relax': 'crossing_margin_relaxation_asphericity'})
        d = d.merge(o, on='name', how='left')
    d.to_csv(os.path.join(OUT, 'human_regions.csv'), index=False)
    f = pd.read_csv(os.path.join(K, 'trust_features', 'features.csv')).drop(
        columns=['margin', 'label', 'training_overlap', 'heldout_overlap', 'pro_frac', 'aro_frac', 'oof_margin',
                 'oof_pro_margin'], errors='ignore')
    f.drop(columns=[c for c in ('accession', 'gene', 'protein_length', 'start', 'end') if c in f]).to_csv(
        os.path.join(OUT, 'human_regions_features.csv'), index=False)

    c = pd.read_csv(os.path.join(K, 'trust_cap', 'per_region.csv'))
    seq = pd.read_csv(os.path.join(P['project_root'], 'gaivi', 'GAIVI_TRUST', 'regions.tsv'), sep='\t',
                      keep_default_na=False)
    seq = seq[seq.set == 'heldout'][['name', 'sequence']].rename(columns={'name': 'UniProt_ID'})
    h = c[['UniProt_ID', 'n_residues', 'chi_md', 'chi_md_se', 'md_sig', 'raw', 'cap', 'margin', 'flip']].rename(
        columns={'chi_md': 'response_simulated_pct_per_K', 'chi_md_se': 'response_simulated_se', 'md_sig': 'simulated_response_clear',
                 'raw': 'response_raw_pct_per_K', 'cap': 'response_capped_pct_per_K', 'margin': 'crossing_margin_cap',
                 'flip': 'sign_flip_cap'})
    h = h.merge(seq, on='UniProt_ID')
    r = pd.read_csv(os.path.join(K, 'trust_relax', 'per_region_v2.csv'))[['name', 'relax', 'margin_relax']].rename(
        columns={'name': 'UniProt_ID', 'relax': 'response_relaxed_pct_per_K', 'margin_relax': 'crossing_margin_relaxation'})
    h = h.merge(r, on='UniProt_ID', how='left')
    h['label_cap'] = lab3(h.crossing_margin_cap.to_numpy())
    h['label_relaxation'] = np.where(h.crossing_margin_relaxation.isna(), '', lab3(h.crossing_margin_relaxation.fillna(0).to_numpy()))
    h['raw_sign_matches_simulation'] = np.sign(h.response_raw_pct_per_K) == np.sign(h.response_simulated_pct_per_K)
    obh = os.path.join(K, 'trust_observables', 'heldout.csv')
    if os.path.exists(obh):
        o = pd.read_csv(obh)[['name', 'ree_margin', 'ree_margin_relax', 'delta_margin', 'delta_margin_relax']].rename(
            columns={'name': 'UniProt_ID', 'ree_margin': 'crossing_margin_cap_ree',
                     'ree_margin_relax': 'crossing_margin_relaxation_ree', 'delta_margin': 'crossing_margin_cap_asphericity',
                     'delta_margin_relax': 'crossing_margin_relaxation_asphericity'})
        h = h.merge(o, on='UniProt_ID', how='left')
    h.to_csv(os.path.join(OUT, 'heldout_validation.csv'), index=False)

    code = os.path.join(OUT, 'code')
    shutil.rmtree(code, ignore_errors=True)
    for s in SCRIPTS:
        os.makedirs(os.path.join(code, 'scripts'), exist_ok=True)
        shutil.copy(os.path.join(ROOT, 'scripts', s), os.path.join(code, 'scripts', s))
    for s in SRC:
        os.makedirs(os.path.dirname(os.path.join(code, 'src', 'sresp', s)), exist_ok=True)
        shutil.copy(os.path.join(ROOT, 'src', 'sresp', s), os.path.join(code, 'src', 'sresp', s))
    shutil.copytree(os.path.join(ROOT, 'configs', 'kdd27'), os.path.join(code, 'configs', 'kdd27'),
                    ignore=shutil.ignore_patterns('._*', '__pycache__'))
    shutil.copy(os.path.join(ROOT, 'configs', 'paths.yaml'), os.path.join(code, 'configs', 'paths.yaml'))
    # cluster user name out of the public copy of the configs
    for root, _, files in os.walk(os.path.join(code, 'configs')):
        for fn in files:
            fp = os.path.join(root, fn)
            if fn.startswith('._'):
                continue
            txt = open(fp).read()
            new = re.sub(r'/general/[^/\s]+', '/general/$USER', txt)
            if new != txt:
                open(fp, 'w').write(new)
    open(os.path.join(OUT, 'LICENSE'), 'w').write(LICENSE)
    open(os.path.join(OUT, '.gitignore'), 'w').write('._*\n__pycache__/\n*.pyc\n.DS_Store\n')
    n_h, n_d = len(h), len(d)
    open(os.path.join(OUT, 'README.md'), 'w').write(f"""# A free trust score for STARLING ensembles of disordered proteins

Code and per-region tables for the KDD 2027 paper "A Free Trust Score for STARLING Ensembles of Disordered Proteins Mapped
Across the Human Proteome" (in preparation).

The score tells whether the temperature response of an ensemble generated by STARLING can be trusted, without any reference
simulation. The **cap score** compares the response of the samples as generated with their response once the steric repulsion
of each residue pair is capped at 1 kT. The **relaxation score** replaces the capped samples with samples that were relaxed
briefly in the Mpipi-GG force field.

Code is released under the MIT license (see `LICENSE`). The tables are derived from public sequences (UniProt, CC BY 4.0)
and from simulations and samples generated for this work.

## Files

| File | What it is |
|---|---|
| `human_regions.csv` | {n_d:,} unique human disordered regions of 30 to 380 residues (metapredict version 3 on UniProt UP000005640), with their sequence, overlap with the public ALBATROSS library, and the responses, crossing margins and labels of STARLING's samples under both scores |
| `human_regions_features.csv` | the 39 sequence features of those regions (composition, charge, hydropathy, Proline patterning, Mpipi-GG residue size, length and position) |
| `heldout_validation.csv` | the {n_h:,} regions with Mpipi-GG simulations, with simulated and generated responses, scores and labels. The simulated response is clear for 772 of them (`simulated_response_clear`) |
| `code/` | scripts, configs and the `sresp` modules as used. The paths in the configs are those of our cluster and NAS and must be changed |

## Columns

| Column | Meaning |
|---|---|
| `response_*_pct_per_K` | temperature response of the radius of gyration, in percent of its mean per kelvin, from Cov(Rg, H) / RT^2 |
| `response_raw_*`, `response_capped_*`, `response_relaxed_*` | the response of the samples as generated, with the steric repulsion of each pair capped at 1 kT, and after relaxation |
| `crossing_margin_cap`, `crossing_margin_relaxation` | m = -sign(raw response) x (capped or relaxed response) / its jackknife standard error |
| `label_cap`, `label_relaxation` | trusted for m < -2, distrusted for m > 2, uncertain otherwise |
| `sign_flip_cap`, `sign_flip_relaxation` | 1 if the raw response and the capped or relaxed response have opposite signs |
| `*_ree`, `*_asphericity` | the same margins for the end-to-end distance and the asphericity |

## Changes

**December 17, 2026.** The two scores were renamed to match the paper, so columns that ended in `_free` and `_exact` now end
in `_cap` and `_relaxation`. The column `response_relaxed_raw_units` was described as nm per K by mistake. Its values have
always been percent per K, and it is now called `response_relaxed_pct_per_K`. No value in any table changed.

## Requirements

STARLING 2.0.2 (sampling), LAMMPS 22 July 2025 with the `wf/cut` pair style (relaxation), NumPy, SciPy, pandas and
scikit-learn. The Mpipi-GGv23 parameters are in the public file `lammps_Mpipi_GGv23.in` of
github.com/holehouse-lab/supportingdata (2024/albatross_2024/simulations). Place a copy at
`code/src/sresp/forcefield/data/mpipi_gg_v23.in`.
""")
    print('release folder:', OUT, '| human regions', n_d, '| validation regions', n_h)


if __name__ == '__main__':
    main()
