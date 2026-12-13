"""
fig_ismb_chimerax.py — ChimeraX renders of simulated conformers for the ISMB figures.
For each chain and temperature, frames of the CALVADOS-2 run (heldout_analysis.load, the same 3,000 frames the slopes
use) are reweighted with the ``calibrated'' saturating forcing, and the four frames whose Rg lies closest to the
reweighted mean are taken as typical conformers. Each is centred, rotated onto its principal axes and written as a
one-bead-per-residue PDB with bonds; ChimeraX draws the beads coloured by residue class (acidic, basic, aromatic, other).
    BENDER_REANALYSIS_DIR=... python fig_ismb_chimerax.py
Output: manuscript_ml/ISMB2027/latex/figures/renders/<chain>_<T>K.png (+ meta.json with the Rg values)
ChimeraX runs through `open -n -a ChimeraX script.cxc` (the binary itself hangs from a shell); the script ends with exit.
"""
import json
import os
import subprocess
import sys
import time

import mdtraj as md
import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.realpath(__file__))
CODE = os.path.dirname(HERE)
sys.path.insert(0, os.environ.get('BENDER_REANALYSIS_DIR', CODE))
sys.path.insert(0, CODE)
import heldout_analysis as HA  # noqa: E402
import saturating_forcing as SF  # noqa: E402

BM = os.environ['BENDER_MT_ROOT']
RUNS = f'{BM}/simulations/amend5s_CALVADOS2'
OUT = f'{BM}/manuscript_ml/ISMB2027/latex/figures/renders'
CHIMERAX = '/Applications/ChimeraX-1.12.app'
WORK = os.environ.get('CX_WORK', '/tmp/chimerax_work')   # ChimeraX fails on paths with spaces
CASES = [('retro', 'A5S-retro-pH70', [278, 338]), ('mini4', 'A5S-mini4-pH60', [288, 313])]
NPICK = 1
NGHOST = 8                                         # conformers drawn from the calibrated ensemble, shown ghosted
COLORS = {'acidic': '#CA534E', 'basic': '#3E6FA3', 'aromatic': '#E3A35A', 'other': '#8E97A3'}
CLASS = {**{a: 'acidic' for a in 'DE'}, **{a: 'basic' for a in 'KR'}, **{a: 'aromatic' for a in 'FWY'}}
THREE = {'A': 'ALA', 'R': 'ARG', 'N': 'ASN', 'D': 'ASP', 'C': 'CYS', 'E': 'GLU', 'Q': 'GLN', 'G': 'GLY', 'H': 'HIS',
         'I': 'ILE', 'L': 'LEU', 'K': 'LYS', 'M': 'MET', 'F': 'PHE', 'P': 'PRO', 'S': 'SER', 'T': 'THR', 'W': 'TRP',
         'Y': 'TYR', 'V': 'VAL'}


def typical_frames(run_dir, name, T):
    seq = ''.join(r.code for r in md.load_topology(os.path.join(run_dir, 'top.pdb')).residues)
    xyz, _, _ = HA.load(run_dir, name, seq)
    xyz = np.asarray(xyz, float)
    par = pd.read_csv(f'{BM}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv').set_index('name')
    c = SF.contacts('calvados', xyz, seq)
    wt, wh = SF.weights('calvados', seq, float(T), 'DEKR')
    u = (par.loc['calvados', 'gamma_tea'] * SF.energy('calvados', c, wt, 2.0)
         + par.loc['calvados', 'gamma_h'] * SF.energy('calvados', c, wh, 2.0)) / (HA.R_GAS * T)
    w = np.exp(-(u - u.min()))
    w /= w.sum()
    rg = np.sqrt(((xyz - xyz.mean(1, keepdims=True)) ** 2).sum(2).mean(1))
    target = float((w * rg).sum())
    pick = np.argsort(np.abs(rg - target))[:NPICK]
    rng = np.random.default_rng(T)
    ghost = rng.choice(len(xyz), NGHOST, replace=False, p=w)   # sampled by the calibrated weights
    return seq, xyz[pick], rg[pick], target, float((rg).mean()), xyz[ghost]


def orient(x):
    """centre and rotate onto principal axes, in A"""
    x = x - x.mean(0)
    _, _, vt = np.linalg.svd(x, full_matrices=False)
    return x @ vt.T * 10.0


def superpose(x, ref):
    """Kabsch superposition of x (nm) onto ref (A, already oriented)"""
    x = (x - x.mean(0)) * 10.0
    u, _, vt = np.linalg.svd(x.T @ ref)
    d = np.sign(np.linalg.det(u @ vt))
    return x @ (u @ np.diag([1, 1, d]) @ vt)


def write_pdb(path, seq, x):
    lines = []
    for i, (a, p) in enumerate(zip(seq, x), start=1):
        lines.append(f'ATOM  {i:5d}  CA  {THREE[a]} A{i:4d}    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00           C')
    for i in range(1, len(seq)):
        lines.append(f'CONECT{i:5d}{i + 1:5d}')
    lines.append('END')
    open(path, 'w').write('\n'.join(lines) + '\n')


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(WORK, exist_ok=True)
    meta, cxc = {}, ['set bgColor white', 'lighting soft', 'graphics quality 5', 'graphics silhouettes true width 1.2',
                     'camera ortho']
    model = 0
    for key, name, temps in CASES:
        for T in temps:
            seq, frames, rgs, target, plain, ghosts = typical_frames(os.path.join(RUNS, f'{T}K', name), name, T)
            meta[f'{key}_{T}K'] = {'rg_calibrated_mean_nm': target, 'rg_plain_mean_nm': plain, 'rg_picked_nm': rgs.tolist()}
            for j, x in enumerate(frames):
                pdb = os.path.join(WORK, f'{key}_{T}K_{j}.pdb')
                ref = orient(x)
                write_pdb(pdb, seq, ref)
                gfiles = []
                for g, xg in enumerate(ghosts):
                    gp = os.path.join(WORK, f'{key}_{T}K_ghost{g}.pdb')
                    write_pdb(gp, seq, superpose(xg, ref))
                    gfiles.append(gp)
                model += 1
                png = os.path.join(WORK, f'{key}_{T}K_{j}.png')
                cxc += ['close'] + [f'open {gp}' for gp in gfiles] + [f'open {pdb}']
                main = f'#{len(gfiles) + 1}'
                # smooth spline tubes through the beads: thick and coloured for the typical conformer, thin and
                # translucent for the ensemble behind it
                gm = f'#1-{len(gfiles)}'
                cxc += ['hide atoms', 'cartoon', f'cartoon style {gm} xsection round width 1.6 thick 1.6 sides 24',
                        f'cartoon style {main} xsection round width 6 thick 6 sides 24',
                        f'color {gm} #D4D4D4 target c', f'transparency {gm} 82 target c',
                        f'color {main} {COLORS["other"]} target c']
                for cls, col in (('acidic', COLORS['acidic']), ('basic', COLORS['basic']), ('aromatic', COLORS['aromatic'])):
                    res = ','.join(THREE[a] for a, k in CLASS.items() if k == cls)
                    cxc.append(f'color {main}:{res} {col} target c')
                # one scale for every render (0.25 A per pixel), so sizes compare across temperatures and chains
                cxc += ['view', 'zoom pixelSize 0.28', f'save {png} width 900 height 700 supersample 3 transparentBackground true']
            print(f'{key} {T} K: calibrated mean Rg {target:.2f} nm (plain {plain:.2f}), picked {np.round(rgs, 2)}', flush=True)
    cxc.append('exit')
    script = os.path.join(WORK, 'render.cxc')
    open(script, 'w').write('\n'.join(cxc) + '\n')
    json.dump(meta, open(os.path.join(OUT, 'meta.json'), 'w'), indent=1)
    for f in os.listdir(WORK):                      # clear earlier renders so the wait below sees only new files
        if f.endswith('.png'):
            os.remove(os.path.join(WORK, f))
    subprocess.run(['open', '-n', '-a', CHIMERAX, script], check=True)
    expect = [os.path.join(WORK, f'{k}_{T}K_{j}.png') for k, _, ts in CASES for T in ts for j in range(NPICK)]
    time.sleep(5)
    for _ in range(300):                             # wait until ChimeraX has run the script to its exit
        running = subprocess.run(['pgrep', '-x', 'ChimeraX'], capture_output=True).returncode == 0
        if not running and all(os.path.exists(p) for p in expect):
            break
        time.sleep(2)
    import shutil
    for p in expect + [p.replace('.png', '.pdb') for p in expect] + [script]:
        if os.path.exists(p):
            shutil.copy2(p, OUT)
    print('renders:', sum(os.path.exists(p) for p in expect), 'of', len(expect))


if __name__ == '__main__':
    main()
