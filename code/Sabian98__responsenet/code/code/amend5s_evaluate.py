"""
amend5s_evaluate.py — the secondary held-out series of Amendment 5 (designed and unfolded-state chains, GAIVI_AMEND5S):
the calibrated (saturating, charged-group) model with its paper strengths, nothing refitted, exactly as amend5_evaluate.py
does for the primary series.

  prepare : per run, 3,000 evenly spaced frames of the second half (heldout_analysis.load), Rg, the Kirkwood mean of
            1/r_ij (Rh), the dye-to-dye distance for the two Yfh1 FRET constructs (16/120 and 47/120), and the
            per-residue contact counts for the forcing (saturating_forcing.contacts)
  slopes  : calibrated and plain slopes (s = 100 d ln<A>/dT, 10-block jackknife) per construct, observable and
            measurement window, plus the calibrated and plain values at every temperature (curves.csv), before any
            measured value is read

    BENDER_REANALYSIS_DIR=... python amend5s_evaluate.py prepare --model calvados|recharged [--workers 4]
    BENDER_REANALYSIS_DIR=... python amend5s_evaluate.py slopes
Outputs: analysis/heldout_temperature/amendment5s/results/{npz_<model>/, model_slopes.csv, curves.csv}
"""
import sys

sys.dont_write_bytecode = True

import argparse  # noqa: E402
import glob  # noqa: E402
import multiprocessing as mp  # noqa: E402
import os  # noqa: E402
import traceback  # noqa: E402

import mdtraj as md  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, os.environ.get('BENDER_REANALYSIS_DIR', HERE))
sys.path.insert(0, HERE)
import heldout_analysis as HA  # noqa: E402
import saturating_forcing as SF  # noqa: E402

BM = HA.BM
OUT = f'{BM}/analysis/heldout_temperature/amendment5s/results'
RUNS = {'calvados': f'{BM}/simulations/amend5s_CALVADOS2', 'recharged': f'{BM}/simulations/amend5s_MPIPI_Recharged'}
PARAMS = f'{BM}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv'
CSAT = 2.0
NB = 10
LABEL = {'calvados': 'CALVADOS-2', 'recharged': 'Mpipi-Recharged'}
DYES = {'yfh1a': (15, 119), 'yfh1b': (46, 119)}          # 0-based bead indices of the labelled residues 16/120, 47/120
# construct -> list of (window name, observable, low K, high K); observables Rg, Rh, mean_loop (dye-to-dye distance)
WINDOWS = {
    'retro': [('DLS 5-65 C', 'Rh', 270, 340), ('SV AUC 4-37 C', 'Rh', 270, 311), ('all, Rg', 'Rg', 270, 340)],
    'mini1': [('PFG NMR 15-40 C', 'Rh', 280, 320), ('all, Rg', 'Rg', 280, 320)],
    'mini3': [('PFG NMR 15-40 C', 'Rh', 280, 320), ('all, Rg', 'Rg', 280, 320)],
    'mini4': [('PFG NMR 15-40 C', 'Rh', 280, 320), ('all, Rg', 'Rg', 280, 320)],
    'mod24': [('PFG NMR 15-40 C', 'Rh', 280, 320), ('all, Rg', 'Rg', 280, 320)],
    'elp': [('SV AUC and DLS 5-35 C', 'Rh', 270, 315), ('all, Rg', 'Rg', 270, 315)],
    'yfh1a': [('smFRET 1-59 C', 'mean_loop', 270, 340), ('smFRET 1-47 C', 'mean_loop', 270, 321), ('all, Rg', 'Rg', 270, 340)],
    'yfh1b': [('smFRET 1-59 C', 'mean_loop', 270, 340), ('smFRET 1-47 C', 'mean_loop', 270, 321), ('all, Rg', 'Rg', 270, 340)],
    'ctl9': [('SAXS 5-60 C', 'Rg', 270, 340)],
}


def set_of(name):
    return name.split('-')[1]          # A5S-retro-pH70 (CALVADOS-2) or A5S-retro (Mpipi-Recharged) -> retro


def run_dirs(model):
    out = []
    for d in sorted(glob.glob(os.path.join(RUNS[model], '*K', 'A5S-*'))):
        if os.path.basename(d).startswith('._'):
            continue
        out.append((d, os.path.basename(d), int(os.path.basename(os.path.dirname(d))[:-1])))
    return out


def _prepare_one(args):
    model, d, name, T = args
    out = os.path.join(OUT, f'npz_{model}', f'{name}_{T}K.npz')
    if os.path.exists(out):
        return name, T, 'exists'
    try:
        seq = ''.join(r.code for r in md.load_topology(os.path.join(d, 'top.pdb')).residues)
        xyz, idx, n = HA.load(d, name, seq)
        obs = HA.observables(xyz, name)
        st = set_of(name)
        if st in DYES:
            p, q = DYES[st]
            obs['loop'] = np.linalg.norm(np.asarray(xyz, float)[:, p] - np.asarray(xyz, float)[:, q], axis=1)
        c = SF.contacts(model, xyz, seq)
        np.savez_compressed(out, T=T, set=st, seq=seq, n_frames_total=n, c=c, **{f'obs_{k}': v for k, v in obs.items()})
        return name, T, f'ok, {len(c)} frames of {n}'
    except Exception as ex:  # noqa: BLE001
        return name, T, f'FAILED {ex!r} | {traceback.format_exc()[-300:]}'.replace('\n', ' ')


def prepare(model, workers):
    os.makedirs(os.path.join(OUT, f'npz_{model}'), exist_ok=True)
    tasks = [(model, *r) for r in run_dirs(model)]
    print(f'{model}: {len(tasks)} runs', flush=True)
    with mp.get_context('spawn').Pool(workers) as pool:
        for name, T, msg in pool.imap_unordered(_prepare_one, tasks):
            print(f'{name} {T} K: {msg}', flush=True)


def series(model, st, lo, hi):
    out = {}
    for f in glob.glob(os.path.join(OUT, f'npz_{model}', '*.npz')):
        if os.path.basename(f).startswith('._'):
            continue
        z = dict(np.load(f))
        T = int(z['T'])
        if str(z['set']) != st or not (lo <= T <= hi):
            continue
        wt, wh = SF.weights(model, str(z['seq']), float(T), 'DEKR')
        z['E_hyd_tsat'] = SF.energy(model, z['c'], wt, CSAT)
        z['E_hyd_hsat'] = SF.energy(model, z['c'], wh, CSAT)
        z['E_aliph'] = np.zeros(len(z['c']))
        out[T] = z
    return dict(sorted(out.items()))


def slopes():
    par = pd.read_csv(PARAMS).set_index('name')
    rows, curves = [], []
    for model in ('calvados', 'recharged'):
        gam = {'g_tsat': par.loc[model, 'gamma_tea'], 'g_hsat': par.loc[model, 'gamma_h']}
        for st, wins in WINDOWS.items():
            for wname, obs, lo, hi in wins:
                ser = series(model, st, lo, hi)
                if len(ser) < 2:
                    print(f'{st} {model} {wname}: fewer than two temperatures', flush=True)
                    continue
                s_cal, se_cal, Ts = HA.slope(ser, obs, gam, NB)
                s_pl, se_pl, _ = HA.slope(ser, obs, {}, NB)
                ess = min(HA.ess(z, gam, float(T)) for T, z in ser.items())
                rows.append({'set': st, 'model': LABEL[model], 'window': wname, 'observable': obs,
                             'temps_K': ' '.join(str(t) for t in Ts), 'calibrated': s_cal, 'calibrated_se': se_cal,
                             'plain': s_pl, 'plain_se': se_pl, 'min_ess': ess})
                if wname == wins[0][0]:
                    for T, z in ser.items():
                        curves.append({'set': st, 'model': LABEL[model], 'observable': obs, 'T': T,
                                       'calibrated': HA.ensemble_value(z, obs, gam, float(T)),
                                       'plain': HA.ensemble_value(z, obs, {}, float(T))})
            print(f'{LABEL[model]} {st}: done', flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'model_slopes.csv'), index=False)
    pd.DataFrame(curves).to_csv(os.path.join(OUT, 'curves.csv'), index=False)
    pd.set_option('display.width', 220)
    print(df.round(3).to_string(index=False))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['prepare', 'slopes'])
    ap.add_argument('--model', choices=['calvados', 'recharged'])
    ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args()
    if a.mode == 'prepare':
        prepare(a.model, a.workers)
    else:
        slopes()
