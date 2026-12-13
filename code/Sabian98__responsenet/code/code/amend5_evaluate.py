"""
amend5_evaluate.py — Amendment 5 of the held-out temperature test: the calibrated (saturating, charged-group) model with
its frozen paper strengths, applied to the new temperature series simulated in GAIVI_AMEND5.

Nothing is refitted. The pipeline is the one used for the eight held-out series of the paper:
  * frames: heldout_analysis.load (3,000 evenly spaced frames of the second half, DCD header checked);
  * observables: heldout_analysis.observables (Rg, and the Kirkwood mean of 1/r_ij for Rh);
  * forcing: saturating_forcing.contacts / weights / energy with c_sat = 2 and the DEKR hydrophilic set, strengths from
    capped_forcing/capped_model_params.csv (TEA at its prior);
  * slopes: heldout_analysis.slope (s = 100 d ln<A>/dT by least squares, 10-block jackknife).
Each series is compared with its measured slope over the measured window (first_look_ridge.csv), using the observable
of its technique (SAXS -> Rg, DLS and PFG NMR -> Rh). The criteria are those of the original held-out test, as stated
in the series list before any run existed: compaction wherever experiment shows it (beyond two standard errors), and
an error within the noise floor sqrt(2/pi) sigma, sigma^2 = SE_meas^2 + SE_model^2.

    BENDER_REANALYSIS_DIR=... python amend5_evaluate.py prepare --model calvados|recharged [--workers 4]
    BENDER_REANALYSIS_DIR=... python amend5_evaluate.py evaluate
Outputs: analysis/heldout_temperature/amendment5/results/{npz_<model>/, amend5_results.csv, amend5_summary.txt}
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
A5 = f'{BM}/analysis/heldout_temperature/amendment5'
OUT = f'{A5}/results'
RUNS = {'calvados': f'{BM}/simulations/amend5_CALVADOS2', 'recharged': f'{BM}/simulations/amend5_MPIPI_Recharged'}
PARAMS = f'{BM}/analysis/heldout_temperature/capped_forcing/capped_model_params.csv'
CONDITIONS = f'{BM}/gaivi_staging/GAIVI_AMEND5/conditions.tsv'
MEASURED = f'{A5}/first_look_ridge.csv'
CSAT = 2.0
NB = 10
OBS = {'SAXS Rg': 'Rg', 'DLS Rh': 'Rh', 'PFG NMR Rh': 'Rh'}
LABEL = {'calvados': 'CALVADOS-2', 'recharged': 'Mpipi-Recharged'}
KEY = {'calvados': 'C', 'recharged': 'R'}


def set_of(name):
    return name.split('-')[1]                    # A5-p53GLY-pH70 (CALVADOS-2) or A5-p53GLY (Mpipi-Recharged) -> p53GLY


def run_dirs(model):
    out = []
    for d in sorted(glob.glob(os.path.join(RUNS[model], '*K', 'A5-*'))):
        if os.path.basename(d).startswith('._'):
            continue
        out.append((d, os.path.basename(d), int(os.path.basename(os.path.dirname(d))[:-1])))
    return out


def _prepare_one(args):
    model, d, name, T = args
    od = os.path.join(OUT, f'npz_{model}')
    out = os.path.join(od, f'{name}_{T}K.npz')
    if os.path.exists(out):
        return name, T, 'exists'
    try:
        seq = ''.join(r.code for r in md.load_topology(os.path.join(d, 'top.pdb')).residues)
        xyz, idx, n = HA.load(d, name, seq)
        obs = HA.observables(xyz, name)
        c = SF.contacts(model, xyz, seq)
        np.savez_compressed(out, T=T, set=set_of(name), seq=seq, n_frames_total=n, c=c,
                            **{f'obs_{k}': v for k, v in obs.items()})
        return name, T, f'ok, {len(c)} frames of {n}, median c {np.median(c):.2f}'
    except Exception as ex:  # noqa: BLE001
        return name, T, f'FAILED {ex!r} | {traceback.format_exc()[-300:]}'.replace('\n', ' ')


def prepare(model, workers):
    os.makedirs(os.path.join(OUT, f'npz_{model}'), exist_ok=True)
    tasks = [(model, *r) for r in run_dirs(model)]
    print(f'{model}: {len(tasks)} runs', flush=True)
    with mp.get_context('spawn').Pool(workers) as pool:
        for name, T, msg in pool.imap_unordered(_prepare_one, tasks):
            print(f'{name} {T} K: {msg}', flush=True)


def series(model, st, temps):
    """{T: z} with the saturated TEA and hydrophilic energies per unit strength, for the temperatures in temps."""
    out = {}
    for f in glob.glob(os.path.join(OUT, f'npz_{model}', '*.npz')):
        z = dict(np.load(f))
        if str(z['set']) != st or int(z['T']) not in temps:
            continue
        T, seq = int(z['T']), str(z['seq'])
        wt, wh = SF.weights(model, seq, float(T), 'DEKR')
        z['E_hyd_tsat'] = SF.energy(model, z['c'], wt, CSAT)
        z['E_hyd_hsat'] = SF.energy(model, z['c'], wh, CSAT)
        z['E_aliph'] = np.zeros(len(z['c']))     # length only (heldout_analysis.bias sizes its array from it)
        out[T] = z
    return dict(sorted(out.items()))


def window_temps(model, st, window):
    lo, hi = (float(x) for x in window.split()[0].split('-'))
    temps = sorted({int(np.load(f)['T']) for f in glob.glob(os.path.join(OUT, f'npz_{model}', '*.npz'))
                    if str(np.load(f)['set']) == st})
    return [T for T in temps if lo - 0.5 <= T - 273.15 <= hi + 0.5]


def evaluate():
    par = pd.read_csv(PARAMS).set_index('name')
    cond = pd.read_csv(CONDITIONS, sep='\t').set_index('set')
    meas = pd.read_csv(MEASURED, dtype={'measured_se': str}).set_index('series')
    rows = []
    for st in cond.index:
        base = st[:-2] if st.endswith('gs') else st          # GS-tag versions are scored against the untagged data
        if base not in meas.index:
            continue
        m = meas.loc[base]
        obs = OBS[cond.loc[st, 'readout']]
        for model in ('calvados', 'recharged'):
            temps = window_temps(model, st, m['window_C'])
            ser = series(model, st, temps)
            if len(ser) < 2:
                print(f'{st} {model}: fewer than two temperatures in the window', flush=True)
                continue
            gam = {'g_tsat': par.loc[model, 'gamma_tea'], 'g_hsat': par.loc[model, 'gamma_h']}
            s_cal, se_cal, Ts = HA.slope(ser, obs, gam, NB)
            s_pl, se_pl, _ = HA.slope(ser, obs, {}, NB)
            ess = min(HA.ess(z, gam, float(T)) for T, z in ser.items())
            se_m = float(m['measured_se']) if str(m['measured_se']) not in ('', 'nan') else np.nan
            rows.append({'set': st, 'role': cond.loc[st, 'role'], 'model': LABEL[model], 'observable': obs,
                         'window_C': m['window_C'], 'temps_K': ' '.join(str(t) for t in Ts),
                         'measured': float(m['measured_slope_pct_per_K']), 'measured_se': se_m,
                         'calibrated': s_cal, 'calibrated_se': se_cal, 'plain': s_pl, 'plain_se': se_pl,
                         'ridge': float(m['ridge_C2'] if model == 'calvados' else m['ridge_MR']), 'min_ess': ess})
    df = pd.DataFrame(rows)
    df['err_cal'] = (df.calibrated - df.measured).abs()
    df['err_plain'] = (df.plain - df.measured).abs()
    df['err_ridge'] = (df.ridge - df.measured).abs()
    sig = np.sqrt(df.measured_se.fillna(0) ** 2 + df.calibrated_se ** 2)
    df['noise_floor'] = np.sqrt(2 / np.pi) * sig
    se_for_sign = df.measured_se.fillna(0)
    df['compacts_in_vitro'] = (df.measured < -2 * se_for_sign) | (df.measured_se.isna() & (df.measured < 0))
    df['model_compacts'] = df.calibrated < -2 * df.calibrated_se
    os.makedirs(OUT, exist_ok=True)
    df.to_csv(os.path.join(OUT, 'amend5_results.csv'), index=False)
    lines = []
    for lab in ('CALVADOS-2', 'Mpipi-Recharged'):
        p = df[(df.model == lab) & (df.role == 'primary')]
        comp = p[p.compacts_in_vitro]
        lines.append(f'{lab}, {len(p)} primary series: MAE calibrated {p.err_cal.mean():.3f}, plain {p.err_plain.mean():.3f}, '
                     f'ridge {p.err_ridge.mean():.3f}, noise floor {p.noise_floor.mean():.3f} % per K; '
                     f'compaction predicted for {int(comp.model_compacts.sum())} of {len(comp)} series that compact in vitro')
    txt = '\n'.join(lines)
    open(os.path.join(OUT, 'amend5_summary.txt'), 'w').write(txt + '\n')
    pd.set_option('display.width', 220)
    print(df[['set', 'model', 'observable', 'temps_K', 'measured', 'measured_se', 'calibrated', 'calibrated_se', 'plain',
              'ridge', 'min_ess', 'compacts_in_vitro', 'model_compacts']].round(3).to_string(index=False))
    print(txt)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['prepare', 'evaluate'])
    ap.add_argument('--model', choices=['calvados', 'recharged'])
    ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args()
    if a.mode == 'prepare':
        prepare(a.model, a.workers)
    else:
        evaluate()
