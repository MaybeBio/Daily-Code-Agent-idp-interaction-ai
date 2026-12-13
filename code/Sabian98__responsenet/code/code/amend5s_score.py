"""
amend5s_score.py — score the secondary held-out series against experiment: measured slopes (s = 100 d ln A / dT by
weighted least squares over each measurement window, SE scaled by the reduced chi-square when it exceeds 1) against the
calibrated and plain force fields (amend5s_evaluate.py model_slopes.csv) and the two sequence models recorded before any
measured value was read (stage 1 boosted trees, analysis/ml_stage1/v1_random_folds/amend5_predictions.csv; ResponseNet,
analysis/ml_stage2/construct_predictions.csv). The sequence models give the 300 K Rg slope at BENDER conditions, so they
are compared on direction and size only.
Criteria as for the primary series: compaction wherever experiment shows it (beyond two standard errors), and an error
within the noise floor sqrt(2/pi) sigma, sigma^2 = SE_meas^2 + SE_model^2.
    python amend5s_score.py
Output: analysis/heldout_temperature/amendment5s/results/score.csv, score_summary.txt
"""
import sys

sys.dont_write_bytecode = True

import os  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

BM = os.environ['BENDER_MT_ROOT']
A = f'{BM}/analysis/heldout_temperature/amendment5s'
MEAS = f'{A}/raw/measured_series.csv'
# set, measurement window (label), technique filter, T range (K), model window name in model_slopes.csv
SERIES = [
    ('retro', 'DLS Rh 5-65 C', 'DLS', 270, 340, 'DLS 5-65 C'),
    ('retro', 'SV AUC Rh 4-37 C', 'SV AUC', 270, 311, 'SV AUC 4-37 C'),
    ('elp', 'SV AUC f/f0 5-35 C', 'SV AUC', 270, 315, 'SV AUC and DLS 5-35 C'),
    ('yfh1a', 'smFRET segment Rg 1-59 C', 'smFRET', 270, 340, 'smFRET 1-59 C'),
    ('yfh1a', 'smFRET segment Rg 1-47 C', 'smFRET', 270, 321, 'smFRET 1-47 C'),
    ('yfh1b', 'smFRET segment Rg 1-59 C', 'smFRET', 270, 340, 'smFRET 1-59 C'),
    ('yfh1b', 'smFRET segment Rg 1-47 C', 'smFRET', 270, 321, 'smFRET 1-47 C'),
    ('ctl9', 'SAXS DSE Rg 5-60 C', 'SAXS', 270, 340, 'SAXS 5-60 C'),
]
# Greenland et al. 2018 Fig. 6d prints the fitted Rh slopes (A per C, +- SE); mean Rh read from the panel
MINI = {'mini4': (-0.12, 0.01, 34.2), 'mini1': (-0.10, 0.02, 32.3), 'mini3': (-0.08, 0.02, 28.2), 'mod24': (-0.04, 0.02, 14.5)}


def wls_slope(T, y, se):
    T, y = np.asarray(T, float), np.asarray(y, float)
    ly = 100 * np.log(y)
    if se is None or np.isnan(se).any():
        w = np.ones_like(T)
    else:
        w = 1.0 / (100 * np.asarray(se) / y) ** 2
    X = np.vstack([np.ones_like(T), T]).T
    W = np.diag(w)
    cov = np.linalg.inv(X.T @ W @ X)
    b = cov @ X.T @ W @ ly
    res = ly - X @ b
    dof = max(len(T) - 2, 1)
    chi2 = float(res @ W @ res) / dof
    if se is None or np.isnan(se).any():
        cov = cov * chi2                          # unweighted: residual variance sets the SE
    else:
        cov = cov * max(1.0, chi2)
    return float(b[1]), float(np.sqrt(cov[1, 1]))


def main():
    M = pd.read_csv(MEAS)
    ms = pd.read_csv(f'{A}/results/model_slopes.csv')
    rn = pd.read_csv(f'{BM}/analysis/ml_stage2/construct_predictions.csv')
    s1 = pd.read_csv(f'{BM}/analysis/ml_stage1/v1_random_folds/amend5_predictions.csv', index_col=0)
    rows = []
    meas = []
    for st, label, tech, lo, hi, mwin in SERIES:
        d = M[(M.set == st) & (M.technique == tech) & (M.T_K >= lo) & (M.T_K <= hi)]
        s, se = wls_slope(d.T_K, d.value, d.se.values if d.se.notna().all() else None)
        meas.append((st, label, mwin, s, se, len(d)))
    for st, (b, bse, rh) in MINI.items():
        meas.append((st, 'PFG NMR Rh 15-40 C', 'PFG NMR 15-40 C', 100 * b / rh, 100 * bse / rh, 6))
    for st, label, mwin, s, se, n in meas:
        for lab, ff in (('CALVADOS-2', 'C'), ('Mpipi-Recharged', 'R')):
            m = ms[(ms.set == st) & (ms.model == lab) & (ms.window == mwin)].iloc[0]
            r = rn[(rn.set == st) & (rn.ff == ff)].iloc[0]
            rows.append({'set': st, 'measurement': label, 'n_T': n, 'measured': s, 'measured_se': se, 'model': lab,
                         'calibrated': m.calibrated, 'calibrated_se': m.calibrated_se, 'plain': m.plain,
                         'min_ess': m.min_ess, 'responsenet_total': r.total,
                         'stage1_gbt': float(s1.loc[st, f'{ff}_gbt_assembled'])})
    df = pd.DataFrame(rows)
    df['compacts_in_vitro'] = df.measured < -2 * df.measured_se
    df['expands_in_vitro'] = df.measured > 2 * df.measured_se
    df['cal_compacts'] = df.calibrated < -2 * df.calibrated_se
    df['noise_floor'] = np.sqrt(2 / np.pi) * np.sqrt(df.measured_se ** 2 + df.calibrated_se ** 2)
    df['err_cal'] = (df.calibrated - df.measured).abs()
    df['err_plain'] = (df.plain - df.measured).abs()
    df['err_rn'] = (df.responsenet_total - df.measured).abs()
    df['within_floor'] = df.err_cal <= df.noise_floor
    df.to_csv(f'{A}/results/score.csv', index=False)
    pd.set_option('display.width', 240)
    cols = ['set', 'measurement', 'model', 'measured', 'measured_se', 'calibrated', 'plain', 'responsenet_total',
            'stage1_gbt', 'min_ess', 'compacts_in_vitro', 'cal_compacts', 'within_floor']
    lines = [df[cols].round(3).to_string(index=False), '']
    for lab in ('CALVADOS-2', 'Mpipi-Recharged'):
        p = df[df.model == lab]
        c = p[p.compacts_in_vitro]
        lines.append(f'{lab}: compaction predicted by the calibrated model for {int(c.cal_compacts.sum())} of {len(c)} '
                     f'series that compact in vitro; MAE calibrated {p.err_cal.mean():.3f}, plain {p.err_plain.mean():.3f}, '
                     f'ResponseNet {p.err_rn.mean():.3f} % per K')
    txt = '\n'.join(lines)
    open(f'{A}/results/score_summary.txt', 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
