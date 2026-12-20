"""Exercise the public workflow and the exact monad baseline."""
import json
import subprocess
import sys

import pandas as pd
import pytest


def test_workflow_joint_scoring_and_matched_baseline(tmp_path):
    pool, data = tmp_path / 'pool', tmp_path / 'input'
    pool.mkdir()
    data.mkdir()
    names = ['model1.pdb', 'model2.pdb', 'model10.pdb']
    for index, name in enumerate(names, start=1):
        atoms = [
            f'ATOM  {i:5d}  CA  ALA A{i:4d}    {i * index:8.3f}{0:8.3f}{0:8.3f}'
            '  1.00 20.00           C\n' for i in range(1, 4)]
        (pool / name).write_text(''.join(atoms) + 'END\n')
    experiment = data / 'exp_example.saxs'
    experiment.write_bytes(b'index,value,error\n0.015,1.23456789012345678,0.01\n'
                           b'0.031,0.78,0.015\n0.06,0.57,0.02\n0.10,0.39,0.03\n')
    saxs = dict(zip(names, [[1.25, 0.73, 0.58, 0.39], [1.2, 0.78, 0.54, 0.41],
                           [1.15, 0.81, 0.55, 0.37]]))
    (data / 'bc_example.saxs').write_text(json.dumps({
        'format': [0.015, 0.031, 0.06, 0.10], **dict(reversed(list(saxs.items()))),
        }))
    (data / 'exp_example.cs').write_text(
        'index,resnum,atomname,value,error\n1,1,CA,54.1,0.2\n')
    (data / 'bc_example.cs').write_text(json.dumps({
        'format': {'res': [1]}, **{name: {'CA': [54.0 + i]} for i, name in enumerate(names)},
        }))
    config = tmp_path / 'study.json'
    config.write_text(json.dumps({
        'protein': 'Test protein', 'output': 'results', 'pool': 'pool',
        'ensemble_sizes': [1, 2], 'search': {'epochs': 2, 'exchanges': 3, 'ncores': 1, 'seed': 0},
        'branches': [{'name': 'joint', 'data': 'input',
                      'search_args': ['--reweight', '--reweight-driven-swaps'],
                      'guinier_window_Ainv': [0.015, 0.10]}],
        }))
    result = subprocess.run([sys.executable, '-m', 'xeisd', 'workflow', str(config)],
                            cwd=tmp_path, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    branch = tmp_path / 'results' / 'joint'
    sizes = pd.read_csv(branch / 'ensemble_sizes.csv', float_precision='round_trip')
    monads = pd.read_csv(branch / 'es1/results.csv', float_precision='round_trip')
    epochs = pd.read_csv(branch / 'es2/results.csv', float_precision='round_trip')
    assert len(monads) == 3
    assert sizes['total_score'].tolist() == pytest.approx([
        (monads['saxs_score'] + monads['cs_score']).max(), epochs['rw_total_score'].max()])
    assert sizes.loc[1, 'ensemble_complementarity'] == pytest.approx(
        sizes.loc[1, 'total_score'] - sizes.loc[0, 'total_score'])
    members = pd.read_csv(branch / 'winning_members.csv')
    assert len(members) == 3 and set(members.pdb_ca_dmax_A).issubset({2., 4., 6.})
    assert (branch / 'data/exp_example.saxs').read_bytes() == experiment.read_bytes()
    assert (branch / 'experimental_guinier.json').is_file()
    assert (branch / 'total_score_vs_ensemble_size.png').is_file()
    assert (tmp_path / 'results' / 'COMPLETE').is_file()
