"""Tests for exhaustive SAXS plus chemical-shift grid scoring."""
import gzip
import math
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from xeisd.clis import cli_score
from xeisd.components.scorers import cs_optimization_ensemble


def _combined_data():
    exp_data = {
        cli_score.saxs_name: SimpleNamespace(data=pd.DataFrame({
            cli_score.exp_idx: [0.1, 0.2],
            cli_score.exp_val: [2.0, 4.0],
            cli_score.exp_err: [0.5, 0.5],
            })),
        cli_score.cs_name: SimpleNamespace(data=pd.DataFrame({
            cli_score.exp_val: [8.0, 120.0],
            cli_score.exp_err: [0.1, 1.0],
            cli_score.exp_atmID: ['H', 'N'],
            })),
        }
    bc_data = {
        cli_score.saxs_name: SimpleNamespace(
            data=pd.DataFrame([
                [1.0, 2.0],
                [2.0, 3.0],
                [4.0, 5.0],
                ]),
            sigma=0.006,
            ),
        cli_score.cs_name: SimpleNamespace(
            data=pd.DataFrame([
                [8.1, 121.0],
                [7.9, 119.0],
                [8.2, 122.0],
                ]),
            sigma={'H': 0.31, 'N': 1.81},
            ),
        }
    return exp_data, bc_data


def test_score_parser_accepts_combined_grid_controls():
    args = cli_score.ap.parse_args([
        '-df', 'data',
        '--modules', 'saxs', 'cs',
        '--grid-search-1', '--grid-search-2',
        '--saxs-amplitude-mode', 'ls-aligned',
        '--saxs-pointwise-correction', 'off',
        ])

    assert args.per_conformer and args.per_conformer_pairs
    assert args.modules == ['saxs', 'cs']
    assert args.saxs_amplitude_mode == 'ls-aligned'
    assert args.saxs_pointwise_correction == 'off'


def test_single_combined_score_is_sum_of_saxs_and_cs(monkeypatch):
    exp_data, bc_data = _combined_data()
    observed = {}

    def fake_saxs(*args, **kwargs):
        observed.update(kwargs)
        return 1.25, 12.5, np.array([1.0, 2.0]), np.zeros(2), 2.0, 0.0

    monkeypatch.setattr(cli_score, 'saxs_optimization_ensemble', fake_saxs)
    monkeypatch.setattr(
        cli_score,
        'cs_optimization_ensemble',
        lambda *args, **kwargs: (0.75, 3.25, np.array([8.1, 121.0]), None),
        )

    row = cli_score._score_single_conformer((
        0,
        exp_data,
        bc_data,
        418,
        221.32,
        'ls-aligned',
        'off',
        True,
        ))

    assert observed['saxs_amplitude_mode'] == 'ls-aligned'
    assert observed['saxs_pointwise_correction'] == 'off'
    assert row['saxs_score'] == pytest.approx(12.5)
    assert row['cs_score'] == pytest.approx(3.25)
    assert row['total_score'] == pytest.approx(15.75)


def test_vectorized_cs_batch_matches_scalar_cs_scores():
    exp_data, bc_data = _combined_data()
    batch_rmse, batch_score = cli_score._score_cs_profile_batch(
        bc_data[cli_score.cs_name].data.to_numpy(),
        exp_data,
        bc_data,
        )

    for index in range(3):
        scalar = cs_optimization_ensemble(
            exp_data,
            bc_data,
            1,
            [index],
            )
        assert batch_rmse[index] == pytest.approx(scalar[0])
        assert batch_score[index] == pytest.approx(scalar[1])


def test_pair_grid_writes_top_total_and_matched_synergy(
        tmp_path,
        monkeypatch,
        ):
    exp_data, bc_data = _combined_data()
    observed = {}

    def fake_saxs(profiles, *args, **kwargs):
        observed['saxs_profiles'] = np.asarray(profiles).copy()
        observed.update(kwargs)
        count = len(profiles)
        return np.zeros(count), np.zeros(count), np.zeros(count)

    def fake_cs(profiles, *args, **kwargs):
        observed['cs_profiles'] = np.asarray(profiles).copy()
        return np.zeros(len(profiles)), np.asarray(profiles)[:, 0]

    monkeypatch.setattr(cli_score, '_score_saxs_profile_batch', fake_saxs)
    monkeypatch.setattr(cli_score, '_score_cs_profile_batch', fake_cs)
    monkeypatch.setattr(
        cli_score,
        '_weighted_least_squares_saxs',
        lambda profiles, *args: (
            np.ones(len(profiles)),
            np.zeros(len(profiles)),
            ),
        )

    singles = pd.DataFrame({
        'tes_index': [0, 1, 2],
        'pdb_name': ['p1.pdb', 'p2.pdb', 'p3.pdb'],
        'saxs_rmse': [0.0, 0.0, 0.0],
        'saxs_score': [0.0, 0.0, 0.0],
        'cs_score': [5.0, 6.0, 4.0],
        'total_score': [5.0, 6.0, 4.0],
        })
    output = tmp_path / 'pairs.csv.gz'

    summary = cli_score._score_conformer_pairs(
        exp_data,
        bc_data,
        nres=418,
        nconfs=3,
        output_path=output,
        top_n=2,
        singles=singles,
        pdbs2operate=['/pool/p1.pdb', '/pool/p2.pdb', '/pool/p3.pdb'],
        saxs_amplitude_mode='ls-aligned',
        saxs_pointwise_correction='on',
        include_cs=True,
        chunk_size=10,
        progress_interval=100,
        )

    assert observed['saxs_amplitude_mode'] == 'ls-aligned'
    assert observed['saxs_pointwise_correction'] == 'on'
    assert observed['saxs_profiles'][0] == pytest.approx([1.5, 2.5])
    assert observed['cs_profiles'][0] == pytest.approx([8.0, 120.0])

    with gzip.open(output, 'rt') as handle:
        pairs = pd.read_csv(handle)
    assert {'cs_rmse', 'cs_score', 'total_score'}.issubset(pairs.columns)

    top_total = pd.read_csv(summary['top_total_path'])
    assert (
        int(top_total.iloc[0]['tes_index_1']),
        int(top_total.iloc[0]['tes_index_2']),
        ) == (0, 2)
    assert top_total.iloc[0]['total_score'] == pytest.approx(8.15)

    comparison = pd.read_csv(summary['combined_comparison_path']).iloc[0]
    assert comparison['best_single_total_score'] == pytest.approx(6.0)
    assert comparison['best_pair_total_score'] == pytest.approx(8.15)
    assert comparison['total_log_score_delta'] == pytest.approx(2.15)
    assert comparison['likelihood_ratio'] == pytest.approx(math.exp(2.15))
    assert bool(comparison['pair_exceeds_best_single']) is True


def test_saxs_only_pair_schema_remains_unchanged():
    fields = cli_score._pair_output_fields(
        include_pdb_names=False,
        include_cs=False,
        )

    assert 'cs_score' not in fields
    assert 'total_score' not in fields


def test_grid_legacy_aliases_preserve_paths():
    args = cli_score.ap.parse_args([
        '-df', 'data', '--per-conformer', '--per-conformer-output', 'old_singles.csv',
        '--per-conformer-pairs', '--per-conformer-pairs-output', 'old_pairs.csv.gz',
        '--per-conformer-pairs-top-n', '30',
        ])
    assert args.per_conformer and args.per_conformer_pairs
    assert args.per_conformer_output == 'old_singles.csv'
    assert args.per_conformer_pairs_output == 'old_pairs.csv.gz'
    assert args.per_conformer_pairs_top_n == 30
