"""Tests for dual-backend SAXS scoring."""
import gzip
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from xeisd.clis import cli_score
from xeisd.components.parser import Stack


def _experimental(values=(2.0, 4.0, 6.0), errors=(1.0, 1.0, 1.0)):
    return {
        cli_score.saxs_name: SimpleNamespace(data=pd.DataFrame({
            cli_score.exp_idx: [0.1, 0.2, 0.3],
            cli_score.exp_val: values,
            cli_score.exp_err: errors,
        }))
    }


def test_score_parser_accepts_both_and_extremes():
    args = cli_score.ap.parse_args([
        '-df', 'data', '--saxs-backend', 'both', '--grid-search-1',
        '--plot-saxs-ls-extremes',
        ])

    assert args.saxs_backend == 'both'
    assert args.per_conformer
    assert args.plot_saxs_ls_extremes


def test_dual_single_rows_have_independent_metrics_and_pool_names(monkeypatch):
    backend_stacks = {
        'crysol': Stack('saxs', pd.DataFrame(np.ones((3, 3))), 0.006, [0.1, 0.2, 0.3]),
        'pepsi': Stack('saxs', pd.DataFrame(np.full((3, 3), 2.0)), 0.006, [0.1, 0.2, 0.3]),
    }

    def fake_metrics(backend, profiles, *args, **kwargs):
        offset = 10.0 if backend == 'crysol' else 20.0
        size = len(profiles)
        return {
            f'{backend}_saxs_rmse': np.full(size, offset + 1),
            f'{backend}_saxs_score': np.full(size, offset + 2),
            f'{backend}_saxs_chi2': np.full(size, offset + 3),
            f'{backend}_saxs_ls_scale': np.full(size, offset + 4),
            f'{backend}_saxs_ls_chi2': np.full(size, offset + 5),
        }

    monkeypatch.setattr(cli_score, '_score_backend_profile_batch', fake_metrics)
    rows = cli_score._score_dual_single_conformers(
        _experimental(),
        backend_stacks,
        nres=418,
        nconfs=3,
        pdbs2operate=['/pool/p1.pdb', '/pool/p2.pdb', '/pool/p3.pdb'],
        saxs_dmax=221.32,
    )

    assert rows.loc[0, 'crysol_saxs_score'] == pytest.approx(12.0)
    assert rows.loc[0, 'pepsi_saxs_score'] == pytest.approx(22.0)
    assert rows.loc[0, 'pdb_name'] == 'p1.pdb'
    assert 'saxs_score' not in rows.columns


def test_dual_pairs_average_each_backend_and_keep_pool_names(tmp_path, monkeypatch):
    crysol = np.array([[1., 2., 3.], [3., 4., 5.], [5., 6., 7.]])
    pepsi = np.array([[10., 20., 30.], [30., 40., 50.], [50., 60., 70.]])
    backend_stacks = {
        'crysol': Stack('saxs', pd.DataFrame(crysol), 0.006, [0.1, 0.2, 0.3]),
        'pepsi': Stack('saxs', pd.DataFrame(pepsi), 0.006, [0.1, 0.2, 0.3]),
    }
    observed = {'crysol': [], 'pepsi': []}

    def fake_metrics(backend, profiles, *args, **kwargs):
        profiles = np.asarray(profiles)
        observed[backend].append(profiles.copy())
        first = profiles[:, 0]
        return {
            f'{backend}_saxs_rmse': first,
            f'{backend}_saxs_score': -first,
            f'{backend}_saxs_chi2': first + 1,
            f'{backend}_saxs_ls_scale': first + 2,
            f'{backend}_saxs_ls_chi2': first + 3,
        }

    monkeypatch.setattr(cli_score, '_score_backend_profile_batch', fake_metrics)
    output = tmp_path / 'pairs.csv.gz'
    summary = cli_score._score_conformer_pairs_dual(
        _experimental(),
        backend_stacks,
        nres=418,
        nconfs=3,
        output_path=output,
        top_n=2,
        pdbs2operate=['/pool/p1.pdb', '/pool/p2.pdb', '/pool/p3.pdb'],
        chunk_size=10,
        progress_interval=100,
    )

    assert observed['crysol'][0][0] == pytest.approx([2., 3., 4.])
    assert observed['pepsi'][0][0] == pytest.approx([20., 30., 40.])
    with gzip.open(output, 'rt') as handle:
        pairs = pd.read_csv(handle)
    row = pairs.iloc[0]
    assert row['pdb_name_1'] == 'p1.pdb'
    assert 'saxs_score' not in pairs.columns

    expected_top_keys = {
        (backend, metric)
        for backend in cli_score.SAXS_BACKENDS
        for metric in ('score', 'rmse', 'ls')
    }
    assert set(summary['top_paths']) == expected_top_keys
    for path in summary['top_paths'].values():
        assert pd.read_csv(path).shape[0] == 2
    assert summary['ls_extremes']['crysol']['best']['tes_index_1'] == 0
    assert summary['ls_extremes']['crysol']['worst']['tes_index_1'] == 1
    assert summary['ls_extremes']['pepsi']['best']['tes_index_1'] == 0
    assert summary['ls_extremes']['pepsi']['worst']['tes_index_1'] == 1


def test_dual_metric_wrapper_matches_legacy_batch_values(monkeypatch):
    expected = (
        np.array([1.25, 2.25]),
        np.array([101.0, 102.0]),
        np.array([3.5, 4.5]),
    )
    monkeypatch.setattr(cli_score, '_score_saxs_profile_batch', lambda *a, **k: expected)
    monkeypatch.setattr(
        cli_score,
        '_weighted_least_squares_saxs',
        lambda *a, **k: (np.array([5., 6.]), np.array([7., 8.])),
    )
    profiles = np.ones((2, 3))
    result = cli_score._score_backend_profile_batch(
        'crysol', profiles, _experimental(), SimpleNamespace(sigma=0.006), 418
    )

    assert result['crysol_saxs_rmse'] == pytest.approx(expected[0])
    assert result['crysol_saxs_score'] == pytest.approx(expected[1])
    assert result['crysol_saxs_chi2'] == pytest.approx(expected[2])


@pytest.mark.parametrize('amplitude,pointwise', [('fixed', 'on'), ('ls-aligned', 'off')])
def test_dual_ls_extreme_plotter_writes_both_exact_views(tmp_path, amplitude, pointwise):
    exp_data = _experimental(
        values=(2.0, 4.0, 6.0),
        errors=(0.5, 0.6, 0.7),
    )
    backend_stacks = {
        'crysol': Stack(
            'saxs',
            pd.DataFrame([
                [1.0, 2.0, 3.0],
                [1.2, 1.7, 3.4],
                [0.4, 2.6, 2.0],
            ]),
            0.006,
            [0.1, 0.2, 0.3],
        ),
        'pepsi': Stack(
            'saxs',
            pd.DataFrame([
                [0.9, 2.1, 2.9],
                [1.5, 1.3, 3.7],
                [0.5, 2.3, 2.1],
            ]),
            0.006,
            [0.1, 0.2, 0.3],
        ),
    }
    singles = cli_score._score_dual_single_conformers(
        exp_data,
        backend_stacks,
        nres=418,
        nconfs=3,
        pdbs2operate=['/pool/p1.pdb', '/pool/p2.pdb', '/pool/p3.pdb'],
        saxs_dmax=221.32,
        saxs_amplitude_mode=amplitude,
        saxs_pointwise_correction=pointwise,
    )
    selections = cli_score._select_dual_ls_extremes(singles)

    paths = cli_score.write_ls_extreme_figures(
        exp_data,
        backend_stacks,
        selections,
        nres=418,
        output_source=tmp_path / 'per_conformer_scores.csv',
        saxs_dmax=221.32,
        saxs_amplitude_mode=amplitude,
        saxs_pointwise_correction=pointwise,
    )

    for path in paths.values():
        assert pd.io.common.file_exists(path)
        assert __import__('os').path.getsize(path) > 0
    selected = pd.read_csv(paths['selection_csv'])
    assert set(zip(selected['backend'], selected['ls_extreme'])) == {
        ('crysol', 'best'), ('crysol', 'worst'),
        ('pepsi', 'best'), ('pepsi', 'worst'),
    }
