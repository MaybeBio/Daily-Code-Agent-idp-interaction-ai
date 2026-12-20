"""Residual reporting must preserve the scored state and experimental input."""
import json

import numpy as np
import pandas as pd
import pytest

from xeisd.clis import cli_cov, cli_optimize, cli_score
from xeisd.components import saxs_name
from xeisd.components.covariance import CovarianceLikelihood
from xeisd.components.covariance_workflow import CovarianceDataset, optimize_dataset, score_candidates
from xeisd.components.optimizer import XEISD
from xeisd.components.parser import Stack
from xeisd.components import saxs_residuals as residuals
from xeisd.components.scorers import calc_opt_params, saxs_profile_score


@pytest.fixture
def sample(tmp_path):
    source = tmp_path / 'exp_test.saxs'
    source.write_text(
        'index,value,error\n'
        '0.010000000000000001,1.23456789012345678,0.030000000000000001\n'
        '0.027,0.78000000000000003,0.04\n'
        '0.08,0.57000000000000006,0.05\n'
        '0.12,0.39000000000000001,0.06\n')
    frame = pd.read_csv(source, float_precision='round_trip')
    profiles = np.array([[0.6, 0.49, 0.37, 0.25],
                         [0.72, 0.52, 0.34, 0.20],
                         [0.55, 0.45, 0.35, 0.29]])
    exp = {saxs_name: Stack(saxs_name, frame)}
    bc = {saxs_name: Stack(saxs_name, pd.DataFrame(profiles), 0.006)}
    return source, exp, bc


@pytest.fixture
def no_figures(monkeypatch):
    monkeypatch.setattr(residuals, 'plot_residual_report', lambda *args: None)


@pytest.mark.parametrize('amplitude,pointwise', [('fixed', 'on'), ('fixed', 'off'), ('ls-aligned', 'on'), ('ls-aligned', 'off')])
def test_native_residuals_match_scored_profile(sample, amplitude, pointwise):
    _, exp, bc = sample
    frame = exp['saxs'].data
    q, y, e = [frame[key].to_numpy() for key in ('index', 'value', 'error')]
    merged = np.array([0.2, 0.8]) @ bc['saxs'].data.to_numpy()[:2]
    expected = saxs_profile_score(merged, y, e, 0.006, gamma=0.27,
                                  amplitude_mode=amplitude, pointwise_correction=pointwise)
    arrays, meta = residuals.residual_arrays(q, y, e, merged, 0.006, 0.27, amplitude, pointwise)
    assert meta['score'] == expected[1]
    np.testing.assert_array_equal(arrays['active_profile'], expected[2])
    np.testing.assert_array_equal(arrays['q'], q)
    np.testing.assert_allclose(arrays['z_exp'], (y - expected[2]) / e)
    assert meta['gamma'] == 0.27
    if pointwise == 'on':
        np.testing.assert_allclose(arrays['delta'], calc_opt_params(expected[2], y, e, 0.006))
        np.testing.assert_allclose(arrays['z_total'], (y - expected[2]) / np.sqrt(e**2 + 0.006**2))
        assert np.all(np.abs(arrays['z_after']) <= np.abs(arrays['z_exp']))
    else:
        np.testing.assert_array_equal(arrays['z_total'], arrays['z_exp'])
        assert 'delta' not in arrays and 'z_after' not in arrays


def test_covariance_whitening_and_posterior_match_exact_quadratic(sample):
    _, exp, bc = sample
    q, y, e = [exp['saxs'].data[key].to_numpy() for key in ('index', 'value', 'error')]
    kernel = np.ones((4, 4)) * 0.003
    model = CovarianceLikelihood(y, e, kernel)
    merged = bc['saxs'].data.to_numpy()[0]
    arrays, meta = residuals.residual_arrays(q, y, e, merged, None, model=model, amplitude='gls')
    r = y - arrays['active_profile']
    assert arrays['z_whitened'] @ arrays['z_whitened'] == pytest.approx(r @ np.linalg.solve(model.total, r))
    np.testing.assert_allclose(arrays['delta'], kernel @ np.linalg.solve(model.total, r))
    assert meta['gamma'] == 1
    assert not np.allclose(arrays['z_total'], arrays['z_whitened'])


def test_student_t_does_not_invent_discrepancy_or_gaussian_whitening(sample):
    _, exp, bc = sample
    q, y, e = [exp['saxs'].data[key].to_numpy() for key in ('index', 'value', 'error')]
    model = CovarianceLikelihood(y, e, np.eye(4) * 0.01, 'student-t', 5)
    arrays, meta = residuals.residual_arrays(q, y, e, bc['saxs'].data.to_numpy()[0], None, model=model)
    assert meta['student_t_df'] == 5
    assert 'delta' not in arrays and 'z_after' not in arrays and 'z_whitened' not in arrays


def test_full_experimental_covariance_residual_report(sample):
    _, exp, bc = sample
    q, y, e = [exp['saxs'].data[key].to_numpy() for key in ('index', 'value', 'error')]
    experimental = .6 * np.outer(e, e) + .4 * np.diag(e ** 2)
    kernel = np.eye(4) * .003
    model = CovarianceLikelihood(y, e, kernel, exp_covariance=experimental)
    profile = bc['saxs'].data.to_numpy()[0]
    arrays, meta = residuals.residual_arrays(q, y, e, profile, None, model=model)
    r = y - profile
    np.testing.assert_array_equal(arrays['experimental_covariance'], experimental)
    np.testing.assert_array_equal(arrays['back_calculation_covariance'], kernel)
    np.testing.assert_allclose(arrays['total_covariance'], experimental + kernel)
    np.testing.assert_allclose(arrays['z_exp'], r / e)
    assert arrays['z_whitened'] @ arrays['z_whitened'] == pytest.approx(
        r @ np.linalg.solve(experimental + kernel, r))
    np.testing.assert_allclose(arrays['delta'], kernel @ np.linalg.solve(experimental + kernel, r))
    assert meta['after_correction_is_conditional']


def test_provenance_preserves_exact_tokens_and_detects_reordered_points(sample):
    source, exp, _ = sample
    original = source.read_bytes()
    frame = exp['saxs'].data.iloc[[0, 2, 3]]
    args = [frame[key].to_numpy() for key in ('index', 'value', 'error')]
    provenance = residuals.experimental_provenance(source, *args)
    assert provenance['selected_exact_rows'] == [source.read_text().splitlines()[i] for i in (1, 3, 4)]
    assert provenance['row_count'] == 3
    assert source.read_bytes() == original
    with pytest.raises(ValueError, match='source or its order'):
        residuals.experimental_provenance(source, *[arg[::-1] for arg in args])


def test_report_rejects_score_mismatch_and_existing_results(sample, no_figures, tmp_path):
    source, exp, bc = sample
    report, gamma = residuals.legacy_reports(tmp_path / 'reports', exp, bc, source, 112)
    with pytest.raises(ValueError, match='saved SAXS score'):
        residuals.add_legacy_candidate(report, gamma, bc, [0], -123, 'wrong')
    assert not (report.output / 'candidate_000000').exists()
    with pytest.raises(FileExistsError):
        residuals.legacy_reports(report.output, exp, bc, source, 112)


def test_source_change_marks_reports_stale(sample, no_figures, tmp_path):
    source, exp, bc = sample
    report, _ = residuals.legacy_reports(tmp_path / 'reports', exp, bc, source, 112)
    source.write_bytes(source.read_bytes() + b'\n')
    with pytest.raises(ValueError, match='stale'):
        report.finish()
    assert not (report.output / 'best_summary.json').exists()
    assert json.loads((report.output / 'STALE.json').read_text())['usable_for_production'] is False


def test_score_wrapper_keeps_selection_and_rng_sequence(sample):
    _, exp, bc = sample
    engine = XEISD(exp, bc, 112, 3)
    np.random.seed(17)
    expected = engine.calc_scores('saxs', 2)
    next_expected = np.random.random()
    np.random.seed(17)
    observed = residuals.score_with_indices(engine, 'saxs', 2)
    assert observed[:2][0] == expected[0]
    for a, b in zip(observed[1], expected[1]):
        np.testing.assert_array_equal(a, b)
    assert np.random.random() == next_expected
    np.testing.assert_array_equal(observed[1][2], bc['saxs'].data.to_numpy()[observed[2]].mean(axis=0))


@pytest.mark.parametrize('driven', [False, True])
def test_final_epochs_saved_weights_and_search_objective(sample, no_figures, tmp_path, driven):
    source, exp, bc = sample
    engine = XEISD(exp, bc, 112, 3, saxs_amplitude_mode='ls-aligned')
    runs = [engine.optimize((epoch, 12 + epoch), 2, iters=3, reweight=True,
                            reweight_values=[0.2, 0.8], reweight_driven_swaps=driven)
            for epoch in range(2)]
    results = pd.DataFrame([run[1] for run in runs], columns=runs[0][0])
    indices = pd.DataFrame([run[2] for run in runs])
    original = source.read_bytes()
    report = residuals.optimization_reports(
        tmp_path / 'epochs', exp, bc, source, 112, results, indices,
        3, 'max', 'ls-aligned', 'on', names=['a', 'b', 'c'],
        reweight=True, reweight_driven=driven)
    best = json.loads((report.output / 'best_summary.json').read_text())
    assert len(report.rows) == 4
    objective = results['saxs_rw_score'] if driven else results['saxs_score']
    winner = int(np.argmax(objective))
    for group in ('epochs_uniform', 'epochs_reweighted'):
        assert best['best_by_group'][group]['candidate_id'].startswith(f'epoch_{winner}_')
    meta = json.loads((report.output / 'candidate_000001' / 'summary.json').read_text())
    weights = results.iloc[0][['w_1', 'w_2']].to_numpy(float)
    with np.load(report.output / 'candidate_000001' / 'residuals.npz') as archive:
        np.testing.assert_array_equal(archive['merged_profile'], weights @ bc['saxs'].data.to_numpy()[indices.iloc[0]])
    assert meta['weights'] == weights.tolist()
    assert source.read_bytes() == original


def test_cli_flags_are_optional():
    for parser in (cli_score.ap, cli_optimize.ap):
        extra = ['-eps', '1', '-fc', '2'] if parser is cli_optimize.ap else []
        args = parser.parse_args(['-df', 'data', *extra, '--residual-plots', '--residual-label', 'Protein X pH7'])
        assert args.residual_plots and args.residual_label == 'Protein X pH7'
    args = cli_cov.ap.parse_args(['score', '--config', 'condition.json', '--output', 'out', '--residual-plots'])
    assert args.residual_plots


def _dataset(sample, tmp_path):
    source, exp, bc = sample
    np.savez(tmp_path / 'profiles.npz', names=['a', 'b', 'c'],
             profiles=bc['saxs'].data.to_numpy(), q=exp['saxs'].data['index'].to_numpy())
    path = tmp_path / 'config.json'
    path.write_text(json.dumps({'label': 'Protein X synthetic validation', 'nres': 112, 'dmax': 220,
                               'experiments': {'saxs': {'experiment': str(source),
                                                        'profiles': str(tmp_path / 'profiles.npz')}}}))
    return CovarianceDataset(path)


def test_covariance_score_and_optimize_reports_preserve_results(sample, no_figures, tmp_path):
    dataset = _dataset(sample, tmp_path)
    models = dataset.models()
    candidates = dataset.candidates()
    expected = score_candidates(dataset, candidates, models)
    observed = score_candidates(dataset, candidates, models, output=tmp_path / 'score', residual_plots=True)
    assert observed == expected
    baseline = optimize_dataset(dataset, models, 2, 2, 3, 17, 'fixed', tmp_path / 'baseline')
    plotted = optimize_dataset(dataset, models, 2, 2, 3, 17, 'fixed', tmp_path / 'plotted', residual_plots=True)
    assert baseline == plotted
    best = json.loads((tmp_path / 'plotted/residuals/best_summary.json').read_text())
    winner = max(plotted, key=lambda row: row['total_score'])
    assert best['best_by_group']['candidates']['candidate_id'] == winner['candidate_id']


def test_ordinary_score_and_optimize_cli_reports(sample, no_figures, tmp_path, monkeypatch):
    source, exp, bc = sample
    monkeypatch.chdir(tmp_path)
    raw = {'format': exp['saxs'].data['index'].tolist()}
    raw.update({f'c_{i}.pdb': row for i, row in enumerate(bc['saxs'].data.to_numpy().tolist())})
    (tmp_path / 'bc_test.saxs').write_text(json.dumps(raw))
    for enabled in (False, True):
        np.random.seed(23)
        cli_score.main(tmp_path, 3, 112, tmp_path / f'score_{enabled}.json',
                        modules=['saxs'], residual_plots=enabled, saxs_qmax=0.08)
        cli_optimize.main(tmp_path, 3, 112, 2, 2, num_exchange=3, random_seed=23,
                           output_folder=tmp_path / f'opt_{enabled}', residual_plots=enabled,
                           saxs_qmax=0.08)
    assert json.loads((tmp_path / 'score_True.json').read_text()) == json.loads((tmp_path / 'score_False.json').read_text())
    for name in ('indices.csv', 'results.csv'):
        assert (tmp_path / f'opt_True/{name}').read_bytes() == (tmp_path / f'opt_False/{name}').read_bytes()
    with np.load(tmp_path / 'score_True_residuals/candidate_000000/residuals.npz') as archive:
        np.testing.assert_array_equal(archive['q'], exp['saxs'].data['index'].to_numpy()[:3])
    provenance = json.loads((tmp_path / 'score_True_residuals/provenance.json').read_text())
    assert provenance['experiment']['last_exact_row'] == source.read_text().splitlines()[3]


def test_dual_backend_reports_keep_scores_and_backends_separate(sample, no_figures, tmp_path):
    source, exp, bc = sample
    stacks = {'pepsi': bc['saxs'], 'crysol': Stack('saxs', bc['saxs'].data * 1.03, 0.006)}
    options = dict(per_conformer=True, per_conformer_pairs=True,
                   per_conformer_output=tmp_path / 'single.csv',
                   per_conformer_pairs_output=tmp_path / 'pairs.csv',
                   saxs_amplitude_mode='ls-aligned')
    baseline = cli_score._run_dual_saxs_outputs(exp, stacks, 112, 3, tmp_path / 'baseline.json', **options)
    plotted = cli_score._run_dual_saxs_outputs(exp, stacks, 112, 3, tmp_path / 'plotted.json',
                                               residual_plots=True, residual_source=source, **options)
    assert baseline == plotted
    index = json.loads((tmp_path / 'plotted_residuals/index.json').read_text())
    assert len(index['reports']) == 10
    best = json.loads((tmp_path / 'plotted_residuals/best_summary.json').read_text())
    assert 'pepsi_single_conformers' in best['best_by_group']
    assert 'crysol_single_conformers' in best['best_by_group']


def test_best_epoch_uses_combined_objective(sample, no_figures, tmp_path):
    source, exp, bc = sample
    engine = XEISD(exp, bc, 112, 3)
    runs = [engine.optimize((epoch, epoch + 8), 1, iters=1) for epoch in range(2)]
    results = pd.DataFrame([run[1] for run in runs], columns=runs[0][0])
    results['cs_score'] = [1000 - results.iloc[0]['saxs_score'],
                            2000 - results.iloc[1]['saxs_score']]
    report = residuals.optimization_reports(
        tmp_path / 'combined', dict(exp, cs=object()), bc, source, 112,
        results, pd.DataFrame([run[2] for run in runs]), 1, 'max', 'fixed', 'on')
    best = json.loads((report.output / 'best_summary.json').read_text())
    assert best['best_by_group']['epochs_uniform']['candidate_id'] == 'epoch_1_uniform'
    assert best['best_by_group']['epochs_uniform']['selection_objective'] == 2000


def test_preflight_prevents_companion_result_overwrite(sample, no_figures, tmp_path):
    source, exp, bc = sample
    directory = tmp_path / 'scored_residuals'
    directory.mkdir()
    (directory / 'index.json').write_text('existing report')
    score = tmp_path / 'scored.json'
    score.write_bytes(b'existing scientific result')
    with pytest.raises(FileExistsError):
        cli_score.main(tmp_path, 3, 112, score, residual_plots=True)
    assert score.read_bytes() == b'existing scientific result'
    dataset = _dataset(sample, tmp_path)
    models = dataset.models()
    output = tmp_path / 'cov'
    (output / 'residuals').mkdir(parents=True)
    (output / 'residuals/index.json').write_text('existing report')
    (output / 'scores.csv').write_text('existing scientific result')
    with pytest.raises(FileExistsError):
        score_candidates(dataset, dataset.candidates(), models, output=output, residual_plots=True)
    with pytest.raises(FileExistsError):
        optimize_dataset(dataset, models, 2, 2, 3, 17, 'fixed', output, residual_plots=True)
    assert (output / 'scores.csv').read_text() == 'existing scientific result'


def test_zero_amplitude_is_flagged_without_rescaling_residuals():
    arrays, meta = residuals.residual_arrays([0.01, 0.02], [-1, -2], [0.1, 0.2],
                                             [1, 2], 0.006, amplitude='ls-aligned')
    assert meta['amplitude_at_zero'] is True
    np.testing.assert_array_equal(arrays['z_exp'], [-10, -10])


def test_plot_files_render(sample, tmp_path):
    source, exp, bc = sample
    dataset = _dataset(sample, tmp_path)
    score_candidates(dataset, dataset.candidates()[:1], dataset.models(),
                      output=tmp_path / 'rendered', residual_plots=True,
                      residual_label='Protein X, synthetic diagnostic validation')
    folder = tmp_path / 'rendered/residuals/candidate_000000'
    for stem in ('q_residuals', 'distributions', 'discrepancy'):
        for extension in ('png', 'pdf'):
            assert (folder / f'{stem}.{extension}').stat().st_size > 1000
    best = json.loads((folder.parent / 'best_summary.json').read_text())
    name = best['best_by_group']['candidates']['figures']['q_residuals_png']
    assert (folder.parent / name).read_bytes() == (folder / 'q_residuals.png').read_bytes()


def test_joint_driven_residual_summary_uses_total(sample, monkeypatch):
    source, exp, bc = sample
    exp['cs'] = object()
    results = pd.DataFrame({
        'index': [0, 1], 'accepts': [1, 1], 'saxs_score': [5., 4.],
        'saxs_rw_score': [10., 8.], 'cs_rw_score': [1., 5.],
        'rw_total_score': [11., 13.], 'w_1': [.4, .6], 'w_2': [.6, .4],
    }, index=[100, 200])
    reported = []
    class Report:
        def finish(self):
            pass
    monkeypatch.setattr(residuals, 'legacy_reports', lambda *a, **kw: (Report(), 1.))
    monkeypatch.setattr(residuals, 'add_legacy_candidate',
                        lambda *a, **kw: reported.append((a[5], kw['objective'])))
    residuals.optimization_reports(
        'unused', exp, bc, source, 112, results, pd.DataFrame([[0, 1], [0, 2]]),
        3, 'max', 'ls-aligned', 'on', reweight=True, reweight_driven=True,
        )
    assert max(reported, key=lambda item: item[1]) == ('epoch_1_uniform', 13.)
    assert ('epoch_1_reweighted', 13.) in reported


def test_native_grid_and_weighted_score_commands(sample, no_figures, tmp_path, monkeypatch):
    source, exp, bc = sample
    monkeypatch.chdir(tmp_path)
    before = source.read_bytes()
    raw = {'format': exp['saxs'].data['index'].tolist()}
    raw.update({f'c_{i}.pdb': row for i, row in enumerate(bc['saxs'].data.to_numpy().tolist())})
    (tmp_path / 'bc_test.saxs').write_text(json.dumps(raw))
    required = ['-df', str(tmp_path), '-nc', '3', '-nr', '112']
    grid = cli_score.ap.parse_args(required + [
        '--grid-search-1', '--grid-search-1-output', 'grid/singles.csv',
        '--grid-search-2', '--grid-search-2-output', 'grid/pairs.csv.gz',
        '-o', 'grid.json',
    ])
    cli_score.main(**vars(grid))
    singles = pd.read_csv('grid/singles.csv', float_precision='round_trip')
    pairs = pd.read_csv('grid/pairs.csv.gz', float_precision='round_trip')
    comparison = pd.read_csv('grid/pairs_comparison_to_per_conformer.csv',
                             float_precision='round_trip').iloc[0]
    assert len(singles) == len(pairs) == 3
    assert comparison['log_score_delta'] == pytest.approx(
        pairs['saxs_score'].max() - singles['saxs_score'].max())

    weighted = cli_score.ap.parse_args(required + [
        '--reweight', '--residual-plots', '-o', 'weighted.json',
    ])
    cli_score.main(**vars(weighted))
    result = json.loads((tmp_path / 'weighted.json').read_text())['reweight']
    summary = json.loads((tmp_path / 'weighted_residuals/best_summary.json').read_text())
    reported = summary['best_by_group']['reweighted_ensemble']
    assert reported['saxs_score'] == pytest.approx(result['saxs_rw_score'])
    details = json.loads((tmp_path / 'weighted_residuals' / reported['directory'] /
                          'summary.json').read_text())
    assert details['weights'] == result['weights']
    assert source.read_bytes() == before
