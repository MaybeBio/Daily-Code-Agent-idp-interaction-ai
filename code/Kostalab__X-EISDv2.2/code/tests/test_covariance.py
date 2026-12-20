"""Scientific identities and integration tests for optional covariance mode."""
import json

import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.stats import multivariate_normal, t

from xeisd.components.covariance import (
    CovarianceLikelihood, covariance_kernel, cs_reference_covariance,
    ensemble_deviations, estimate_perturbation_covariance, sha256_file,
    uncertainty_grid,
    )
from xeisd.components.covariance_workflow import (
    CovarianceDataset, optimize_dataset, score_candidates,
    )
from xeisd.components.scorers import calc_opt_params, saxs_profile_score


def test_gaussian_marginal_and_posterior():
    y = np.array([2.0, 1.0, 0.5])
    b = np.array([1.5, 1.1, 0.7])
    e = np.array([0.1, 0.2, 0.1])
    k = np.array([[0.2, 0.1, 0.0], [0.1, 0.3, 0.02], [0, 0.02, 0.1]])
    model = CovarianceLikelihood(y, e, k)
    result = model.evaluate(b)
    assert result['score'] == pytest.approx(multivariate_normal.logpdf(y, b, model.total))
    delta = result['delta']
    q = np.sum(((y - b - delta) / e) ** 2) + delta @ np.linalg.solve(k, delta)
    assert q == pytest.approx(result['quadratic'])
    gradient = (delta - (y - b)) / e ** 2 + np.linalg.solve(k, delta)
    np.testing.assert_allclose(gradient, 0, atol=1e-12)
    expected = np.linalg.inv(np.diag(1 / e ** 2) + np.linalg.inv(k))
    np.testing.assert_allclose(result['delta_sigma'] ** 2, np.diag(expected))


def test_diagonal_reduces_to_current_optimum_without_epsilon():
    y, b, e = np.array([2., 3.]), np.array([1., 2.]), np.array([0.2, 0.3])
    sigma = 0.4
    model = CovarianceLikelihood(y, e, np.eye(2) * sigma ** 2)
    result = model.evaluate(b)
    np.testing.assert_allclose(result['delta'], calc_opt_params(b, y, e, sigma))
    variance = e ** 2 + sigma ** 2
    expected = -0.5 * np.sum((y - b) ** 2 / variance + np.log(2 * np.pi * variance))
    assert result['score'] == pytest.approx(expected)


def test_low_rank_and_zero_discrepancy():
    for k in [np.zeros((3, 3)), np.ones((3, 3)) * 0.1]:
        result = CovarianceLikelihood(np.ones(3), np.ones(3) * 0.2, k).evaluate(np.zeros(3))
        assert np.isfinite(result['score'])
        assert np.all(result['delta_sigma'] >= 0)
    with pytest.raises(ValueError, match='semidefinite'):
        CovarianceLikelihood(np.ones(2), np.ones(2), np.diag([1., -0.1]))


def test_student_variance_matching_and_no_invented_delta():
    model = CovarianceLikelihood(np.ones(2), np.ones(2), np.eye(2), 'student-t', 5)
    result = model.evaluate(np.zeros(2))
    assert result['score'] == pytest.approx(t.logpdf(np.ones(2), 5, scale=np.sqrt(2 * 3 / 5)).sum())
    assert result['delta'] is None
    with pytest.raises(ValueError, match='diagonal'):
        CovarianceLikelihood(np.ones(2), np.ones(2), np.ones((2, 2)) * 1e-10, 'student-t')


def test_gls_amplitude_and_scale_covariance():
    model = CovarianceLikelihood(np.array([2., 1., 0.3]), np.array([0.1, 0.2, 0.3]), np.ones((3, 3)) * 0.1)
    b = np.array([1.2, 0.8, 0.2])
    result = model.evaluate(b, 'gls')
    optimum = minimize_scalar(lambda a: -model.evaluate(a * b)['score'], bounds=(0, 5), method='bounded')
    assert result['scale'] == pytest.approx(optimum.x, rel=1e-5)
    factor = 3.2
    scaled = CovarianceLikelihood(model.values * factor, model.exp_sigma * factor, model.kernel * factor ** 2)
    assert scaled.evaluate(b * factor)['quadratic'] == pytest.approx(model.evaluate(b)['quadratic'])


def test_covariance_moments_and_shared_ensemble_parameters():
    values = np.array([[[1., 2.], [3., 4.]], [[2., 4.], [6., 8.]]])
    covariance, means, second = estimate_perturbation_covariance(values)
    np.testing.assert_allclose(second, covariance + means.T @ means / 2)
    identical = np.repeat(values[:1], 4, axis=0)
    merged = ensemble_deviations(identical, np.ones(4) / 4)
    np.testing.assert_allclose(merged, values[0])
    np.testing.assert_allclose(np.diag(covariance_kernel(0.006, covariance, 'correlation')), 0.006 ** 2)
    full = covariance_kernel(0.006, covariance, 'correlated')
    diagonal = covariance_kernel(0.006, covariance, 'diagonal')
    np.testing.assert_allclose(np.diag(full), np.diag(diagonal))


def test_reference_offsets_and_grid():
    k = cs_reference_covariance([0.8, 1.0, 1.8], ['CA', 'CB', 'N'], offset=0.5)
    assert k[0, 1] > 0 and k[0, 2] == 0
    grid = uncertainty_grid([0.00006, 0.00008], [0.0638])
    assert grid[0] == pytest.approx(0.000007)
    assert grid[-1] == 0.0638
    assert 0.006 not in grid
    np.testing.assert_allclose(uncertainty_grid([6., 8.]),
                               100000 * uncertainty_grid([0.00006, 0.00008]))
    assert np.all(np.diff(grid) > 0)


def test_magnitude_sweep_matches_cholesky():
    from xeisd.components.covariance import GaussianMagnitudeSweep
    rng = np.random.default_rng(41)
    basis = rng.normal(size=(12, 3))
    shape = basis @ basis.T
    y = rng.normal(size=12)
    errors = np.geomspace(0.01, 0.4, 12)
    profiles = rng.normal(size=(23, 12))
    for amplitude in ['fixed', 'ls-aligned']:
        sweep = GaussianMagnitudeSweep(y, errors, shape, profiles, amplitude)
        for sigma in [0.00007, 0.006, 0.2]:
            expected = CovarianceLikelihood(y, errors, sigma ** 2 * shape).score_batch(profiles, amplitude)[0]
            np.testing.assert_allclose(sweep.score(sigma), expected, rtol=1e-10, atol=1e-6)


def test_conditional_covariance_merges_before_amplitude():
    from xeisd.components.covariance import conditional_ensemble_covariance
    from xeisd.components.scorers import fit_saxs_amplitude
    profiles = np.array([[[1., 2., 3.], [1., 1., 2.], [2., 2., 1.]],
                         [[2., 1., 1.], [3., 2., 1.], [2., 3., 2.]]])
    references = profiles[:, 0]
    weights = np.array([0.25, 0.75])
    y, errors = np.array([1., 0.7, 0.4]), np.ones(3) * 0.1
    covariance, _, _ = conditional_ensemble_covariance(profiles, references, weights, y, errors, 'ls-aligned')
    merged = np.einsum('c,ckq->kq', weights, profiles)
    ref = weights @ references
    alpha = fit_saxs_amplitude(merged, y, errors)[0]
    ref_alpha = fit_saxs_amplitude(ref, y, errors)[0]
    expected = estimate_perturbation_covariance((alpha[:, None] * merged - ref_alpha * ref)[None])[0]
    np.testing.assert_allclose(covariance, expected)


@pytest.fixture
def dataset(tmp_path):
    saxs = tmp_path / 'exp.saxs'
    saxs.write_text('index,value,error\n0.010000000000000001,1.23456789012345678,0.010000000000000001\n0.02,0.8,0.02\n0.03,0.4,0.03\n')
    cs = tmp_path / 'exp.cs'
    cs.write_text('index,resnum,atomname,value,error\n1,1,CA,52.12345678901234567,0.01\n2,1,N,120.0,0.1\n')
    names = np.array(['a.pdb', 'b.pdb', 'c.pdb', 'd.pdb'])
    np.savez(tmp_path / 'saxs.npz', names=names, q=[0.01, 0.02, 0.03], profiles=[[1.2, 0.8, 0.4], [1.1, 0.9, 0.5], [1, 1, 1], [2, 2, 2]])
    np.savez(tmp_path / 'cs.npz', names=names[::-1], profiles=[[50, 110], [51, 115], [53, 121], [52, 120]])
    config = {'label': 'synthetic validation', 'nres': 2, 'dmax': 20., 'experiments': {
        'saxs': {'experiment': str(saxs), 'profiles': str(tmp_path / 'saxs.npz')},
        'cs': {'experiment': str(cs), 'profiles': str(tmp_path / 'cs.npz')}}}
    p = tmp_path / 'config.json'
    p.write_text(json.dumps(config))
    return CovarianceDataset(p)


def test_alignment_precision_and_immutable_experiments(dataset, tmp_path):
    before = {name: sha256_file(source['source']) for name, source in dataset.sources.items()}
    assert dataset.blocks['cs']['profiles'][0, 0] == 52
    candidates = dataset.candidates()
    models = dataset.models()
    rows = score_candidates(dataset, candidates, models, output=tmp_path / 'score')
    assert len(rows) == 4
    for name, source in dataset.sources.items():
        assert sha256_file(source['source']) == before[name]
    assert dataset.sources['saxs']['first_exact_row'].startswith('0.010000000000000001,1.23456789012345678')
    path = dataset.sources['saxs']['source']
    with open(path, 'a') as stream:
        stream.write('0.04,0.2,0.02\n')
    with pytest.raises(ValueError, match='stale'):
        dataset.verify_sources()


def test_existing_optimizer_uses_same_engine(dataset, tmp_path):
    models = dataset.models()
    rows = optimize_dataset(dataset, models, 2, 2, 5, 99, 'fixed', tmp_path / 'opt')
    candidates = json.loads((tmp_path / 'opt/ensembles.json').read_text())
    direct = score_candidates(dataset, candidates, models)
    assert [r['total_score'] for r in rows] == [r['total_score'] for r in direct]
    from xeisd.components.covariance_workflow import write_rows
    # Preserve finite component values through the optimizer's own result table.
    import csv
    with open(tmp_path / 'opt/optimization.csv') as stream:
        optimized = list(csv.DictReader(stream))
    for result, expected in zip(optimized, rows):
        assert float(result['saxs_score']) == pytest.approx(expected['saxs_score'])
        assert float(result['cs_score']) == pytest.approx(expected['cs_score'])


def test_opt_in_saxs_tuple_and_legacy_reproduction(dataset):
    block = dataset.blocks['saxs']
    result = saxs_profile_score(block['profiles'], block['values'], block['errors'], 0.00007)
    candidates = dataset.candidates()
    legacy = dataset.legacy_scores(candidates, 0.00007, gamma_mode='unit')
    np.testing.assert_allclose(result[1], legacy['saxs'])
    model = dataset.models()['saxs']
    optional = saxs_profile_score(block['profiles'], block['values'], block['errors'], 0.00007, covariance_model=model)
    np.testing.assert_allclose(optional[1], model.score_batch(block['profiles'])[0])


def test_covariance_artifact_must_match_observation_order_and_source(dataset, tmp_path):
    config = dataset.config
    p = tmp_path / 'shape.npz'
    np.savez(p, covariance=np.eye(3), observation_ids=['0.03', '0.02', '0.01'], experimental_sha256=dataset.sources['saxs']['sha256'])
    config['experiments']['saxs']['covariance'] = str(p)
    dataset.config_path.write_text(json.dumps(config))
    with pytest.raises(ValueError, match='order'):
        CovarianceDataset(dataset.config_path)


def test_diagnose_never_calls_optimizer(dataset, tmp_path, monkeypatch):
    import xeisd.components.covariance_diagnostics as diagnostics
    monkeypatch.setattr(diagnostics, 'uncertainty_grid', lambda *args: np.array([0.00007, 0.006]))
    rows = diagnostics.diagnose_dataset(dataset, dataset.candidates(), tmp_path / 'diagnose')
    assert rows
    assert (tmp_path / 'diagnose/grid_scores.npz').exists()
    assert (tmp_path / 'diagnose/cs_grid_scores.npz').exists()


def test_cov_cli_parse_and_unsupported_experiment(dataset):
    from xeisd.clis.cli import ap
    args = ap.parse_args(['cov', 'score', '--config', str(dataset.config_path), '--output', 'new'])
    assert args.action == 'score'
    config = dataset.config
    config['experiments']['fret'] = config['experiments']['saxs']
    dataset.config_path.write_text(json.dumps(config))
    with pytest.raises(ValueError, match='not implemented'):
        CovarianceDataset(dataset.config_path)


def test_full_experimental_covariance_marginal_map_and_posterior():
    y, b = np.array([2., 1., .5]), np.array([1.5, 1.1, .7])
    e = np.array([[.04, .02, -.005], [.02, .09, .01], [-.005, .01, .04]])
    k = np.array([[.2, .04, .01], [.04, .15, -.02], [.01, -.02, .1]])
    model = CovarianceLikelihood(y, np.sqrt(np.diag(e)), k, exp_covariance=e)
    result = model.evaluate(b)
    assert result['score'] == pytest.approx(multivariate_normal.logpdf(y, b, e+k))
    delta = result['delta']
    gradient = np.linalg.solve(e, delta-(y-b)) + np.linalg.solve(k, delta)
    np.testing.assert_allclose(gradient, 0, atol=1e-12)
    expected = np.linalg.inv(np.linalg.inv(e) + np.linalg.inv(k))
    np.testing.assert_allclose(result['delta_sigma']**2, np.diag(expected))
    quadratic = (y-b-delta) @ np.linalg.solve(e, y-b-delta) + delta @ np.linalg.solve(k,delta)
    assert quadratic == pytest.approx(result['quadratic'])
    np.testing.assert_allclose(delta + e @ np.linalg.solve(e+k,y-b), y-b)
    assert not np.allclose(e @ k, k @ e)
    # Correlated E still permits the independent baseline K=0.
    assert np.isfinite(CovarianceLikelihood(y, np.sqrt(np.diag(e)), np.zeros((3,3)),
                                           exp_covariance=e).evaluate(b)['score'])


def test_experimental_covariance_diagonal_compatibility_and_validation():
    y, errors, k = np.ones(3), np.array([.1,.2,.3]), np.eye(3)*.05
    a = CovarianceLikelihood(y, errors, k)
    b = CovarianceLikelihood(y, errors, k, exp_covariance=np.diag(errors**2))
    np.testing.assert_array_equal(a.score_batch([y*.8,y*1.3])[0], b.score_batch([y*.8,y*1.3])[0])
    with pytest.raises(ValueError, match='diagonal'):
        CovarianceLikelihood(y, errors, k, exp_covariance=np.diag(errors**2)*2)
    bad = np.diag(errors**2); bad[0,1]=.001
    with pytest.raises(ValueError, match='symmetric'):
        CovarianceLikelihood(y, errors, k, exp_covariance=bad)
    bad = np.diag(errors**2); bad[0,1]=bad[1,0]=1
    with pytest.raises(ValueError, match='semidefinite'):
        CovarianceLikelihood(y, errors, k, exp_covariance=bad)
    e = np.outer(errors,errors) # Singular E, but positive definite total E+K.
    assert np.isfinite(CovarianceLikelihood(y,errors,k,exp_covariance=e).evaluate(y*.8)['score'])
    with pytest.raises(ValueError, match='diagonal'):
        CovarianceLikelihood(y,errors,k,'student-t',5,exp_covariance=e)


def test_full_experimental_covariance_sweep_gls_and_unit_scaling():
    from xeisd.components.covariance import GaussianMagnitudeSweep
    rng = np.random.default_rng(274)
    basis = rng.normal(size=(7,3)); shape = basis @ basis.T
    e = .03*np.eye(7) + .01*np.ones((7,7))
    errors = np.sqrt(np.diag(e)); y = rng.normal(size=7)
    profiles = rng.normal(size=(15,7))
    for amplitude in ('fixed','ls-aligned'):
        sweep = GaussianMagnitudeSweep(y,errors,shape,profiles,amplitude,exp_covariance=e)
        for sigma in (0., .006, .2):
            expected = CovarianceLikelihood(y,errors,shape*sigma**2,exp_covariance=e)
            np.testing.assert_allclose(sweep.score(sigma),expected.score_batch(profiles,amplitude)[0],atol=1e-8)
    model = CovarianceLikelihood(y,errors,shape*.04,exp_covariance=e)
    result = model.evaluate(profiles[0], 'gls')
    optimum = minimize_scalar(lambda a:-model.evaluate(a*profiles[0])['score'],bounds=(0,10),method='bounded')
    assert result['scale'] == pytest.approx(optimum.x,abs=1e-5)
    scale=3.2
    scaled=CovarianceLikelihood(y*scale,errors*scale,shape*.04*scale**2,exp_covariance=e*scale**2)
    assert scaled.evaluate(profiles[0]*scale)['quadratic'] == pytest.approx(model.evaluate(profiles[0])['quadratic'])


def add_experimental_artifact(dataset, tmp_path, module):
    block=dataset.blocks[module]; errors=block['errors']
    e=np.outer(errors,errors)*.4 + np.diag(errors**2)*.6
    path=tmp_path/f'{module}_experimental.npz'
    np.savez(path,covariance=e,covariance_role='experimental',
             observation_ids=dataset.observation_ids(module,block['frame']),
             experimental_sha256=dataset.sources[module]['sha256'])
    config=dataset.config
    config['experiments'][module]['experimental_covariance']=str(path)
    config['experiments'][module]['experimental_covariance_status']='synthetic validation only'
    dataset.config_path.write_text(json.dumps(config))
    return path,e


@pytest.mark.parametrize('module',['saxs','cs'])
def test_experimental_artifact_mapping_output_and_source_guard(dataset,tmp_path,module):
    path,e=add_experimental_artifact(dataset,tmp_path,module)
    loaded=CovarianceDataset(dataset.config_path)
    np.testing.assert_array_equal(loaded.models()[module].experimental,e)
    out=tmp_path/'full_E_scores'
    rows=score_candidates(loaded,loaded.candidates(),loaded.models(),output=out)
    with np.load(out/'discrepancies.npz',allow_pickle=False) as saved:
        np.testing.assert_array_equal(saved[f'{module}_experimental_covariance'],e)
        np.testing.assert_allclose(saved[f'{module}_total_covariance'],
            saved[f'{module}_back_calculation_covariance']+e)
    assert len(rows)==4
    with path.open('ab') as stream:stream.write(b'changed')
    with pytest.raises(ValueError,match='stale'):
        loaded.verify_sources()


def test_experimental_artifact_role_hash_and_order(dataset,tmp_path):
    path,e=add_experimental_artifact(dataset,tmp_path,'saxs')
    common=dict(covariance=e,covariance_role='experimental',
                observation_ids=dataset.observation_ids('saxs',dataset.blocks['saxs']['frame']),
                experimental_sha256=dataset.sources['saxs']['sha256'])
    for field,value,message in [('covariance_role','backend','role'),
                                ('experimental_sha256','stale','stale'),
                                ('observation_ids',common['observation_ids'][::-1],'order')]:
        np.savez(path,**dict(common,**{field:value}))
        with pytest.raises(ValueError,match=message):CovarianceDataset(dataset.config_path)


def test_correlated_experimental_diagnose_and_optimizer(dataset,tmp_path,monkeypatch):
    import xeisd.components.covariance_diagnostics as diagnostics
    add_experimental_artifact(dataset,tmp_path,'saxs')
    loaded=CovarianceDataset(dataset.config_path)
    add_experimental_artifact(loaded,tmp_path,'cs')
    loaded=CovarianceDataset(dataset.config_path)
    monkeypatch.setattr(diagnostics,'uncertainty_grid',lambda *args:np.array([.00007,.006]))
    out=tmp_path/'diagnose_E'
    diagnostics.diagnose_dataset(loaded,loaded.candidates(),out)
    import csv
    meta=list(csv.DictReader((out/'grid_models.csv').open()))
    assert not any(row['likelihood']=='student-t' for row in meta)
    assert 'Student-t' in (out/'skipped_models.csv').read_text()
    models=loaded.models()
    rows=optimize_dataset(loaded,models,2,2,5,99,'fixed',tmp_path/'opt_E')
    candidates=json.loads((tmp_path/'opt_E/ensembles.json').read_text())
    direct=score_candidates(loaded,candidates,models)
    assert [r['total_score'] for r in rows]==[r['total_score'] for r in direct]


def test_covariance_reads_native_saxs_json(dataset, tmp_path):
    block = dataset.blocks['saxs']
    original = block['frame']['index'].to_numpy(dtype=float)
    native = tmp_path / 'bc_example.saxs'
    native.write_text(json.dumps({
        'format': original.tolist(),
        **dict(zip(dataset.names, block['profiles'].tolist())),
        }))
    data = dataset.config
    data['experiments']['saxs']['profiles'] = native.name
    dataset.config_path.write_text(json.dumps(data))
    experiment = dataset.path(data['experiments']['saxs']['experiment'])
    before = experiment.read_bytes()
    native_dataset = CovarianceDataset(dataset.config_path)
    np.testing.assert_array_equal(native_dataset.blocks['saxs']['profiles'], block['profiles'])
    assert native_dataset.saxs_sigma() == np.median(block['errors'])
    assert native_dataset.saxs_sigma(0.) == 0.
    assert experiment.read_bytes() == before
