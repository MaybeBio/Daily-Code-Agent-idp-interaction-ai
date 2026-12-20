"""Frozen-candidate sensitivity diagnostics for optional covariance scoring."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
from scipy.signal import lombscargle
from scipy.stats import kurtosis, pearsonr, probplot, skew, spearmanr

from xeisd.components.covariance import (
    CovarianceLikelihood, GaussianMagnitudeSweep, covariance_kernel, cs_reference_covariance,
    uncertainty_grid, write_json,
    )
from xeisd.components.covariance_workflow import write_rows


def likelihood_model(block, kernel, likelihood='gaussian', nu=5.0, values=None):
    """Use the same separately specified E in every normalized comparator."""
    return CovarianceLikelihood(
        block['values'] if values is None else values, block['errors'], kernel,
        likelihood, nu, exp_covariance=block.get('experimental_covariance'))


def correlation_statistic(values, lags=10):
    """Ljung--Box statistic, without an unjustified post-selection p-value."""
    values = np.asarray(values, float) - np.mean(values)
    denominator = values @ values
    lags = min(lags, len(values) - 2)
    if denominator == 0:
        return 0.0, np.zeros(lags)
    acf = np.array([values[:-lag] @ values[lag:] / denominator for lag in range(1, lags + 1)])
    statistic = len(values) * (len(values) + 2) * np.sum(
        acf ** 2 / (len(values) - np.arange(1, lags + 1)))
    return float(statistic), acf


def residual_figures(output, label, x, model, profile, amplitude):
    """Plot residuals descriptively; one residual is not a noise covariance."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    result = model.evaluate(profile, amplitude)
    z, w = result['standardized_residual'], result['whitened_residual']
    statistic, acf = correlation_statistic(w)
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    axes[0, 0].plot(x, z, lw=0.8, label='Marginally standardized')
    axes[0, 0].set(xlabel='Scattering vector q (Å⁻¹)' if np.issubdtype(np.asarray(x).dtype, np.floating) else 'Observation index', ylabel='Standardized residual')
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].hist(z, bins=30, density=True, alpha=0.5, label='Marginally standardized')
    axes[0, 1].hist(w, bins=30, density=True, alpha=0.5, label='Whitened')
    axes[0, 1].set(xlabel='Standardized residual', ylabel='Density')
    probplot(w, dist='norm', plot=axes[0, 2])
    axes[0, 2].set_title('Whitened residual normal Q–Q plot')
    if len(acf):
        axes[1, 0].stem(np.arange(1, len(acf) + 1), acf)
    axes[1, 0].set(xlabel='Observation-index lag', ylabel='Whitened autocorrelation')
    axes[1, 1].plot(x, result['residual'], label='Before discrepancy correction')
    if result['delta'] is not None:
        axes[1, 1].plot(x, result['corrected_residual'], label='After posterior-mean correction')
    axes[1, 1].set(xlabel='q (Å⁻¹)' if np.issubdtype(np.asarray(x).dtype, np.floating) else 'Observation index', ylabel='Residual (observable units)')
    axes[1, 1].legend(fontsize=8)
    if np.issubdtype(np.asarray(x).dtype, np.floating) and np.all(np.diff(x) > 0):
        frequency = np.linspace(1 / np.ptp(x), 1 / (2 * np.median(np.diff(x))), 400)
        power = lombscargle(x, z - z.mean(), 2 * np.pi * frequency, normalize=True)
        axes[1, 2].plot(frequency, power)
        axes[1, 2].set(xlabel='Frequency conjugate to q (Å)', ylabel='Descriptive Lomb–Scargle power')
    else:
        axes[1, 2].axis('off')
        axes[1, 2].text(0, 0.5, 'Spectral model deferred:\nobservation index is not a physical coordinate.')
    fig.suptitle(f'{label} — residual uncertainty assessment', fontsize=13)
    fig.text(0.02, 0.01, 'Frozen-candidate diagnostics; distributions and serial structure do not independently establish experimental noise.', fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 0.95))
    fig.savefig(output, dpi=170)
    plt.close(fig)
    return {'ljung_box_statistic_index_lags': statistic, 'p_value': None,
            'p_value_reason': 'Candidate selection and model fitting are not independent of the residual.',
            'skewness': float(skew(w)), 'excess_kurtosis': float(kurtosis(w)),
            'whitened_rms': float(np.sqrt(np.mean(w ** 2)))}


def covariance_figures(output, label, shape, errors, q, exp_covariance=None):
    """Show covariance modes in intensity and experimental-whitened metrics."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sd = np.sqrt(np.maximum(np.diag(shape), 0))
    denom = np.outer(sd, sd)
    correlation = np.divide(shape, denom, out=np.zeros_like(shape), where=denom > 0)
    eigenvalues = np.maximum(np.linalg.eigvalsh(shape)[::-1], 0)
    if exp_covariance is None:
        whitened = shape / np.outer(errors, errors)
    else:
        factor = np.linalg.cholesky(exp_covariance)
        left = solve_triangular(factor, shape, lower=True)
        whitened = solve_triangular(factor, left.T, lower=True).T
    whitened_eigenvalues = np.maximum(np.linalg.eigvalsh(whitened)[::-1], 0)
    rows = []
    for metric, eigen in [('observable', eigenvalues), ('experimental_whitened', whitened_eigenvalues)]:
        fraction = eigen / eigen.sum() if eigen.sum() else np.zeros_like(eigen)
        for i, value in enumerate(eigen):
            rows.append({'metric': metric, 'mode': i + 1, 'eigenvalue': float(value),
                         'fraction': float(fraction[i]), 'cumulative_fraction': float(fraction[:i + 1].sum())})
    write_rows(output.with_suffix('.csv'), rows)
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for ax, matrix, title in [(axes[0, 0], shape, 'Centered back-calculation covariance'), (axes[0, 1], correlation, 'Back-calculation correlation')]:
        img = ax.imshow(matrix, origin='lower', aspect='auto', cmap='coolwarm')
        ax.set(xlabel='Observation index', ylabel='Observation index', title=title)
        fig.colorbar(img, ax=ax)
    axes[1, 0].semilogy(np.arange(1, len(eigenvalues) + 1), np.maximum(eigenvalues / max(eigenvalues.sum(), 1e-300), 1e-18), label='Observable space')
    axes[1, 0].semilogy(np.arange(1, len(eigenvalues) + 1), np.maximum(whitened_eigenvalues / max(whitened_eigenvalues.sum(), 1e-300), 1e-18), label='Experimental-error whitened')
    axes[1, 0].set(xlabel='Mode number', ylabel='Fraction of covariance trace')
    axes[1, 0].legend()
    if q is not None:
        distance = np.abs(np.subtract.outer(q, q))
        edges = np.linspace(0, distance.max(), 41)
        centers, means = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            select = (distance >= lo) & (distance < hi) & (distance > 0)
            if select.any():
                centers.append((lo + hi) / 2)
                means.append(correlation[select].mean())
        axes[1, 1].plot(centers, means)
        axes[1, 1].set(xlabel='Separation |Δq| (Å⁻¹)', ylabel='Mean parameter-sensitivity correlation')
    else:
        axes[1, 1].axis('off')
    fig.suptitle(f'{label} — forward-model uncertainty')
    fig.text(0.03, 0.015, 'Centered parameter-sensitivity covariance; equal grid weights are an exploratory prior, not measured error probabilities.', fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 0.95))
    fig.savefig(output, dpi=170)
    plt.close(fig)


def diagnose_dataset(dataset, candidates, output, amplitude='fixed', historical=(),
                     baseline_sigma=None, seed=0):
    """Run matched grids without launching any ensemble search."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    merged = {name: dataset.merged(candidates, name) for name in dataset.blocks}
    meta, score_columns = [], []
    baseline_sigma = dataset.saxs_sigma(baseline_sigma)
    base_legacy = dataset.legacy_scores(candidates, baseline_sigma, amplitude, merged=merged)
    baseline = sum(base_legacy.values())
    baseline_saxs = base_legacy.get('saxs')
    baseline_cs = base_legacy.get('cs')
    n_top = min(20, len(candidates))
    summaries = []
    cs_scores = {}
    skipped = []
    if 'cs' in dataset.blocks:
        block = dataset.blocks['cs']
        atoms = block['frame']['atomname'].to_numpy()
        from xeisd.components import default_bc_errors
        sigmas = block['spec'].get('bc_errors', default_bc_errors['cs'])
        sigmas = np.array([sigmas[atom] for atom in atoms])
        cs_meta, cs_columns = [], []
        for scale in [0.25, 0.5, 1.0, 2.0, 4.0]:
            for offset in [0.0, 0.25, 0.5, 1.0]:
                matrix = cs_reference_covariance(sigmas, atoms, scale, offset)
                variants = [('correlated', matrix)]
                if offset:
                    variants.append(('matched_diagonal', np.diag(np.diag(matrix))))
                for kind, kernel in variants:
                    model = likelihood_model(block, kernel)
                    scores = model.score_batch(merged['cs'])[0]
                    cs_meta.append({'scale': scale, 'offset_fraction': offset, 'kind': kind, 'likelihood': 'gaussian'})
                    cs_columns.append(scores)
                    if offset == 0:
                        cs_scores[scale] = scores
            for nu in [3, 5, 10, 30]:
                if block['has_experimental_correlations']:
                    skipped.append(dict(module='cs', likelihood='student-t', nu=nu, scale=scale,
                        reason='Independent Student-t marginals cannot represent the supplied correlated experimental E.'))
                    continue
                model = likelihood_model(block, np.diag((scale * sigmas) ** 2), 'student-t', nu)
                cs_meta.append({'scale': scale, 'offset_fraction': 0.0, 'kind': 'diagonal', 'likelihood': 'student-t', 'nu': nu})
                cs_columns.append(model.score_batch(merged['cs'])[0])
        np.savez_compressed(output / 'cs_grid_scores.npz', scores=np.array(cs_columns), candidate_ids=np.array([c['id'] for c in candidates]))
        write_rows(output / 'cs_grid_models.csv', cs_meta)
        write_rows(output / 'cs_rank_stability.csv', [
            dict(row, spearman_vs_legacy=float(spearmanr(scores, baseline_cs)[0]),
                 top20_overlap=len(set(np.argsort(-scores)[:n_top]) & set(np.argsort(-baseline_cs)[:n_top])),
                 best_candidate=candidates[int(np.argmax(scores))]['id'])
            for row, scores in zip(cs_meta, cs_columns)])
        if baseline_saxs is not None:
            write_rows(output / 'cs_combined_rank_stability.csv', [
                dict(row, spearman_vs_legacy=float(spearmanr(scores + baseline_saxs, baseline)[0]),
                     best_candidate=candidates[int(np.argmax(scores + baseline_saxs))]['id'],
                     saxs_control='frozen legacy SAXS at configured baseline sigma')
                for row, scores in zip(cs_meta, cs_columns)])
        model = likelihood_model(block, np.diag(sigmas ** 2))
        order = np.argsort(-baseline_cs, kind='stable')
        cs_stats = []
        for category, index in [('leading', order[0]), ('middle', order[len(order) // 2]), ('poor', order[-1])]:
            stats = residual_figures(output / f'cs_residual_{category}.png',
                f"{dataset.config['label']}, chemical shifts, {category} candidate",
                np.arange(len(block['values'])), model, merged['cs'][index], 'fixed')
            cs_stats.append(dict(stats, candidate_id=candidates[index]['id'], category=category,
                                 observation_order='experimental residue/nucleus rows; not q'))
        write_json(output / 'cs_residual_statistics.json', cs_stats)

    def retain(scores, description):
        model_index = len(meta)
        meta.append(dict(description, model_index=model_index))
        score_columns.append(scores)
        views = [('saxs', scores, baseline_saxs)] if baseline_saxs is not None else []
        for scale, cs in cs_scores.items():
            views.append((f'saxs_cs_scale_{scale}', scores + cs, baseline))
        if not views:
            views = [('combined', scores, baseline)]
        sizes = np.array([len(c['members']) for c in candidates])
        for view, values, reference in views:
            for size in sorted(set(sizes)):
                chosen = np.flatnonzero(sizes == size)
                count = min(20, len(chosen))
                top = chosen[np.argsort(-values[chosen], kind='stable')[:count]]
                reference_top = set(chosen[np.argsort(-reference[chosen], kind='stable')[:count]])
                spearman = float(spearmanr(values[chosen], reference[chosen])[0]) if len(chosen) > 1 else None
                pearson = float(pearsonr(values[chosen], reference[chosen])[0]) if len(chosen) > 1 else None
                best = chosen[np.argmax(values[chosen])]
                monads = np.flatnonzero(sizes == 1)
                gain = float(values[best] - values[monads].max()) if len(monads) else None
                summaries.append(dict(description, model_index=model_index, view=view,
                    ensemble_size=int(size), best_candidate=candidates[best]['id'],
                    best_score=float(values[best]), gain_vs_best_panel_monad=gain,
                    spearman_vs_legacy=spearman,
                    pearson_vs_legacy=pearson,
                    top20_overlap=len(set(top) & reference_top), top_count=count,
                    comparison_scope='within ensemble size; frozen library'))

    if 'saxs' in dataset.blocks:
        block = dataset.blocks['saxs']
        empirical_sigma = float(np.sqrt(np.trace(block['covariance']) / len(block['values'])))
        anchors = list(historical)
        if baseline_sigma > 0:
            anchors.append(baseline_sigma)
        if block['has_empirical_covariance'] and empirical_sigma > 0:
            anchors.append(empirical_sigma)
        median_error = float(np.median(block['errors']))
        probe_sigmas = np.unique([baseline_sigma, median_error / 2, median_error * 2])
        grid = uncertainty_grid(block['errors'], anchors)
        variants = [('constant', 0.0)]
        if block['has_empirical_covariance']:
            variants += [('diagonal', 0.0)]
            variants += [(kind, rho) for kind in ('correlation', 'correlated') for rho in [0.25, 0.5, 0.75, 1.0]]
        sweeps = {
            (kind, rho): GaussianMagnitudeSweep(block['values'], block['errors'],
                covariance_kernel(1.0, block['covariance'], kind, rho),
                merged['saxs'], amplitude, exp_covariance=block['experimental_covariance'])
            for kind, rho in variants}
        for i, sigma in enumerate(grid):
            for kind, rho in variants:
                kernel = covariance_kernel(sigma, block['covariance'], kind, rho)
                scores = sweeps[(kind, rho)].score(sigma)
                retain(scores, {'likelihood': 'gaussian', 'sigma_bc': float(sigma), 'kind': kind, 'rho': rho, 'amplitude': amplitude})
                if kind in ('constant', 'diagonal'):
                    for nu in [3, 5, 10, 30]:
                        if block['has_experimental_correlations']:
                            skipped.append(dict(module='saxs', likelihood='student-t', nu=nu,
                                sigma_bc=float(sigma), kind=kind,
                                reason='Independent Student-t marginals cannot represent the supplied correlated experimental E.'))
                            continue
                        robust = likelihood_model(block, kernel, 'student-t', nu)
                        retain(robust.score_batch(merged['saxs'], amplitude)[0],
                               {'likelihood': 'student-t', 'nu': nu, 'sigma_bc': float(sigma), 'kind': kind, 'rho': 0.0, 'amplitude': amplitude})
            for gamma_mode, clipping, epsilon, pointwise, label in [
                    ('legacy', False, 1e-10, True, 'legacy_current'),
                    ('legacy', True, 1e-10, True, 'historical_clipped'),
                    ('unit', False, 1e-10, True, 'legacy_unit_gamma'),
                    ('unit', False, 0.0, True, 'legacy_unit_gamma_no_epsilon')]:
                scores = dataset.legacy_scores(candidates, sigma, amplitude, gamma_mode, clipping, epsilon, pointwise, merged=merged)['saxs']
                retain(scores, {'likelihood': label, 'sigma_bc': float(sigma), 'kind': 'constant', 'rho': 0.0, 'amplitude': amplitude})
            if i % 10 == 0:
                print(f"{dataset.config['label']}: uncertainty grid {i + 1}/{len(grid)}", flush=True)
        # Pointwise-off is a separate experimental-error-only control.
        if amplitude == 'ls-aligned':
            retain(dataset.legacy_scores(candidates, baseline_sigma, amplitude, pointwise=False, merged=merged)['saxs'],
                   {'likelihood': 'legacy_pointwise_off', 'sigma_bc': None, 'kind': 'experimental_only', 'rho': 0.0, 'amplitude': amplitude})
        # Refit amplitude under a fixed Gaussian covariance as a separate check.
        if amplitude == 'ls-aligned':
            for sigma in probe_sigmas:
                kind = 'correlated' if block['has_empirical_covariance'] else 'constant'
                model = likelihood_model(block, covariance_kernel(sigma, block['covariance'], kind))
                retain(model.score_batch(merged['saxs'], 'gls')[0],
                       {'likelihood': 'gaussian', 'sigma_bc': sigma, 'kind': kind, 'rho': 1.0, 'amplitude': 'gls'})
        q = block['frame']['index'].astype(float).to_numpy()
        if block['has_empirical_covariance']:
            covariance_figures(output / 'covariance.png', dataset.config['label'], block['covariance'], block['errors'], q,
                               exp_covariance=block['experimental_covariance'])
            artifact = dataset.path(block['spec']['covariance'])
            with np.load(artifact, allow_pickle=False) as source:
                for key in source.files:
                    if key.startswith('alternative_covariance__'):
                        alternative = source[key]
                        for sigma in np.unique([*probe_sigmas, empirical_sigma]):
                            for kind in ['diagonal', 'correlated']:
                                model = likelihood_model(block, covariance_kernel(sigma, alternative, kind))
                                retain(model.score_batch(merged['saxs'], amplitude)[0], {
                                    'likelihood': 'gaussian', 'sigma_bc': sigma,
                                    'kind': kind + '_' + key[len('alternative_covariance__'):],
                                    'rho': 1.0 if kind == 'correlated' else 0.0, 'amplitude': amplitude})
                if {'deviations', 'heldout_indices'}.issubset(source.files):
                    deviations = source['deviations'][source['heldout_indices']]
                    centered = deviations - deviations.mean(axis=1, keepdims=True)
                    rng = np.random.default_rng(seed)
                    residual = centered.reshape(-1, centered.shape[-1])
                    if block['experimental_covariance'] is None:
                        residual = residual + rng.normal(size=residual.shape) * block['errors']
                    else:
                        factor = np.linalg.cholesky(block['experimental_covariance'])
                        residual = residual + rng.normal(size=residual.shape) @ factor.T
                    checks = []
                    for name, kernel in [('full', block['covariance']),
                                         ('matched_diagonal', np.diag(np.diag(block['covariance'])))]:
                        model = likelihood_model(block, kernel, values=np.zeros(len(q)))
                        logp = model.score_batch(-residual)[0]
                        white = solve_triangular(model.factor[0], residual.T, lower=True).T
                        standardized = residual / np.sqrt(np.diag(model.total))
                        checks.append({'model': name, 'parameter_vectors': len(residual),
                            'mean_log_density': float(logp.mean()),
                            'mean_quadratic_per_point': float(np.mean(white ** 2)),
                            'marginal_95pct_coverage': float(np.mean(np.abs(standardized) <= 1.959963984540054)),
                            'interpretation': 'held-out conformer parameter sensitivity plus simulated experimental noise; not independent experimental validation',
                            'noise_seed': seed})
                    write_json(output / 'heldout_predictive_checks.json', checks)
        residual_stats = []
        for sigma in probe_sigmas:
            kind = 'correlated' if block['has_empirical_covariance'] else 'constant'
            model = likelihood_model(block, covariance_kernel(sigma, block['covariance'], kind))
            order = np.argsort(-baseline_saxs, kind='stable')
            for category, index in [('leading', order[0]), ('middle', order[len(order) // 2]), ('poor', order[-1])]:
                stats = residual_figures(output / f'residual_{sigma}_{category}.png',
                    f"{dataset.config['label']}, {category} candidate, σ_bc={sigma:.3g}",
                    q, model, merged['saxs'][index], amplitude)
                residual_stats.append(dict(stats, candidate_id=candidates[index]['id'], sigma_bc=sigma, category=category))
        write_json(output / 'residual_statistics.json', residual_stats)
        write_json(output / 'sweep_numerical_checks.json', [
            {'kind': kind, 'rho': rho, 'cholesky_fallbacks': sweep.fallback_count,
             'check': 'four selected candidates per magnitude; rtol=1e-10, atol=1e-6'}
            for (kind, rho), sweep in sweeps.items()])

    if score_columns:
        np.savez_compressed(output / 'grid_scores.npz', scores=np.array(score_columns), candidate_ids=np.array([c['id'] for c in candidates]))
        write_rows(output / 'grid_models.csv', meta)
        write_rows(output / 'rank_stability.csv', summaries)
        stability_figure(output / 'rank_stability.png', dataset.config['label'], summaries)
    write_json(output / 'candidates.json', candidates)
    dataset.verify_sources()
    write_rows(output / 'skipped_models.csv', skipped)
    write_json(output / 'provenance.json', {'inputs': dataset.sources, 'config': dataset.config,
        'candidate_count': len(candidates), 'model_count': len(meta),
        'baseline_sigma_bc': baseline_sigma, 'noise_seed': seed,
        'noise_classification': 'unresolved; residual mismatch is not an independent noise sample',
        'experimental_covariance': {name: source['experimental_covariance_status']
                                    for name, source in dataset.sources.items()},
        'legacy_experimental_covariance': 'declared diagonal errors; exact historical comparator',
        'selection_scope': 'frozen candidate library; not new ensemble optima'})
    (output / 'REPORT.md').write_text(
        f"# {dataset.config['label']} — covariance sensitivity\n\n"
        f"Compared {len(candidates)} frozen candidates across {len(meta)} SAXS model settings.\n\n"
        "See rank_stability.csv for separate experimental and combined comparisons, "
        "including ensemble improvement relative to the best monad in this panel. "
        "Absolute scores across legacy and marginalized definitions are not comparable.\n\n"
        "Residual histograms, Q–Q plots, serial statistics and Lomb–Scargle power are descriptive. "
        "They do not identify experimental noise from one selected fit. Individual experimental frames "
        "are not inferred by this command. Supplied experimental covariance requires independent calibration; "
        "legacy controls retain declared diagonal errors. Incompatible independent Student-t models "
        "are recorded in skipped_models.csv. A parameter-sensitivity K is not calibrated error probabilities.\n\n"
        "Use broad ranking stability, held-out perturbation checks and physically supported uncertainty "
        "ranges to decide whether to expand. Favorable synergy alone cannot select an uncertainty model.\n")
    return summaries


def stability_figure(path, label, summaries):
    """Show the uncertainty gradient without interpreting raw score magnitude."""
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 6))
    labels = {'constant': 'Constant independent variance', 'diagonal': 'q-dependent independent variance',
              'correlation': 'Constant variance with learned correlations',
              'correlated': 'q-dependent correlated variance'}
    for kind in ['constant', 'diagonal', 'correlation', 'correlated']:
        rows = [r for r in summaries if r.get('likelihood') == 'gaussian'
                and r['kind'] == kind and r['view'] == 'saxs' and r['ensemble_size'] == 1
                and r['amplitude'] != 'gls' and r['rho'] in (0.0, 1.0)]
        if rows:
            rows.sort(key=lambda r: r['sigma_bc'])
            ax.semilogx([r['sigma_bc'] for r in rows], [r['spearman_vs_legacy'] for r in rows], label=labels[kind])
    ax.set(xlabel='RMS marginal back-calculation uncertainty (intensity units)', ylabel='Spearman correlation with legacy rankings')
    ax.legend()
    fig.suptitle(f'{label} — structural ranking sensitivity')
    fig.text(0.03, 0.015, 'Frozen candidate library; covariance and diagonal controls share marginal variances within each family.', fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 0.95))
    fig.savefig(path, dpi=170)
    plt.close(fig)
