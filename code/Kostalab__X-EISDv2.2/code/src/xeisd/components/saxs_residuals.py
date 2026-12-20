"""Optional final-ensemble SAXS residual diagnostics, independent of search.

Use the original observation order and the exact scoring profile. Neither
experimental errors nor residuals are rescaled to obtain a normal histogram.
"""
import csv
import hashlib
import json
import re
import shutil
from decimal import Decimal
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import norm, probplot, t

from xeisd.components.scorers import calc_gamma, saxs_profile_score


def score_with_indices(engine, module, ens_size, pre_ratios=False, indices=None):
    """Retain score's actual random selection without another random draw."""
    if indices is None:
        indices = np.random.choice(engine.candidate_indices, ens_size, replace=False)
    result = engine.calc_scores(module, ens_size, pre_ratios, indices)
    return result + (np.asarray(indices, dtype=int),)


def _write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def check_residual_output(output):
    """Reject existing diagnostics before any companion results are written."""
    output = Path(output)
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise FileExistsError(f'Refusing to overwrite residual reports in {output}')


def experimental_provenance(source, q, values, errors):
    """Verify selected numeric values against immutable, exact source lines.

    This writes metadata only, never a replacement experimental input. Source
    lines and their original numeric spelling remain available in the manifest.
    """
    source = Path(source).resolve()
    payload = source.read_bytes()
    lines = payload.decode('utf-8-sig').splitlines()
    reader = csv.reader(lines)
    header = next(reader)
    columns = [item.strip() for item in header]
    from xeisd.components.parser import is_saxs_beamline_header
    beamline = is_saxs_beamline_header(lines[0].split())
    positions = [0, 1, 2] if beamline else [columns.index(key) for key in ('index', 'value', 'error')]
    records = []
    for line in lines[1:]:
        if not line.strip():
            continue
        fields = line.split() if beamline else next(csv.reader([line]))
        tokens = [fields[position].strip() for position in positions]
        numeric = tuple(float(Decimal(token)) for token in tokens)
        if numeric != tuple(float(token) for token in tokens):
            raise ValueError('Experimental residual source failed numeric parsing.')
        records.append((numeric, line))
    selected, start = [], 0
    for observed in zip(q, values, errors):
        for position in range(start, len(records)):
            numeric, line = records[position]
            if numeric == tuple(observed):
                selected.append(line)
                start = position + 1
                break
        else:
            raise ValueError(
                'Residual observations differ from the experimental source '
                'or its order.'
                )
    return {
        'source': str(source), 'sha256': hashlib.sha256(payload).hexdigest(),
        'row_rule': 'exact observations passed to scoring, in source order; '
                    'only explicitly requested upstream filters apply',
        'row_count': len(selected), 'first_exact_row': selected[0],
        'last_exact_row': selected[-1], 'selected_exact_rows': selected,
        'source_header': lines[0], 'independent_numeric_check': True,
        }


def residual_arrays(q, values, errors, merged, sigma_bc, gamma=1.0,
                    amplitude='fixed', pointwise='on', model=None,
                    posterior_sigma=None):
    """Reproduce the selected scorer and expose distinct residual meanings."""
    q, values, errors, merged = [np.asarray(x, dtype=float) for x in
                                  (q, values, errors, merged)]
    if (q.ndim != 1 or q.size == 0
            or any(x.shape != q.shape for x in (values, errors, merged))
            or not all(np.all(np.isfinite(x)) for x in (q, values, errors, merged))
            or np.any(errors <= 0) or np.any(np.diff(q) <= 0)):
        raise ValueError(
            'Residual diagnostics require finite, ordered q and positive '
            'experimental errors.'
            )
    arrays = {'q': q, 'experimental_intensity': values,
              'experimental_sigma': errors, 'merged_profile': merged}
    if model is None:
        result = saxs_profile_score(merged, values, errors, sigma_bc,
                                   gamma, amplitude, pointwise)
        score, active, scale, delta = result[1], result[2], result[4], result[6]
        bc_variance = np.broadcast_to(np.asarray(sigma_bc, float) ** 2, q.shape)
        if pointwise == 'off':
            bc_variance = np.zeros_like(errors)
            delta = None
        total_variance = errors ** 2 + bc_variance
        metadata = {'likelihood': 'legacy-profile-joint' if pointwise == 'on'
                    else 'legacy-experimental-only', 'gamma': float(gamma),
                    'likelihood_variance_offset': 1e-10,
                    'standardization_uses': 'declared uncertainties without '
                                            'gamma or numerical offset',
                    'sigma_bc': np.asarray(sigma_bc).tolist()}
        if pointwise == 'on':
            # The native optimum does not use epsilon, whereas each native
            # Gaussian penalty uses sigma**2 + 1e-10. Expose both explicitly.
            arrays['z_after_likelihood'] = (
                (values - active - delta) / np.sqrt(errors ** 2 + 1e-10)
                )
            arrays['z_delta_prior_likelihood'] = delta / np.sqrt(bc_variance + 1e-10)
    else:
        if not np.array_equal(model.values, values) or not np.array_equal(model.exp_sigma, errors):
            raise ValueError('Covariance model and residual observations differ.')
        scores, profiles, scales = model.score_batch(merged, amplitude)
        score, active, scale = scores[0], profiles[0], scales[0]
        delta = None
        total_variance = np.diag(model.total)
        arrays['total_covariance'] = model.total
        arrays['experimental_covariance'] = model.experimental
        arrays['back_calculation_covariance'] = model.kernel
        metadata = {'likelihood': model.likelihood, 'gamma': 1.0,
                    'likelihood_variance_offset': 0.0,
                    'standardization_uses': 'frozen marginal covariance',
                    'experimental_covariance': 'model E; marginal errors preserved',
                    'after_correction_is_conditional': True}
        if model.likelihood == 'gaussian':
            delta = model.kernel @ model.solve(values - active)
            arrays['z_whitened'] = solve_triangular(
                model.factor[0], values - active, lower=True)
            if posterior_sigma is None:
                posterior = model.kernel - model.kernel @ model.solve(model.kernel)
                posterior_sigma = np.sqrt(np.maximum(np.diag(posterior), 0))
            arrays['delta_sigma'] = posterior_sigma
        else:
            metadata['student_t_df'] = float(model.nu)
    residual = values - active
    arrays.update(active_profile=active, residual=residual,
                  total_sigma=np.sqrt(total_variance),
                  z_exp=residual / errors,
                  z_total=residual / np.sqrt(total_variance))
    if delta is not None:
        arrays.update(delta=delta, corrected_profile=active + delta,
                      z_after=(residual - delta) / errors)
    metadata.update(score=float(score), amplitude_mode=amplitude,
                    amplitude=float(scale), pointwise_correction=pointwise,
                    q_count=int(q.size), q_min=float(q[0]), q_max=float(q[-1]),
                    amplitude_at_zero=bool(scale == 0),
                    fitted_residuals_are_not_independent_noise_samples=True)
    return arrays, metadata


def residual_statistics(values):
    """Descriptive statistics; do not invent iid normality-test p-values."""
    values = np.asarray(values, float)
    centered = values - values.mean()
    denominator = centered @ centered
    lag_count = min(40, len(values) - 1)
    lags = np.arange(lag_count + 1)
    acf = np.array([float(centered[:len(values)-lag] @ centered[lag:] / denominator)
                    for lag in lags]) if denominator > 0 else np.zeros(len(lags))
    return {
        'count': len(values), 'mean': float(values.mean()),
        'std_population': float(values.std()),
        'rms': float(np.sqrt(np.mean(values ** 2))),
        'fraction_abs_gt_2': float(np.mean(np.abs(values) > 2)),
        'fraction_abs_gt_3': float(np.mean(np.abs(values) > 3)),
        'max_abs': float(np.max(np.abs(values))),
        'constant_series': bool(denominator == 0),
        'sign_changes': int(np.sum(np.sign(values[:-1]) * np.sign(values[1:]) < 0)),
        'acf_lags': lags.tolist(), 'acf': acf.tolist(),
        'acf_lag_unit': 'observation steps, not constant q spacing',
        }


def _reference_lines(ax):
    ax.axhline(0, color='0.25', lw=0.8)
    for bound in (-2, -1, 1, 2):
        ax.axhline(bound, color='0.65', lw=0.65, ls='--' if abs(bound) == 2 else ':')


def plot_residual_report(directory, arrays, metadata, label):
    """Write q-sequence, distribution and dependence figures for one state."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    q = arrays['q']
    fig, axes = plt.subplots(4, 1, figsize=(10, 10), sharex=True,
                             gridspec_kw={'height_ratios': [2, 1, 1, 1]})
    axes[0].errorbar(q, arrays['experimental_intensity'], arrays['experimental_sigma'],
                     fmt='.', color='0.35', ms=2, alpha=0.5, label='Experiment ± experimental σ')
    axes[0].plot(q, arrays['active_profile'], color='#c44e52', label='Final ensemble prediction')
    if 'corrected_profile' in arrays:
        axes[0].plot(q, arrays['corrected_profile'], color='#8172b2', ls='--', label='Prediction + fitted δ(q)')
    axes[0].set_yscale('symlog', linthresh=float(np.median(arrays['experimental_sigma'])))
    axes[0].set_ylabel('Intensity (input units)')
    axes[0].legend(fontsize=8)
    for ax, key, ylabel in zip(axes[1:3], ('z_exp', 'z_total'),
                               ('Residual /\nexperimental σ', 'Residual /\ntotal marginal σ')):
        ax.plot(q, arrays[key], '.', color='#3569b0', ms=3)
        _reference_lines(ax)
        ax.set_ylabel(ylabel)
    if 'z_after' in arrays:
        axes[3].plot(q, arrays['z_after'], '.', color='#8172b2', ms=3,
            label='After fitted δ(q): shrunk, not an independent noise test')
        _reference_lines(axes[3])
        axes[3].set_ylabel('Corrected residual /\nexperimental σ')
    else:
        correction_label = (
            'Student-t model: separate δ(q) posterior not defined'
            if metadata['likelihood'] == 'student-t'
            else 'δ(q) correction disabled'
            )
        axes[3].plot(q, arrays['residual'], '.', color='#3569b0', ms=3,
                     label=correction_label)
        axes[3].axhline(0, color='0.25', lw=0.8)
        axes[3].set_ylabel('Residual (input units)')
    axes[3].legend(fontsize=8)
    axes[3].set_xlabel(r'$q$ ($\mathrm{\AA}^{-1}$)')
    axes[3].set_xlim(q[0], q[-1] if len(q) > 1 else q[0] + 1e-6)
    likelihood_label = {'legacy-profile-joint': 'Gaussian discrepancy correction',
                        'legacy-experimental-only': 'experimental-error Gaussian',
                        'gaussian': 'Gaussian covariance',
                        'student-t': 'Student-t'}.get(metadata['likelihood'], metadata['likelihood'])
    fig.suptitle(f'{label}: SAXS ensemble agreement and residuals\n'
                 f"{metadata['candidate_id']}; {metadata['q_count']} measured q points; "
                 f"{metadata['amplitude_mode']} amplitude "
                 f"(α={metadata['amplitude']:.4g}); {likelihood_label}", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    for extension in ('png', 'pdf'):
        fig.savefig(directory / f'q_residuals.{extension}', dpi=220)
    plt.close(fig)

    series = [('z_exp', 'Experimental-error\nstandardized residual'),
              ('z_total', 'Total-error\nstandardized residual')]
    if 'z_whitened' in arrays:
        series.append(('z_whitened', 'Covariance-whitened\ncoordinates'))
    fig, axes = plt.subplots(len(series), 4, figsize=(15, 3.2 * len(series)), squeeze=False)
    for row, (key, name) in enumerate(series):
        z = arrays[key]
        x = np.arange(1, len(z) + 1) if key == 'z_whitened' else q
        ax = axes[row, 0]
        ax.plot(x, z, '.', ms=3, color='#3569b0')
        _reference_lines(ax)
        ax.set_xlabel('Transformed coordinate index' if key == 'z_whitened'
                      else r'$q$ ($\mathrm{\AA}^{-1}$)')
        ax.set_ylabel(name)
        ax = axes[row, 1]
        ax.hist(z, bins=min(40, max(3, int(np.sqrt(len(z))))), density=True,
                color='#3569b0', alpha=0.6)
        grid = np.linspace(min(-4, z.min()), max(4, z.max()), 300)
        ax.plot(grid, norm.pdf(grid), color='0.2', label='N(0,1) reference')
        if metadata['likelihood'] == 'student-t' and key == 'z_total':
            nu = metadata['student_t_df']
            ax.plot(grid, t.pdf(grid, nu, scale=np.sqrt((nu - 2) / nu)),
                    color='#c44e52', label='Variance-matched Student-t')
        ax.set_xlabel('Standardized residual')
        ax.set_ylabel('Density')
        ax.legend(fontsize=7)
        theoretical, ordered = probplot(z, dist='norm', fit=False)
        axes[row, 2].plot(theoretical, ordered, '.', color='#3569b0', ms=3)
        axes[row, 2].plot([-3, 3], [-3, 3], color='0.3', lw=0.8)
        axes[row, 2].set_xlabel('N(0,1) theoretical quantile')
        axes[row, 2].set_ylabel('Observed quantile (no rescaling)')
        stats = residual_statistics(z)
        axes[row, 3].stem(stats['acf_lags'], stats['acf'], basefmt=' ')
        axes[row, 3].set_xlabel('Lag (observation steps)')
        axes[row, 3].set_ylabel('Centered autocorrelation')
        for ax, title in zip(axes[row], ('Sequence', 'Distribution', 'Normal Q–Q', 'Dependence')):
            ax.set_title(title, fontsize=9)
    fig.suptitle(f'{label}: SAXS residual distribution and dependence\n'
                 'Descriptive fitted-residual checks; normal references do not establish independent noise', fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for extension in ('png', 'pdf'):
        fig.savefig(directory / f'distributions.{extension}', dpi=220)
    plt.close(fig)
    if 'delta' in arrays:
        fig, ax = plt.subplots(figsize=(10, 3.5))
        ax.plot(q, arrays['delta'], color='#8172b2', label='Fitted discrepancy δ(q)')
        if 'delta_sigma' in arrays:
            ax.fill_between(q, arrays['delta'] - arrays['delta_sigma'],
                            arrays['delta'] + arrays['delta_sigma'], alpha=0.2,
                            color='#8172b2', label='Posterior marginal ±1σ')
        ax.axhline(0, color='0.4', lw=0.7)
        ax.set_xlabel(r'$q$ ($\mathrm{\AA}^{-1}$)')
        ax.set_ylabel('Discrepancy (input intensity units)')
        ax.set_title(f'{label}: fitted SAXS discrepancy\n'
                     'Conditional correction for this ensemble; does not independently validate the noise model', fontsize=10)
        ax.legend(fontsize=8)
        fig.tight_layout()
        for extension in ('png', 'pdf'):
            fig.savefig(directory / f'discrepancy.{extension}', dpi=220)
        plt.close(fig)


class ResidualReports:
    """Stream one final-state report at a time and select an actual best state."""

    def __init__(self, output, q, values, errors, source, label=None, settings=None):
        self.output = Path(output)
        check_residual_output(self.output)
        self.q, self.values, self.errors = [np.asarray(x, float) for x in (q, values, errors)]
        self.provenance = experimental_provenance(source, self.q, self.values, self.errors)
        self.label = label or Path(source).stem
        self.settings = settings or {}
        self.rows = []
        self.posterior_sigmas = {}
        self.output.mkdir(parents=True, exist_ok=True)
        _write_json(self.output / 'provenance.json', {
            'experiment': self.provenance, 'settings': self.settings,
            'label': self.label, 'trajectory_averaged': False,
            'uncertainties_rescaled': False,
            'implementation': {
                name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                for name in ('saxs_residuals.py', 'scorers.py', 'covariance.py')},
            })

    def add(self, candidate_id, merged, sigma_bc, expected_score,
            weights, members, objective=None, group='default', state=None, **kwargs):
        """Validate against the scored state before plotting or saving arrays."""
        weights = np.asarray(weights, float)
        if (len(weights) != len(members) or np.any(weights < 0)
                or not np.all(np.isfinite(weights))
                or not np.isclose(weights.sum(), 1, rtol=0, atol=1e-12)):
            raise ValueError('Residual ensemble weights are invalid.')
        model = kwargs.get('model')
        if model is not None and model.likelihood == 'gaussian':
            if model not in self.posterior_sigmas:
                posterior = model.kernel - model.kernel @ model.solve(model.kernel)
                self.posterior_sigmas[model] = np.sqrt(np.maximum(np.diag(posterior), 0))
            kwargs['posterior_sigma'] = self.posterior_sigmas[model]
        arrays, metadata = residual_arrays(self.q, self.values, self.errors,
                                           merged, sigma_bc, **kwargs)
        if not np.isfinite(expected_score) or not np.isclose(
                metadata['score'], expected_score, rtol=1e-10, atol=1e-8):
            raise ValueError('Residual profile does not reproduce the saved SAXS score.')
        position = len(self.rows)
        directory = self.output / f'candidate_{position:06d}'
        directory.mkdir()
        metadata.update(candidate_id=str(candidate_id), members=list(map(str, members)),
                        weights=weights.tolist(), expected_score=float(expected_score),
                        group=group, state=state or {}, **self.settings)
        metadata['diagnostics'] = {key: residual_statistics(value) for key, value in
                                   arrays.items() if key in ('z_exp', 'z_total', 'z_after', 'z_whitened')}
        np.savez_compressed(directory / 'residuals.npz', **arrays)
        _write_json(directory / 'summary.json', metadata)
        plot_residual_report(directory, arrays, metadata, self.label)
        objective = expected_score if objective is None else float(objective)
        if not np.isfinite(objective):
            raise ValueError('Residual summary objective must be finite.')
        self.rows.append({'candidate_id': str(candidate_id), 'group': group,
                          'directory': directory.name, 'saxs_score': float(expected_score),
                          'selection_objective': float(objective)})

    def finish(self):
        """Keep epoch reports separate; summarize the best actual objective."""
        current = hashlib.sha256(Path(self.provenance['source']).read_bytes()).hexdigest()
        if current != self.provenance['sha256']:
            _write_json(self.output / 'STALE.json', {
                'usable_for_production': False,
                'reason': 'Experimental input changed during residual reporting.',
                'expected_sha256': self.provenance['sha256'], 'current_sha256': current,
                })
            raise ValueError('Experimental input changed during residual reporting; reports are stale.')
        best = {}
        for row in self.rows:
            group = row['group']
            if group not in best or row['selection_objective'] > best[group]['selection_objective']:
                best[group] = dict(row)
        for position, (group, row) in enumerate(best.items()):
            stem = re.sub(r'[^A-Za-z0-9_-]', '_', group)
            row['figures'] = {}
            for figure in ('q_residuals', 'distributions', 'discrepancy'):
                for extension in ('png', 'pdf'):
                    source = self.output / row['directory'] / f'{figure}.{extension}'
                    if source.exists():
                        name = f'best_{position:02d}_{stem}_{figure}.{extension}'
                        shutil.copyfile(source, self.output / name)
                        row['figures'][f'{figure}_{extension}'] = name
        _write_json(self.output / 'index.json', {'reports': self.rows})
        _write_json(self.output / 'best_summary.json', {
            'best_by_group': best, 'selection': 'maximum actual scoring/search objective; first tie',
            'trajectory_averaged': False, 'epochs_averaged': False,
            'convergence': 'Final state after requested attempts; a local optimum is not guaranteed.',
            'interpretation': 'Trends can reflect model bias or correlation; tails can reflect '
                              'outliers; spread can reflect uncertainty calibration or fitting. '
                              'These plots do not establish Gaussian independent noise.',
            })


def legacy_reports(output, exp_data, back_data, source, nres, dmax=None,
                   label=None, settings=None):
    """Build reporting context from the exact aligned SAXS input stacks."""
    frame = exp_data['saxs'].data
    report = ResidualReports(output, frame['index'].to_numpy(float),
                             frame['value'].to_numpy(float), frame['error'].to_numpy(float),
                             source, label, settings)
    gamma = calc_gamma(len(frame), nres, report.q.max(), report.q.min(), dmax)
    return report, gamma


def add_legacy_candidate(report, gamma, back_data, indices, expected_score,
                         candidate_id, weights=None, names=None, **kwargs):
    """Reconstruct one ensemble using its ordered members and saved weights."""
    indices = np.asarray(indices, int)
    if weights is None:
        weights = np.full(len(indices), 1 / len(indices))
        merged = back_data['saxs'].data.to_numpy(float)[indices].mean(axis=0)
    else:
        weights = np.asarray(weights, float)
        merged = weights @ back_data['saxs'].data.to_numpy(float)[indices]
    members = [names[index] if names is not None and index < len(names)
               else f'TES_{index}' for index in indices]
    report.add(candidate_id, merged, back_data['saxs'].sigma, expected_score,
               weights, members, gamma=gamma, **kwargs)


def optimization_reports(output, exp_data, back_data, source, nres, results,
                         indices, iterations, mode, amplitude, pointwise,
                         dmax=None, names=None, label=None, reweight=False,
                         reweight_driven=False, settings=None):
    """Report final epochs, retaining uniform and optional reweighted states."""
    weighted_score = 'rw_total_score' if 'rw_total_score' in results else 'saxs_rw_score'
    settings = dict(settings or {}, attempted_exchanges=int(iterations),
                    optimization_mode=mode,
                    search_objective=weighted_score if reweight_driven
                    else 'sum of optimized experimental module scores')
    report, gamma = legacy_reports(output, exp_data, back_data, source, nres,
                                   dmax, label, settings)
    for position, (_, row) in enumerate(results.iterrows()):
        members = indices.iloc[position].to_numpy(dtype=int)
        objective = (float(row[weighted_score]) if reweight_driven else
                     sum(float(row[f'{module}_score']) for module in exp_data))
        options = dict(amplitude=amplitude, pointwise=pointwise, names=names,
                       objective=objective, state={'epoch': int(row['index']),
                       'accepted_exchanges': int(row['accepts'])})
        add_legacy_candidate(report, gamma, back_data, members, row['saxs_score'],
                              f"epoch_{int(row['index'])}_uniform", group='epochs_uniform',
                              **options)
        if reweight:
            weights = row[[f'w_{i+1}' for i in range(len(members))]].to_numpy(float)
            add_legacy_candidate(report, gamma, back_data, members, row['saxs_rw_score'],
                                  f"epoch_{int(row['index'])}_reweighted", weights=weights,
                                  group='epochs_reweighted', **options)
    report.finish()
    return report
