"""Input alignment, provenance and shared optional covariance workflows."""
import csv
import json
from decimal import Decimal
from pathlib import Path

import numpy as np
import pandas as pd

from xeisd.components import default_bc_errors
from xeisd.components.covariance import (
    CovarianceLikelihood, covariance_kernel, cs_reference_covariance,
    experimental_covariance, has_offdiagonal,
    sha256_file, write_json,
    )
from xeisd.components.helper import align_cs_predictions
from xeisd.components.parser import Stack
from xeisd.components.scorers import (
    calc_gamma, calc_opt_params, calc_score, fit_saxs_amplitude,
    saxs_profile_score,
    )


def read_experiment(path):
    """Parse immutable custom CSV with independently checked float64 tokens."""
    path = Path(path).resolve()
    lines = path.read_bytes().splitlines(keepends=True)
    decoded = [line.decode('utf-8').rstrip('\r\n') for line in lines]
    reader = csv.DictReader(decoded)
    rows = list(reader)
    if not rows or not {'index', 'value', 'error'}.issubset(reader.fieldnames):
        raise ValueError('Covariance mode requires an index,value,error CSV input.')
    for row in rows:
        for key in ('index', 'value', 'error'):
            # Python's decimal and numpy decimal-string parsers are checked
            # independently; pandas inference never reads scientific tokens.
            token = row[key]
            a = float(token)
            b = float(Decimal(token))
            c = np.fromstring(token, sep=' ', dtype=np.float64)
            if c.size != 1 or a != b or a != c[0] or not np.isfinite(a):
                raise ValueError(f'Experimental token failed parsing check: {token}')
            if key != 'index':
                row[key] = a
    frame = pd.DataFrame(rows)
    provenance = {
        'source': str(path), 'sha256': sha256_file(path),
        'row_rule': 'all source data rows; no experimental output copy',
        'row_count': len(rows), 'first_exact_row': decoded[1],
        'last_exact_row': decoded[-1], 'independent_numeric_check': True,
        }
    return frame, provenance


def write_rows(path, rows):
    """Write calculated tables using Python float round-trip representations."""
    rows = list(rows)
    if not rows:
        Path(path).write_text('')
        return
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with open(path, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, columns)
        writer.writeheader()
        writer.writerows(rows)


class CovarianceDataset:
    """One backend/condition with independently identified observation blocks.

    Config paths resolve relative to the config file. Input profiles use an
    NPZ with ``names``, ``profiles`` and (for SAXS) ``q`` arrays. Archived
    project NPZ key conventions are also accepted without rewriting them.
    """

    def __init__(self, config_path):
        self.config_path = Path(config_path).resolve()
        self.config = json.loads(self.config_path.read_text())
        self.config.setdefault('label', self.config_path.stem)
        self.blocks = {}
        self.sources = {}
        self.names = None
        for module, spec in self.config['experiments'].items():
            if module not in ('saxs', 'cs'):
                raise ValueError(f'Covariance adapter is not implemented for {module}.')
            frame, source = read_experiment(self.path(spec['experiment']))
            self.sources[module] = source
            profile_path = self.path(spec['profiles'])
            if profile_path.suffix.lower() == '.npz':
                with np.load(profile_path, allow_pickle=False) as archive:
                    keys = set(archive.files)
                    names = archive['names' if 'names' in keys else 'pdb_names'].astype(str).tolist()
                    key = 'profiles' if 'profiles' in keys else 'intensity_cm_inv_per_mg_ml'
                    profiles = np.asarray(archive[key], dtype=float)
                    if module == 'saxs':
                        q = archive['q' if 'q' in keys else 'q_A_inv']
            else:
                raw = json.loads(profile_path.read_text())
                names = [name for name in raw if name != 'format']
                if module == 'saxs':
                    names = [name for name in names if isinstance(raw[name], list)]
                    q = np.asarray(raw['format'], dtype=float)
                    profiles = np.asarray([raw[name] for name in names], dtype=float)
                else:
                    profiles = np.array([
                        align_cs_predictions(raw['format']['res'], raw[name], frame,
                                             chain_mode=spec.get('chain_mode', 'first'))
                        for name in names
                        ])
            if module == 'saxs':
                target = frame['index'].to_numpy(dtype=float)
                if (q.ndim != 1 or not q.size or not np.isfinite(q).all()
                        or np.any(np.diff(q) <= 0) or target.min() < q[0] or target.max() > q[-1]):
                    raise ValueError('SAXS interpolation must remain within a finite, increasing source grid.')
                if profiles.shape != (len(names), len(q)) or not np.isfinite(profiles).all():
                    raise ValueError('SAXS profiles must be finite and match the source grid.')
                profiles = np.array([np.interp(target, q, curve) for curve in profiles])
            if len(names) != len(set(names)):
                raise ValueError('Duplicate conformer identities in a profile archive.')
            if self.names is None:
                self.names = names
            if set(self.names) != set(names):
                raise ValueError('Experimental blocks do not cover the same conformer identities.')
            lookup = {name: i for i, name in enumerate(names)}
            profiles = profiles[[lookup[name] for name in self.names]]
            profiles *= spec.get('profile_scale', 1.0)
            if profiles.shape != (len(self.names), len(frame)) or not np.all(np.isfinite(profiles)):
                raise ValueError('Back-calculated profiles are nonfinite or misaligned.')
            covariance = np.eye(len(frame))
            if spec.get('covariance'):
                covariance_path = self.path(spec['covariance'])
                with np.load(covariance_path, allow_pickle=False) as archive:
                    covariance = archive['covariance']
                    if 'experimental_sha256' not in archive or str(archive['experimental_sha256']) != source['sha256']:
                        raise ValueError('Covariance artifact is stale or lacks an experimental source hash.')
                    if 'observation_ids' not in archive:
                        raise ValueError('Covariance artifact requires observation_ids.')
                    expected = self.observation_ids(module, frame)
                    if not np.array_equal(archive['observation_ids'].astype(str), expected):
                        raise ValueError('Covariance artifact observation order differs from input.')
                self.sources[module]['covariance_sha256'] = sha256_file(covariance_path)
                self.sources[module]['covariance_path'] = str(covariance_path)
            exp_covariance = None
            if spec.get('experimental_covariance'):
                exp_path = self.path(spec['experimental_covariance'])
                with np.load(exp_path, allow_pickle=False) as archive:
                    if str(archive.get('covariance_role', '')) != 'experimental':
                        raise ValueError('Experimental covariance artifact must declare covariance_role=experimental.')
                    if str(archive.get('experimental_sha256', '')) != source['sha256']:
                        raise ValueError('Experimental covariance artifact is stale or lacks an experimental source hash.')
                    if not np.array_equal(archive.get('observation_ids', np.array([])).astype(str),
                                          self.observation_ids(module, frame)):
                        raise ValueError('Experimental covariance artifact observation order differs from input.')
                    exp_covariance = experimental_covariance(
                        frame['error'].to_numpy(dtype=float), archive['covariance'])
                self.sources[module]['experimental_covariance_path'] = str(exp_path)
                self.sources[module]['experimental_covariance_sha256'] = sha256_file(exp_path)
            self.sources[module]['experimental_covariance_status'] = (
                spec.get('experimental_covariance_status', 'supplied matrix; calibration provenance requires assessment')
                if exp_covariance is not None else 'unknown correlations; diagonal approximation')
            self.blocks[module] = {
                'frame': frame, 'profiles': profiles, 'covariance': covariance,
                'has_empirical_covariance': bool(spec.get('covariance')),
                'experimental_covariance': exp_covariance,
                'has_experimental_correlations': (exp_covariance is not None and has_offdiagonal(exp_covariance)),
                'values': frame['value'].to_numpy(dtype=float),
                'errors': frame['error'].to_numpy(dtype=float), 'spec': spec,
                }
            self.sources[module]['profiles'] = str(profile_path)
            self.sources[module]['profiles_sha256'] = sha256_file(profile_path)
            self.sources[module]['profile_source_precision'] = spec.get('source_precision', 'see source archive')
        self.lookup = {name: i for i, name in enumerate(self.names)}

    def path(self, value):
        path = Path(value)
        return path if path.is_absolute() else self.config_path.parent / path

    @staticmethod
    def observation_ids(module, frame):
        if module == 'saxs':
            return np.array(frame['index'].astype(str).tolist(), dtype=str)
        return np.array([
            f'{row.resnum}:{row.atomname}:{row.index}'
            for row in frame.itertuples(index=False)
            ], dtype=str)

    def verify_sources(self):
        """Reject input changes before emitting a result that could look current."""
        for source in self.sources.values():
            if sha256_file(source['source']) != source['sha256']:
                raise ValueError('Experimental input changed; dependent results are stale.')
            if sha256_file(source['profiles']) != source['profiles_sha256']:
                raise ValueError('Back-calculated profiles changed during the run.')
            if source.get('covariance_path') and sha256_file(source['covariance_path']) != source['covariance_sha256']:
                raise ValueError('Covariance artifact changed during the run.')
            if source.get('experimental_covariance_path') and sha256_file(source['experimental_covariance_path']) != source['experimental_covariance_sha256']:
                raise ValueError('Experimental covariance artifact changed during the run; dependent results are stale.')

    def saxs_sigma(self, sigma=None):
        """Resolve the discrepancy scale in the units of this SAXS dataset."""
        if 'saxs' not in self.blocks:
            return None
        if sigma is None:
            sigma = self.config.get('baseline_sigma_bc')
        if sigma is None:
            sigma = np.median(self.blocks['saxs']['errors'])
        sigma = float(sigma)
        if not np.isfinite(sigma) or sigma < 0:
            raise ValueError('SAXS discrepancy scale must be finite and nonnegative.')
        return sigma

    def models(self, sigma=None, kind='constant', rho=1.0,
               likelihood='gaussian', nu=5.0, cs_scale=1.0, cs_offset=0.0,
               cs_diagonal=False):
        models = {}
        for module, block in self.blocks.items():
            if module == 'saxs':
                if kind != 'constant' and not block['has_empirical_covariance']:
                    raise ValueError('An empirical covariance artifact is required for this model.')
                kernel = covariance_kernel(self.saxs_sigma(sigma), block['covariance'], kind, rho)
            else:
                sigmas = block['spec'].get('bc_errors', default_bc_errors['cs'])
                atoms = block['frame']['atomname'].to_numpy()
                baseline = np.array([sigmas[atom] for atom in atoms])
                kernel = cs_reference_covariance(baseline, atoms, cs_scale, cs_offset)
                if cs_diagonal:
                    kernel = np.diag(np.diag(kernel))
            models[module] = CovarianceLikelihood(
                block['values'], block['errors'], kernel, likelihood, nu,
                exp_covariance=block['experimental_covariance'],
                )
        return models

    def candidates(self, path=None, pool=None):
        """Load frozen ensemble identities and weights; no implicit renumbering."""
        names = self.names
        if pool:
            with open(pool) as stream:
                names = [row['pdb_name'] for row in csv.DictReader(stream)]
        candidates = [{'id': name, 'members': [name], 'weights': [1.0]} for name in names]
        if path:
            candidates += json.loads(Path(path).read_text())
        seen = set()
        output = []
        for candidate in candidates:
            members = candidate['members']
            weights = np.asarray(candidate.get('weights', [1 / len(members)] * len(members)), float)
            if len(members) != len(set(members)) or len(weights) != len(members):
                raise ValueError('Duplicate or misaligned ensemble members.')
            if np.any(~np.isfinite(weights)) or np.any(weights < 0) or not np.isclose(weights.sum(), 1):
                raise ValueError('Invalid ensemble weights.')
            if any(name not in self.lookup for name in members):
                raise ValueError(f'Candidate contains an unavailable conformer: {members}')
            key = tuple(sorted(zip(members, weights.tolist())))
            if key in seen:
                continue
            seen.add(key)
            candidate = dict(candidate, weights=weights.tolist())
            candidate.setdefault('id', f'ensemble_{len(output)}')
            output.append(candidate)
        return output

    def merged(self, candidates, module):
        block = self.blocks[module]
        return np.array([
            np.asarray(candidate['weights']) @ block['profiles'][
                [self.lookup[name] for name in candidate['members']]
                ] for candidate in candidates
            ])

    def legacy_scores(self, candidates, sigma, amplitude='fixed', gamma_mode='legacy',
                      clipping=False, epsilon=1e-10, pointwise=True, merged=None):
        """Reproduce current legacy equations and isolate historical clipping."""
        output = {}
        for module, block in self.blocks.items():
            profiles = self.merged(candidates, module) if merged is None else merged[module]
            values, errors = block['values'], block['errors']
            gamma = 1.0
            if module == 'saxs':
                if amplitude != 'fixed':
                    scales, _ = fit_saxs_amplitude(profiles, values, errors)
                    profiles = profiles * scales[:, None]
                if gamma_mode == 'legacy':
                    q = block['frame']['index'].astype(float).to_numpy()
                    gamma = calc_gamma(len(q), self.config['nres'], q.max(), q.min(), self.config.get('dmax'))
                bc_sigma = sigma
            else:
                sigmas = block['spec'].get('bc_errors', default_bc_errors['cs'])
                bc_sigma = np.array([sigmas[atom] for atom in block['frame']['atomname']])
            delta = calc_opt_params(profiles, values, errors, bc_sigma) if pointwise else np.zeros_like(profiles)
            terms = np.zeros(len(profiles))
            pairs = [(values - profiles - delta, errors)]
            if pointwise:
                pairs.insert(0, (delta, bc_sigma))
            for residual, sig in pairs:
                variance = np.asarray(sig) ** 2 + epsilon
                logp = -0.5 * np.log(2 * np.pi * variance) - gamma * residual ** 2 / (2 * variance)
                if clipping:
                    logp = np.maximum(logp, np.log(1e-300))
                terms += logp.sum(axis=1)
            output[module] = terms
        return output


def score_candidates(dataset, candidates, models, amplitude='fixed', output=None,
                     residual_plots=False, residual_label=None, residual_settings=None):
    """Score frozen candidates and write full-precision discrepancy arrays."""
    if residual_plots:
        from xeisd.components.saxs_residuals import check_residual_output
        if output is None or 'saxs' not in models:
            raise ValueError('Residual plots require an output directory and SAXS observations.')
        check_residual_output(Path(output) / 'residuals')
    rows = [{'candidate_id': c['id'], 'ensemble_size': len(c['members']),
             'members': json.dumps(c['members']), 'weights': json.dumps(c['weights'])}
            for c in candidates]
    arrays = {}
    for module, model in models.items():
        profiles = dataset.merged(candidates, module)
        treatment = amplitude if module == 'saxs' else 'fixed'
        scores, active, scales = model.score_batch(profiles, treatment)
        residual = model.values - active
        arrays[f'{module}_active'] = active
        arrays[f'{module}_residual'] = residual
        arrays[f'{module}_total_covariance'] = model.total
        arrays[f'{module}_experimental_covariance'] = model.experimental
        arrays[f'{module}_back_calculation_covariance'] = model.kernel
        if model.likelihood == 'gaussian':
            arrays[f'{module}_delta'] = (model.kernel @ model.solve(residual.T)).T
            posterior = model.kernel - model.kernel @ model.solve(model.kernel)
            arrays[f'{module}_delta_sigma'] = np.sqrt(np.maximum(np.diag(posterior), 0))
        for i, row in enumerate(rows):
            row[f'{module}_score'] = float(scores[i])
            row[f'{module}_scale'] = float(scales[i])
            row[f'{module}_rmse'] = float(np.sqrt(np.mean(residual[i] ** 2)))
    for row in rows:
        row['total_score'] = sum(row[f'{module}_score'] for module in models)
    if output:
        output = Path(output)
        output.mkdir(parents=True, exist_ok=True)
        dataset.verify_sources()
        write_rows(output / 'scores.csv', rows)
        np.savez_compressed(output / 'discrepancies.npz', candidate_ids=np.array([c['id'] for c in candidates]), **arrays)
        write_json(output / 'provenance.json', {'inputs': dataset.sources, 'config': dataset.config,
                   'covariance_frozen': True, 'discrepancy_policy': 'marginalized once',
                   'student_t_posterior': 'not defined by this marginal model'})
    if residual_plots:
        from xeisd.components.saxs_residuals import ResidualReports
        block = dataset.blocks['saxs']
        report = ResidualReports(
            Path(output) / 'residuals', block['frame']['index'].to_numpy(float),
            block['values'], block['errors'], dataset.sources['saxs']['source'],
            residual_label or dataset.config.get('label'),
            dict(residual_settings or {}, backend=dataset.config.get('backend'),
                 condition=dataset.config.get('label'), search_objective='sum of module scores'),
            )
        merged = dataset.merged(candidates, 'saxs')
        for index, candidate in enumerate(candidates):
            report.add(candidate['id'], merged[index], None, rows[index]['saxs_score'],
                       candidate['weights'], candidate['members'],
                       objective=rows[index]['total_score'], model=models['saxs'],
                       amplitude=amplitude, pointwise='marginalized', group='candidates')
        report.finish()
        dataset.verify_sources()
    return rows


def optimize_dataset(dataset, models, size, epochs, iterations, seed, amplitude, output,
                     residual_plots=False, residual_label=None):
    """Use the existing exchange optimizer with opt-in covariance adapters."""
    if residual_plots:
        from xeisd.components.saxs_residuals import check_residual_output
        if 'saxs' not in models:
            raise ValueError('Residual plots require SAXS observations.')
        check_residual_output(Path(output) / 'residuals')
    from xeisd.components.optimizer import XEISD
    exp_data, bc_data = {}, {}
    for module, block in dataset.blocks.items():
        frame = block['frame'].copy()
        if module == 'saxs':
            frame['index'] = frame['index'].astype(float)
        sigma = (block['spec'].get('bc_errors', default_bc_errors['cs']) if module == 'cs'
                 else float(np.sqrt(np.mean(np.diag(models[module].kernel)))))
        exp_data[module] = Stack(module, frame)
        bc_data[module] = Stack(module, pd.DataFrame(block['profiles']), sigma)
        bc_data[module].covariance_model = models[module]
    engine = XEISD(exp_data, bc_data, dataset.config['nres'], len(dataset.names),
                   saxs_dmax=dataset.config.get('dmax'), saxs_amplitude_mode=amplitude)
    if not 0 < size < len(dataset.names) or epochs < 1 or iterations < 1:
        raise ValueError('Invalid optimization size, epochs or iterations.')
    rows, candidates = [], []
    for epoch in range(epochs):
        result = engine.optimize((epoch, seed + epoch), size, iters=iterations)
        rows.append(dict(zip(result[0], result[1])))
        candidates.append({'id': f'epoch_{epoch}',
                           'members': [dataset.names[i] for i in result[2]],
                           'weights': [1 / size] * size})
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    write_rows(output / 'optimization.csv', rows)
    write_json(output / 'ensembles.json', candidates)
    return score_candidates(dataset, candidates, models, amplitude, output,
                            residual_plots=residual_plots, residual_label=residual_label,
                            residual_settings={'attempted_exchanges': iterations,
                                               'optimization_mode': 'max', 'random_seed': seed})
