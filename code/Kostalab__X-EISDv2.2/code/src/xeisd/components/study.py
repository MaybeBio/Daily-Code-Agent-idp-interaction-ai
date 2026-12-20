"""Run and summarize an ensemble-size study with the native X-EISD scorer."""
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from natsort import os_sorted
from scipy.spatial.distance import pdist

from xeisd.components import eisd_modules, parse_mode_exp
from xeisd.components.covariance import sha256_file, write_json
from xeisd.components.parser import parse_data


def _run(command, directory, commands):
    """Capture the invocation and the child process output."""
    command = [str(argument) for argument in command]
    directory.mkdir(parents=True, exist_ok=False)
    with commands.open('a') as journal:
        journal.write(json.dumps({'directory': str(directory), 'argv': command}) + '\n')
    with (directory / 'command.log').open('w') as log:
        status = subprocess.run(command, cwd=directory, stdout=log,
                                stderr=subprocess.STDOUT).returncode
    if status:
        raise RuntimeError(f'Command exited with status {status}. See {directory / "command.log"}.')


def _stage_inputs(source, destination, backend, names):
    """Copy experiments verbatim and align precomputed predictions by PDB name."""
    destination.mkdir()
    inputs = {}
    observed, calculated = set(), set()
    for path in sorted(source.iterdir()):
        module = path.suffix[1:]
        if module not in eisd_modules:
            continue
        target = destination / path.name
        if path.name.startswith('exp_'):
            if module in observed:
                raise ValueError(f'Multiple experimental files for {module} in {source}.')
            observed.add(module)
            shutil.copyfile(path, target)
            if sha256_file(path) != sha256_file(target):
                raise ValueError(f'Experimental input changed while copying {path}.')
            lines = target.read_bytes().splitlines()
            inputs[path.name] = {
                'source': str(path), 'sha256': sha256_file(target),
                'row_rule': 'all source lines copied verbatim',
                'line_count': len(lines),
                'first_exact_line': lines[0].decode(),
                'last_exact_line': lines[-1].decode(),
                }
        elif path.name.startswith('bc_') and not (
                module == 'saxs' and backend in ('crysol', 'pepsi')
                ):
            if module in calculated:
                raise ValueError(f'Multiple back-calculation files for {module} in {source}.')
            calculated.add(module)
            raw = json.loads(path.read_text())
            missing = set(names).difference(raw)
            if missing:
                raise ValueError(f'{path} lacks {len(missing)} PDB-named predictions, e.g. {min(missing)}.')
            aligned = {'format': raw['format']} if 'format' in raw else {}
            aligned.update((name, raw[name]) for name in names)
            with target.open('x') as handle:
                json.dump(aligned, handle, allow_nan=False)
            inputs[path.name] = {'source': str(path), 'sha256': sha256_file(path),
                                 'aligned_sha256': sha256_file(target)}
    if not observed:
        raise ValueError(f'No experimental inputs found in {source}.')
    if 'saxs' in observed and backend == 'precomputed' and 'saxs' not in calculated:
        raise ValueError(f'{source} needs a precomputed SAXS file or a live SAXS backend.')
    return inputs


def _result(directory, size, expected_rows, weighted):
    """Validate one native result and select the highest-scoring final ensemble."""
    scores = pd.read_csv(directory / 'results.csv', float_precision='round_trip')
    members = pd.read_csv(directory / 'indices.csv', header=None).to_numpy(dtype=int)
    if len(scores) != expected_rows or members.shape != (expected_rows, size):
        raise ValueError(f'Unexpected result dimensions in {directory}.')
    columns = [name for name in scores if name.endswith('_score')
               and not name.endswith('_rw_score') and name != 'rw_total_score']
    if not columns:
        raise ValueError(f'No component scores in {directory}.')
    if weighted and size > 1:
        columns = [name.replace('_score', '_rw_score') for name in columns]
        if not set(columns).issubset(scores):
            raise ValueError('Weighted ranking needs weighted scores for every observable.')
    objective = scores[columns].to_numpy(dtype=float)
    if not np.isfinite(objective).all():
        raise ValueError(f'Nonfinite score in {directory}.')
    totals = objective.sum(axis=1)
    best = int(np.argmax(totals))
    weight_columns = [f'w_{i + 1}' for i in range(size)]
    weights = (scores.loc[best, weight_columns].to_numpy(dtype=float)
               if weighted and size > 1 else np.full(size, 1 / size))
    if not np.isfinite(weights).all() or np.any(weights < 0) or not np.isclose(weights.sum(), 1):
        raise ValueError(f'Invalid weights in {directory}.')
    return (dict(zip((col.replace('_rw_score', '_score') for col in columns), objective[best])),
            float(totals[best]), int(scores.loc[best, 'index']), members[best], weights)


def _ca_dimensions(path):
    """Calculate equal-weight Cα Rg and maximum distance for the first model."""
    atoms = {}
    with path.open() as stream:
        for line in stream:
            if line.startswith('ENDMDL'):
                break
            if (line.startswith('ATOM  ') and line[12:16].strip() == 'CA'
                    and line[16] in (' ', 'A')):
                atoms.setdefault(line[21:27], [float(line[i:i + 8])
                                               for i in (30, 38, 46)])
    if not atoms:
        raise ValueError(f'{path} has no standard Cα atoms.')
    coords = np.asarray(list(atoms.values()))
    distances = pdist(coords)
    return {
        'ca_count': len(coords),
        'pdb_ca_rg_A': float(np.sqrt(np.mean(np.sum((coords - coords.mean(axis=0)) ** 2, axis=1)))),
        'pdb_ca_dmax_A': float(distances.max()) if distances.size else 0.0,
        }


def _guinier(q, intensity, window, errors=None):
    """Fit ln I versus q² in the explicitly supplied low-q interval."""
    q, intensity = np.asarray(q), np.asarray(intensity)
    keep = (q >= window[0]) & (q <= window[1])
    q, intensity = q[keep], intensity[keep]
    if len(q) < 3 or np.any(intensity <= 0) or np.unique(q).size < 3:
        raise ValueError('Guinier fitting needs at least three distinct q values and positive intensities.')
    weight = intensity / np.asarray(errors)[keep] if errors is not None else None
    if weight is not None and (not np.isfinite(weight).all() or np.any(weight <= 0)):
        raise ValueError('Weighted Guinier fitting needs finite positive errors.')
    slope, intercept = np.polyfit(q ** 2, np.log(intensity), 1, w=weight)
    if slope >= 0:
        raise ValueError('The selected Guinier interval has a nonnegative slope.')
    rg = float(np.sqrt(-3 * slope))
    return {'rg_A': rg, 'i0': float(np.exp(intercept)), 'q_min_Ainv': float(q.min()),
            'q_max_Ainv': float(q.max()), 'max_qRg': float(q.max() * rg), 'points': len(q),
            'method': 'error-weighted Guinier' if errors is not None else 'unweighted Guinier'}


def _plot(protein, branch, summary, output):
    """Write one score figure per set of experimental and scoring conditions."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
    axes.plot(summary['ensemble_size'], summary['total_score'], marker='o')
    axes.set(xticks=summary['ensemble_size'], xlabel='Number of conformers in ensemble',
             ylabel='Total X-EISD score')
    fig.suptitle(f'{protein} — ensemble size and agreement with experiment')
    axes.set_title(f'{branch} · Highest score among evaluated final ensembles', fontsize=10)
    fig.savefig(output, dpi=200)
    plt.close(fig)


def _args(options, reserved):
    """Prevent native options from overriding paths and sizes owned by the study."""
    if not isinstance(options, list) or any(not isinstance(arg, str) for arg in options):
        raise ValueError('Supply additional command arguments as a list of strings.')
    overlap = {arg.split('=', 1)[0] for arg in options} & set(reserved)
    if overlap:
        raise ValueError(f'Set these options in the study configuration: {", ".join(sorted(overlap))}.')
    return options


def _search_settings(base_command, options, search_options):
    """Keep the monad reference and search on the same scoring settings."""
    from xeisd.clis.optimize_args import ap

    command = [str(arg) for arg in base_command[4:]] + ['-fc', '1', '-eps', '1']
    baseline = vars(ap.parse_args(command + options))
    search = ap.parse_args(command + options + search_options)
    search_fields = {'mode', 'mc_beta', 'residual_plots', 'residual_label'}
    changed = {
        key for key, value in vars(search).items()
        if value != baseline[key] and key not in search_fields
        and not key.startswith('reweight')
        }
    if changed:
        raise ValueError(f'Put scoring controls in score_args: {", ".join(sorted(changed))}.')
    return search


def run_study(config, output=None):
    """Execute independent back-calculator and ensemble-search branches."""
    config = Path(config).resolve()
    spec = json.loads(config.read_text())
    base = config.parent
    output = (Path(output).resolve() if output else (base / spec['output']).resolve())
    sizes = sorted(set(spec.get('ensemble_sizes', [1, 2, 3, 4, 5, 6, 12, 24])))
    if not sizes or sizes[0] != 1 or any(type(size) is not int for size in sizes):
        raise ValueError('Ensemble sizes must be positive integers and include 1.')
    branches = spec['branches']
    branch_names = [branch['name'] for branch in branches]
    if (not branch_names or len(set(branch_names)) != len(branch_names)
            or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', n) for n in branch_names)):
        raise ValueError('Use distinct branch names with letters, digits, underscores or hyphens.')
    output.mkdir(parents=True, exist_ok=False)
    commands = output / 'commands.jsonl'
    (output / 'study.json').write_bytes(config.read_bytes())
    generator = spec.get('generator')
    if generator:
        mode = generator['command']
        if mode not in ('build', 'ldrs'):
            raise ValueError('Use build for a full IDP or ldrs for a folded template.')
        pool = output / 'pool'
        executable = generator.get('executable', 'idpconfgen')
        if '/' in executable:
            executable = str((base / executable).resolve())
        input_flags = {'sequence': '-seq', 'database': '-db'}
        if mode == 'ldrs':
            input_flags['folded_structure'] = '-fld'
        if generator.get('csss'):
            input_flags['csss'] = '-csss'
        command = [executable, mode, '-nc', generator['count'], '-of', pool]
        generator_inputs = {}
        for key, flag in input_flags.items():
            source = (base / generator[key]).resolve()
            command.extend([flag, source])
            generator_inputs[key] = {'source': str(source), 'sha256': sha256_file(source)}
        write_json(output / 'generator_inputs.json', generator_inputs)
        extra = _args(generator.get('args', []), (
            '-seq', '--input_seq', '-db', '--database', '-fld', '--folded-structure',
            '-nc', '--nconfs', '-of', '--output-folder', '-csss', '--custom-sampling',
            ))
        _run(command + extra, output / 'generate', commands)
        expected_pool = generator['count']
    else:
        pool = (base / spec['pool']).resolve()
        expected_pool = spec.get('expected_pool_count')
    pdbs = os_sorted(pool.glob('*.pdb'))
    names = [path.name for path in pdbs]
    if not names or (expected_pool is not None and len(names) != expected_pool):
        raise ValueError(f'Found {len(names)} final PDBs in {pool}. Expected {expected_pool}.')
    if any(size > 1 and size >= len(names) for size in sizes):
        raise ValueError('Each searched ensemble size must be smaller than the candidate pool.')
    pd.DataFrame([{'pdb_name': path.name, 'sha256': sha256_file(path)}
                  for path in pdbs]).to_csv(output / 'pool.csv', index=False)
    search = spec['search']
    epochs, exchanges, seed, ncores = (search[key] for key in ('epochs', 'exchanges', 'seed', 'ncores'))
    if min(epochs, exchanges, ncores) < 1:
        raise ValueError('Epochs, exchanges and core count must be positive.')
    experimental_sources = []
    for branch in branches:
        name = branch['name']
        output_branch = output / name
        output_branch.mkdir()
        data = output_branch / 'data'
        backend = branch.get('saxs_backend', 'precomputed')
        if backend not in ('crysol', 'pepsi', 'precomputed'):
            raise ValueError(f'Unknown SAXS backend {backend!r}.')
        inputs = _stage_inputs((base / branch['data']).resolve(), data, backend, names)
        write_json(output_branch / 'input_provenance.json', inputs)
        for filename, record in inputs.items():
            if filename.startswith('exp_'):
                experimental_sources.append((Path(record['source']), record['sha256']))
                experimental_sources.append((data / filename, record['sha256']))
        managed = (
            '-pdbs', '--pdb-files', '-df', '--data-files', '-n', '--ncores',
            '-rs', '--random-seed', '-nc', '--nconfs', '-fc', '--final-confs',
            '-of', '--output-folder', '-eps', '--epochs', '-nex', '--num-exchange',
            '--saxs-backend', '--monads-only', '--save-saxs-profiles',
            )
        options = _args(branch.get('score_args', []), managed)
        search_options = _args(branch.get('search_args', []), managed)
        ranking = branch.get('rank_by', 'search')
        if ranking not in ('search', 'uniform', 'weighted'):
            raise ValueError('Rank by search, uniform, or weighted.')
        base_command = [sys.executable, '-m', 'xeisd', 'optimize', '-pdbs', pool,
                        '-df', data, '-n', ncores, '-rs', seed]
        if backend in ('crysol', 'pepsi'):
            base_command.extend(['--saxs-backend', backend])
        settings = _search_settings(base_command, options, search_options)
        weighted = ranking == 'weighted' or (ranking == 'search' and settings.reweight_driven_swaps)
        summary_rows, geometry = [], []
        profiles = None
        window = branch.get('guinier_window_Ainv')
        if window is not None:
            experimental = next(data.glob('exp_*.saxs'), None)
            if experimental is None or len(window) != 2 or not 0 <= window[0] < window[1]:
                raise ValueError('Guinier fitting needs experimental SAXS and an increasing q interval.')
            parsed, _ = parse_data({'saxs': experimental}, parse_mode_exp)
            observed = parsed['saxs'].data
            write_json(output_branch / 'experimental_guinier.json',
                       _guinier(observed['index'].to_numpy(), observed['value'].to_numpy(),
                                window, observed['error'].to_numpy()))
        for size in sizes:
            directory = output_branch / f'es{size}'
            task = base_command + ['-fc', size, '-of', directory] + options
            if size == 1:
                task.extend(['-eps', 1, '--monads-only'])
                if backend in ('crysol', 'pepsi') and any(data.glob('exp_*.saxs')):
                    task.extend(['--save-saxs-profiles', data / 'bc_workflow.saxs'])
            else:
                task.extend(['-eps', epochs, '-nex', exchanges, *search_options])
            _run(task, directory, commands)
            component, total, epoch, indices, weights = _result(
                directory, size, len(names) if size == 1 else epochs, weighted)
            if min(indices) < 0 or max(indices) >= len(pdbs) or len(set(indices)) != size:
                raise ValueError(f'Invalid member indices in {directory}.')
            if size == 1:
                baseline = total
                saxs_file = next(data.glob('bc_*.saxs'), None)
                profiles = json.loads(saxs_file.read_text()) if saxs_file is not None else None
            row = dict(ensemble_size=size, total_score=total, ensemble_complementarity=total - baseline,
                       epoch=epoch, ranking='weighted' if weighted else 'native', **component)
            for position, (index, weight) in enumerate(zip(indices, weights), start=1):
                geometry.append(dict(ensemble_size=size, position=position, pdb_name=names[index],
                                     weight=float(weight), **_ca_dimensions(pdbs[index])))
            if profiles is not None:
                q = np.asarray(profiles['format'], dtype=float)
                intensity = weights @ np.asarray([profiles[names[index]] for index in indices])
                pd.DataFrame({'q_Ainv': q, 'calculated_intensity': intensity}).to_csv(
                    directory / 'winning_profile.csv', index=False)
                if window is not None:
                    fit = _guinier(q, intensity, window)
                    row['calculated_guinier_rg_A'] = fit['rg_A']
                    write_json(directory / 'guinier.json', fit)
            summary_rows.append(row)
            summary = pd.DataFrame(summary_rows)
            summary.to_csv(output_branch / 'ensemble_sizes.csv', index=False)
            pd.DataFrame(geometry).to_csv(output_branch / 'winning_members.csv', index=False)
        _plot(spec['protein'], branch.get('label', name.replace('_', ' ')), summary,
              output_branch / 'total_score_vs_ensemble_size.png')
    for source, expected in experimental_sources:
        actual = sha256_file(source) if source.is_file() else None
        if actual != expected:
            write_json(output / 'STALE.json', {
                'source': str(source), 'expected_sha256': expected, 'current_sha256': actual,
                'usable_for_production': False,
                })
            raise ValueError(f'Experimental input changed during the study: {source}')
    (output / 'COMPLETE').touch()
