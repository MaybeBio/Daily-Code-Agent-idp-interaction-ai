"""Optional covariance scoring, diagnostics and ensemble optimization.

USAGE:
    $ xeisd cov diagnose --config condition.json --output diagnostics
    $ xeisd cov score --config condition.json --output scores
    $ xeisd cov optimize --config condition.json --output optimization
"""
import argparse
from pathlib import Path

from xeisd.libs import libcli


_name = 'cov'
_help = 'Optional covariance diagnostics, scoring and ensemble optimization.'
_prog, _description, _usage = libcli.parse_doc_params(__doc__)
ap = libcli.CustomParser(
    description=_description, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
ap.add_argument('action', choices=('diagnose', 'score', 'optimize'))
ap.add_argument('--config', required=True, type=Path,
                help='Condition/backend JSON with immutable experimental and profile paths.')
ap.add_argument('--output', required=True, type=Path,
                help='New output directory; existing scientific results are never overwritten.')
ap.add_argument('--pool', type=Path, help='CSV containing verified pdb_name identities.')
ap.add_argument('--candidates', type=Path,
                help='Additional saved ensembles as JSON id/members/weights records.')
ap.add_argument('--sigma-bc', type=float,
                help='SAXS discrepancy scale in intensity units. Defaults to the config baseline '
                     'or median experimental error.')
ap.add_argument('--covariance', choices=('constant', 'diagonal', 'correlation', 'correlated'), default='constant')
ap.add_argument('--rho', type=float, default=1.0)
ap.add_argument('--likelihood', choices=('gaussian', 'student-t'), default='gaussian')
ap.add_argument('--nu', type=float, default=5.0)
ap.add_argument('--cs-scale', type=float, default=1.0)
ap.add_argument('--cs-offset', type=float, default=0.0,
                help='Hypothetical nucleus-group offset as a fraction of baseline CS sigma.')
ap.add_argument('--cs-matched-diagonal', action='store_true')
ap.add_argument('--amplitude-mode', choices=('fixed', 'ls-aligned', 'gls'), default='fixed')
ap.add_argument('-fc', '--final-confs', type=int, default=2,
                help='Ensemble size for cov optimize (default: 2; formerly --nconfs).')
ap.add_argument('--nconfs', dest='final_confs', type=int,
                default=argparse.SUPPRESS, help=argparse.SUPPRESS)
ap.add_argument('-eps', '--epochs', type=int, default=1)
ap.add_argument('-nex', '--num-exchange', '--iterations', dest='iterations',
                type=int, default=100, help='Exchange attempts per optimization epoch.')
ap.add_argument('-rs', '--random-seed', type=int, default=0,
                help='Seed for optimization and simulated diagnostic noise (default: 0).')
libcli.add_residual_arguments(ap)


def main(action, config, output, pool=None, candidates=None, sigma_bc=None,
         covariance='constant', rho=1.0, likelihood='gaussian', nu=5.0,
         cs_scale=1.0, cs_offset=0.0, cs_matched_diagonal=False,
         amplitude_mode='fixed', final_confs=2, epochs=1, iterations=100,
         random_seed=0, residual_plots=False, residual_label=None, **kwargs):
    """Run only the requested action; diagnosing never launches a search."""
    from xeisd.components.covariance import write_json
    from xeisd.components.covariance_workflow import (
        CovarianceDataset, optimize_dataset, score_candidates,
        )

    output = Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f'Refusing to overwrite results in {output}')
    dataset = CovarianceDataset(config)
    sigma_bc = dataset.saxs_sigma(sigma_bc)
    expected_amplitude = dataset.config.get('amplitude_mode')
    if expected_amplitude and amplitude_mode != expected_amplitude:
        if not (expected_amplitude == 'ls-aligned' and amplitude_mode == 'gls'):
            raise ValueError('Amplitude treatment does not match the covariance calibration config.')
    selected = dataset.candidates(candidates, pool)
    output.mkdir(parents=True, exist_ok=True)
    write_json(output / 'run_settings.json', {
        'action': action, 'sigma_bc': sigma_bc, 'covariance': covariance,
        'rho': rho, 'likelihood': likelihood, 'nu': nu, 'cs_scale': cs_scale,
        'cs_offset': cs_offset, 'cs_matched_diagonal': cs_matched_diagonal,
        'amplitude': amplitude_mode, 'seed': random_seed,
        'final_confs': final_confs, 'epochs': epochs, 'iterations': iterations,
        'residual_plots': residual_plots, 'residual_label': residual_label,
        })
    try:
        if action == 'diagnose':
            if residual_plots:
                raise ValueError('--residual-plots applies to cov score or optimize; '
                                 'cov diagnose already has its own grid diagnostics.')
            if amplitude_mode == 'gls':
                raise ValueError('Diagnose uses fixed or LS-aligned amplitude; GLS is a separate control.')
            from xeisd.components.covariance_diagnostics import diagnose_dataset
            return diagnose_dataset(dataset, selected, output, amplitude_mode,
                                    dataset.config.get('historical_sigmas', []),
                                    baseline_sigma=sigma_bc, seed=random_seed)
        models = dataset.models(sigma_bc, covariance, rho, likelihood, nu,
                                cs_scale, cs_offset, cs_matched_diagonal)
        if action == 'score':
            return score_candidates(dataset, selected, models, amplitude_mode, output,
                                    residual_plots=residual_plots, residual_label=residual_label)
        if pool:
            names = [candidate['members'][0] for candidate in selected if len(candidate['members']) == 1]
            indices = [dataset.lookup[name] for name in names]
            for block in dataset.blocks.values():
                block['profiles'] = block['profiles'][indices]
            dataset.names = names
            dataset.lookup = {name: i for i, name in enumerate(names)}
        return optimize_dataset(dataset, models, final_confs, epochs, iterations,
                                random_seed, amplitude_mode, output,
                                residual_plots=residual_plots, residual_label=residual_label)
    except Exception as error:
        write_json(output / 'FAILED.json', {'error': str(error), 'usable_for_production': False})
        raise
