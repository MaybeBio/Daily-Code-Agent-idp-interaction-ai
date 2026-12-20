"""
Main interface for optimization module of X-EISD.

Please note that if you provide a path to PDB structures AND
back-calculated files, X-EISD will attempt to parse the back-calculated
files first and if they're not in the right format, we will back-calculate
the information for you using SPyCi-PDB.

For `--data-files`, please name all your experimental files
ending with the extension(s) corresponding to the experiment
of interest and starting with `exp_`.
    
    For example:
    exp_*.saxs, exp_*.cs, exp_*.fret, exp_*.jc,
    exp_*.noe, exp_*.pre, exp_*.rdc, exp_*.rh
    
For back-calculated files (if they're already in the correct format),
please start them with the `bc_` prefix, ending with the same file
extensions as seen above.
The internal formatting can be .JSON however.
    
    For example:
    bc_*.saxs, bc_*.cs, bc_*.fret, etc.

USAGE:
    $ xeisd optimize \
        [--data-files] \
        [--pdb-structures] \
        [--nconfs] \
        [--nres] \
        [--custom-error] \
        [--epochs] \
        [--random-seed] \
        [--mode] \
        [--num-exchange] \
        [--mc-beta] \
        [--output-folder] \
        [--ncores]

OUTPUT:

Please provide an output directory for the 3 .CSV files to be saved.
The three files will include final optimized results, indicies, and
best J-coupling scores.
"""
import argparse

from xeisd import Path
from xeisd.components import (
    DEFAULT_SAMPLED_SIMPLEX_COUNT, add_optimization_mode,
    )
from xeisd.libs import libcli


TMPDIR = '__tmpoptimize__'

_name = 'optimize'
_help = 'Optimize conformational ensembles against experimental data.'

_prog, _des, _usage = libcli.parse_doc_params(__doc__)

ap = libcli.CustomParser(
    prog=_prog,
    description=libcli.detailed.format(_des),
    usage=_usage,
    formatter_class=argparse.RawDescriptionHelpFormatter,
    )

libcli.add_argument_data_files(ap)
ap.add_argument(
    '--pre-ratios',
    help=(
        'Switch to interpret PRE data as intensity ratios. '
        'The default interpretation is distances. '
        'If you want to use ratios instead, please add this flag. '
        ),
    action="store_true",
    )
libcli.add_argument_pdb_files(ap)
libcli.add_argument_number_conformers(ap)
libcli.add_argument_number_residues(ap)
libcli.add_argument_custom_bc_error(ap)
libcli.add_argument_epochs(ap)
add_optimization_mode(ap)

ap.add_argument(
    '--monads-only', action='store_true',
    help='Score every single candidate under the optimizer settings without exchanges.',
    )
ap.add_argument(
    '--save-saxs-profiles', type=Path,
    help='Save newly calculated SAXS curves in the standard precomputed format.',
    )

ap.add_argument(
    '-nex',
    '--num-exchange',
    help=(
        'Number of conformer exchange attempts. '
        'Defaults to 100.'
        ),
    default=100,
    type=int,
    )

ap.add_argument(
    '-mct',
    '--mc-beta',
    help=(
        'Temperature parameter for Metropolis Monte Carlo optimization mode. '
        'Defaults to 0.1.'
        ),
    default=0.1,
    type=float,
    )

ap.add_argument(
    '-fc',
    '--final-confs',
    help=(
        'Final number of conformers after scoring and reweighting. '
        'Must be smaller than ensemble pool size (nconfs).'
        ),
    required=True,
    type=int,
    )

ap.add_argument(
    '--saxs-scale-factor',
    help=(
        'Scale factor applied to back-calculated SAXS intensities after '
        'interpolation onto the experimental q-grid. Defaults to 1.0.'
        ),
    default=1.0,
    type=float,
    )

ap.add_argument(
    '--saxs-amplitude-mode',
    help=(
        "SAXS amplitude treatment: 'fixed' preserves native X-EISD; "
        "'ls-aligned' fits one nonnegative amplitude after each ensemble "
        'profile is merged. Defaults to fixed.'
        ),
    choices=('fixed', 'ls-aligned'),
    default='fixed',
    )

ap.add_argument(
    '--saxs-pointwise-correction',
    help=(
        "Pointwise SAXS nuisance correction: 'on' "
        "applies the native X-EISD delta(q); 'off' evaluates only the "
        'experimental-error likelihood. Defaults to on.'
        ),
    choices=('on', 'off'),
    default='on',
    )

ap.add_argument(
    '--rg',
    help=(
        'Radius of gyration used for optional SAXS qRg filtering. '
        'Only used together with --saxs-qrg-max.'
        ),
    default=None,
    type=float,
    )

ap.add_argument(
    '--saxs-qrg-max',
    help=(
        'Optional qRg cutoff for SAXS. Experimental q-points with q * Rg '
        'greater than this value are removed before interpolation/scoring.'
        ),
    default=None,
    type=float,
    )

libcli.add_argument_output_folder(ap)
libcli.add_residual_arguments(ap)
libcli.add_argument_ncores(ap)
libcli.add_argument_random_seed(ap)
libcli.add_argument_cs_ph(ap)
libcli.add_argument_cs_chain_mode(ap)

# CRYSOL back-calculator parameters
libcli.add_argument_crysol_lm(ap)
libcli.add_argument_crysol_ns(ap)
libcli.add_argument_crysol_smax(ap)
libcli.add_argument_crysol_shell(ap)
libcli.add_argument_crysol_dns(ap)
libcli.add_argument_crysol_dro(ap)
libcli.add_argument_crysol_fb(ap)
libcli.add_argument_saxs_backend(ap)
libcli.add_argument_pepsi_dro_percent(ap)
libcli.add_argument_pepsi_bulk_sld(ap)
libcli.add_argument_pepsi_ncoeff(ap)
libcli.add_argument_pepsi_esmodel(ap)
libcli.add_argument_saxs_qmax(ap)
libcli.add_argument_saxs_dmax(ap)

ap.add_argument(
    '--tmpdir',
    help=(
        'Temporary directory to store data during calculation '
        'if needed.'
        ),
    type=Path,
    default=TMPDIR,
    )

ap.add_argument(
    '--reweight',
    help=(
        'Test one conformer at a time at each anchor weight '
        '(defaults to 0.33,0.67), sharing the remaining weight among other members. '
        'Report the best active SAXS and/or CS likelihood. Use '
        '--reweight-driven-swaps to apply this scan before swap acceptance. '
        'Adds reweighted RMSE, score, fit diagnostics, effective size, '
        'and w_1..w_N columns to results.csv. '
        'Defaults to False (original X-EISDv2.1 behavior preserved).'
        ),
    action='store_true',
    default=False,
    )

ap.add_argument(
    '--reweight-combinatorial',
    help=(
        'Enable combinatorial inter-swap conformer reweighting. '
        'Each ensemble position is assigned one anchor from '
        '--reweight-values, then the full vector is normalized to sum '
        'to 1 before SAXS and/or CS scoring. By itself this only changes the '
        'reported reweight scan; --reweight-driven-swaps also changes the '
        'swap objective.'
        ),
    action='store_true',
    default=False,
    )

ap.add_argument(
    '--reweight-simplex',
    help=(
        'Enable a positive discrete simplex reweight scan. Each final weight '
        'is selected directly from --reweight-values, and only vectors that '
        'already sum to 1 are scored. Values are not normalized after '
        'selection, and zero-weight conformers are never generated. Defaults '
        'to the grid 0.1,0.2,...,1.0.'
        ),
    action='store_true',
    default=False,
    )

ap.add_argument(
    '--reweight-simplex-sampled',
    help=(
        'Enable a scalable sampled positive simplex scan. Values supplied by '
        '--reweight-values are multipliers of the uniform weight 1/fc. Only '
        'direct final vectors that sum to 1 are eligible; no normalization or '
        'zero weights are used. A deterministic candidate sample is generated '
        'from --random-seed. Defaults to relative multipliers '
        '0.5,1.0,1.5,2.0,2.5,3.0.'
        ),
    action='store_true',
    default=False,
    )

ap.add_argument(
    '--reweight-values',
    help=(
        'Comma-separated anchor values for reweight scans. '
        'For --reweight, defaults to 0.33,0.67. '
        'For --reweight-combinatorial, defaults to 0.33,0.67,1.0. '
        'For --reweight-simplex, defaults to 0.1,0.2,...,1.0. '
        'For --reweight-simplex-sampled, values are relative to 1/fc and '
        'default to 0.5,1.0,1.5,2.0,2.5,3.0.'
        ),
    default=None,
    type=str,
    )

ap.add_argument(
    '--reweight-simplex-samples',
    help=(
        'Complete sampled-simplex candidate budget per fixed ensemble, '
        'including the uniform baseline. Defaults to 126.'
        ),
    default=DEFAULT_SAMPLED_SIMPLEX_COUNT,
    type=int,
    )

ap.add_argument(
    '--reweight-max-combos',
    help=(
        'Maximum number of combinatorial or simplex candidates per scan. '
        'Requests that exceed this count fail fast before optimization. '
        'Defaults to 5000.'
        ),
    default=5000,
    type=int,
    )

ap.add_argument(
    '--reweight-driven-swaps',
    help=(
        'Use the best reweighted SAXS and/or CS score to drive swap acceptance during '
        'optimize. Requires one reweight candidate mode and uses the mode '
        'selected by that flag. '
        'This is substantially more expensive than post-hoc reweighting.'
        ),
    action='store_true',
    default=False,
    )


def main(**kwargs):
    """Load the scientific implementation after argparse handles help."""
    from xeisd.clis.cli_optimize import main as run
    return run(**kwargs)
