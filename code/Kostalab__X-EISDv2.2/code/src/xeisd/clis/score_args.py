r"""
Main interface for scoring module of X-EISD.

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
    $ xeisd score \
        [--data-files] \
        [--pdb-structures] \
        [--nconfs] \
        [--nres] \
        [--custom-error] \
        [--output] \
        [--ncores]

OUTPUT:

"""
import argparse

from xeisd import Path
from xeisd.components import eisd_modules
from xeisd.libs import libcli


TMPDIR = '__tmpscore__'

_name = 'score'
_help = 'Score conformational ensembles against experimental data.'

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
libcli.add_argument_output(ap)
libcli.add_residual_arguments(ap)
libcli.add_argument_ncores(ap)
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
libcli.add_argument_saxs_backend(ap, allow_both=True)
libcli.add_argument_pepsi_dro_percent(ap)
libcli.add_argument_pepsi_bulk_sld(ap)
libcli.add_argument_pepsi_ncoeff(ap)
libcli.add_argument_pepsi_esmodel(ap)
libcli.add_argument_saxs_qmax(ap)
libcli.add_argument_saxs_dmax(ap)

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

ap.add_argument(
    '--plot',
    help=(
        'Generate a SAXS overlay plot showing experimental data, '
        'all back-calculated conformer profiles, and the average '
        'ensemble. Saves both PNG (300 dpi) and PDF next to the '
        'output file.'
        ),
    action='store_true',
    default=False,
    )

ap.add_argument(
    '--plot-saxs-ls-extremes',
    help=(
        'For --saxs-backend both with a grid search, plot the lowest and '
        'highest amplitude-fitted SAXS chi-square for each backend. '
        'Also plot the profiles and residuals used by the selected X-EISD scorer.'
        ),
    action='store_true',
    default=False,
    )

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
    '--modules',
    help=(
        'Optional list of modules to score. Defaults to all experimental '
        'modules found. Per-conformer modes support SAXS alone or SAXS plus '
        'chemical shifts.'
        ),
    nargs='+',
    choices=eisd_modules,
    default=None,
    )

ap.add_argument(
    '--grid-search-1', dest='per_conformer', action='store_true',
    help='Score every single conformer (formerly --per-conformer).',
    )
ap.add_argument(
    '--grid-search-1-output', dest='per_conformer_output',
    default='per_conformer_scores.csv', metavar='CSV',
    help='Single-conformer CSV path (default: per_conformer_scores.csv).',
    )
ap.add_argument(
    '--grid-search-2', dest='per_conformer_pairs', action='store_true',
    help='Score every unordered pair at equal weights (formerly --per-conformer-pairs).',
    )
ap.add_argument(
    '--grid-search-2-output', dest='per_conformer_pairs_output',
    default='per_conformer_pairs.csv.gz', metavar='CSV_OR_GZ',
    help='Pair CSV or CSV.GZ path (default: per_conformer_pairs.csv.gz).',
    )
ap.add_argument(
    '--grid-search-2-top-n', dest='per_conformer_pairs_top_n', type=int, default=100, metavar='N',
    help='Rows per pair ranking summary (default: 100).',
    )

# Keep old grid spellings for existing job scripts without duplicating help.
for old_option, destination, options in (
        ('--per-conformer', 'per_conformer', dict(action='store_true')),
        ('--per-conformer-output', 'per_conformer_output', {}),
        ('--per-conformer-pairs', 'per_conformer_pairs', dict(action='store_true')),
        ('--per-conformer-pairs-output', 'per_conformer_pairs_output', {}),
        ('--per-conformer-pairs-top-n', 'per_conformer_pairs_top_n', dict(type=int)),
        ):
    ap.add_argument(old_option, dest=destination, help=argparse.SUPPRESS,
                    default=argparse.SUPPRESS, **options)

ap.add_argument('--reweight', action='store_true',
                help='Scan simple SAXS and/or CS weights for the scored ensemble.')
ap.add_argument('--reweight-values', help='Simple anchor weights, comma-separated (default 0.33,0.67).')


def main(**kwargs):
    """Load the scientific implementation after argparse handles help."""
    from xeisd.clis.cli_score import main as run
    return run(**kwargs)
