"""
Operations shared by client interfaces.

Inspired fromIDPConformerGenerator:
https://github.com/julie-forman-kay-lab/IDPConformerGenerator/blob/3aef6b085ec09eeebc5812639a5eb6832c0215cd/src/idpconfgen/libs/libcli.py
"""
import argparse
import sys
from os import cpu_count

from xeisd import __version__
from xeisd.libs.libparse import values_to_dict


detailed = "detailed instructions:\n\n{}"


def load_args(ap):
    """Load argparse commands."""
    return ap.parse_args()


def get_cli_command():
    """Return the full command-line invocation as a single string."""
    return ' '.join(sys.argv)


def maincli(ap, main):
    """CLI entry point."""
    cmd = load_args(ap)
    main(**vars(cmd))


class FolderOrTar(argparse.Action):
    """Check if input is a folder, files, or tarball."""

    def __call__(self, parser, namespace, values, option_string=None):
        """Check the extension of input."""
        if values[0].endswith('.tar'):
            setattr(namespace, self.dest, values[0])
        else:
            setattr(namespace, self.dest, values)


class ArgsToTuple(argparse.Action):
    """Convert list of arguments in tuple."""

    def __call__(self, parser, namespace, values, option_string=None):
        """Call the function."""
        setattr(namespace, self.dest, tuple(values))


class ParamsToDict(argparse.Action):
    """
    Convert command-line parameters in an argument to a dictionary.
    
    Adapted from https://github.com/joaomcteixeira/taurenmd
    
    Example
    -------
    Where ``-x`` is an optional argument of the command-line client
    interface.
        >>> par1=1 par2='my name' par3=[1,2,3]
        >>> {'par1': 1, 'par2': 'my name', 'par3': [1, 2, 3]}
    """

    def __call__(self, parser, namespace, values, option_string=None):
        """Execute."""
        param_dict = values_to_dict(values)

        namespace.plotvars = param_dict
        setattr(namespace, self.dest, True)


class CustomParser(argparse.ArgumentParser):
    """Custom parser class."""

    def error(self, message):
        """Present error message."""
        self.print_help()
        sys.stderr.write(f'\nerror: {message}\n')
        sys.exit(2)


def parse_doc_params(docstring):
    """
    Parse client docstrings.
    
    Separates PROG, DESCRIPTION and USAGE from client main docstring.
    
    Parameters
    ----------
    docstring : str
        The module docstring.
    
    Returns
    -------
    tuple
        (prog, description, usage)
    """
    doclines = docstring.lstrip().split('\n')
    prog = doclines[0]
    description = '\n'.join(doclines[2:doclines.index('USAGE:')])
    usage = '\n' + '\n'.join(doclines[doclines.index('USAGE:') + 1:])

    return prog, description, usage


def add_subparser(parser, module):
    """
    Add a subcommand to a parser.
    
    Parameters
    ----------
    parser : `argparse.add_suparsers object <https://docs.python.org/3/library/argparse.html#argparse.ArgumentParser.add_subparsers>`_
        The parser to add the subcommand to.
    module
        A python module containing the characteristics of a taurenmd
        client interface. Client interface modules require the following
        attributes: ``__doc__`` which feeds the `description argument <https://docs.python.org/3/library/argparse.html#description>`_
        of `add_parser <https://docs.python.org/3/library/argparse.html#other-utilities>`_,
        ``_help`` which feeds `help <https://docs.python.org/3/library/argparse.html#help>`_,
        ``ap`` which is an `ArgumentParser <https://docs.python.org/3/library/argparse.html#argparse.ArgumentParser>`_,
        and a ``main`` function, which executes the main logic of the interface.
    """  # noqa: E501
    new_ap = parser.add_parser(
        module._name,
        usage=module._usage,
        # prog=module._prog,
        description=module._prog + '\n\n' + module.ap.description,
        help=module._help,
        parents=[module.ap],
        add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        )
    new_ap.set_defaults(func=module.main)


def add_version(parser):
    """
    Add version ``-v`` option to parser.
    
    Displays a message informing the current version.
    Also accessible via ``--version``.
    
    Parameters
    ----------
    parser : `argparse.ArgumentParser <https://docs.python.org/3/library/argparse.html#argparse.ArgumentParser>`_
        The argument parser to add the version argument.
    """  # noqa: E501
    parser.add_argument(
        '-v',
        '--version',
        action='version',
        # the _BANNER contains information on the version number
        version=__version__,
        )


def add_argument_data_files(parser):
    """
    Add experimental files entry to argument parser.
    
    Parameters
    ----------
    parser : `argparse.ArgumentParser` object
    """
    parser.add_argument(
        '-df',
        '--data-files',
        help=(
            'Path to the folder containing experimental '
            'and back-calculated data.'
            ),
        type=str,
        required=True,
        default=None,
        )


def add_argument_epochs(parser):
    """
    Add number of epochs to argument parser.
    
    Parameters
    ----------
    parser : `argparse.ArgumentParser` object
    """
    parser.add_argument(
        '-eps',
        '--epochs',
        help=(
            'Number of times to run main optimization,'
            ' recommended at least the size of your'
            ' ensemble.'
            ),
        type=int,
        required=True,
        )


def add_argument_pdb_files(parser):
    """
    Add PDBs Files entry to argument parser.

    Parameters
    ----------
    parser : `argparse.ArgumentParser` object
    """
    parser.add_argument(
        '-pdbs',
        '--pdb-files',
        help=(
            'Paths to PDB files in the disk. '
            'Accepts a TAR file.'
            ),
        nargs='+',
        action=FolderOrTar,
        )


def add_argument_ncores(parser):
    """Add argument for number of cores to use."""
    ncpus = max(cpu_count() - 1, 1)
    parser.add_argument(
        '-n',
        '--ncores',
        help=(
            'Number of cores to use. If `-n` uses all available '
            'cores except one. To select the exact number of cores '
            'use -n #, where # is the desired number.'
            ),
        type=int,
        default=1,
        const=ncpus,
        nargs='?',
        )


def add_argument_random_seed(parser):
    """Add argument to select a random seed number."""
    parser.add_argument(
        '-rs',
        '--random-seed',
        help=(
            'Define a random seed number for reproducibility. '
            'Defaults to 0.'
            ),
        default=0,
        type=int,
        )


def add_argument_output(parser):
    """Add argument for general output string."""
    parser.add_argument(
        '-o',
        '--output',
        help=(
            'Output back-calculated information into'
            ' a .JSON readabale file.'
            'Formatting may vary across modules.'
            'Defaults to `output.json`.'
            ),
        type=str,
        default='output.json',
        )


def add_argument_output_folder(parser):
    """Add argument for general output string."""
    parser.add_argument(
        '-of',
        '--output-folder',
        help=(
            "The folder where to save the output. "
            "NOTE: if new files have the same name of old files in the "
            "folder, new files will replace old files."
            ),
        type=str,
        default=None,
        )


def add_argument_custom_bc_error(parser):
    """Add argument for custom back-calculator error file."""
    parser.add_argument(
        '-ce',
        '--custom-error',
        help=(
            'Path to file for custom back-calculator errors. '
            'First column should be module name, second column should be '
            'error of interest. Do not add whitespace other than to '
            'separate columns.'
            ),
        type=str,
        default=None
        )


def add_argument_number_conformers(parser):
    """Add argument for number of conformers in ensemble."""
    parser.add_argument(
        '-nc',
        '--nconfs',
        help=(
            'Number of conformers in ensemble. '
            'Auto-determined from PDB files if -pdbs is given.'
            ),
        type=int,
        default=None,
        )


def add_argument_crysol_lm(parser):
    """Add argument for CRYSOL number of harmonics."""
    parser.add_argument(
        '--lm',
        help=(
            'Number of spherical harmonics for CRYSOL. '
            'Higher values increase accuracy but cost more time. '
            'Defaults to 20.'
            ),
        type=int,
        default=20,
        )


def add_argument_crysol_ns(parser):
    """Add argument for CRYSOL number of data points."""
    parser.add_argument(
        '--ns',
        help=(
            'Number of data points for the SAXS back-calculator output. '
            'If not set, automatically matches the number of experimental '
            'SAXS q-points (with a small margin). Falls back to 101 when '
            'no experimental SAXS data is found.'
            ),
        type=int,
        default=None,
        )


def add_argument_crysol_smax(parser):
    """Add argument for CRYSOL maximum scattering angle."""
    parser.add_argument(
        '--smax',
        help=(
            'Maximum scattering angle (in 1/Angstrom) for the SAXS '
            'back-calculator. If not set, automatically derived from the '
            'experimental SAXS q-range (max q * 1.05). Falls back to 0.5 '
            'when no experimental SAXS data is found.'
            ),
        type=float,
        default=None,
        )


def add_argument_crysol_shell(parser):
    """Add argument for CRYSOL shell type."""
    parser.add_argument(
        '--shell',
        help=(
            "Shell kind for CRYSOL: 'directional' or 'water'. "
            "Defaults to 'water'."
            ),
        type=str,
        choices=['directional', 'water'],
        default='water',
        )


def add_argument_crysol_dns(parser):
    """Add argument for CRYSOL solvent density."""
    parser.add_argument(
        '--dns',
        help=(
            'Solvent density for CRYSOL in e/A^3. '
            'Defaults to 0.334.'
            ),
        type=float,
        default=0.334,
        )


def add_argument_crysol_dro(parser):
    """Add argument for CRYSOL hydration shell contrast."""
    parser.add_argument(
        '--dro',
        help=(
            'Contrast of the hydration shell for CRYSOL in e/A^3. '
            'Defaults to 0.03.'
            ),
        type=float,
        default=0.03,
        )


def add_argument_crysol_fb(parser):
    """Add argument for CRYSOL fibonacci grid order."""
    parser.add_argument(
        '--fb',
        help=(
            'Order of the fibonacci grid for CRYSOL directional shell. '
            'Defaults to 17.'
            ),
        type=int,
        default=17,
        )


def add_argument_cs_ph(parser):
    """Add the pH used for UCBShift chemical-shift prediction."""
    parser.add_argument(
        '--cs-ph',
        help=(
            'pH used when UCBShift back-calculates chemical shifts. '
            'Defaults to 5.'
            ),
        type=int,
        default=5,
        )


def add_argument_cs_chain_mode(parser):
    """Add chemical-shift handling for repeated chain residue numbers."""
    parser.add_argument(
        '--cs-chain-mode',
        help=(
            "How equivalent-chain chemical shifts are aligned: 'first' "
            "keeps the legacy first matching residue; 'mean-equivalent' "
            'averages all matching chain copies. Defaults to first.'
            ),
        type=str,
        choices=['first', 'mean-equivalent'],
        default='first',
        )


def add_argument_saxs_backend(parser, allow_both=False):
    """Add argument for SAXS back-calculator backend selection."""
    choices = ['crysol', 'pepsi']
    if allow_both:
        choices.append('both')
    parser.add_argument(
        '--saxs-backend',
        help=(
            "SAXS back-calculator to use: 'crysol' or 'pepsi'"
            + (", or 'both'" if allow_both else '') + ". "
            "Defaults to 'crysol'."
            ),
        type=str,
        choices=choices,
        default='crysol',
        )


def add_argument_pepsi_dro_percent(parser):
    """Add Pepsi-SAXS hydration-shell contrast percentage."""
    parser.add_argument(
        '--pepsi-dro-percent',
        help=(
            'Pepsi-SAXS hydration-shell contrast as a percentage of the '
            'bulk solvent density. If omitted, Pepsi-SAXS chooses its native '
            'prediction default. This is not the same unit as CRYSOL --dro.'
            ),
        type=float,
        default=None,
        )


def add_argument_pepsi_bulk_sld(parser):
    """Add Pepsi-SAXS bulk solvent scattering-length density."""
    parser.add_argument(
        '--pepsi-bulk-sld',
        help=(
            'Pepsi-SAXS bulk solvent SLD in the units accepted by '
            'Pepsi-SAXS (10^-6 A^-2). If omitted, Pepsi-SAXS uses its '
            'native water default.'
            ),
        type=float,
        default=None,
        )


def add_argument_pepsi_ncoeff(parser):
    """Add optional Pepsi-SAXS expansion order."""
    parser.add_argument(
        '--pepsi-ncoeff',
        help=(
            'Explicit Pepsi-SAXS spherical-harmonic expansion order. '
            'If omitted, Pepsi-SAXS selects the order adaptively.'
            ),
        type=int,
        default=None,
        )


def add_argument_pepsi_esmodel(parser):
    """Add Pepsi-SAXS excluded-solvent model selection."""
    parser.add_argument(
        '--pepsi-esmodel',
        help=(
            'Pepsi-SAXS excluded-solvent model: 0 is the Fraser model '
            '(default), 1 is numeric density integration.'
            ),
        type=int,
        choices=[0, 1],
        default=0,
        )


def add_argument_saxs_qmax(parser):
    """Add an optional experimental SAXS q cutoff."""
    parser.add_argument(
        '--saxs-qmax',
        help=(
            'Maximum experimental SAXS q value to retain for scoring, in '
            'inverse Angstroms. Filtering occurs before interpolation and '
            'automatic --ns/--smax selection.'
            ),
        type=float,
        default=None,
        )


def add_argument_saxs_dmax(parser):
    """Add an optional physical Dmax for SAXS Shannon correction."""
    parser.add_argument(
        '--saxs-dmax',
        help=(
            'Experimental SAXS maximum particle dimension in Angstroms. '
            'When supplied, Dmax replaces the legacy residue-count proxy in '
            'the Shannon oversampling correction.'
            ),
        type=float,
        default=None,
        )


def add_argument_number_residues(parser):
    """Add argument for number of residues in protein."""
    parser.add_argument(
        '-nr',
        '--nres',
        help=(
            'Number of residues in protein. '
            'Auto-determined from PDB files if -pdbs is given.'
            ),
        type=int,
        default=None,
        )


def add_residual_arguments(parser):
    """Add the same opt-in reporting controls to score and optimize."""
    parser.add_argument(
        '--residual-plots', action='store_true',
        help='Write final-ensemble SAXS residual arrays, q-sequence plots, '
             'histograms, Q-Q plots and autocorrelation; no search changes.',
        )
    parser.add_argument(
        '--residual-label', default=None,
        help='Scientific system and condition for residual figure titles.',
        )
