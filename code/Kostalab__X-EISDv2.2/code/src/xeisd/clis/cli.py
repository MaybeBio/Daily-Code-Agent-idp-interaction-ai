"""
X-EISDv2.

Score, optimize, and extract protein ensembles with X-EISD
(extended experimental inferential structure determination).

Please see: https://github.com/THGLab/X-EISD
for reference and citing.

USAGE:
    $ xeisd [--version] <command> [options]
    $ xeisd <command> --help
"""
import argparse
import sys
from importlib import import_module

from xeisd import __version__, log
from xeisd.libs import libcli
from xeisd.logger import S


COMMANDS = {
    'score': 'Score conformational ensembles against experimental data.',
    'optimize': 'Optimize an ensemble against experimental data.',
    'subset': 'Extract structures from optimize results or score grid tables.',
    'workflow': 'Build a conformer pool and run a configured ensemble study.',
    'cov': 'Optional covariance diagnostics, scoring and ensemble optimization.',
    }

_prog, _description, _usage = libcli.parse_doc_params(__doc__)


class _RootParser(libcli.CustomParser):
    """Load the selected command before argparse validates its options."""

    def parse_args(self, args=None, namespace=None):
        argv = sys.argv[1:] if args is None else list(args)
        if argv and argv[0] in COMMANDS:
            return _parser(argv[0]).parse_args(argv, namespace)
        return super().parse_args(argv, namespace)


def _parser(command=None):
    """Describe all commands, loading the full parser for the selected one."""
    parser_type = libcli.CustomParser if command else _RootParser
    parser = parser_type(
        prog='xeisd',
        description=libcli.detailed.format(_description),
        usage=_usage,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        )
    libcli.add_version(parser)
    subparsers = parser.add_subparsers(title='X-EISD routines', required=True)
    for name, help_text in COMMANDS.items():
        if name == command:
            module_name = f'.{name}_args' if name in ('score', 'optimize') else f'.cli_{name}'
            module = import_module(module_name, __package__)
            libcli.add_subparser(subparsers, module)
        else:
            subparsers.add_parser(name, help=help_text)
    return parser


ap = _parser()


def load_args(argv=None):
    """Load only the requested subcommand before parsing its options."""
    return ap.parse_args(argv)


def maincli():
    """Execute the selected routine."""
    if len(sys.argv) < 2:
        ap.print_help()
        ap.exit()

    cmd = load_args()

    with open('xeisd.version', 'w') as fout:
        fout.write(f'version: {__version__}')

    cmd.func(**vars(cmd))
    log.info(S('finished properly'))


if __name__ == '__main__':
    maincli()
