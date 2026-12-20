"""Build a conformer pool and run an X-EISD ensemble-size study.

USAGE:
    $ xeisd workflow study.json
    $ xeisd workflow study.json --output new_results
"""
import argparse
from pathlib import Path

from xeisd.libs import libcli


_name = 'workflow'
_help = 'Build a conformer pool and run a configured ensemble study.'
_prog, _description, _usage = libcli.parse_doc_params(__doc__)
ap = libcli.CustomParser(description=_description,
                         formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('config', type=Path, help='Study configuration in JSON format.')
ap.add_argument('--output', type=Path, help='Override the output directory.')


def main(config, output=None, func=None):
    """Run the study using the selected conformer generator and X-EISD."""
    from xeisd.components.study import run_study
    run_study(config, output)


if __name__ == '__main__':
    libcli.maincli(ap, main)
