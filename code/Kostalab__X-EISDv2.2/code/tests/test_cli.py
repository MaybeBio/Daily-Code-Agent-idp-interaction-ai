"""Test main command-line client."""

import subprocess
import sys

import pytest

from xeisd.clis.cli import maincli


def test_main(monkeypatch):
    """Test CLI main function."""
    monkeypatch.setattr(sys, "argv", ["xeisd"])
    with pytest.raises(SystemExit) as error:
        maincli()
    assert error.value.code == 0


@pytest.mark.parametrize('options', [
    ('--help',), ('--version',), ('cov', '--help'), ('score', '-h'), ('optimize', '-h'),
    ])
def test_help_and_version_skip_scientific_imports(options):
    result = subprocess.run(
        [sys.executable, '-c', """
import sys
from xeisd.clis.cli import maincli
try:
    maincli()
finally:
    assert not {'numpy', 'pandas', 'scipy', 'spycipdb', 'idpconfgen', 'matplotlib', 'numba', 'llvmlite'} & sys.modules.keys()
""", *options],
        capture_output=True, text=True,
        )
    assert result.returncode == 0, result.stderr
    assert result.stdout


def test_cov_optimize_size_options():
    from xeisd.clis.cli import load_args
    for option in ('-fc', '--final-confs', '--nconfs'):
        args = load_args(['cov', 'optimize', '--config', 'config.json',
                          '--output', 'result', option, '3', '-nex', '5'])
        assert args.final_confs == 3
        assert args.iterations == 5
        assert args.random_seed == 0
