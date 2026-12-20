"""Tests for backend-specific SAXS controls."""
import numpy as np
import pandas as pd
import pytest

from xeisd.clis.cli_optimize import ap as optimize_parser
from xeisd.clis.cli_score import ap as score_parser
from xeisd.components.helper import (
    build_pepsi_saxs_command,
    crysol_helper,
    filter_saxs_frame,
    )
from xeisd.components.scorers import calc_gamma
from xeisd.components import exp_err, exp_idx, exp_val, parse_mode_exp, saxs_name
from xeisd.components.parser import parse_data


def test_crysol_reads_absolute_profile_and_forwards_custom_options(tmp_path, monkeypatch):
    source = tmp_path / 'model with spaces.pdb'
    source.write_text('END\n')
    workdirs = []

    def run(command, *, cwd, env, check, **kwargs):
        from pathlib import Path

        workdir = Path(cwd)
        workdirs.append(workdir)
        assert command == [
            'crysol', 'model.pdb', '--lm=12', '--ns=55', '--smax=0.36',
            '--shell=directional', '--dns=0.34', '--dro=0.04', '--fb=19',
            ]
        assert check
        assert (workdir / 'model.pdb').read_bytes() == source.read_bytes()
        (workdir / 'model.abs').write_text('header\n0.0 2.75 0.0\n0.1 1.125 0.0\n')
        (workdir / 'model.int').write_text('header\n0.0 1000.0\n')

    monkeypatch.setattr('xeisd.components.helper.subprocess.run', run)
    name, result = crysol_helper(source, lm=12, ns=55, smax=0.36,
                                 shell='directional', dns=0.34, dro=0.04, fb=19)
    assert name == source.name
    assert result == {'index': [0.0, 0.1], 'value': [2.75, 1.125]}
    assert not workdirs[0].exists()


def test_pepsi_command_omits_native_optional_defaults():
    """Pepsi must not inherit CRYSOL's hydration-contrast value."""
    command = build_pepsi_saxs_command(
        'model.pdb',
        'model.dat',
        ns=101,
        smax=0.5,
        )

    assert command == [
        'Pepsi-SAXS', 'model.pdb', '-o', 'model.dat',
        '-ns', '101', '-ms', '0.5', '--esmodel', '0',
        ]
    assert '--dro' not in command


def test_pepsi_command_uses_backend_native_parameters():
    """Pepsi-specific values are mapped to the documented executable flags."""
    command = build_pepsi_saxs_command(
        'model.pdb',
        'model.dat',
        ns=387,
        smax=0.836,
        dro_percent=1.0,
        bulk_sld=3.45,
        ncoeff=100,
        esmodel=1,
        )

    assert command[command.index('--dro') + 1] == '1.0'
    assert command[command.index('--bulkSLD') + 1] == '3.45'
    assert command[command.index('-n') + 1] == '100'
    assert command[command.index('--esmodel') + 1] == '1'


def test_saxs_q_filters_are_intersected():
    """Absolute-q and qRg filters both constrain the experimental frame."""
    frame = pd.DataFrame({
        'index': [0.05, 0.10, 0.20, 0.30],
        'value': [1.0, 0.8, 0.4, 0.2],
        'error': [0.1, 0.1, 0.1, 0.1],
        })

    filtered = filter_saxs_frame(
        frame,
        qmax=0.25,
        rg=10.0,
        qrg_max=1.5,
        )

    assert filtered['index'].tolist() == [0.05, 0.10]


def test_custom_saxs_csv_strips_padded_header_names(tmp_path):
    """Locked instrument-derived CSV headers may contain harmless padding."""
    path = tmp_path / 'exp_curve.saxs'
    path.write_text(
        'index    , value         , error\n'
        '0.01, 0.05, 0.005\n'
        '0.02, 0.04, 0.004\n'
        )

    parsed, errors = parse_data(
        {saxs_name: path},
        mode=parse_mode_exp,
        )

    assert errors == []
    assert parsed[saxs_name].data.columns.tolist() == [exp_idx, exp_val, exp_err]


def test_custom_saxs_csv_round_trips_full_precision_tokens(tmp_path):
    """Every experimental decimal is parsed to its nearest float64 value."""
    tokens = (
        '0.008681599999999999',
        '0.04651737844000001',
        '0.005675118921425328',
        )
    path = tmp_path / 'exp_curve.saxs'
    path.write_text('index,value,error\n' + ','.join(tokens) + '\n')

    parsed, errors = parse_data({saxs_name: path}, mode=parse_mode_exp)
    observed = parsed[saxs_name].data.iloc[0].tolist()

    assert errors == []
    assert observed == [float(token) for token in tokens]


def test_original_beamline_header_and_negative_intensity_are_preserved(tmp_path):
    path = tmp_path / 'exp_curve.saxs'
    source = ('qSample\trSample\tsSample\n'
              '0.008681599999999999\t-0.000012345678901234567\t0.005675118921425328\n')
    path.write_text(source)
    parsed, errors = parse_data({saxs_name: path}, mode=parse_mode_exp)
    assert errors == []
    assert parsed[saxs_name].data.iloc[0].tolist() == [
        float(token) for token in source.splitlines()[1].split()]
    from xeisd.components.saxs_residuals import experimental_provenance
    frame = parsed[saxs_name].data
    provenance = experimental_provenance(path, frame['index'], frame['value'], frame['error'])
    assert provenance['row_count'] == 1
    assert path.read_text() == source


def test_calc_gamma_uses_dmax_when_supplied():
    """Dmax replaces, rather than combines with, the residue-count proxy."""
    legacy = calc_gamma(100, 418, 0.8, 0.0)
    physical = calc_gamma(100, 418, 0.8, 0.0, dmax=221)

    assert legacy == pytest.approx(418 * 0.8 / (np.pi * 100))
    assert physical == pytest.approx(221 * 0.8 / (np.pi * 100))


def test_custom_cs_csv_round_trips_full_precision_tokens(tmp_path):
    from xeisd.components import cs_name
    path = tmp_path / 'exp_shifts.cs'
    tokens = ['8.12345678901234567', '0.012345678901234567']
    path.write_text('index,resnum,atomname,value,error\n1,4,H,' + ','.join(tokens) + '\n')
    parsed, errors = parse_data({cs_name: path}, mode=parse_mode_exp)
    assert errors == []
    assert parsed[cs_name].data.iloc[0]['value'] == float(tokens[0])
    assert parsed[cs_name].data.iloc[0]['error'] == float(tokens[1])


@pytest.mark.parametrize('parser,required', [
    (score_parser, ['-df', 'data']),
    (optimize_parser, ['-df', 'data', '-eps', '1', '-fc', '1']),
    ])
def test_cli_accepts_pepsi_and_saxs_controls(parser, required):
    """Both public workflows expose the same SAXS controls."""
    args = parser.parse_args(required + [
        '--saxs-backend', 'pepsi',
        '--saxs-qmax', '0.796',
        '--saxs-dmax', '221',
        '--pepsi-dro-percent', '1',
        '--pepsi-bulk-sld', '3.45',
        '--pepsi-ncoeff', '100',
        '--pepsi-esmodel', '0',
        ])

    assert args.saxs_backend == 'pepsi'
    assert args.saxs_qmax == pytest.approx(0.796)
    assert args.saxs_dmax == pytest.approx(221)
    assert args.pepsi_dro_percent == pytest.approx(1)
    assert args.pepsi_bulk_sld == pytest.approx(3.45)
    assert args.pepsi_ncoeff == 100
    assert args.pepsi_esmodel == 0
