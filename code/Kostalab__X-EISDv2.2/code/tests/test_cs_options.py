"""Tests for chemical-shift back-calculation controls and alignment."""

import json

import pandas as pd
import pytest

from xeisd.clis.cli_optimize import ap as optimize_parser
from xeisd.clis.cli_score import ap as score_parser
from xeisd.components import cs_name, exp_atmID, exp_resnum
from xeisd.components import helper
from xeisd.components.helper import (
    align_cs_predictions,
    parse_cs_json_to_frame,
    selective_calculator,
    )


@pytest.mark.parametrize('parser,required', [
    (score_parser, ['-df', 'data']),
    (optimize_parser, ['-df', 'data', '-eps', '1', '-fc', '1']),
    ])
def test_cli_accepts_cs_ph_and_chain_mode(parser, required):
    """Score and optimize expose identical chemical-shift controls."""
    args = parser.parse_args(required + [
        '--cs-ph', '4',
        '--cs-chain-mode', 'mean-equivalent',
        ])

    assert args.cs_ph == 4
    assert args.cs_chain_mode == 'mean-equivalent'


def test_align_cs_predictions_preserves_legacy_first_chain():
    """The default mode retains the first matching residue prediction."""
    exp_data = pd.DataFrame({
        exp_resnum: [4, 4],
        exp_atmID: ['H', 'N'],
        })
    predictions = {
        'H': [8.1, 8.5],
        'N': [120.0, 124.0],
        }

    observed = align_cs_predictions(
        [4, 4],
        predictions,
        exp_data,
        )

    assert observed == [8.1, 120.0]


def test_align_cs_predictions_averages_equivalent_chains():
    """Equivalent-chain mode averages matching chain-copy predictions."""
    exp_data = pd.DataFrame({
        exp_resnum: [4, 4],
        exp_atmID: ['H', 'N'],
        })
    predictions = {
        'H': [8.1, 8.5],
        'N': [120.0, 124.0],
        }

    observed = align_cs_predictions(
        [4, 4],
        predictions,
        exp_data,
        chain_mode='mean-equivalent',
        )

    assert observed == pytest.approx([8.3, 122.0])


def test_mean_equivalent_requires_repeated_residue_predictions():
    """A requested chain average must not silently degrade to one chain."""
    exp_data = pd.DataFrame({
        exp_resnum: [4],
        exp_atmID: ['H'],
        })

    with pytest.raises(ValueError, match='at least two predictions'):
        align_cs_predictions(
            [4],
            {'H': [8.1]},
            exp_data,
            chain_mode='mean-equivalent',
            )


def test_precomputed_cs_uses_equivalent_chain_alignment(tmp_path):
    """Cached SPyCi-PDB JSON follows the same chain policy as live output."""
    path = tmp_path / 'bc_test.cs'
    path.write_text(json.dumps({
        'format': {'res': [4, 4], 'resname': ['E', 'E']},
        'conformer_1.pdb': {
            'H': [8.1, 8.5],
            'N': [120.0, 124.0],
            },
        }))
    exp_data = pd.DataFrame({
        exp_resnum: [4, 4],
        exp_atmID: ['H', 'N'],
        })

    observed = parse_cs_json_to_frame(
        path,
        exp_data,
        chain_mode='mean-equivalent',
        )

    assert observed.iloc[0].tolist() == pytest.approx([8.3, 122.0])


def test_live_cs_forwards_ph_uses_n_and_averages_chains(tmp_path, monkeypatch):
    """Live UCBShift output uses the requested pH and nitrogen column."""
    exp_path = tmp_path / 'exp_test.cs'
    exp_path.write_text(
        'index,resnum,atomname,value,error\n'
        '1,4,H,8.3,0.1\n'
        '2,4,N,122.0,1.0\n'
        )
    prediction = pd.DataFrame({
        'RESNUM': [4, 4],
        'H_UCBShift': [8.1, 8.5],
        'HA_UCBShift': [4.0, 4.2],
        'C_UCBShift': [174.0, 176.0],
        'CA_UCBShift': [54.0, 56.0],
        'CB_UCBShift': [30.0, 32.0],
        'N_UCBShift': [120.0, 124.0],
        })
    calculator = object()

    def fake_pool(execute, paths, method, ncores):
        assert execute.args[0] is calculator
        assert execute.keywords['pH'] == 4
        assert paths == ['conformer_1.pdb']
        assert method == 'imap'
        assert ncores == 1
        return [('conformer_1.pdb', prediction)]

    monkeypatch.setattr(helper, 'calc_sing_pdb', calculator, raising=False)
    monkeypatch.setattr(helper, 'pool_function', fake_pool)
    monkeypatch.setattr(helper, 'init_files', lambda *args, **kwargs: None)

    observed = selective_calculator(
        ['conformer_1.pdb'],
        {cs_name: exp_path},
        [cs_name],
        ncores=1,
        cs_ph=4,
        cs_chain_mode='mean-equivalent',
        )

    assert observed[cs_name].data.iloc[0].tolist() == pytest.approx([8.3, 122.0])
    assert observed[cs_name].mu is None
