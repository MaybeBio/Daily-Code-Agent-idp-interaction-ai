"""Tests for custom secondary structure sampling in ldrs."""
import json

import numpy as np
import pytest

from idpconfgen.cli_build import get_adjacent_angles
from idpconfgen.cli_ldrs import (
    ap,
    check_csss_fragments,
    check_csss_sequence_alignment,
    local_csss_for_disorder,
    match_csss_chains,
    prepare_csss_for_chains,
    )
from idpconfgen.core.definitions import dssp_ss_keys


def write_csss(tmp_path, data):
    path = tmp_path / 'csss.json'
    path.write_text(json.dumps(data))
    return path


def test_cli_csss_argument():
    args = ap.parse_args(
        '-db dummy.json -seq AAAA -fld core.pdb --dloop-off -csss csss.json'.split()  # noqa: E501
        )
    assert args.custom_sampling == 'csss.json'


def test_flat_csss_for_identical_chains(tmp_path):
    data = {'1': {'H': 0.25, 'E': 0.25, 'L': 0.5}}
    path = write_csss(tmp_path, data)
    result, codes = prepare_csss_for_chains(path, {'A': 'AAAA', 'B': 'AAAA'})  # noqa: E501
    assert codes == {'H', 'E', 'L'}
    assert result['A']['1'] == result['B']['1']
    assert result['A']['1'] is not result['B']['1']
    assert json.loads(path.read_text()) == data


def test_chain_csss_for_different_sequences(tmp_path):
    path = write_csss(tmp_path, {
        'A': {'1': {'H': 2, 'L': 2}},
        'B': {'1': {'E': 1, 'L': 3}},
        })
    result, codes = prepare_csss_for_chains(path, {'A': 'AAAA', 'B': 'BBBB'})  # noqa: E501
    assert codes == {'H', 'E', 'L'}
    assert result['A']['1']['H'] == 0.5
    assert result['B']['1']['E'] == 0.25


def test_distinct_chains_use_explicit_fasta_ids():
    matched = {'A': ('AAA', 1, None), 'B': ('BBB', 0, None)}
    corrected = match_csss_chains(matched, {'A': 'AAAX', 'B': 'BBBY'})
    assert corrected['A'][1] == 0
    assert corrected['B'][1] == 1
    with pytest.raises(ValueError, match='matching the folded template'):
        match_csss_chains({'C': ('AAA', 0, None)}, {'A': 'AAAX', 'B': 'BBBY'})  # noqa: E501


def test_csss_folded_sequence_must_align_once():
    folded = {'A': ('AAA', 0, None)}
    check_csss_sequence_alignment(folded, {'A': 'XXAAAXX'})
    with pytest.raises(ValueError, match='exactly once'):
        check_csss_sequence_alignment(folded, {'A': 'XXAAAXXAAA'})
    with pytest.raises(ValueError, match='exactly once'):
        check_csss_sequence_alignment(folded, {'A': 'XXBBBXX'})


@pytest.mark.parametrize(
    'data, sequences',
    [
        ({'1': {'L': 1}}, {'A': 'AAAA', 'B': 'BBBB'}),
        ({'A': {'1': {'L': 1}}}, {'A': 'AAAA', 'B': 'BBBB'}),
        ({'0': {'L': 1}}, {'A': 'AAAA'}),
        ({'5': {'L': 1}}, {'A': 'AAAA'}),
        ({'1': {'L': -1, 'H': 2}}, {'A': 'AAAA'}),
        ({'1': {'L': 0, 'H': 0}}, {'A': 'AAAA'}),
        ({'1': {'Z': 1}}, {'A': 'AAAA'}),
        ],
    )
def test_invalid_csss_rejected(tmp_path, data, sequences):
    path = write_csss(tmp_path, data)
    with pytest.raises(ValueError):
        prepare_csss_for_chains(path, sequences)


@pytest.mark.parametrize(
    'bounds, fragment_bounds, expected',
    [
        ((0, 3), (0, 5), ['L', 'H', 'E', 'X', 'X']),
        ((2, 5), (0, 5), ['X', 'X', 'E', 'L', 'H']),
        ((2, 4), (0, 6), ['X', 'X', 'E', 'L', 'X', 'X']),
        ],
    )
def test_disorder_csss_mapping(bounds, fragment_bounds, expected):
    full_csss = {
        '1': {'L': 1}, '2': {'H': 1}, '3': {'E': 1},
        '4': {'L': 1}, '5': {'H': 1}, '6': {'E': 1},
        }
    local = local_csss_for_disorder(
        full_csss, bounds[0], bounds[1],
        fragment_bounds[0], fragment_bounds[1],
        )
    all_codes = ''.join(dssp_ss_keys.valid)
    assert [next(iter(local[str(i)])) for i in range(1, len(expected) + 1)] == [  # noqa: E501
        all_codes if code == 'X' else code for code in expected
        ]


def test_missing_disordered_position_rejected():
    with pytest.raises(ValueError, match='missing disordered residue'):
        local_csss_for_disorder({'1': {'L': 1}}, 0, 2, 0, 4)


def test_unavailable_fragment_class_rejected():
    all_codes = ''.join(dssp_ss_keys.valid)
    slices = {1: {'A': {'L': [slice(0, 1)], all_codes: [slice(0, 1)]}}}  # noqa: E501
    check_csss_fragments('A', {'1': {'L': 1}}, slices, None)
    check_csss_fragments('A', {'1': {'X': 1}}, slices, None)
    with pytest.raises(ValueError, match='No database fragment'):
        check_csss_fragments('A', {'1': {'E': 1}}, slices, None)


def test_fragment_draws_follow_csss_probabilities():
    np.random.seed(7)
    angle_db = np.array([[1.0, 1.0, 1.0], [2.0, 2.0, 2.0]])
    slices = {1: {'A': {'H': [slice(0, 1)], 'L': [slice(1, 2)]}}}
    draw = get_adjacent_angles(
        [1], [1.0], 'AAAA', angle_db, 'fixed', slices,
        {'1': {'H': 0.7, 'L': 0.3}},
        )
    helices = sum(draw(0)[1][0] == 1.0 for _ in range(5000))
    assert abs(helices / 5000 - 0.7) < 0.03
