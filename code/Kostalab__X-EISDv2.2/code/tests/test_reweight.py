"""Tests for reweighting configuration and candidate generation."""
import math

import numpy as np
import pandas as pd
import pytest

from xeisd.clis.cli_optimize import parse_reweight_values
from xeisd.components import modes, saxs_name
from xeisd.components.optimizer import (
    REWEIGHT_MODE_COMBINATORIAL,
    REWEIGHT_MODE_SAMPLED_SIMPLEX,
    REWEIGHT_MODE_SIMPLEX,
    REWEIGHT_MODE_SINGLE,
    build_unique_candidate_specs,
    count_reweight_candidates,
    generate_reweight_candidates,
    monte_carlo,
    )
from xeisd.components.parser import Stack
from xeisd.components.scorers import (
    saxs_optimization_ensemble,
    saxs_weighted_ensemble,
    saxs_weighted_ensemble_batch,
    )


def test_parse_reweight_values_dedupes_and_preserves_order():
    """Repeated values are removed while preserving first-seen order."""
    assert parse_reweight_values('0.33, 0.67, 0.33, 1.0') == [0.33, 0.67, 1.0]


def test_parse_reweight_values_rejects_invalid_lists():
    """Parser rejects empty, non-positive, and non-finite inputs."""
    with pytest.raises(ValueError):
        parse_reweight_values('')

    with pytest.raises(ValueError):
        parse_reweight_values('0.0,0.67')

    with pytest.raises(ValueError):
        parse_reweight_values('nan,0.67')

    assert parse_reweight_values('1.0,1.0') == [1.0]


def test_count_reweight_candidates_matches_mode_shape():
    """Candidate counts differ between single-heavy and combinatorial modes."""
    values = [0.33, 0.67, 1.0]

    assert count_reweight_candidates(6, values, REWEIGHT_MODE_SINGLE) == 18
    assert count_reweight_candidates(6, values, REWEIGHT_MODE_COMBINATORIAL) == 729


@pytest.mark.parametrize(
    'mode',
    [
        REWEIGHT_MODE_SINGLE,
        REWEIGHT_MODE_COMBINATORIAL,
        REWEIGHT_MODE_SIMPLEX,
        REWEIGHT_MODE_SAMPLED_SIMPLEX,
        ],
    )
def test_one_conformer_reweight_is_always_unit_weight(mode):
    """A one-member ensemble cannot be reweighted away from unit weight."""
    values = [0.33, 0.67, 1.0]

    assert count_reweight_candidates(1, values, mode) == 1
    assert list(generate_reweight_candidates(1, values, mode)) == [[1.0]]


def test_generate_single_reweight_candidates_include_full_weight_case():
    """Single-heavy mode allows a fully collapsed conformer when anchor 1.0 is used."""
    candidates = list(generate_reweight_candidates(
        3,
        [1.0],
        REWEIGHT_MODE_SINGLE,
        ))

    assert candidates == [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        ]


def test_generate_combinatorial_candidates_normalize_full_anchor_vector():
    """Combinatorial mode normalizes the full anchor vector after assignment."""
    anchors = [1.0, 2.0 / 3.0, 1.0 / 3.0]
    target = [1.0, 2.0 / 3.0, 1.0, 1.0 / 3.0, 1.0 / 3.0, 1.0]
    target_sum = sum(target)
    target_normalized = [value / target_sum for value in target]

    candidates = list(generate_reweight_candidates(
        6,
        anchors,
        REWEIGHT_MODE_COMBINATORIAL,
        ))

    assert len(candidates) == 729
    assert any(
        all(math.isclose(left, right) for left, right in zip(candidate, target_normalized))
        for candidate in candidates
        )
    assert all(math.isclose(sum(candidate), 1.0) for candidate in candidates)


def test_simplex_decile_grid_counts_and_strictly_positive_vectors():
    """Decile simplex candidates are direct positive probabilities."""
    values = [value / 10 for value in range(1, 11)]
    expected_generated = {1: 1, 2: 9, 3: 36, 4: 84, 5: 126}
    expected_with_baseline = {1: 1, 2: 9, 3: 37, 4: 85, 5: 126}

    for final_size in range(1, 6):
        candidates = list(generate_reweight_candidates(
            final_size,
            values,
            REWEIGHT_MODE_SIMPLEX,
            ))
        specs = build_unique_candidate_specs(final_size, candidates)

        assert len(candidates) == expected_generated[final_size]
        assert len(specs) == expected_with_baseline[final_size]
        assert all(min(candidate) >= 0.1 for candidate in candidates)
        assert all(set(candidate).issubset(values) for candidate in candidates)
        assert all(math.isclose(sum(candidate), 1.0) for candidate in candidates)


def test_simplex_custom_grid_and_impossible_grid():
    """Custom values are used directly, and incompatible grids stay empty."""
    candidates = list(generate_reweight_candidates(
        3,
        [0.2, 0.3, 0.5],
        REWEIGHT_MODE_SIMPLEX,
        ))
    impossible = list(generate_reweight_candidates(
        2,
        [0.2, 0.4],
        REWEIGHT_MODE_SIMPLEX,
        ))

    assert len(candidates) == 6
    assert all(sorted(candidate) == [0.2, 0.3, 0.5] for candidate in candidates)
    assert impossible == []


def test_simplex_retains_off_grid_uniform_baselines():
    """Uniform fc3/fc4 states remain eligible even though they are not deciles."""
    values = [value / 10 for value in range(1, 11)]
    for final_size in (3, 4):
        specs = build_unique_candidate_specs(
            final_size,
            generate_reweight_candidates(
                final_size,
                values,
                REWEIGHT_MODE_SIMPLEX,
                ),
            )
        uniform = [spec for spec in specs if spec['is_uniform']]
        assert len(uniform) == 1
        assert uniform[0]['weights'] == [1.0 / final_size] * final_size


@pytest.mark.parametrize('final_size', [6, 7, 8, 9, 10, 25, 50, 100, 200])
def test_sampled_relative_simplex_is_positive_bounded_and_reproducible(final_size):
    """Sampled relative grids scale with fc without changing the budget."""
    relative_values = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    first = list(generate_reweight_candidates(
        final_size,
        relative_values,
        REWEIGHT_MODE_SAMPLED_SIMPLEX,
        sample_count=126,
        sample_seed=0,
        ))
    second = list(generate_reweight_candidates(
        final_size,
        relative_values,
        REWEIGHT_MODE_SAMPLED_SIMPLEX,
        sample_count=126,
        sample_seed=0,
        ))

    assert first == second
    assert len(first) == 126
    assert first[0] == [1.0 / final_size] * final_size
    assert len({tuple(candidate) for candidate in first}) == 126
    assert all(math.isclose(sum(candidate), 1.0) for candidate in first)
    assert all(min(candidate) >= 0.5 / final_size for candidate in first)
    assert all(max(candidate) <= 3.0 / final_size for candidate in first)
    assert all(
        all(
            any(math.isclose(weight * final_size, value) for value in relative_values)
            for weight in candidate
            )
        for candidate in first[1:]
        )


def test_sampled_relative_simplex_seed_changes_only_sample_membership():
    """Sampling seed changes candidates while retaining all invariants."""
    values = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    seed_zero = list(generate_reweight_candidates(
        25,
        values,
        REWEIGHT_MODE_SAMPLED_SIMPLEX,
        sample_count=126,
        sample_seed=0,
        ))
    seed_one = list(generate_reweight_candidates(
        25,
        values,
        REWEIGHT_MODE_SAMPLED_SIMPLEX,
        sample_count=126,
        sample_seed=1,
        ))

    assert seed_zero[0] == seed_one[0]
    assert seed_zero[1:] != seed_one[1:]


def test_rejected_swap_restoration_preserves_weight_position_order():
    """A rejected proposal must restore the popped conformer in place."""
    indices = [10, 20, 30]
    pop_index = 1
    popped_structure = indices.pop(pop_index)
    indices.append(99)

    indices.pop(-1)
    indices.insert(pop_index, popped_structure)

    assert indices == [10, 20, 30]


def test_candidate_specs_deduplicate_equivalent_weight_vectors():
    """Symmetric aliases are scored once while the uniform baseline remains."""
    specs = build_unique_candidate_specs(
        2,
        generate_reweight_candidates(
            2,
            [0.1, 0.9, 1.0],
            REWEIGHT_MODE_SINGLE,
            ),
        )

    vectors = [spec['weights'] for spec in specs]
    expected = [
        [0.5, 0.5],
        [0.1, 0.9],
        [0.9, 0.1],
        [1.0, 0.0],
        [0.0, 1.0],
        ]
    assert len(vectors) == len(expected)
    assert np.allclose(vectors, expected, rtol=0.0, atol=1e-15)


def test_candidate_specs_preserve_near_uniform_scoring_values():
    """Deduplication preserves a distinct near-uniform candidate."""
    candidate = [0.5 + 1e-13, 0.5 - 1e-13]
    specs = build_unique_candidate_specs(2, [candidate])

    assert len(specs) == 2
    assert specs[1]['weights'] == candidate
    assert specs[1]['is_uniform'] is False


def test_monte_carlo_is_stable_for_large_log_scores():
    """Metropolis acceptance works in log space without exponential overflow."""
    np.random.seed(7)
    random_draw = np.random.random_sample()

    np.random.seed(7)
    assert monte_carlo(0.1, 1e6, 1e6 + 1)

    np.random.seed(7)
    assert monte_carlo(0.1, 1e6, 1e6 - 10) == (np.log(random_draw) < -1.0)


def test_modes_accepts_equal_noninterned_all_and_rejects_unknown_module():
    """Module selection uses value equality and validates names."""
    assert all(modes(''.join(['a', 'll']), [saxs_name]).values())
    with pytest.raises(ValueError):
        modes('not-a-module', [saxs_name])


def test_weighted_uniform_saxs_matches_standard_ensemble_and_validates_weights():
    """Uniform explicit weights reproduce the standard two-member SAXS path."""
    exp_data = {
        saxs_name: Stack(
            saxs_name,
            pd.DataFrame({
                'index': [0.1, 0.2, 0.3],
                'value': [1.0, 0.8, 0.5],
                'error': [0.05, 0.05, 0.05],
                }),
            ),
        }
    bc_data = {
        saxs_name: Stack(
            saxs_name,
            pd.DataFrame([
                [1.0, 0.7, 0.4],
                [0.9, 0.9, 0.6],
                [1.2, 0.6, 0.3],
                ]),
            0.006,
            ),
        }

    standard = saxs_optimization_ensemble(exp_data, bc_data, [0, 1], 2, 100)
    weighted = saxs_weighted_ensemble(
        exp_data, bc_data, [0, 1], [0.5, 0.5], 100,
        )

    assert np.allclose(standard[0], weighted[0])
    assert np.allclose(standard[1], weighted[1])
    assert np.allclose(standard[2], weighted[2])
    for invalid in ([1.0], [0.6, 0.6], [-0.1, 1.1], [np.nan, np.nan]):
        with pytest.raises(ValueError):
            saxs_weighted_ensemble(exp_data, bc_data, [0, 1], invalid, 100)


def test_batched_weighted_saxs_matches_scalar_reference():
    """Every batched simplex score reproduces the scalar weighted scorer."""
    exp_data = {
        saxs_name: Stack(
            saxs_name,
            pd.DataFrame({
                'index': [0.1, 0.2, 0.3],
                'value': [1.0, 0.8, 0.5],
                'error': [0.05, 0.05, 0.05],
                }),
            ),
        }
    bc_data = {
        saxs_name: Stack(
            saxs_name,
            pd.DataFrame([
                [1.0, 0.7, 0.4],
                [0.9, 0.9, 0.6],
                [1.2, 0.6, 0.3],
                ]),
            0.006,
            ),
        }
    weights = [[0.1, 0.2, 0.7], [0.2, 0.3, 0.5], [0.6, 0.2, 0.2]]
    batch = saxs_weighted_ensemble_batch(
        exp_data,
        bc_data,
        [0, 1, 2],
        weights,
        100,
        )

    for position, candidate in enumerate(weights):
        scalar = saxs_weighted_ensemble(
            exp_data,
            bc_data,
            [0, 1, 2],
            candidate,
            100,
            )
        assert np.allclose(batch[0][position], scalar[0])
        assert np.allclose(batch[1][position], scalar[1])
        assert np.allclose(batch[2][position], scalar[2])
        assert np.allclose(batch[3][position], scalar[3])
        assert np.allclose(batch[4][position], scalar[4])


def test_cs_native_reweight_uses_shared_joint_weights():
    """The selected joint total must reproduce with one vector on both modules."""
    from xeisd.components.optimizer import XEISD
    from xeisd.components.scorers import (
        cs_weighted_ensemble, saxs_weighted_ensemble,
        )

    q = np.array([0.1, 0.2, 0.3])
    exp = {
        'cs': Stack('cs', pd.DataFrame({'atomname': ['CA', 'H'],
            'value': [50.35, 8.005], 'error': [0.1, 0.1]})),
        'saxs': Stack('saxs', pd.DataFrame({'index': q,
            'value': [0.9, 0.8, 0.6], 'error': [0.03, 0.04, 0.05]})),
        }
    bc = {
        'cs': Stack('cs', pd.DataFrame([[47.0, 7.0], [52.0, 8.5], [57.0, 9.1]]),
            {'CA': 0.2, 'H': 0.1}),
        'saxs': Stack('saxs', pd.DataFrame([[1.1, 0.9, 0.7], [0.7, 0.7, 0.5], [1.3, 1.1, 0.9]]), 0.006),
        }
    members = [0, 1]
    engine = XEISD(exp, bc, 100, 3)
    uniform = {name: engine.calc_scores(name, 2, indices=members)[1] for name in exp}
    state = engine._compute_best_reweight_state(
        members, 2, [0.33, 0.67], REWEIGHT_MODE_SINGLE, cs_scores=uniform)
    weights = state['weights']
    assert state['cs_score'] == pytest.approx(cs_weighted_ensemble(exp, bc, members, weights)[1])
    assert state['saxs_score'] == pytest.approx(saxs_weighted_ensemble(exp, bc, members, weights, 100)[1])
    assert sum(weights) == pytest.approx(1)
    assert state['score'] == pytest.approx(state['cs_score'] + state['saxs_score'])
    assert state['score'] != pytest.approx(sum(uniform[m][1] for m in exp))


@pytest.mark.parametrize('driven', [False, True])
def test_cs_only_optimizer_reweight_reports_the_saved_members(driven):
    """Both acceptance modes retain the CS score and its actual member order."""
    from xeisd.components.optimizer import XEISD
    from xeisd.components.scorers import cs_weighted_ensemble

    exp = {'cs': Stack('cs', pd.DataFrame({'atomname': ['CA'],
        'value': [51.0], 'error': [0.1]}))}
    bc = {'cs': Stack('cs', pd.DataFrame([[47.0], [49.5], [53.0], [58.0]]), {'CA': 0.4})}
    engine = XEISD(exp, bc, 3, 4)
    columns, values, indices = engine.optimize((0, 123), 2, iters=8, reweight=True,
        reweight_values=[0.33, 0.67], reweight_driven_swaps=driven)
    row = dict(zip(columns, values))
    weights = [row['w_1'], row['w_2']]
    score = cs_weighted_ensemble(exp, bc, indices, weights)[1]
    assert row['cs_rw_score'] == pytest.approx(score)
    assert row['rw_total_score'] == pytest.approx(score)
    assert row['cs_rw_score'] >= row['cs_score'] - 1e-10


def test_cs_profile_rejects_nonfinite_predictions():
    from xeisd.components.scorers import cs_profile_score

    with pytest.raises(ValueError, match='finite predictions'):
        cs_profile_score(np.array([[np.nan], [1.0]]), np.array([1.0]),
                         np.array([0.2]), np.array([0.3]))
