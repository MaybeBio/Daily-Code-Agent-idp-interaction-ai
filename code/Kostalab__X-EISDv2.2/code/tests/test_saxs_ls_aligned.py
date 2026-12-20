"""Tests for LS-aligned X-EISD SAXS optimization."""

import numpy as np
import pandas as pd
import pytest

from xeisd.clis.cli_optimize import ap as optimize_parser
from xeisd.clis.cli_optimize import write_saxs_synergy_log
from xeisd.clis.cli_score import _score_single_conformer
from xeisd.components import saxs_name
from xeisd.components.optimizer import XEISD
from xeisd.components.parser import Stack
from xeisd.components.scorers import (
    calc_opt_params,
    calc_score,
    fit_saxs_amplitude,
    normal_loglike,
    saxs_optimization_ensemble,
    saxs_profile_score,
    saxs_weighted_ensemble,
    saxs_weighted_ensemble_batch,
)


def test_normal_loglike_does_not_clip_small_sigma_tail():
    observed = normal_loglike(np.array([0.02]), 0.0, 0.00007, eps=0.0)
    expected = (
        -0.5 * np.log(2.0 * np.pi * 0.00007 ** 2)
        - 0.02 ** 2 / (2.0 * 0.00007 ** 2)
        )
    assert np.isfinite(observed[0])
    assert observed[0] == pytest.approx(expected)
    assert observed[0] < np.log(1e-300)


def _saxs_stacks():
    exp_data = {
        saxs_name: Stack(
            saxs_name,
            pd.DataFrame(
                {
                    "index": [0.01, 0.02, 0.03, 0.04],
                    "value": [1.0, 0.78, 0.57, 0.39],
                    "error": [0.03, 0.04, 0.05, 0.06],
                }
            ),
        ),
    }
    back_data = {
        saxs_name: Stack(
            saxs_name,
            pd.DataFrame(
                [
                    [0.60, 0.49, 0.37, 0.25],
                    [0.72, 0.52, 0.34, 0.20],
                    [0.55, 0.45, 0.35, 0.29],
                ]
            ),
            0.006,
        ),
    }
    return exp_data, back_data


def test_fit_saxs_amplitude_has_known_solution():
    scale, chi2 = fit_saxs_amplitude(
        np.array([1.0, 2.0]),
        np.array([2.0, 4.0]),
        np.array([0.5, 1.0]),
    )

    assert scale == pytest.approx(2.0)
    assert chi2 == pytest.approx(0.0)


def test_fixed_profile_score_reproduces_native_equations():
    exp = np.array([1.0, 0.7, 0.4])
    sigma = np.array([0.05, 0.06, 0.07])
    profile = np.array([0.9, 0.65, 0.45])
    sigma_bc = 0.006
    gamma = 0.23

    delta = calc_opt_params(profile, exp, sigma, sigma_bc)
    expected_loglikes, _ = calc_score(
        profile,
        exp,
        sigma,
        sigma_bc,
        delta,
        gamma=gamma,
    )
    observed = saxs_profile_score(
        profile,
        exp,
        sigma,
        sigma_bc,
        gamma=gamma,
    )

    assert observed[0] == pytest.approx(np.sqrt(np.nanmean(np.square(exp - profile))))
    assert observed[1] == pytest.approx(np.nansum(expected_loglikes))
    assert np.array_equal(observed[2], profile)
    assert np.allclose(observed[6], delta)


def test_existing_single_score_caller_ignores_appended_optimizer_diagnostics():
    exp_data, back_data = _saxs_stacks()

    row = _score_single_conformer((0, exp_data, back_data, 209, 221.32))

    assert row["tes_index"] == 0
    assert np.isfinite(row["saxs_score"])
    assert np.isfinite(row["saxs_ls_scale"])


def test_ls_aligned_scoring_is_invariant_to_common_input_scale():
    exp = np.array([1.0, 0.75, 0.48, 0.30])
    sigma = np.array([0.04, 0.04, 0.05, 0.06])
    profile = np.array([0.55, 0.44, 0.31, 0.18])

    reference = saxs_profile_score(
        profile,
        exp,
        sigma,
        0.006,
        gamma=0.2,
        amplitude_mode="ls-aligned",
    )
    rescaled = saxs_profile_score(
        0.749 * profile,
        exp,
        sigma,
        0.006,
        gamma=0.2,
        amplitude_mode="ls-aligned",
    )

    assert rescaled[4] == pytest.approx(reference[4] / 0.749)
    assert np.allclose(rescaled[2], reference[2], rtol=1e-13, atol=1e-15)
    assert rescaled[1] == pytest.approx(reference[1], abs=1e-12)
    assert rescaled[5] == pytest.approx(reference[5], abs=1e-12)


def test_correction_off_has_pure_ls_ordering():
    exp = np.array([1.0, 0.75, 0.48, 0.30])
    sigma = np.array([0.04, 0.04, 0.05, 0.06])
    profiles = np.array(
        [
            [0.55, 0.44, 0.31, 0.18],
            [0.60, 0.40, 0.25, 0.13],
            [0.50, 0.39, 0.26, 0.17],
        ]
    )

    result = saxs_profile_score(
        profiles,
        exp,
        sigma,
        0.0,
        gamma=0.2,
        amplitude_mode="ls-aligned",
        pointwise_correction="off",
    )

    assert np.array_equal(
        np.argsort(result[5], kind="stable"),
        np.argsort(-result[1], kind="stable"),
    )


def test_small_sigma_bc_approaches_correction_off_score_separation():
    exp = np.array([1.0, 0.75, 0.48, 0.30])
    sigma = np.array([0.04, 0.04, 0.05, 0.06])
    profiles = np.array(
        [
            [0.55, 0.44, 0.31, 0.18],
            [0.60, 0.40, 0.25, 0.13],
        ]
    )
    correction_off = saxs_profile_score(
        profiles,
        exp,
        sigma,
        0.0,
        gamma=0.2,
        amplitude_mode="ls-aligned",
        pointwise_correction="off",
    )
    small_sigma = saxs_profile_score(
        profiles,
        exp,
        sigma,
        1e-8,
        gamma=0.2,
        amplitude_mode="ls-aligned",
        pointwise_correction="on",
    )

    assert np.diff(small_sigma[1]) == pytest.approx(
        np.diff(correction_off[1]),
        rel=1e-8,
        abs=1e-10,
    )


def test_larger_sigma_bc_reduces_controlled_profile_separation():
    exp = np.array([1.0, 0.75, 0.48, 0.30])
    sigma = np.array([0.04, 0.04, 0.05, 0.06])
    profiles = np.array(
        [
            [0.55, 0.44, 0.31, 0.18],
            [0.60, 0.40, 0.25, 0.13],
        ]
    )
    narrow = saxs_profile_score(
        profiles,
        exp,
        sigma,
        0.006,
        gamma=0.2,
        amplitude_mode="ls-aligned",
    )
    broad = saxs_profile_score(
        profiles,
        exp,
        sigma,
        0.06,
        gamma=0.2,
        amplitude_mode="ls-aligned",
    )

    assert abs(float(np.diff(broad[1])[0])) < abs(float(np.diff(narrow[1])[0]))


def test_fixed_mode_without_correction_retains_amplitude_and_experimental_error():
    profile = np.array([0.7, 0.4])
    experiment = np.array([1.0, 0.5])
    error = np.array([0.1, 0.2])
    result = saxs_profile_score(profile, experiment, error, 0.006,
        gamma=0.3, amplitude_mode='fixed', pointwise_correction='off')
    variance = error ** 2 + 1e-10
    expected = np.sum(-0.5*np.log(2*np.pi*variance)
                      -0.3*(experiment-profile)**2/(2*variance))
    assert result[1] == pytest.approx(expected)
    assert result[4] == 1.0
    assert np.array_equal(result[2], profile)
    assert np.array_equal(result[6], np.zeros(2))
    other_sigma = saxs_profile_score(profile, experiment, error, 0.00007,
        gamma=0.3, amplitude_mode='fixed', pointwise_correction='off')
    assert other_sigma[1] == result[1]


@pytest.mark.parametrize("sigma_bc", [0.0, -0.006, np.nan, np.inf])
def test_correction_on_requires_positive_finite_sigma_bc(sigma_bc):
    with pytest.raises(ValueError, match="finite and positive"):
        saxs_profile_score(
            np.array([1.0, 0.5]),
            np.array([1.0, 0.5]),
            np.array([0.1, 0.1]),
            sigma_bc,
            amplitude_mode="ls-aligned",
            pointwise_correction="on",
        )


def test_incremental_ls_aligned_swap_matches_full_recomputation():
    exp_data, back_data = _saxs_stacks()
    initial = saxs_optimization_ensemble(
        exp_data,
        back_data,
        [0, 1],
        2,
        209,
        saxs_amplitude_mode="ls-aligned",
    )
    incremental = saxs_optimization_ensemble(
        exp_data,
        back_data,
        None,
        2,
        209,
        old_vals=initial[2],
        popped_structure=0,
        new_index=2,
        saxs_amplitude_mode="ls-aligned",
    )
    complete = saxs_optimization_ensemble(
        exp_data,
        back_data,
        [1, 2],
        2,
        209,
        saxs_amplitude_mode="ls-aligned",
    )

    assert np.allclose(incremental[2], complete[2])
    assert incremental[0] == pytest.approx(complete[0])
    assert incremental[1] == pytest.approx(complete[1])
    assert incremental[4] == pytest.approx(complete[4])
    assert incremental[5] == pytest.approx(complete[5])


def test_weighted_scalar_and_batch_ls_aligned_scores_match():
    exp_data, back_data = _saxs_stacks()
    weights = [[0.2, 0.3, 0.5], [0.6, 0.2, 0.2]]
    batch = saxs_weighted_ensemble_batch(
        exp_data,
        back_data,
        [0, 1, 2],
        weights,
        209,
        saxs_amplitude_mode="ls-aligned",
    )

    for position, candidate in enumerate(weights):
        scalar = saxs_weighted_ensemble(
            exp_data,
            back_data,
            [0, 1, 2],
            candidate,
            209,
            saxs_amplitude_mode="ls-aligned",
        )
        for metric in (0, 1, 3, 4, 5, 6):
            assert batch[metric][position] == pytest.approx(scalar[metric])
        assert np.allclose(batch[2][position], scalar[2])


def test_optimizer_ls_aligned_headers_include_uniform_and_reweighted_metrics():
    exp_data, back_data = _saxs_stacks()
    optimizer = XEISD(
        exp_data,
        back_data,
        209,
        3,
        saxs_amplitude_mode="ls-aligned",
    )
    result = optimizer.optimize(
        (0, 7),
        final_size=2,
        mode=saxs_name,
        iters=1,
        reweight=True,
        reweight_values=[0.33, 0.67],
    )

    assert result[0] == [
        "index",
        "accepts",
        "saxs_rmse",
        "saxs_score",
        "saxs_ls_scale",
        "saxs_ls_chi2",
        "saxs_rw_rmse",
        "saxs_rw_score",
        "saxs_rw_ls_scale",
        "saxs_rw_ls_chi2",
        "saxs_neff",
        "w_1",
        "w_2",
    ]
    assert len(result[0]) == len(result[1])


def test_optimizer_fixed_reweight_headers_remain_legacy_schema():
    exp_data, back_data = _saxs_stacks()
    optimizer = XEISD(exp_data, back_data, 209, 3)

    result = optimizer.optimize(
        (0, 7),
        final_size=2,
        mode=saxs_name,
        iters=1,
        reweight=True,
        reweight_values=[0.33, 0.67],
    )

    assert result[0] == [
        "index",
        "accepts",
        "saxs_rmse",
        "saxs_score",
        "saxs_rw_rmse",
        "saxs_rw_score",
        "saxs_chi2",
        "saxs_neff",
        "w_1",
        "w_2",
    ]


def test_optimize_parser_accepts_ls_aligned_controls():
    args = optimize_parser.parse_args(
        [
            "-df",
            "data",
            "-eps",
            "1",
            "-fc",
            "2",
            "--saxs-backend",
            "pepsi",
            "--saxs-amplitude-mode",
            "ls-aligned",
            "--saxs-pointwise-correction",
            "off",
        ]
    )

    assert args.saxs_backend == "pepsi"
    assert args.saxs_amplitude_mode == "ls-aligned"
    assert args.saxs_pointwise_correction == "off"


def test_synergy_log_uses_exact_monad_reference_and_neff_guard(tmp_path):
    exp_data, back_data = _saxs_stacks()
    profiles = back_data[saxs_name].data.to_numpy(dtype=float)
    exp = exp_data[saxs_name].data["value"].to_numpy(dtype=float)
    sigma = exp_data[saxs_name].data["error"].to_numpy(dtype=float)
    monads = saxs_profile_score(
        profiles,
        exp,
        sigma,
        0.006,
        amplitude_mode="ls-aligned",
    )
    reference = float(np.max(monads[1]))
    results = pd.DataFrame(
        {
            "index": [0],
            "accepts": [1],
            "saxs_score": [reference + 0.2],
            "saxs_ls_scale": [1.2],
            "saxs_ls_chi2": [0.8],
            "saxs_rw_score": [reference + 0.3],
            "saxs_rw_ls_scale": [1.3],
            "saxs_rw_ls_chi2": [0.7],
            "saxs_neff": [1.0],
            "w_1": [1.0],
            "w_2": [0.0],
        }
    )
    indices = pd.DataFrame([[0, 1]])
    output = tmp_path / ".saxs_synergy.log"

    write_saxs_synergy_log(
        output,
        results,
        indices,
        exp_data,
        back_data,
        209,
        2,
        "pepsi",
        1.0,
        221.32,
        "on",
        pdb_names=["one.pdb", "two.pdb", "three.pdb"],
        reweight=True,
    )
    text = output.read_text()

    assert "[exact_es1_reference]" in text
    assert "[best_equal_weight_ensemble]" in text
    assert "pdb_names=one.pdb,two.pdb" in text
    assert "delta_score_vs_exact_es1=" in text
    assert "[best_reweighted_ensemble]" in text
    assert "saxs_neff=1" in text
    assert "synergy_detected=false" in text
