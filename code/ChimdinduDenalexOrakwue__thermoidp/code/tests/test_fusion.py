"""Exact parity and invariant tests for zero-shot pLM fusion (`fuse_plm_scores`, `fuse_af2_gated`)."""

from __future__ import annotations

import math
import random

from thermoidp import (
    FusionResult,
    fuse_af2_gated,
    fuse_plm_scores,
    spearman_correlation,
    zscore,
)


def test_zscore_exact_and_constant_guard() -> None:
    vals = [1.0, 2.0, 3.0, 4.0, 5.0]
    zs = zscore(vals)
    mean = sum(zs) / len(zs)
    var = sum(v * v for v in zs) / len(zs)
    assert abs(mean) < 1e-14
    assert abs(var - 1.0) < 1e-14
    assert zscore([3.5, 3.5, 3.5]) == [0.0, 0.0, 0.0]


def test_spearman_handles_ties_and_matches_scipy_when_available() -> None:
    rng = random.Random(42)
    x = [round(rng.uniform(-3.0, 3.0), 1) for _ in range(80)]  # intentional ties
    y = [0.6 * v + round(rng.uniform(-1.5, 1.5), 1) for v in x]
    r_pure = spearman_correlation(x, y)
    assert -1.0 <= r_pure <= 1.0
    assert abs(spearman_correlation(x, x) - 1.0) < 1e-14
    assert abs(spearman_correlation(x, [-v for v in x]) + 1.0) < 1e-14
    assert spearman_correlation([1.0, 1.0, 1.0], [1.0, 2.0, 3.0]) == 0.0

    try:
        from scipy.stats import spearmanr  # type: ignore
    except ImportError:
        return
    r_scipy = float(spearmanr(x, y).statistic)
    assert abs(r_pure - r_scipy) < 1e-12


def test_fuse_plm_scores_exact_formula() -> None:
    rng = random.Random(7)
    plm = [rng.gauss(0.0, 2.0) for _ in range(60)]
    thermo = [rng.gauss(0.5, 1.3) for _ in range(60)]
    fused = fuse_plm_scores(plm, thermo, weight=0.20, standardize="zscore")
    zb = zscore(plm)
    zt = zscore(thermo)
    for f, b, t in zip(fused, zb, zt):
        assert abs(f - (b + 0.20 * t)) < 1e-14

    # Check raw mode
    raw_fused = fuse_plm_scores(plm, thermo, weight=0.25, standardize="none")
    for f, b, t in zip(raw_fused, plm, thermo):
        assert abs(f - (b + 0.25 * t)) < 1e-14


def test_fuse_af2_gated_exact_formula_and_plddt85_noop_guarantee() -> None:
    """Verify exact AF2Mut_corr math and strict no-op guarantee for pLDDT >= 75 (and >= 85)."""
    rng = random.Random(101)
    n = 120
    plm = [rng.gauss(0.0, 1.5) for _ in range(n)]
    # Create negative correlation case (like TADBP) AND positive correlation case
    for polarity in (+1.0, -1.0):
        thermo = [polarity * (0.7 * p + rng.gauss(0.0, 0.8)) for p in plm]
        # Mix of disordered (<50), twilight (50-75), folded (>=75 and >=85), and None/NaN
        plddt = (
            [35.0, 48.0, 50.0, 60.0, 74.9, 75.0, 85.0, 92.3, 98.5, None, float("nan")]
            + [rng.uniform(30.0, 98.0) for _ in range(n - 11)]
        )

        res = fuse_af2_gated(plm, thermo, plddt, return_details=True)
        assert isinstance(res, FusionResult)
        zb = zscore(plm)
        zt = zscore(thermo)
        r_bt = spearman_correlation(plm, thermo)
        assert abs(res.r_bt - r_bt) < 1e-14
        assert abs(res.sign_factor - r_bt) < 1e-14
        assert (res.sign_factor > 0) == (polarity > 0)

        for i, p in enumerate(plddt):
            p_eff = 85.0 if (p is None or not math.isfinite(p)) else p
            expected_gate = max(0.0, min(1.0, (75.0 - p_eff) / 25.0))
            assert abs(res.gate_weights[i] - expected_gate) < 1e-14
            if p_eff >= 75.0:
                # Strict bitwise identity with standardized pLM score on folded variants (including >= 85)
                assert res.gate_weights[i] == 0.0
                assert res.scores[i] == zb[i]
            else:
                expected = zb[i] + 0.70 * r_bt * expected_gate * zt[i]
                assert abs(res.scores[i] - expected) < 1e-14

        # Verify all-folded (>= 85) assay has exact 1.000000 Spearman with base pLM (0 perturbation)
        all_folded_plddt = [85.0 + (i % 15) for i in range(n)]
        folded_res = fuse_af2_gated(plm, thermo, all_folded_plddt, return_details=True)
        assert isinstance(folded_res, FusionResult)
        assert folded_res.n_gated_variants == 0
        assert folded_res.n_untouched_variants == n
        assert folded_res.scores == zb
        assert abs(spearman_correlation(folded_res.scores, plm) - 1.0) < 1e-14


def test_fuse_af2_gated_assay_mode_and_nan_plm_handling() -> None:
    plm = [1.0, float("nan"), 3.0, -2.0, 0.5, 4.0]
    thermo = [0.2, 0.5, 1.1, -0.9, 0.1, 1.8]
    plddt = [40.0, 55.0, 68.0, 88.0, 91.0, 95.0]  # 3/6 < 70 -> assay gate = 0.5
    res = fuse_af2_gated(
        plm,
        thermo,
        plddt,
        alpha=0.5,
        sign_mode="unsupervised_sign",
        gate_mode="assay",
        return_details=True,
    )
    assert isinstance(res, FusionResult)
    assert all(math.isfinite(v) for v in res.scores)
    assert abs(res.mean_gate - 0.5) < 1e-14
    assert res.sign_factor == 1.0
