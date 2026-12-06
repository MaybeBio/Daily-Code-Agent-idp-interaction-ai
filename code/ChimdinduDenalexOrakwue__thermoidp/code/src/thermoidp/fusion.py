"""Strictly zero-shot complementary physics + pLM fusion utilities.

Implements the exact label-free fusion rules benchmarked across all 217
ProteinGym v1.3 substitution assays (~2.47M variants) with zero required
third-party dependencies (pure Python stdlib exact Spearman & z-score).

Rules:
    1. `fuse_plm_scores`: Ungated sequence-only complementary fusion
       `z(plm) + weight * z(thermo)` (default `weight=0.20`), yielding
       +0.0107 (+5.5 sigma) on ESMC-600M and +0.0101 (+5.2 sigma) on ESM2-650M.
    2. `fuse_af2_gated`: Per-mutant AlphaFold2 pLDDT confidence-gated fusion
       (`AF2Mut_corr`):
       `z(plm) + alpha * r_bt * clip((75 - pLDDT) / 25, 0, 1) * z(thermo)`
       where `r_bt = Spearman(plm, thermo)` aligns polarity using ONLY unlabeled
       model outputs (zero DMS labels), and high-confidence sites (`pLDDT >= 75`)
       receive zero physics weight while preserving within-assay z-score
       standardization of the base scores.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from statistics import median
from typing import List, Optional, Sequence, Union

try:
    import thermoidp_rs as _thermoidp_rs  # type: ignore[import-not-found]
except ImportError:
    _thermoidp_rs = None  # type: ignore[assignment]


Number = Union[int, float]


@dataclass(frozen=True)
class FusionResult:
    """Detailed result returned when `return_details=True`."""

    scores: List[float]
    r_bt: float
    sign_factor: float
    gate_weights: List[float]
    mean_gate: float
    n_gated_variants: int
    n_untouched_variants: int


def _fill_nan_with_median(values: Sequence[Number]) -> List[float]:
    arr = [float(v) for v in values]
    finite = [v for v in arr if math.isfinite(v)]
    if not finite:
        return [0.0] * len(arr)
    med = float(median(finite))
    return [v if math.isfinite(v) else med for v in arr]


def zscore(values: Sequence[Number]) -> List[float]:
    """Population z-score `(x - mean) / std` (ddof=0), returning zeros if std <= 1e-12."""
    n = len(values)
    if n == 0:
        return []
    arr = _fill_nan_with_median(values)
    mean = sum(arr) / n
    var = sum((v - mean) ** 2 for v in arr) / n
    std = math.sqrt(var)
    if std <= 1e-12:
        return [0.0] * n
    inv_std = 1.0 / std
    return [(v - mean) * inv_std for v in arr]


def _average_ranks(values: Sequence[float]) -> List[float]:
    """Compute exact 1-based average ranks (identical to scipy.stats.rankdata)."""
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i + 1
        vi = values[order[i]]
        while j < n and values[order[j]] == vi:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        for k in range(i, j):
            ranks[order[k]] = avg_rank
        i = j
    return ranks


def spearman_correlation(x: Sequence[Number], y: Sequence[Number]) -> float:
    """Exact pure-Python Spearman rank correlation (matches scipy.stats.spearmanr)."""
    n = len(x)
    if n != len(y):
        raise ValueError(f"Length mismatch: len(x)={n} != len(y)={len(y)}")
    if n < 2:
        return 0.0
    xf = _fill_nan_with_median(x)
    yf = _fill_nan_with_median(y)
    rx = _average_ranks(xf)
    ry = _average_ranks(yf)
    mx = sum(rx) / n
    my = sum(ry) / n
    num = 0.0
    dx2 = 0.0
    dy2 = 0.0
    for a, b in zip(rx, ry):
        da = a - mx
        db = b - my
        num += da * db
        dx2 += da * da
        dy2 += db * db
    denom = math.sqrt(dx2 * dy2)
    if denom <= 0.0:
        return 0.0
    return max(-1.0, min(1.0, num / denom))


def _standardize(values: Sequence[float], method: str) -> List[float]:
    if method == "zscore":
        return zscore(values)
    if method == "rank":
        return zscore(_average_ranks(values))
    if method == "none":
        return list(values)
    raise ValueError(f"Unknown standardize method {method!r}; expected 'zscore', 'rank', or 'none'")


def fuse_plm_scores(
    plm_scores: Sequence[Number],
    thermo_scores: Sequence[Number],
    weight: float = 0.20,
    standardize: str = "zscore",
    sign_mode: str = "fixed_pos",
    *,
    return_details: bool = False,
) -> Union[List[float], FusionResult]:
    """Zero-shot ungated orthogonal fusion of pLM/MSA scores with ThermoIDP scores.

    Computes `std(plm_scores) + weight * sign_factor * std(thermo_scores)`.
    With the default `weight=0.20`, `standardize="zscore"`, `sign_mode="fixed_pos"`,
    this reproduces the exact ProteinGym v1.3 ungated sequence-only fusion that
    improves ESMC-600M (+0.0107, 5.5 sigma), ESM2-650M (+0.0101, 5.2 sigma), and
    GEMME (+0.0052) across all 217 assays with zero DMS labels.

    Args:
        plm_scores: Base pLM / MSA / structure model scores (one per variant).
        thermo_scores: ThermoIDP scores aligned to `plm_scores`.
        weight: Relative weight on ThermoIDP term (default: 0.20).
        standardize: Standardization mode: `"zscore"` (default), `"rank"`, or `"none"`.
        sign_mode: Polarity alignment mode using strictly unlabeled outputs:
            `"fixed_pos"` (default +1.0), `"unsupervised_sign"`, or `"unsupervised_corr"`.
        return_details: If True, return a `FusionResult` dataclass instead of `List[float]`.

    Returns:
        List of fused scores (or `FusionResult` if `return_details=True`).
    """
    n = len(plm_scores)
    if n != len(thermo_scores):
        raise ValueError(
            f"Length mismatch: len(plm_scores)={n} != len(thermo_scores)={len(thermo_scores)}"
        )
    if n == 0:
        if return_details:
            return FusionResult([], 0.0, 1.0, [], 0.0, 0, 0)
        return []

    if (
        not return_details
        and sign_mode == "fixed_pos"
        and _thermoidp_rs is not None
        and hasattr(_thermoidp_rs, "fuse_plm_scores")
    ):
        return [
            float(v)
            for v in _thermoidp_rs.fuse_plm_scores(
                [float(v) for v in plm_scores],
                [float(v) for v in thermo_scores],
                weight=float(weight),
                standardize=standardize,
            )
        ]

    plm_clean = _fill_nan_with_median(plm_scores)
    th_clean = _fill_nan_with_median(thermo_scores)
    zb = _standardize(plm_clean, standardize)
    zt = _standardize(th_clean, standardize)

    r_bt = spearman_correlation(plm_clean, th_clean)
    if sign_mode == "fixed_pos":
        sign_factor = 1.0
    elif sign_mode == "unsupervised_sign":
        sign_factor = 1.0 if r_bt >= 0.0 else -1.0
    elif sign_mode == "unsupervised_corr":
        sign_factor = r_bt
    else:
        raise ValueError(
            f"Unknown sign_mode {sign_mode!r}; expected 'fixed_pos', 'unsupervised_sign', or 'unsupervised_corr'"
        )

    coeff = float(weight) * sign_factor
    fused = [b + coeff * t for b, t in zip(zb, zt)]

    if return_details:
        gates = [1.0] * n
        return FusionResult(
            scores=fused,
            r_bt=r_bt,
            sign_factor=sign_factor,
            gate_weights=gates,
            mean_gate=1.0,
            n_gated_variants=n,
            n_untouched_variants=0,
        )
    return fused


def fuse_af2_gated(
    plm_scores: Sequence[Number],
    thermo_scores: Sequence[Number],
    plddt_scores: Sequence[Optional[Number]],
    *,
    alpha: float = 0.70,
    plddt_cutoff: float = 75.0,
    plddt_scale: float = 25.0,
    sign_mode: str = "unsupervised_corr",
    gate_mode: str = "per_mutant",
    assay_plddt_cutoff: float = 70.0,
    missing_plddt_default: float = 85.0,
    return_details: bool = False,
) -> Union[List[float], FusionResult]:
    """Zero-shot AlphaFold2-pLDDT confidence-gated fusion (`AF2Mut_corr`).

    Applies ThermoIDP perturbations selectively at low-pLDDT positions while
    setting zero physics weight (`w_dis == 0.0`) at high-confidence sites
    (`pLDDT >= plddt_cutoff`), preserving within-assay z-score standardization
    of the base model scores (`s_fused(v) = z(plm)(v)`):

        `w_dis(v) = clip((plddt_cutoff - pLDDT(v)) / plddt_scale, 0.0, 1.0)`
        `s_fused(v) = z(plm)(v) + alpha * sign_factor * w_dis(v) * z(thermo)(v)`

    With default parameters (`alpha=0.70`, `plddt_cutoff=75.0`, `plddt_scale=25.0`,
    `sign_mode="unsupervised_corr"`, `gate_mode="per_mutant"`), this reproduces
    the exact `AF2Mut_corr` fusion yielding positive all-217 point estimates
    across 6/6 diverse ProteinGym v1.3 baselines (grouped 95% CIs strictly > 0
    for 3/6 and crossing zero for 3/6) with zero DMS labels.

    Args:
        plm_scores: Base model variant scores.
        thermo_scores: ThermoIDP variant scores.
        plddt_scores: Per-variant mean WT AlphaFold2 pLDDT (0-100) at mutated
            position(s). None/NaN values default conservatively to
            `missing_plddt_default` (85.0, folded no-op).
        alpha: Disorder-gated coupling strength (default: 0.70).
        plddt_cutoff: Upper pLDDT threshold above which gate is identically 0 (default: 75.0).
        plddt_scale: Transition width below `plddt_cutoff` (default: 25.0 -> full weight at pLDDT <= 50).
        sign_mode: Unlabeled sign alignment (`"unsupervised_corr"`, `"unsupervised_sign"`, `"fixed_pos"`).
        gate_mode: `"per_mutant"` (default `AF2Mut_corr`) or `"assay"` (fraction with pLDDT < `assay_plddt_cutoff`).
        assay_plddt_cutoff: Threshold used only when `gate_mode="assay"` (default: 70.0).
        missing_plddt_default: Conservative fallback pLDDT when missing/NaN (default: 85.0).
        return_details: If True, return a `FusionResult` dataclass.

    Returns:
        List of fused scores (or `FusionResult` if `return_details=True`).
    """
    n = len(plm_scores)
    if n != len(thermo_scores) or n != len(plddt_scores):
        raise ValueError(
            f"Length mismatch: plm={n}, thermo={len(thermo_scores)}, plddt={len(plddt_scores)}"
        )
    if plddt_scale <= 0.0:
        raise ValueError(f"plddt_scale must be positive, got {plddt_scale}")
    if n == 0:
        if return_details:
            return FusionResult([], 0.0, 0.0, [], 0.0, 0, 0)
        return []

    if (
        not return_details
        and gate_mode == "per_mutant"
        and math.isclose(missing_plddt_default, 85.0, abs_tol=1e-12)
        and _thermoidp_rs is not None
        and hasattr(_thermoidp_rs, "fuse_af2_gated")
    ):
        return [
            float(v)
            for v in _thermoidp_rs.fuse_af2_gated(
                [float(v) for v in plm_scores],
                [float(v) for v in thermo_scores],
                [None if p is None else float(p) for p in plddt_scores],
                alpha=float(alpha),
                plddt_cutoff=float(plddt_cutoff),
                plddt_scale=float(plddt_scale),
                sign_mode=sign_mode,
                gate_mode=gate_mode,
            )
        ]

    plm_clean = _fill_nan_with_median(plm_scores)
    th_clean = _fill_nan_with_median(thermo_scores)
    zb = zscore(plm_clean)
    zt = zscore(th_clean)

    r_bt = spearman_correlation(plm_clean, th_clean)
    if sign_mode == "unsupervised_corr":
        sign_factor = r_bt
    elif sign_mode == "unsupervised_sign":
        sign_factor = 1.0 if r_bt >= 0.0 else -1.0
    elif sign_mode == "fixed_pos":
        sign_factor = 1.0
    else:
        raise ValueError(
            f"Unknown sign_mode {sign_mode!r}; expected 'unsupervised_corr', 'unsupervised_sign', or 'fixed_pos'"
        )

    clean_plddt: List[float] = []
    valid_plddt: List[float] = []
    for p in plddt_scores:
        if p is None or not math.isfinite(float(p)):
            clean_plddt.append(float(missing_plddt_default))
        else:
            pf = float(p)
            clean_plddt.append(pf)
            valid_plddt.append(pf)

    if gate_mode == "per_mutant":
        inv_scale = 1.0 / float(plddt_scale)
        gates = [
            max(0.0, min(1.0, (plddt_cutoff - p) * inv_scale))
            for p in clean_plddt
        ]
    elif gate_mode == "assay":
        g_val = (
            sum(1.0 for p in valid_plddt if p < assay_plddt_cutoff) / len(valid_plddt)
            if valid_plddt
            else 0.0
        )
        gates = [g_val] * n
    else:
        raise ValueError(f"Unknown gate_mode {gate_mode!r}; expected 'per_mutant' or 'assay'")

    coeff = float(alpha) * sign_factor
    fused = [
        b if g == 0.0 else b + coeff * g * t
        for b, t, g in zip(zb, zt, gates)
    ]

    if return_details:
        n_untouched = sum(1 for g in gates if g == 0.0)
        return FusionResult(
            scores=fused,
            r_bt=r_bt,
            sign_factor=sign_factor,
            gate_weights=gates,
            mean_gate=sum(gates) / n,
            n_gated_variants=n - n_untouched,
            n_untouched_variants=n_untouched,
        )
    return fused
