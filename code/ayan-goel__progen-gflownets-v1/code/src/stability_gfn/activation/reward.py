"""Fixed activation preference and inherited IDR eligibility, without model calls.

Calibration uses only the prespecified original-ProGen training pool. The returned
log factor multiplies the immutable ProGen prior in log space; it is already
weighted by beta and must not be multiplied by beta again in trajectory balance.
"""

import math
from dataclasses import dataclass

import numpy as np

ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")


@dataclass(frozen=True)
class ActivationRewardConfig:
    """Fixed engineering choices; scores are proxies, not biological probabilities."""

    tail_length: int = 53
    beta: float = 2.0
    disorder_cutoff: float = 0.5
    minimum_disordered_fraction: float = 0.8
    disorder_deficit_scale: float = 0.2
    disorder_penalty: float = 2.5

    def __post_init__(self):
        if type(self.tail_length) is not int or self.tail_length != 53:
            raise ValueError("PADDLE activation requires native 53-residue tails.")
        if not math.isfinite(self.beta) or self.beta < 0:
            raise ValueError("beta must be finite and nonnegative.")
        for name in ("disorder_cutoff", "minimum_disordered_fraction"):
            value = getattr(self, name)
            if not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(f"{name} must lie in [0, 1].")
        for name in ("disorder_deficit_scale", "disorder_penalty"):
            value = getattr(self, name)
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive.")


def calibrate_activation(scores, iqr_floor=1.0):
    """Freeze median/IQR scaling from the declared training-only prior pool.

    Sorting and the explicit linear quantile convention make the result invariant
    to input order. An IQR floor of one PADDLE Z-score unit prevents a concentrated
    prior pool from magnifying tiny score differences. This is a fixed engineering
    guard, not an estimate of assay noise. Do not call on final samples or refit
    after inspecting the withheld evaluator.
    """
    values = np.asarray(scores, dtype=np.float64)
    if values.ndim != 1 or len(values) < 2 or not np.isfinite(values).all():
        raise ValueError("Calibration requires at least two finite scalar scores.")
    if not math.isfinite(iqr_floor) or iqr_floor <= 0:
        raise ValueError("iqr_floor must be finite and positive.")
    values = np.sort(values)
    lower, center, upper = np.quantile(values, [0.25, 0.5, 0.75], method="linear")
    raw_iqr = float(upper - lower)
    if not np.isfinite([lower, center, upper, raw_iqr]).all():
        raise ValueError("Calibration score range exceeds finite numeric precision.")
    return {
        "center": float(center),
        "scale": max(raw_iqr, float(iqr_floor)),
        "q25": float(lower),
        "q75": float(upper),
        "raw_iqr": raw_iqr,
        "iqr_floor": float(iqr_floor),
        "count": len(values),
        "method": "training_prior_median_and_linear_iqr",
    }


def activation_reward(
    tails, paddle_scores, disorder_scores, calibration, settings=None
):
    """Return detached NumPy log weights and complete-tail diagnostics.

    u = tanh((PADDLE - center) / scale),
    log factor = beta * (u - 1) - penalty * disorder shortfall / deficit scale.
    The activation contribution lies in [-2*beta, 0]. The property factor is
    strictly positive mathematically and never exceeds one. No charge targets
    remain. Disorder eligibility preserves the historical strict residue cutoff
    and inclusive fraction threshold; mean disorder is a diagnostic only.
    """
    settings = settings or ActivationRewardConfig()
    if isinstance(tails, str):
        raise TypeError("Supply a collection of generated tails.")
    tails = list(tails)
    for index, tail in enumerate(tails):
        if (
            not isinstance(tail, str)
            or len(tail) != settings.tail_length
            or set(tail) - ALPHABET
        ):
            raise ValueError(f"Tail {index} must be a canonical native 53-mer.")
    scores = np.asarray(paddle_scores, dtype=np.float64)
    disorder = np.asarray(disorder_scores, dtype=np.float64)
    if scores.shape != (len(tails),) or not np.isfinite(scores).all():
        raise ValueError("Need one finite PADDLE score per tail.")
    if disorder.shape != (len(tails), settings.tail_length):
        raise ValueError("Need one isolated-tail disorder score per residue.")
    if not np.isfinite(disorder).all() or np.any((disorder < 0) | (disorder > 1)):
        raise ValueError("Disorder scores must be finite and in [0, 1].")
    center = calibration["center"]
    scale = calibration["scale"]
    if not math.isfinite(center) or not math.isfinite(scale) or scale <= 0:
        raise ValueError(
            "Frozen activation calibration must have a finite positive scale."
        )
    # Finite extreme inputs may overflow the difference; tanh's correct limiting
    # value is still +/-1. This is saturation, not clipping ordinary predictions.
    with np.errstate(over="ignore"):
        activation_utility = np.tanh((scores - center) / scale)
    disorder_fraction = (disorder > settings.disorder_cutoff).mean(axis=1)
    disorder_pass = disorder_fraction >= settings.minimum_disordered_fraction
    violations = (
        np.maximum(settings.minimum_disordered_fraction - disorder_fraction, 0)
        / settings.disorder_deficit_scale
    )
    log_factor = settings.beta * (activation_utility - 1)
    log_factor -= settings.disorder_penalty * violations
    if not np.isfinite(log_factor).all():
        raise ValueError("Activation reward produced nonfinite log weights.")
    return {
        "log_factor": log_factor,
        "activation_utility": activation_utility,
        "disorder_mean": disorder.mean(axis=1),
        "disorder_fraction": disorder_fraction,
        "disorder_pass": disorder_pass,
        "violations": violations,
    }
