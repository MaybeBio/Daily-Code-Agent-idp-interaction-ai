"""Training-only calibration of one fixed, constrained activation target.

The finite prior bank supplies Monte Carlo estimates, not guarantees about the
full sequence distribution. No evaluator predictions enter this module. Each
prompt gets the strongest supported activation tilt within declared quality,
reverse-KL and importance-weight ESS budgets; the result is frozen before fit.
"""

import math
from dataclasses import asdict, dataclass
from numbers import Real

import numpy as np

from .reward import ALPHABET, calibrate_activation

METHOD = "training_prior_constrained_linear_clipped_v1"


@dataclass(frozen=True)
class ConstrainedRewardConfig:
    """Engineering operating points, not biological activity thresholds."""

    tail_length: int = 53
    disorder_cutoff: float = 0.5
    minimum_disordered_fraction: float = 0.8
    target_disorder_pass: float = 0.95
    max_kl: float = 1.0
    minimum_ess: int = 32
    minimum_ess_fraction: float = 0.125
    lower_quantile: float = 0.01
    upper_quantile: float = 0.99
    beta_ceiling: float = 32.0
    minimum_activation_gain: float = 0.25

    def __post_init__(self):
        if type(self.tail_length) is not int or self.tail_length != 53:
            raise ValueError("PADDLE activation requires native 53-residue tails.")
        if type(self.minimum_ess) is not int or self.minimum_ess < 1:
            raise ValueError("minimum_ess must be a positive integer.")
        for name, value in asdict(self).items():
            if isinstance(value, bool) or not isinstance(value, Real):
                raise ValueError(f"{name} must be a finite number.")
            if not math.isfinite(value):
                raise ValueError(f"{name} must be a finite number.")
        for name in ("disorder_cutoff", "minimum_disordered_fraction"):
            if not 0 <= getattr(self, name) <= 1:
                raise ValueError(f"{name} must lie in [0, 1].")
        if not 0 < self.target_disorder_pass < 1:
            raise ValueError("target_disorder_pass must lie strictly between 0 and 1.")
        if not 0 < self.minimum_ess_fraction <= 1:
            raise ValueError("minimum_ess_fraction must lie in (0, 1].")
        if not 0 <= self.lower_quantile < self.upper_quantile <= 1:
            raise ValueError("Require 0 <= lower_quantile < upper_quantile <= 1.")
        if self.max_kl <= 0 or self.beta_ceiling <= 0:
            raise ValueError("max_kl and beta_ceiling must be positive.")
        if self.minimum_activation_gain < 0:
            raise ValueError("minimum_activation_gain must be nonnegative.")


def _predictions(paddle_scores, disorder_scores, prompt_indices, settings):
    scores = np.asarray(paddle_scores, dtype=np.float64)
    disorder = np.asarray(disorder_scores, dtype=np.float64)
    indices = np.asarray(prompt_indices)
    if scores.ndim != 1 or not np.isfinite(scores).all():
        raise ValueError("Need one finite PADDLE score per tail.")
    if disorder.shape != (len(scores), settings.tail_length):
        raise ValueError("Need one isolated-tail disorder score per residue.")
    if not np.isfinite(disorder).all() or np.any((disorder < 0) | (disorder > 1)):
        raise ValueError("Disorder scores must be finite and in [0, 1].")
    if (
        indices.shape != scores.shape
        or not np.issubdtype(indices.dtype, np.integer)
        or np.any(indices < 0)
    ):
        raise ValueError("Need one nonnegative integer prompt index per tail.")
    fractions = (disorder > settings.disorder_cutoff).mean(axis=1)
    return scores, disorder, indices, fractions


def _utility(scores, calibration):
    values = (
        np.clip(scores, calibration["clip_lower"], calibration["clip_upper"])
        - calibration["center"]
    ) / calibration["scale"]
    if not np.isfinite(values).all():
        raise ValueError("Calibrated activation utility must be finite.")
    return values


def _target(utility, eligible, beta, target_quality):
    """Solve the failure multiplier exactly for a proposed activation pressure."""
    # Subtracting a constant avoids exponent overflow and changes only log Z.
    activity = beta * (utility - utility.max())
    log_good = float(np.logaddexp.reduce(activity[eligible]))
    log_bad = (
        float(np.logaddexp.reduce(activity[~eligible]))
        if (~eligible).any()
        else -math.inf
    )
    penalty = max(
        0.0, log_bad - log_good + math.log(target_quality / (1 - target_quality))
    )
    log_factor = activity - penalty * (~eligible)
    log_z = float(np.logaddexp.reduce(log_factor) - math.log(len(utility)))
    weights = np.exp(log_factor - log_z) / len(utility)
    return weights, {
        "beta": float(beta),
        "penalty": float(penalty),
        "quality": float(weights @ eligible),
        "kl": max(0.0, float(weights @ (log_factor - log_z))),
        "ess": float(1 / (weights @ weights)),
        "maximum_sample_weight": float(weights.max()),
    }


def calibrate_constrained_activation(
    paddle_scores, disorder_scores, prompt_indices, settings, iqr_floor=1.0
):
    """Freeze score range and per-prompt multipliers from prior training draws.

    For beta >= 0, KL is nondecreasing and ESS nonincreasing. With an active
    quality constraint, the eligible/ineligible masses stay fixed and each
    group's conditional distribution is an exponential tilt; without it the
    whole distribution is a tilt. The same monotonicities hold on either side
    of their continuous boundary. This permits a deterministic 64-step bisection.

    Repeated independent prior draws must remain repeated: deduplicating them
    would change the empirical prior measure. Failed screens return reasons so
    callers can save the diagnosis, but cannot be used by the reward function.
    """
    if not isinstance(settings, ConstrainedRewardConfig):
        raise TypeError("settings must be ConstrainedRewardConfig.")
    scores, _, indices, fractions = _predictions(
        paddle_scores, disorder_scores, prompt_indices, settings
    )
    calibration = calibrate_activation(scores, iqr_floor)
    lower, upper = np.quantile(
        np.sort(scores),
        [settings.lower_quantile, settings.upper_quantile],
        method="linear",
    )
    calibration.update(
        method=METHOD,
        clip_lower=float(lower),
        clip_upper=float(upper),
        lower_quantile=settings.lower_quantile,
        upper_quantile=settings.upper_quantile,
        settings=asdict(settings),
        per_prompt={},
        screen_passed=True,
        reasons=[],
    )
    utility = _utility(scores, calibration)
    for prompt_index in np.unique(indices):
        mask = indices == prompt_index
        prompt_scores = scores[mask]
        prompt_eligible = fractions[mask] >= settings.minimum_disordered_fraction
        # A canonical order makes floating-point reductions permutation invariant.
        order = np.lexsort((prompt_eligible.astype(int), prompt_scores))
        prompt_scores = prompt_scores[order]
        prompt_utility = utility[mask][order]
        prompt_eligible = prompt_eligible[order]
        required_ess = max(
            float(settings.minimum_ess), settings.minimum_ess_fraction * len(order)
        )
        record = {
            "count": len(order),
            "eligible_count": int(prompt_eligible.sum()),
            "prior_quality": float(prompt_eligible.mean()),
            "prior_paddle": float(prompt_scores.mean()),
            "prior_utility": float(prompt_utility.mean()),
            "required_ess": required_ess,
            "beta": None,
            "penalty": None,
            "screen_passed": False,
            "reasons": [],
        }
        if not prompt_eligible.any():
            record["reasons"].append(
                "No eligible training examples support the target."
            )
        else:
            weights, metrics = _target(
                prompt_utility, prompt_eligible, 0.0, settings.target_disorder_pass
            )
            if metrics["kl"] > settings.max_kl + 1e-12:
                record["reasons"].append("Quality alone exceeds the KL budget.")
            if metrics["ess"] < required_ess - 1e-12:
                record["reasons"].append("Quality alone has insufficient ESS support.")
            if not record["reasons"]:
                low, high = 0.0, settings.beta_ceiling
                ceiling_weights, ceiling_metrics = _target(
                    prompt_utility, prompt_eligible, high, settings.target_disorder_pass
                )
                if (
                    ceiling_metrics["kl"] <= settings.max_kl
                    and ceiling_metrics["ess"] >= required_ess
                ):
                    weights, metrics = ceiling_weights, ceiling_metrics
                else:
                    for _ in range(64):
                        middle = (low + high) / 2
                        candidate_weights, candidate_metrics = _target(
                            prompt_utility,
                            prompt_eligible,
                            middle,
                            settings.target_disorder_pass,
                        )
                        if (
                            candidate_metrics["kl"] <= settings.max_kl
                            and candidate_metrics["ess"] >= required_ess
                        ):
                            low = middle
                            weights, metrics = candidate_weights, candidate_metrics
                        else:
                            high = middle
            record.update(metrics)
            record["expected_paddle"] = float(weights @ prompt_scores)
            record["expected_utility"] = float(weights @ prompt_utility)
            record["activation_gain"] = (
                record["expected_utility"] - record["prior_utility"]
            )
            if record["activation_gain"] < settings.minimum_activation_gain - 1e-12:
                record["reasons"].append(
                    "Activation gain is below the declared minimum."
                )
            record["screen_passed"] = not record["reasons"]
        calibration["per_prompt"][str(int(prompt_index))] = record
        calibration["reasons"].extend(
            f"Prompt {int(prompt_index)}: {reason}" for reason in record["reasons"]
        )
    calibration["screen_passed"] = not calibration["reasons"]
    return calibration


def constrained_activation_reward(
    tails, paddle_scores, disorder_scores, prompt_indices, calibration, settings
):
    """Apply a successful frozen calibration; never update it from fresh samples.

    log factor = beta_c * (A(x) - A_upper) - lambda_c * 1[disorder fails].
    The subtracted prompt-specific constant only changes Z. All rewards retain
    positive mathematical support; computations stay in finite log space.
    """
    if not isinstance(settings, ConstrainedRewardConfig):
        raise TypeError("settings must be ConstrainedRewardConfig.")
    if isinstance(tails, str):
        raise TypeError("Supply a collection of generated tails.")
    tails = list(tails)
    if any(
        not isinstance(tail, str)
        or len(tail) != settings.tail_length
        or set(tail) - ALPHABET
        for tail in tails
    ):
        raise ValueError("Every tail must be a canonical native 53-mer.")
    scores, disorder, indices, fractions = _predictions(
        paddle_scores, disorder_scores, prompt_indices, settings
    )
    if len(tails) != len(scores):
        raise ValueError("Need one PADDLE score per tail.")
    if (
        calibration.get("method") != METHOD
        or calibration.get("screen_passed") is not True
        or calibration.get("reasons") != []
        or calibration.get("settings") != asdict(settings)
    ):
        raise ValueError("Need a successful frozen calibration with matching settings.")
    for key in ("center", "scale", "clip_lower", "clip_upper"):
        if not isinstance(calibration.get(key), Real) or not math.isfinite(
            calibration[key]
        ):
            raise ValueError(f"Calibration {key} must be finite.")
    if (
        calibration["scale"] <= 0
        or calibration["clip_lower"] > calibration["clip_upper"]
    ):
        raise ValueError("Calibration requires positive scale and ordered clip bounds.")
    utility = _utility(scores, calibration)
    upper_utility = (calibration["clip_upper"] - calibration["center"]) / calibration[
        "scale"
    ]
    eligible = fractions >= settings.minimum_disordered_fraction
    violations = (~eligible).astype(np.float64)
    log_factor = np.empty(len(tails), dtype=np.float64)
    for prompt_index in np.unique(indices):
        record = calibration["per_prompt"].get(str(int(prompt_index)))
        if record is None or record.get("screen_passed") is not True:
            raise ValueError(f"No successful calibration for prompt {prompt_index}.")
        beta, penalty = record["beta"], record["penalty"]
        if (
            not isinstance(beta, Real)
            or not isinstance(penalty, Real)
            or not math.isfinite(beta)
            or not math.isfinite(penalty)
            or not 0 <= beta <= settings.beta_ceiling
            or penalty < 0
        ):
            raise ValueError(
                "Frozen beta and failure penalty must be finite and valid."
            )
        mask = indices == prompt_index
        log_factor[mask] = beta * (utility[mask] - upper_utility)
        log_factor[mask] -= penalty * violations[mask]
    if not np.isfinite(log_factor).all() or np.any(log_factor > 1e-12):
        raise ValueError("Constrained reward produced invalid log weights.")
    return {
        "log_factor": log_factor,
        "activation_utility": utility,
        "disorder_mean": disorder.mean(axis=1),
        "disorder_fraction": fractions,
        "disorder_pass": eligible,
        "violations": violations,
    }
