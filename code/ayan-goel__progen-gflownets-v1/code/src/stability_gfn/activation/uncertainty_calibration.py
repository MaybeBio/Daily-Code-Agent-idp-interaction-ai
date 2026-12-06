"""Finite-sample calibration of predicted disorder under a fixed reward family.

Clips and the beta grid are frozen before acquisition. Empirical Bernstein
bounds cover every prompt/grid point before choosing coefficients. Independent
validation bounds predicted quality; KL, ESS and gain remain empirical screens.
No model, evaluator or production trainer is imported here.
"""

import copy
import math
from numbers import Real

import numpy as np

from .constrained_reward import ConstrainedRewardConfig

METHOD = "uncertainty_bounded_prompt_local_v1"
TOLERANCE = 1e-12
BOUND_SOURCE = "https://www.cs.mcgill.ca/~colt2009/papers/012.pdf"


def validate_settings(settings):
    """Require a fixed finite family and explicit family error allocations."""
    if set(settings) != {
        "beta_grid",
        "calibration_error_probability",
        "validation_error_probability",
    }:
        raise ValueError("Unexpected uncertainty-calibration settings")
    grid = settings["beta_grid"]
    if not isinstance(grid, list) or len(grid) < 2:
        raise ValueError("Need a fixed beta grid with at least two points")
    for value in grid:
        if (
            isinstance(value, bool)
            or not isinstance(value, Real)
            or not math.isfinite(value)
        ):
            raise ValueError("Beta grid must contain finite numbers")
    if grid[0] != 0 or any(left >= right for left, right in zip(grid, grid[1:])):
        raise ValueError("Beta grid must start at zero and increase strictly")
    for name in ("calibration_error_probability", "validation_error_probability"):
        value = settings[name]
        if isinstance(value, bool) or not isinstance(value, Real) or not 0 < value < 1:
            raise ValueError("Family error probabilities must lie in (0, 1)")
    if (
        settings["calibration_error_probability"]
        + settings["validation_error_probability"]
        >= 1
    ):
        raise ValueError("Combined error allocation must be below one")


def mean_bounds(values, direction_error):
    """Maurer-Pontil (2009), Theorem 4, for bounded IID observations.

    Each direction has failure probability at most direction_error. The caller
    allocates both directions separately when using the complete interval. The
    additive term remains positive even when no failures were observed.
    """
    values = np.asarray(values, dtype=np.float64)
    if (
        values.ndim != 1
        or len(values) < 2
        or not np.isfinite(values).all()
        or np.any((values < 0) | (values > 1))
        or not 0 < direction_error < 1
    ):
        raise ValueError(
            "Need at least two bounded observations and a valid error allocation"
        )
    logarithm = math.log(2 / direction_error)
    radius = math.sqrt(2 * float(values.var(ddof=1)) * logarithm / len(values))
    radius += 7 * logarithm / (3 * (len(values) - 1))
    mean = float(values.mean())
    return {
        "mean": mean,
        "lower": max(0.0, mean - radius),
        "upper": min(1.0, mean + radius),
        "radius": radius,
    }


def _group_rows(rows, reward_settings):
    """Validate scorer arrays and prior sampling; do not deduplicate tails."""
    groups = {}
    identities = set()
    for row in rows:
        if any("adhunter" in str(key).lower() for key in row):
            raise ValueError("Evaluator outcomes are forbidden calibration inputs")
        if row.get("arm") != "prior" or "source_proposal_log_policy" in row:
            raise ValueError("Only unselected original-prior draws are allowed")
        identity = row.get("id")
        if not isinstance(identity, str) or identity in identities:
            raise ValueError("Each sampled draw needs its own identity")
        identities.add(identity)
        index = row.get("prompt_index")
        if (
            type(index) is not int
            or index < 0
            or not isinstance(row.get("prompt_id"), str)
        ):
            raise ValueError("Invalid prompt identity")
        for key in ("paddle_score", "log_prior", "log_policy"):
            value = row.get(key)
            if (
                isinstance(value, bool)
                or not isinstance(value, Real)
                or not math.isfinite(value)
            ):
                raise ValueError(f"Invalid {key}")
        if row["log_prior"] != row["log_policy"] or row["log_prior"] > 0:
            raise ValueError("Expected identical original-prior path probabilities")
        disorder = np.asarray(row.get("disorder_scores"), dtype=float)
        if (
            disorder.shape != (reward_settings.tail_length,)
            or not np.isfinite(disorder).all()
            or np.any((disorder < 0) | (disorder > 1))
        ):
            raise ValueError("Need native per-residue disorder scores")
        eligible = (
            float((disorder > reward_settings.disorder_cutoff).mean())
            >= reward_settings.minimum_disordered_fraction
        )
        if "disorder_pass" in row and (
            type(row["disorder_pass"]) is not bool or row["disorder_pass"] != eligible
        ):
            raise ValueError("Stored eligibility disagrees with residue predictions")
        groups.setdefault(str(index), []).append(row)
    if not groups or any(len(group) < 2 for group in groups.values()):
        raise ValueError("Need at least two prior draws for every prompt")
    if any(len({row["prompt_id"] for row in group}) != 1 for group in groups.values()):
        raise ValueError("Prompt indices map to inconsistent identities")
    return groups


def prepare_design(original_calibration, original_training_rows, settings):
    """Freeze transforms from old training data, independently of fresh draws."""
    validate_settings(settings)
    reward_settings = ConstrainedRewardConfig(**original_calibration["settings"])
    if settings["beta_grid"][-1] > reward_settings.beta_ceiling:
        raise ValueError("Grid exceeds the inherited beta ceiling")
    center, scale = original_calibration["center"], original_calibration["scale"]
    if not math.isfinite(center) or not math.isfinite(scale) or scale <= 0:
        raise ValueError("Invalid inherited utility transform")
    if any(row.get("split") != "train" for row in original_training_rows):
        raise ValueError("Clip design requires original training rows")
    groups = _group_rows(original_training_rows, reward_settings)
    if set(groups) != set(original_calibration["per_prompt"]):
        raise ValueError("Design prompt panel differs from original calibration")
    per_prompt = {}
    for index, group in groups.items():
        lower, upper = np.quantile(
            [row["paddle_score"] for row in group],
            [reward_settings.lower_quantile, reward_settings.upper_quantile],
            method="linear",
        )
        per_prompt[index] = {
            "prompt_id": group[0]["prompt_id"],
            "clip_lower": float(lower),
            "clip_upper": float(upper),
            "design_draws": len(group),
        }
    return {
        "method": METHOD,
        "production_supported": False,
        "center": center,
        "scale": scale,
        "reward_settings": copy.deepcopy(original_calibration["settings"]),
        "calibration_settings": copy.deepcopy(settings),
        "per_prompt": per_prompt,
        "clip_source": "original_training_bank_before_fresh_acquisition",
        "bound_source": BOUND_SOURCE,
    }


def _inputs(rows, design, settings):
    validate_settings(settings)
    if design.get("method") != METHOD or design["calibration_settings"] != settings:
        raise ValueError("Frozen design/settings mismatch")
    reward_settings = ConstrainedRewardConfig(**design["reward_settings"])
    groups = _group_rows(rows, reward_settings)
    if set(groups) != set(design["per_prompt"]):
        raise ValueError("Every fixed prompt must be present")
    arrays = {}
    for index, group in groups.items():
        record = design["per_prompt"][index]
        if group[0]["prompt_id"] != record["prompt_id"]:
            raise ValueError("Fixed prompt identity changed")
        scores = np.asarray([row["paddle_score"] for row in group])
        disorder = np.asarray([row["disorder_scores"] for row in group])
        eligible = (disorder > reward_settings.disorder_cutoff).mean(
            axis=1
        ) >= reward_settings.minimum_disordered_fraction
        utility = (
            np.clip(scores, record["clip_lower"], record["clip_upper"])
            - design["center"]
        ) / design["scale"]
        upper = (record["clip_upper"] - design["center"]) / design["scale"]
        arrays[index] = (scores, eligible, utility, upper)
    return reward_settings, groups, arrays


def _quality(passing_mass, failing_mass, penalty):
    if passing_mass <= 0:
        return 0.0
    if failing_mass <= 0:
        return 1.0
    log_odds = math.log(passing_mass) - math.log(failing_mass) + penalty
    return float(np.exp(-np.logaddexp(0.0, -log_odds)))


def _metrics(scores, eligible, utility, upper, beta, penalty, settings):
    factors = beta * (utility - upper) - penalty * (~eligible)
    log_z = float(np.logaddexp.reduce(factors) - math.log(len(factors)))
    weights = np.exp(factors - log_z) / len(factors)
    ess = float(1 / (weights @ weights))
    kl = max(0.0, float(weights @ factors - log_z))
    gain = float(weights @ utility - utility.mean())
    required_ess = max(
        settings.minimum_ess, settings.minimum_ess_fraction * len(factors)
    )
    checks = {
        "empirical_kl_within_budget": kl <= settings.max_kl + TOLERANCE,
        "empirical_ess_supported": ess >= required_ess - TOLERANCE,
        "empirical_utility_gain_sufficient": gain
        >= settings.minimum_activation_gain - TOLERANCE,
    }
    return {
        "count": len(factors),
        "quality": float(weights @ eligible),
        "prior_quality": float(eligible.mean()),
        "kl": kl,
        "ess": ess,
        "ess_fraction": ess / len(factors),
        "required_ess": required_ess,
        "clipped_utility_gain": gain,
        "target_raw_paddle": float(weights @ scores),
        "prior_raw_paddle": float(scores.mean()),
        "maximum_weight": float(weights.max()),
        "empirical_checks": checks,
    }


def calibrate_target(fresh_calibration_rows, design, settings):
    """Select the strongest feasible grid beta after simultaneous mass bounds.

    The union bound covers G lower and B upper for all prompts and grid points.
    It also covers the data-dependent penalty, since its algebra uses those same
    uniform bounds. Other calibration screens do not acquire confidence guarantees.
    """
    reward_settings, groups, arrays = _inputs(fresh_calibration_rows, design, settings)
    grid = settings["beta_grid"]
    direction_error = settings["calibration_error_probability"] / (
        2 * len(groups) * len(grid)
    )
    result = {
        "method": METHOD,
        "production_supported": False,
        "design": copy.deepcopy(design),
        "screen_passed": True,
        "reasons": [],
        "per_prompt": {},
        "confidence": {
            "family_error_probability": settings["calibration_error_probability"],
            "directions": 2 * len(groups) * len(grid),
            "direction_error_probability": direction_error,
            "simultaneously_covered_bounds": [
                "passing_mass.lower",
                "failing_mass.upper",
            ],
        },
    }
    desired = reward_settings.target_disorder_pass
    for index, (scores, eligible, utility, upper) in arrays.items():
        candidates = []
        selected = None
        for beta in grid:
            activity = np.exp(beta * (utility - upper))
            good = mean_bounds(activity * eligible, direction_error)
            bad = mean_bounds(activity * (~eligible), direction_error)
            point = {
                "beta": beta,
                "passing_mass": good,
                "failing_mass": bad,
                "screen_passed": False,
                "reasons": [],
                "penalty": None,
            }
            if good["lower"] <= 0:
                point["reasons"].append(
                    "Passing reward mass has no positive lower bound"
                )
            else:
                penalty = max(
                    0.0,
                    math.log(bad["upper"])
                    - math.log(good["lower"])
                    + math.log(desired / (1 - desired)),
                )
                point["penalty"] = penalty
                point["quality_lower_bound"] = _quality(
                    good["lower"], bad["upper"], penalty
                )
                point["metrics"] = _metrics(
                    scores, eligible, utility, upper, beta, penalty, reward_settings
                )
                point["reasons"].extend(
                    name
                    for name, passed in point["metrics"]["empirical_checks"].items()
                    if not passed
                )
                if point["quality_lower_bound"] < desired - TOLERANCE:
                    point["reasons"].append("Numerical quality bound failed")
                point["screen_passed"] = not point["reasons"]
                if point["screen_passed"]:
                    selected = point
            candidates.append(point)
        prompt_id = design["per_prompt"][index]["prompt_id"]
        result["per_prompt"][index] = {
            "prompt_id": prompt_id,
            "selected": copy.deepcopy(selected),
            "candidates": candidates,
            "screen_passed": selected is not None,
        }
        if selected is None:
            result["reasons"].append(
                f"{prompt_id}: no supported grid coefficient meets every calibration screen"
            )
    result["screen_passed"] = not result["reasons"]
    return result


def validate_target(fresh_validation_rows, target, settings):
    """Assess one frozen target once; validation never adjusts its coefficients."""
    if target.get("method") != METHOD or target.get("screen_passed") is not True:
        raise ValueError("Validation requires a successful frozen calibration")
    design = target["design"]
    reward_settings, groups, arrays = _inputs(fresh_validation_rows, design, settings)
    direction_error = settings["validation_error_probability"] / (4 * len(groups))
    result = {
        "status": "passed",
        "screen_passed": True,
        "reasons": [],
        "per_prompt": {},
        "automatic_training_approval": False,
        "confidence": {
            "family_error_probability": settings["validation_error_probability"],
            "directions": 4 * len(groups),
            "direction_error_probability": direction_error,
            "simultaneously_covered_bounds": [
                "passing_mass.lower",
                "passing_mass.upper",
                "failing_mass.lower",
                "failing_mass.upper",
            ],
        },
        "interpretation": "Predicted-quality confidence bounds under IID original-prior draws; KL, ESS and gain are empirical screens, not simultaneous guarantees. No biological validation or model-fitting claim.",
    }
    for index, (scores, eligible, utility, upper) in arrays.items():
        selected = target["per_prompt"][index]["selected"]
        beta, penalty = selected["beta"], selected["penalty"]
        if (
            not math.isfinite(beta)
            or not math.isfinite(penalty)
            or beta not in settings["beta_grid"]
            or penalty < 0
        ):
            raise ValueError("Invalid frozen coefficients")
        activity = np.exp(beta * (utility - upper))
        good = mean_bounds(activity * eligible, direction_error)
        bad = mean_bounds(activity * (~eligible), direction_error)
        lower = _quality(good["lower"], bad["upper"], penalty)
        upper_quality = _quality(good["upper"], bad["lower"], penalty)
        metrics = _metrics(
            scores, eligible, utility, upper, beta, penalty, reward_settings
        )
        quality_status = (
            "supported"
            if lower >= reward_settings.target_disorder_pass - TOLERANCE
            else "violated"
            if upper_quality < reward_settings.target_disorder_pass - TOLERANCE
            else "inconclusive"
        )
        empirical_pass = all(metrics["empirical_checks"].values())
        status = (
            "failed"
            if quality_status == "violated" or not empirical_pass
            else "passed"
            if quality_status == "supported"
            else "inconclusive"
        )
        prompt_id = design["per_prompt"][index]["prompt_id"]
        result["per_prompt"][index] = {
            "prompt_id": prompt_id,
            "status": status,
            "quality_status": quality_status,
            "quality_interval": [lower, upper_quality],
            "passing_mass": good,
            "failing_mass": bad,
            "metrics": metrics,
            "beta": beta,
            "penalty": penalty,
        }
        if status != "passed":
            result["reasons"].append(
                f"{prompt_id}: {status}; quality {quality_status}, empirical screens {'pass' if empirical_pass else 'fail'}"
            )
            if status == "failed" or result["status"] != "failed":
                result["status"] = status
    result["screen_passed"] = result["status"] == "passed"
    return result
