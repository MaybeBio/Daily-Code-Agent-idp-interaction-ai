"""Compare persistent replay with fixed-bank replay under the same frozen reward.

The two objectives share acquisition within each retention condition. Effects
across conditions therefore describe the complete learning/acquisition loop,
not isolated training updates on an identical sequence pool. Three paired
training seeds are the evidence unit throughout.
"""

import math
from collections import Counter, defaultdict

import numpy as np

from .generation_evaluation import (
    ARMS,
    _repeat_statistics,
    evaluate_generation,
    validate_generation_rows,
)

CONDITIONS = ("no_retention", "retention")
OBJECTIVES = ("gfn", "supervised")
COMPARISON_METRICS = (
    "mean_adhunter_score",
    "disorder_pass_fraction_of_requested",
    "distinct_noncopy_fraction_of_requested",
    "distinct_disorder_noncopy_fraction_of_requested",
    "cluster_fraction_of_requested",
    "eligible_mean_adhunter",
    "eligible_noncopy_mean_adhunter",
)


def validate_retention_rows(rows, config, expected_prompts=None):
    """Check every condition/seed/prompt/arm before any withheld scoring."""
    replicates, prompts = validate_generation_rows(rows)
    if config.get("reward_formulation") != "validated_activation_retention_v1":
        raise ValueError("Expected the validated activation retention study")
    if config.get("conditions") != list(CONDITIONS):
        raise ValueError("Both prespecified retention conditions must be retained")
    names = [item["name"] for item in config["replicates"]]
    if len(names) != 3 or len(set(names)) != 3 or sorted(names) != replicates:
        raise ValueError("Retain all three paired training replicates")
    if {row.get("condition") for row in rows} != set(CONDITIONS):
        raise ValueError("Frozen candidate retention conditions are missing or unknown")
    if expected_prompts is not None and set(prompts) != set(expected_prompts):
        raise ValueError("Frozen candidate prompts differ from the fixed prompt panel")
    requested = config["evaluation_samples_per_prompt"]
    if type(requested) is not int or requested <= 0:
        raise ValueError("The evaluation sample budget must be a positive integer")
    counts = Counter(
        (row["condition"], row["replicate"], row["prompt_id"], row["arm"])
        for row in rows
    )
    for condition in CONDITIONS:
        for replicate in replicates:
            for prompt in prompts:
                for arm in ARMS:
                    observed = counts[(condition, replicate, prompt, arm)]
                    if observed > requested or (
                        arm != "selected" and observed != requested
                    ):
                        raise ValueError(
                            "Frozen candidates violate the condition-specific sample budget"
                        )
    # These are diagnostics on raw draws, never proposal probabilities for a
    # selected distribution. Validate them before launching the final scorer.
    for row in rows:
        if row["arm"] != "selected":
            if "source_proposal_log_policy" in row:
                raise ValueError(
                    "Raw policies cannot use selection-proposal probabilities"
                )
            for name in ("log_policy", "log_prior"):
                value = row.get(name)
                if (
                    isinstance(value, bool)
                    or not isinstance(value, (int, float))
                    or not np.isfinite(value)
                ):
                    raise ValueError(
                        "Raw KL diagnostics require finite policy/prior probabilities"
                    )
    return replicates, prompts


def _mean(values):
    return float(np.mean(values)) if values else None


def _equal_prompt(values):
    """Do not discard a fixed prompt when a conditional subset is empty."""
    return (
        _mean(values) if values and all(value is not None for value in values) else None
    )


def _difference(left, right):
    return left - right if left is not None and right is not None else None


def _diagnostics(rows, scores, training_tails, config, repeats, prompts, target=None):
    grouped = defaultdict(list)
    clip_bounds = {}
    for row in rows:
        grouped[
            (row["condition"], row["replicate"], row["arm"], row["prompt_id"])
        ].append(row)
        if target is not None and row["prompt_id"] not in clip_bounds:
            bounds = target["design"]["per_prompt"][str(row["prompt_index"])]
            if bounds["prompt_id"] != row["prompt_id"]:
                raise ValueError(
                    "Target clipping bounds do not match candidate prompts"
                )
            lower, upper = bounds["clip_lower"], bounds["clip_upper"]
            if not np.isfinite([lower, upper]).all() or lower >= upper:
                raise ValueError("Target clipping bounds must be finite and ordered")
            clip_bounds[row["prompt_id"]] = (lower, upper)
    result = {}
    for condition in CONDITIONS:
        result[condition] = {}
        for repeat in repeats:
            result[condition][repeat] = {}
            for arm in ARMS:
                per_prompt = {}
                for prompt in prompts:
                    selected = grouped[(condition, repeat, arm, prompt)]
                    eligible = [row for row in selected if row["disorder_pass"]]
                    noncopy = [
                        row for row in eligible if row["tail"] not in training_tails
                    ]
                    point = {
                        "requested": config["evaluation_samples_per_prompt"],
                        "emitted": len(selected),
                        "eligible": len(eligible),
                        "eligible_noncopy": len(noncopy),
                        "eligible_mean_adhunter": _mean(
                            [scores[row["id"]] for row in eligible]
                        ),
                        "eligible_noncopy_mean_adhunter": _mean(
                            [scores[row["id"]] for row in noncopy]
                        ),
                        "paddle_below_calibrated_range_fraction": None,
                        "paddle_above_calibrated_range_fraction": None,
                        "calibrated_paddle_range": None,
                        "kl_to_prior": None,
                    }
                    if target is not None:
                        lower, upper = clip_bounds[prompt]
                        point["calibrated_paddle_range"] = [lower, upper]
                        point["paddle_below_calibrated_range_fraction"] = _mean(
                            [row["paddle_score"] < lower for row in selected]
                        )
                        point["paddle_above_calibrated_range_fraction"] = _mean(
                            [row["paddle_score"] > upper for row in selected]
                        )
                    if arm != "selected":
                        log_ratios = [
                            row["log_policy"] - row["log_prior"] for row in selected
                        ]
                        estimate = _mean(log_ratios)
                        point["kl_to_prior"] = {
                            "estimate_nats": estimate,
                            "monte_carlo_standard_error": float(
                                np.std(log_ratios, ddof=1)
                            )
                            / math.sqrt(len(log_ratios))
                            if len(log_ratios) > 1
                            else None,
                            "target_budget_nats": config["reward"]["max_kl"],
                            "within_budget_point_estimate": estimate
                            <= config["reward"]["max_kl"],
                        }
                    per_prompt[prompt] = point
                summary = {
                    name: _equal_prompt([point[name] for point in per_prompt.values()])
                    for name in (
                        "eligible_mean_adhunter",
                        "eligible_noncopy_mean_adhunter",
                        "paddle_below_calibrated_range_fraction",
                        "paddle_above_calibrated_range_fraction",
                    )
                }
                summary["prompts_with_eligible_outputs"] = sum(
                    point["eligible"] > 0 for point in per_prompt.values()
                )
                summary["all_prompts_within_kl_budget_point_estimate"] = (
                    all(
                        point["kl_to_prior"]["within_budget_point_estimate"]
                        for point in per_prompt.values()
                    )
                    if arm != "selected"
                    else None
                )
                result[condition][repeat][arm] = {
                    "equal_prompt": summary,
                    "per_prompt": per_prompt,
                }
    return result


def evaluate_retention(
    rows, scores, training_tails, *, config, reference_tails=(), target=None
):
    """Compute paired retention effects, objective contrasts and their interaction.

    A temporary condition-qualified replicate key lets the existing evaluator
    compute nearest-reference identities once for the entire candidate panel.
    It is then split back into the actual three paired repeats. The six temporary
    groups are never interpreted as six independent training replicates.
    """
    repeats, prompts = validate_retention_rows(rows, config)
    training_tails = set(training_tails)
    qualified = [
        {**row, "replicate": f"{row['condition']}/{row['replicate']}"} for row in rows
    ]
    joint = evaluate_generation(
        qualified,
        scores,
        training_tails,
        expected_per_prompt=config["evaluation_samples_per_prompt"],
        expected_replicates=len(CONDITIONS) * len(repeats),
        reference_tails=reference_tails,
    )
    diagnostics = _diagnostics(
        rows, scores, training_tails, config, repeats, prompts, target
    )
    conditions = {}
    for condition in CONDITIONS:
        points = {
            repeat: joint["replicates"][f"{condition}/{repeat}"] for repeat in repeats
        }
        for repeat in repeats:
            for arm in ARMS:
                points[repeat][arm]["equal_prompt"].update(
                    diagnostics[condition][repeat][arm]["equal_prompt"]
                )
        paired = {}
        for comparator in ARMS[1:]:
            paired[f"gfn_minus_{comparator}"] = {
                metric: _repeat_statistics(
                    [
                        _difference(
                            points[repeat]["gfn"]["equal_prompt"][metric],
                            points[repeat][comparator]["equal_prompt"][metric],
                        )
                        for repeat in repeats
                    ]
                )
                for metric in COMPARISON_METRICS
            }
        conditions[condition] = {
            "replicate_order": repeats,
            "prompt_order": prompts,
            "replicates": points,
            "paired_differences": paired,
        }
    effects = {}
    for arm in OBJECTIVES:
        effects[arm] = {
            metric: _repeat_statistics(
                [
                    _difference(
                        conditions["retention"]["replicates"][repeat][arm][
                            "equal_prompt"
                        ][metric],
                        conditions["no_retention"]["replicates"][repeat][arm][
                            "equal_prompt"
                        ][metric],
                    )
                    for repeat in repeats
                ]
            )
            for metric in COMPARISON_METRICS
        }
    interaction = {
        metric: _repeat_statistics(
            [
                _difference(left, right)
                for left, right in zip(
                    effects["gfn"][metric]["values"],
                    effects["supervised"][metric]["values"],
                )
            ]
        )
        for metric in COMPARISON_METRICS
    }
    margin = config["evaluation_screen"]["minimum_raw_adhunter_advantage"]
    quality = config["reward"]["target_disorder_pass"]
    screens = {}
    for index, repeat in enumerate(repeats):
        screen = {}
        for arm in OBJECTIVES:
            retained = conditions["retention"]["replicates"][repeat][arm][
                "equal_prompt"
            ]
            checks = {
                "raw_retention_gain_at_least_minimum": effects[arm][
                    "mean_adhunter_score"
                ]["values"][index]
                >= margin,
                "retained_policy_disorder_at_least_target": retained[
                    "disorder_pass_fraction_of_requested"
                ]
                >= quality,
                "distinct_eligible_noncopy_yield_not_worse": effects[arm][
                    "distinct_disorder_noncopy_fraction_of_requested"
                ]["values"][index]
                >= 0,
            }
            screen[arm] = {
                "checks": checks,
                "all_screen_checks_pass": all(checks.values()),
            }
        gfn_specific = {
            "gfn_retention_screen_passes": screen["gfn"]["all_screen_checks_pass"],
            "retained_gfn_advantage_over_retained_supervision_at_least_minimum": conditions[
                "retention"
            ]["paired_differences"]["gfn_minus_supervised"]["mean_adhunter_score"][
                "values"
            ][index]
            >= margin,
            "retained_gfn_distinct_eligible_noncopy_yield_not_below_retained_supervision": conditions[
                "retention"
            ]["paired_differences"]["gfn_minus_supervised"][
                "distinct_disorder_noncopy_fraction_of_requested"
            ]["values"][index]
            >= 0,
            "positive_raw_retention_interaction": interaction["mean_adhunter_score"][
                "values"
            ][index]
            > 0,
        }
        screen["gfn_specific"] = {
            "checks": gfn_specific,
            "all_screen_checks_pass": all(gfn_specific.values()),
        }
        screens[repeat] = screen
    return {
        "condition_order": list(CONDITIONS),
        "replicate_order": repeats,
        "prompt_order": prompts,
        "conditions": conditions,
        "conditional_and_kl_diagnostics": diagnostics,
        "paired_retention_effects": effects,
        "retention_by_objective_interaction": interaction,
        "prospective_engineering_screen": {
            "minimum_raw_adhunter_advantage": margin,
            "minimum_equal_prompt_disorder": quality,
            "replicates": screens,
            "all_replicates_pass": {
                name: all(
                    screens[repeat][name]["all_screen_checks_pass"]
                    for repeat in repeats
                )
                for name in (*OBJECTIVES, "gfn_specific")
            },
            "interpretation": "Descriptive point thresholds across three paired repeats, not significance or biological validation; no automatic continuation or winner selection.",
        },
        "primary_endpoint": joint["primary_endpoint"],
        "activity_success_cutoff": None,
        "reference_contract": joint["reference_contract"],
        "requested_per_prompt": config["evaluation_samples_per_prompt"],
        "uncertainty_unit": "Three paired training seeds across conditions; each condition shares acquisition between objectives.",
        "limits": joint["limits"]
        + [
            "Retention effects include its effects on later discovery pools; equal budgets across conditions do not imply identical discovered sequences.",
            "A positive interaction means a larger retention gain for GFN, not automatically better absolute performance than supervision.",
            "Conditional means are undefined if any fixed prompt lacks qualifying outputs; no prompt is dropped.",
            "Sample KL is a fixed-policy Monte Carlo diagnostic, can be negative through sampling error, and is undefined for selected distributions.",
            "The validated target's prior-draw quality does not guarantee the fitted policies' quality.",
            "Earlier inspected ADhunter outcomes make this research sequence development evidence; current outcomes remain withheld until all outputs freeze.",
        ],
    }
