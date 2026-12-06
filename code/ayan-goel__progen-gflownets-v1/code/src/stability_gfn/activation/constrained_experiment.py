"""Prospective diagnostics for the constrained activation comparison.

The historical primary evaluator and reports stay unchanged. This adapter adds
eligibility-conditioned summaries and checks the new target's operating point,
using the same frozen candidates and already-completed ADhunter predictions.
"""

import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

from ..artifacts import file_hash, write_json
from .assets import project_path
from .generation_cli import (
    _load_adhunter_outputs,
    _read_frozen_inputs,
    evaluate_run,
    run_study,
)
from .generation_evaluation import ARMS, verify_generation_freeze


def _verify_supplement_source(run):
    """Check the prospective diagnostic source before reading final scores."""
    manifest = verify_generation_freeze(Path(run) / "final_manifest.json")
    expected = manifest["artifacts"].get("source/constrained_experiment.py")
    current = file_hash(Path(__file__))
    if expected is None or expected["sha256"] != current:
        raise ValueError("Constrained report source differs from frozen code")
    config_entry = manifest["artifacts"]["config"]
    config = json.loads((Path(run) / config_entry["path"]).read_text())
    if config.get("reward_formulation") != "constrained_activation_v1":
        raise ValueError("Expected a constrained activation study")
    return current


def _mean(values):
    return float(np.mean(values)) if values else None


def _equal_prompt(values):
    """An empty eligible prompt cannot disappear from the equal-prompt endpoint."""
    return _mean(values) if values and all(v is not None for v in values) else None


def _paired(values):
    complete = bool(values) and all(v is not None for v in values)
    return {
        "values": values,
        "mean": _mean(values) if complete else None,
        "sample_std": float(np.std(values, ddof=1))
        if complete and len(values) > 1
        else None,
    }


def constrained_metrics(rows, scores, training_tails, config, calibration, primary):
    """Compute declared diagnostics from scores; never select output identities.

    The KL standard error is a conditional Monte Carlo diagnostic for a fixed
    fitted policy, not uncertainty across independent training replicates.
    Selected candidates lack a normalized selection-distribution probability.
    """
    if config.get("reward_formulation") != "constrained_activation_v1":
        raise ValueError("Expected a constrained activation study")
    if set(scores) != {row["id"] for row in rows}:
        raise ValueError("Scores must match every frozen candidate identity")
    if not all(np.isfinite(value) for value in scores.values()):
        raise ValueError("ADhunter scores must be finite")
    low, high = calibration["clip_lower"], calibration["clip_upper"]
    quality = config["reward"]["target_disorder_pass"]
    kl_budget = config["reward"]["max_kl"]
    minimum_gain = config["evaluation_screen"]["minimum_raw_adhunter_advantage"]
    requested = config["evaluation_samples_per_prompt"]
    repeats, prompts = primary["replicate_order"], primary["prompt_order"]
    training_tails = set(training_tails)
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row["replicate"], row["arm"], row["prompt_id"])].append(row)
    result = {}
    screens = {}
    for repeat in repeats:
        result[repeat] = {}
        for arm in ARMS:
            points = {}
            for prompt in prompts:
                selected = grouped[(repeat, arm, prompt)]
                eligible = [row for row in selected if row["disorder_pass"]]
                noncopy = [row for row in eligible if row["tail"] not in training_tails]
                point = {
                    "requested": requested,
                    "emitted": len(selected),
                    "eligible": len(eligible),
                    "eligible_noncopy": len(noncopy),
                    "eligible_fraction_of_requested": len(eligible) / requested,
                    "disorder_target": quality,
                    "meets_disorder_target_point_estimate": len(eligible) / requested
                    >= quality,
                    "eligible_mean_adhunter": _mean(
                        [scores[r["id"]] for r in eligible]
                    ),
                    "eligible_noncopy_mean_adhunter": _mean(
                        [scores[r["id"]] for r in noncopy]
                    ),
                    "paddle_below_calibrated_range_fraction": _mean(
                        [r["paddle_score"] < low for r in selected]
                    ),
                    "paddle_above_calibrated_range_fraction": _mean(
                        [r["paddle_score"] > high for r in selected]
                    ),
                    "kl_to_prior": None,
                }
                if arm != "selected":
                    if any("source_proposal_log_policy" in r for r in selected):
                        raise ValueError(
                            "Raw policies cannot use selection-proposal probabilities"
                        )
                    log_ratios = [r["log_policy"] - r["log_prior"] for r in selected]
                    if not log_ratios or not np.isfinite(log_ratios).all():
                        raise ValueError(
                            "Raw KL diagnostics require finite policy/prior probabilities"
                        )
                    estimate = _mean(log_ratios)
                    point["kl_to_prior"] = {
                        "estimate_nats": estimate,
                        "monte_carlo_standard_error": float(np.std(log_ratios, ddof=1))
                        / math.sqrt(len(log_ratios))
                        if len(log_ratios) > 1
                        else None,
                        "target_budget_nats": kl_budget,
                        "within_budget_point_estimate": estimate <= kl_budget,
                    }
                points[prompt] = point
            summary = {
                key: _equal_prompt([point[key] for point in points.values()])
                for key in (
                    "eligible_mean_adhunter",
                    "eligible_noncopy_mean_adhunter",
                    "eligible_fraction_of_requested",
                    "paddle_below_calibrated_range_fraction",
                    "paddle_above_calibrated_range_fraction",
                )
            }
            summary["prompts_with_eligible_outputs"] = sum(
                p["eligible"] > 0 for p in points.values()
            )
            summary["all_prompts_meet_disorder_target_point_estimate"] = all(
                point["meets_disorder_target_point_estimate"]
                for point in points.values()
            )
            summary["all_prompts_within_kl_budget_point_estimate"] = (
                all(
                    p["kl_to_prior"]["within_budget_point_estimate"]
                    for p in points.values()
                )
                if arm != "selected"
                else None
            )
            result[repeat][arm] = {"per_prompt": points, "equal_prompt": summary}
        raw = primary["replicates"][repeat]
        gfn, supervised = raw["gfn"]["equal_prompt"], raw["supervised"]["equal_prompt"]
        gain = gfn["mean_adhunter_score"] - supervised["mean_adhunter_score"]
        checks = {
            "raw_adhunter_advantage_at_least_declared_minimum": gain >= minimum_gain,
            "gfn_equal_prompt_disorder_at_least_target": gfn[
                "disorder_pass_fraction_of_requested"
            ]
            >= quality,
            "distinct_disorder_noncopy_yield_not_below_supervision": gfn[
                "distinct_disorder_noncopy_fraction_of_requested"
            ]
            >= supervised["distinct_disorder_noncopy_fraction_of_requested"],
        }
        screens[repeat] = {
            "raw_adhunter_difference": gain,
            "checks": checks,
            "all_screen_checks_pass": all(checks.values()),
        }
    paired = {}
    for comparator in ARMS[1:]:
        paired[f"gfn_minus_{comparator}"] = {}
        for metric in ("eligible_mean_adhunter", "eligible_noncopy_mean_adhunter"):
            differences = []
            for repeat in repeats:
                left = result[repeat]["gfn"]["equal_prompt"][metric]
                right = result[repeat][comparator]["equal_prompt"][metric]
                differences.append(
                    left - right if left is not None and right is not None else None
                )
            paired[f"gfn_minus_{comparator}"][metric] = _paired(differences)
    return {
        "replicate_order": repeats,
        "prompt_order": prompts,
        "primary_endpoint": primary["primary_endpoint"],
        "primary_results_file": "metrics.json",
        "replicates": result,
        "paired_conditional_differences": paired,
        "prospective_engineering_screen": {
            "minimum_raw_adhunter_advantage": minimum_gain,
            "minimum_equal_prompt_disorder": quality,
            "replicates": screens,
            "interpretation": "Descriptive point thresholds, not statistical significance or biological validation; KL and every prompt remain separate diagnostics.",
        },
        "calibrated_paddle_range": [low, high],
        "target_kl_budget_nats": kl_budget,
        "evaluator_role": "ADhunter withheld within this run; inspected earlier outcomes make the research sequence development evidence.",
        "limits": [
            "Conditioning on disorder does not make the methods' complete output distributions quality-matched and does not replace raw primary evaluation.",
            "Empirical training-bank quality/KL constraints are not guarantees for the full target or fitted policies.",
            "Sample KL estimates may be negative through Monte Carlo error; standard errors condition on the fitted model.",
            "No normalized selected-distribution probability is available; selection has no KL estimate.",
            "Conditional means are undefined if any fixed prompt has no qualifying output; no prompt is discarded.",
            "Noncopy means absence from the declared common training-tail union, not global biological novelty.",
        ],
    }


def _number(value):
    return "undefined" if value is None else f"{value:.3f}"


def constrained_report(metrics):
    """Keep the new diagnostics separate from the preserved raw primary report."""
    lines = [
        "# Constrained activation: prospective diagnostics",
        "",
        "The raw primary ADhunter comparison remains in [report.md](report.md) and "
        "[metrics.json](metrics.json). These conditional summaries do not replace it. "
        "ADhunter was withheld during this run; earlier inspected results make this "
        "follow-up development evidence, not independent confirmation.",
        "",
        "| Repeat | Arm | ADhunter among disorder passes | ADhunter among noncopy disorder passes | Disorder passes / requested |",
        "|---|---|---:|---:|---:|",
    ]
    for repeat in metrics["replicate_order"]:
        for arm in ARMS:
            point = metrics["replicates"][repeat][arm]["equal_prompt"]
            lines.append(
                f"| {repeat} | {arm} | {_number(point['eligible_mean_adhunter'])} | "
                f"{_number(point['eligible_noncopy_mean_adhunter'])} | "
                f"{point['eligible_fraction_of_requested']:.1%} |"
            )
    lines.extend(
        [
            "",
            "All summaries weight the fixed prompts equally. An empty qualifying prompt "
            "makes a conditional mean undefined. The JSON retains every denominator and paired repeat difference.",
            "",
            "| Repeat | Arm | Prompt | Disorder pass fraction | KL to prior ± Monte Carlo SE | Above supported PADDLE range |",
            "|---|---|---|---:|---:|---:|",
        ]
    )
    for repeat in metrics["replicate_order"]:
        for arm in ARMS:
            for prompt, point in metrics["replicates"][repeat][arm][
                "per_prompt"
            ].items():
                kl = point["kl_to_prior"]
                estimate = (
                    f"{_number(kl['estimate_nats'])} ± {_number(kl['monte_carlo_standard_error'])}"
                    if kl is not None
                    else "not defined for selection"
                )
                lines.append(
                    f"| {repeat} | {arm} | {prompt} | {point['eligible_fraction_of_requested']:.1%} | "
                    f"{estimate} | {_number(point['paddle_above_calibrated_range_fraction'])} |"
                )
    screen = metrics["prospective_engineering_screen"]
    lines.extend(
        [
            "",
            f"The declared engineering screen asks for at least {screen['minimum_raw_adhunter_advantage']:g} "
            f"raw ADhunter units over supervision in each repeat, at least {screen['minimum_equal_prompt_disorder']:.0%} "
            "equal-prompt disorder eligibility, and no loss of distinct disorder-passing noncopy yield. "
            "These are descriptive point thresholds, not statistical significance or validated biological effects.",
            "",
        ]
    )
    for repeat, result in screen["replicates"].items():
        failed = [name for name, passed in result["checks"].items() if not passed]
        lines.append(
            f"- {repeat}: raw difference {result['raw_adhunter_difference']:+.3f}; "
            + (
                "all screen checks pass."
                if not failed
                else "failed checks: " + ", ".join(failed) + "."
            )
        )
    lines.extend(
        [
            "",
            f"The target prior-departure budget is {metrics['target_kl_budget_nats']:g} nat per prompt. "
            "The training-bank constraints and actual output diagnostics are distinct. "
            "KL standard errors describe generation sampling for fixed policies; they do not describe "
            "training-seed uncertainty. Small negative KL estimates can occur from sampling error. "
            "The supervised baseline receives the same property factors but fits a different evolving "
            "proposal-weighted target. No experimental activity is established.",
            "",
        ]
    )
    return "\n".join(lines)


def write_constrained_report(run, output):
    """Aggregate only verified completed predictions, without invoking a scorer."""
    run, output = project_path(run).resolve(), project_path(output).resolve()
    source_hash = _verify_supplement_source(run)
    manifest_path, manifest, rows, inputs, _ = _read_frozen_inputs(run)
    status = json.loads((output / "status.json").read_text())
    if status.get("status") != "complete":
        raise ValueError(
            "Primary evaluation must finish before constrained diagnostics"
        )
    for name in ("metrics.json", "report.md"):
        if file_hash(output / name) != status["result_sha256"][name]:
            raise ValueError("Primary report changed after saving")
    scores, provenance = _load_adhunter_outputs(
        output / "adhunter", manifest_path, manifest, rows
    )
    primary = json.loads((output / "metrics.json").read_text())["metrics"]
    calibration_entry = manifest["artifacts"].get("calibration")
    if calibration_entry is None:
        raise ValueError("Constrained calibration was not frozen")
    calibration = json.loads((run / calibration_entry["path"]).read_text())
    metrics = constrained_metrics(
        rows, scores, inputs["training_tails"], inputs["config"], calibration, primary
    )
    result = {
        "metrics": metrics,
        "source_sha256": source_hash,
        "final_manifest_sha256": file_hash(manifest_path),
        "primary_metrics_sha256": file_hash(output / "metrics.json"),
        "adhunter_predictions_sha256": provenance["predictions_sha256"],
    }
    _verify_supplement_source(run)
    destination = output / "constrained_report.md"
    write_json(output / "constrained_metrics.json", result)
    temporary = destination.with_suffix(".md.tmp")
    temporary.write_text(constrained_report(metrics))
    temporary.replace(destination)
    return destination


def run_constrained_study(config_path, output, device="cuda"):
    """Run the unchanged paired pipeline, then add frozen-input diagnostics."""
    config = json.loads(project_path(config_path).read_text())
    if config.get("reward_formulation") != "constrained_activation_v1":
        raise ValueError("Expected a constrained activation study")
    report = run_study(config_path, output, device)
    return write_constrained_report(output, report.parent)


def evaluate_constrained_run(run, output, device="cuda"):
    """Recover evaluation without fitting or regenerating any output sequences."""
    _verify_supplement_source(project_path(run).resolve())
    evaluate_run(run, output, device)
    return write_constrained_report(run, output)
