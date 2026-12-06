"""Saved-data stress test of one prompt-local clipping repair; no model calls.

The original bank fits the candidate. Already inspected prior proposals stress
both frozen targets. This is post-hoc development evidence, not validation or
permission to train. The candidate format is intentionally unsupported by the
production reward implementation.
"""

import argparse
import hashlib
import json
import math
from dataclasses import asdict
from pathlib import Path

import numpy as np

from ..artifacts import file_hash, write_json
from . import constrained_reward, reward
from .constrained_reward import ConstrainedRewardConfig, _target

TOLERANCE = 1e-10
METHOD = "diagnostic_only_prompt_local_clips_v1"
INPUTS = {
    "config": "config.json",
    "calibration": "calibration.json",
    "development_bank": "development_bank.jsonl",
    "prior_proposals": "prior_proposals.jsonl",
    "prompts": "prompts.json",
    "target_freeze": "target_freeze.json",
    "source/constrained_reward.py": "source/constrained_reward.py",
    "source/reward.py": "source/reward.py",
}


def _finite(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be numeric")
    if not math.isfinite(value):
        raise ValueError(f"{label} must be finite")
    return value


def _expected_ids(config, prompt_count, split):
    """Reconstruct every unfiltered generation identity from the frozen budget."""
    if split == "train":
        stages = [("development", "bank", config["bank_samples_per_prompt"])]
    else:
        count = config["evaluation_samples_per_prompt"] * config["selection_factor"]
        stages = [(rep["name"], "final", count) for rep in config["replicates"]]
    expected = {}
    batch_size = config["batch_size"]
    if type(batch_size) is not int or batch_size < 1:
        raise ValueError("Invalid frozen generation batch size")
    for replicate, stage, count in stages:
        if type(count) is not int or count < 1:
            raise ValueError("Invalid frozen generation count")
        for start in range(0, count * prompt_count, batch_size):
            for offset in range(min(batch_size, count * prompt_count - start)):
                identity = f"{replicate}-prior-{stage}-{start}-{offset}"
                expected[identity] = (replicate, (start + offset) % prompt_count)
    return expected


def validate_prior_rows(rows, prompts, settings, expected_ids, split):
    """Require complete original-prior draws, preserving repeated sequences."""
    if not rows or len({p["id"] for p in prompts}) != len(prompts):
        raise ValueError("Need rows and distinct fixed prompt identities")
    seen = set()
    alphabet = set(reward.ALPHABET)
    for row in rows:
        if any("adhunter" in str(key).lower() for key in row):
            raise ValueError("Forbidden evaluator field in reward-only inputs")
        if any(
            key in row
            for key in (
                "adapted_base_log_probability",
                "source_proposal_log_policy",
                "source_proposal_id",
                "probability_semantics",
            )
        ):
            raise ValueError("Adapted or selected rows are not original-prior draws")
        identity = row.get("id")
        if (
            not isinstance(identity, str)
            or identity in seen
            or identity not in expected_ids
        ):
            raise ValueError("Unexpected or duplicate draw identity")
        seen.add(identity)
        replicate, index = expected_ids[identity]
        if (
            type(row.get("prompt_index")) is not int
            or row["prompt_index"] != index
            or row.get("prompt_id") != prompts[index]["id"]
            or row.get("replicate") != replicate
            or row.get("arm") != "prior"
        ):
            raise ValueError("Prior draw identity or prompt mapping changed")
        prefix = prompts[index]["sequence"][:16]
        tail = row.get("tail")
        if (
            not isinstance(tail, str)
            or len(tail) != 53
            or set(tail) - alphabet
            or row.get("prefix") != prefix
            or row.get("sequence") != prefix + tail
            or len(prefix) != 16
            or set(prefix) - alphabet
        ):
            raise ValueError("Expected fixed canonical prefix and native 53-mer tail")
        prior = _finite(row.get("log_prior"), "log_prior")
        policy = _finite(row.get("log_policy"), "log_policy")
        if prior > TOLERANCE or prior != policy:
            raise ValueError("Expected identical original-prior path probabilities")
        _finite(row.get("paddle_score"), "paddle_score")
        fraction = _finite(row.get("disorder_fraction"), "disorder_fraction")
        disorder_mean = _finite(row.get("disorder_mean"), "disorder_mean")
        if not 0 <= fraction <= 1 or not 0 <= disorder_mean <= 1:
            raise ValueError("Disorder summaries must lie in [0, 1]")
        if not math.isclose(fraction * 53, round(fraction * 53), abs_tol=TOLERANCE):
            raise ValueError("Disorder fraction must count residues in a 53-mer")
        if type(row.get("disorder_pass")) is not bool or row["disorder_pass"] != (
            fraction >= settings.minimum_disordered_fraction
        ):
            raise ValueError("Disorder eligibility disagrees with the fixed rule")
        if split == "train" and row.get("split") != "train":
            raise ValueError("Candidate fitting requires the original training bank")
        if split == "train" or "disorder_scores" in row:
            values = np.asarray(row.get("disorder_scores"), dtype=float)
            if values.shape != (53,) or not np.isfinite(values).all():
                raise ValueError("Expected 53 finite residue disorder scores")
            if np.any((values < 0) | (values > 1)):
                raise ValueError("Residue disorder scores must lie in [0, 1]")
            actual = float((values > settings.disorder_cutoff).mean())
            if (
                abs(actual - fraction) > TOLERANCE
                or abs(values.mean() - disorder_mean) > TOLERANCE
            ):
                raise ValueError("Saved disorder summaries do not match residue scores")
    if seen != set(expected_ids):
        raise ValueError("Missing original-prior draw identities")


def _arrays(rows, center, scale, lower, upper):
    scores = np.asarray([row["paddle_score"] for row in rows], dtype=float)
    eligible = np.asarray([row["disorder_pass"] for row in rows], dtype=bool)
    utility = (np.clip(scores, lower, upper) - center) / scale
    return scores, eligible, utility


def fit_local_candidate(training_rows, original, settings):
    """Change only the clip scope, fitting coefficients on training rows alone."""
    candidate = {
        "method": METHOD,
        "production_supported": False,
        "center": original["center"],
        "scale": original["scale"],
        "settings": asdict(settings),
        "lower_quantile": settings.lower_quantile,
        "upper_quantile": settings.upper_quantile,
        "per_prompt": {},
        "screen_passed": True,
        "reasons": [],
    }
    for index in sorted({row["prompt_index"] for row in training_rows}):
        rows = [row for row in training_rows if row["prompt_index"] == index]
        rows = sorted(rows, key=lambda row: (row["paddle_score"], row["disorder_pass"]))
        scores = np.asarray([row["paddle_score"] for row in rows])
        lower, upper = np.quantile(
            scores, [settings.lower_quantile, settings.upper_quantile], method="linear"
        )
        _, eligible, utility = _arrays(
            rows, original["center"], original["scale"], lower, upper
        )
        required_ess = max(
            settings.minimum_ess, settings.minimum_ess_fraction * len(rows)
        )
        record = {
            "prompt_id": rows[0]["prompt_id"],
            "count": len(rows),
            "clip_lower": float(lower),
            "clip_upper": float(upper),
            "beta": None,
            "penalty": None,
            "required_ess": required_ess,
            "screen_passed": False,
            "reasons": [],
        }
        if not eligible.any():
            record["reasons"].append(
                "No eligible training examples support the target."
            )
        else:
            weights, metrics = _target(
                utility, eligible, 0.0, settings.target_disorder_pass
            )
            if metrics["kl"] > settings.max_kl + TOLERANCE:
                record["reasons"].append("Quality alone exceeds the KL budget.")
            if metrics["ess"] < required_ess - TOLERANCE:
                record["reasons"].append("Quality alone has insufficient ESS support.")
            if not record["reasons"]:
                low, high = 0.0, settings.beta_ceiling
                ceiling_weights, ceiling_metrics = _target(
                    utility, eligible, high, settings.target_disorder_pass
                )
                if (
                    ceiling_metrics["kl"] <= settings.max_kl
                    and ceiling_metrics["ess"] >= required_ess
                ):
                    weights, metrics = ceiling_weights, ceiling_metrics
                else:
                    for _ in range(64):
                        middle = (low + high) / 2
                        trial_weights, trial_metrics = _target(
                            utility, eligible, middle, settings.target_disorder_pass
                        )
                        if (
                            trial_metrics["kl"] <= settings.max_kl
                            and trial_metrics["ess"] >= required_ess
                        ):
                            low = middle
                            weights, metrics = trial_weights, trial_metrics
                        else:
                            high = middle
            record.update(metrics)
            record["activation_gain"] = float(weights @ utility - utility.mean())
            if record["activation_gain"] < settings.minimum_activation_gain - TOLERANCE:
                record["reasons"].append(
                    "Activation gain is below the declared minimum."
                )
            record["screen_passed"] = not record["reasons"]
        candidate["per_prompt"][str(index)] = record
        candidate["reasons"].extend(
            f"Prompt {index}: {reason}" for reason in record["reasons"]
        )
    candidate["screen_passed"] = not candidate["reasons"]
    return candidate


def assess_target(rows, calibration, settings, local_clips=False, data_role="audit"):
    """Apply unchanged coefficients; SNIS estimates are conditional diagnostics."""
    results = {}
    for index in sorted({row["prompt_index"] for row in rows}):
        selected = [row for row in rows if row["prompt_index"] == index]
        record = calibration["per_prompt"][str(index)]
        if record["beta"] is None:
            results[str(index)] = {"defined": False, "reasons": record["reasons"]}
            continue
        clips = record if local_clips else calibration
        lower, upper = clips["clip_lower"], clips["clip_upper"]
        scores, eligible, utility = _arrays(
            selected, calibration["center"], calibration["scale"], lower, upper
        )
        factors = record["beta"] * (
            utility - (upper - calibration["center"]) / calibration["scale"]
        )
        factors -= record["penalty"] * (~eligible)
        log_z = float(np.logaddexp.reduce(factors) - math.log(len(selected)))
        weights = np.exp(factors - log_z) / len(selected)
        quality = float(weights @ eligible)
        ess = float(1 / (weights @ weights))
        kl = max(0.0, float(weights @ (factors - log_z)))
        gain = float(weights @ utility - utility.mean())
        activity_weights = np.exp(record["beta"] * (utility - utility.max()))
        good_activity = float(activity_weights[eligible].sum())
        activity_failure_ratio = (
            float(activity_weights[~eligible].sum()) / good_activity
            if good_activity > 0
            else None
        )
        required_ess = max(
            settings.minimum_ess, settings.minimum_ess_fraction * len(selected)
        )
        checks = {
            "quality_at_least_target": quality
            >= settings.target_disorder_pass - TOLERANCE,
            "kl_within_budget": kl <= settings.max_kl + TOLERANCE,
            "ess_supported": ess >= required_ess - TOLERANCE,
            "clipped_utility_gain_at_least_minimum": gain
            >= settings.minimum_activation_gain - TOLERANCE,
        }
        quality_se = (
            math.sqrt(
                len(selected)
                / (len(selected) - 1)
                * float(np.sum(weights**2 * (eligible - quality) ** 2))
            )
            if len(selected) > 1
            else None
        )
        results[str(index)] = {
            "defined": True,
            "prompt_id": selected[0]["prompt_id"],
            "count": len(selected),
            "distinct_tails": len({row["tail"] for row in selected}),
            "prior_quality": float(eligible.mean()),
            "quality": quality,
            "activity_weighted_failure_to_pass_ratio": activity_failure_ratio,
            "quality_approximate_mc_se": quality_se,
            "quality_se_interpretation": (
                "In-sample descriptive only: target coefficients were fitted on these rows."
                if data_role == "training"
                else "Conditional observed-support approximation; poor ESS or unseen tails can invalidate it."
            ),
            "quality_se_support_screen_passed": checks["ess_supported"],
            "ess": ess,
            "ess_fraction": ess / len(selected),
            "required_ess": required_ess,
            "kl": kl,
            "clipped_utility_gain": gain,
            "prior_clipped_utility": float(utility.mean()),
            "target_clipped_utility": float(weights @ utility),
            "prior_raw_paddle": float(scores.mean()),
            "target_raw_paddle": float(weights @ scores),
            "raw_paddle_gain": float(weights @ scores - scores.mean()),
            "maximum_normalized_weight": float(weights.max()),
            "above_clip_count": int((scores > upper).sum()),
            "above_clip_prior_fraction": float((scores > upper).mean()),
            "above_clip_target_mass": float(weights @ (scores > upper)),
            "clip_lower": lower,
            "clip_upper": upper,
            "empirical_checks": checks,
            "all_empirical_checks_pass": all(checks.values()),
        }
    return results


def load_inputs(run):
    """Verify only needed frozen inputs; never open evaluator artifacts."""
    run = Path(run).resolve()
    manifest_path = run / "final_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    payload = {
        key: value for key, value in manifest.items() if key != "manifest_sha256"
    }
    digest = hashlib.sha256(
        json.dumps(payload, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()
    if (
        manifest.get("schema_version") != 1
        or manifest.get("status") != "frozen"
        or digest != manifest.get("manifest_sha256")
    ):
        raise ValueError("Invalid frozen final manifest")
    target_path = run / "target_freeze.json"
    target = json.loads(target_path.read_text())
    hashes = {
        "final_manifest.json": file_hash(manifest_path),
        "target_freeze.json": file_hash(target_path),
    }
    for label, filename in INPUTS.items():
        entry = manifest["artifacts"][label]
        path = run / filename
        if (run / entry["path"]).resolve() != path.resolve():
            raise ValueError(f"Unexpected frozen path for {label}")
        actual = file_hash(path)
        if path.stat().st_size != entry["bytes"] or actual != entry["sha256"]:
            raise ValueError(f"Frozen input changed: {filename}")
        if (
            label in ("config", "calibration", "development_bank")
            and target["sha256"].get(filename) != actual
        ):
            raise ValueError(f"Target freeze disagrees: {filename}")
        hashes[filename] = actual
    for module in (constrained_reward, reward):
        filename = f"source/{Path(module.__file__).name}"
        if file_hash(module.__file__) != hashes[filename]:
            raise ValueError(
                f"Current reward helper differs from frozen source: {filename}"
            )
    config = json.loads((run / INPUTS["config"]).read_text())
    original = json.loads((run / INPUTS["calibration"]).read_text())
    prompts = json.loads((run / INPUTS["prompts"]).read_text())
    settings = ConstrainedRewardConfig(**config["reward"])
    if (
        config.get("reward_formulation") != "constrained_activation_v1"
        or original.get("method") != constrained_reward.METHOD
    ):
        raise ValueError("Expected original constrained activation target")
    if (
        original.get("settings") != asdict(settings)
        or original.get("screen_passed") is not True
    ):
        raise ValueError("Original target settings or calibration screen changed")
    for name in ("center", "scale", "clip_lower", "clip_upper"):
        _finite(original[name], name)
    if original["scale"] <= 0 or original["clip_lower"] > original["clip_upper"]:
        raise ValueError("Invalid original scale or clipping range")
    if set(original["per_prompt"]) != {str(i) for i in range(len(prompts))}:
        raise ValueError("Original target prompt indices differ from the panel")
    for index, prompt in enumerate(prompts):
        record = original["per_prompt"][str(index)]
        if (
            record.get("prompt_id") != prompt["id"]
            or record.get("screen_passed") is not True
        ):
            raise ValueError("Original target prompt identity changed")
        if (
            not 0 <= _finite(record["beta"], "beta") <= settings.beta_ceiling
            or _finite(record["penalty"], "penalty") < 0
        ):
            raise ValueError("Invalid original target coefficients")
    banks = []
    for label, split in (("development_bank", "train"), ("prior_proposals", "audit")):
        rows = [
            json.loads(line)
            for line in (run / INPUTS[label]).read_text().splitlines()
            if line.strip()
        ]
        validate_prior_rows(
            rows, prompts, settings, _expected_ids(config, len(prompts), split), split
        )
        banks.append(rows)
    if {row["id"] for row in banks[0]} & {row["id"] for row in banks[1]}:
        raise ValueError("Training and stress-test draw identities overlap")
    return config, original, prompts, settings, banks[0], banks[1], hashes


def report_markdown(report):
    lines = [
        "# Activation reward calibration: saved-data stress test",
        "",
        "This is a post-hoc development stress test on previously inspected prior proposals. "
        "It is not untouched validation, biological confirmation, or approval to train.",
        "",
        "The single candidate uses prompt-local 1%/99% training-bank clips, retains the original "
        "global center/scale and constraints, and refits coefficients only on that original bank. "
        "Its calibration format is not supported by production training.",
        "",
        f"Candidate training screen: **{'passed' if report['candidate_training_screen_passed'] else 'failed'}**.",
        "",
        "| Target | Prompt | Data | Quality | ESS / draws | KL | Clipped gain | Raw PADDLE | Largest weight | Above-clip mass | All checks |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for target, datasets in report["targets"].items():
        for split in ("training", "audit"):
            prompts = datasets[split]
            for point in prompts.values():
                if not point["defined"]:
                    continue
                lines.append(
                    f"| {target} | {point['prompt_id']} | {split} | {point['quality']:.2%} | "
                    f"{point['ess']:.2f} / {point['count']} | {point['kl']:.3f} | "
                    f"{point['clipped_utility_gain']:.3f} | {point['target_raw_paddle']:.3f} | "
                    f"{point['maximum_normalized_weight']:.2%} | {point['above_clip_target_mass']:.2%} | "
                    f"{'pass' if point['all_empirical_checks_pass'] else 'fail'} |"
                )
    lines.extend(["", *[f"- {limit}" for limit in report["limitations"]], ""])
    return "\n".join(lines)


def run_diagnostic(run, output):
    """Write a new reviewable saved-array result without modifying old artifacts."""
    run, output = Path(run).resolve(), Path(output).resolve()
    if output.exists():
        raise FileExistsError(f"Preserving existing output: {output}")
    if output.is_relative_to(run):
        raise ValueError("Diagnostic output must be outside the completed run")
    config, original, prompts, settings, training, audit, hashes = load_inputs(run)
    candidate = fit_local_candidate(training, original, settings)
    source_files = [
        Path(__file__),
        Path(constrained_reward.__file__),
        Path(reward.__file__),
        Path(__file__).parents[1] / "artifacts.py",
    ]
    report = {
        "evidence_role": "post_hoc_development_stress_test",
        "input_run": str(run),
        "input_sha256": hashes,
        "source_sha256": {str(path): file_hash(path) for path in source_files},
        "real_models_executed": False,
        "policy_updates": 0,
        "adhunter_data_read": False,
        "candidate_production_supported": False,
        "automatic_training_approval": False,
        "numerical_check_tolerance": TOLERANCE,
        "candidate_training_screen_passed": candidate["screen_passed"],
        "candidate_training_reasons": candidate["reasons"],
        "prompt_order": [prompt["id"] for prompt in prompts],
        "draw_counts": {"training": len(training), "audit": len(audit)},
        "targets": {},
        "limitations": [
            "Audit proposals were already inspected and motivated this repair; this is not independent validation.",
            "Quality, KL, gain and ESS checks are empirical point diagnostics, not distribution-wide guarantees or training approval.",
            "Approximate quality Monte Carlo SE conditions on the frozen target and IID prior draws; poor ESS and unseen rare tails can make it misleading.",
            "Training-row SE is only an in-sample descriptive calculation because coefficients were fitted on the same observations; it is not validation uncertainty.",
            "Repeated sequences remain repeated independent draws; ESS does not measure biological diversity.",
            "Clipped utility differs between targets; raw PADDLE and quality remain separate comparisons.",
            "No predictor, generation, learned-policy fit, ADhunter outcome, or biological experiment is run or assessed here.",
            "Old and candidate targets may fail on different constraints. No settings are relaxed and no further candidate is selected automatically.",
        ],
    }
    for name, calibration, local in (
        ("original_global_clips", original, False),
        ("candidate_local_clips", candidate, True),
    ):
        report["targets"][name] = {
            "training": assess_target(
                training, calibration, settings, local, data_role="training"
            ),
            "audit": assess_target(audit, calibration, settings, local),
            "audit_streams": {
                replicate["name"]: assess_target(
                    [row for row in audit if row["replicate"] == replicate["name"]],
                    calibration,
                    settings,
                    local,
                )
                for replicate in config["replicates"]
            },
        }
    # Recheck the immutable inputs before committing the diagnostic output.
    for filename, expected in hashes.items():
        if file_hash(run / filename) != expected:
            raise ValueError(f"Input changed during diagnosis: {filename}")
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / "candidate_calibration.json", candidate)
    report["candidate_calibration_sha256"] = file_hash(
        output / "candidate_calibration.json"
    )
    write_json(output / "report.json", report)
    (output / "report.md").write_text(report_markdown(report))
    return output


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)
    print(run_diagnostic(args.run, args.output))


if __name__ == "__main__":
    main()
