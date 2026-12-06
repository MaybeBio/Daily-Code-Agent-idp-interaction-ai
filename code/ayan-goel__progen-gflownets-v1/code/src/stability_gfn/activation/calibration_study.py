"""User-run calibration followed by independent prior-sample validation.

Metadata checks and synthetic tests never load a model. The explicit run command
collects fresh original-ProGen samples with fixed PADDLE/disorder predictors; it
does not construct a trainable policy or access biological evaluation outcomes.
Interrupted directories are preserved and cannot be silently resumed or reused.
"""

import argparse
import hashlib
import importlib.metadata
import json
import os
import shutil
import time
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from ..artifacts import file_hash, new_run, write_json
from .assets import ROOT, project_path
from .calibration_diagnostic import _expected_ids, validate_prior_rows
from .constrained_reward import ConstrainedRewardConfig
from .generation_data import source_paths
from .paddle_client import verify_paddle_inputs

ORIGINAL_INPUTS = {
    "config": "config.json",
    "calibration": "calibration.json",
    "development_bank": "development_bank.jsonl",
    "prompts": "prompts.json",
    "provenance": "provenance.json",
    "target_freeze": "target_freeze.json",
}
CONFIG_KEYS = {
    "study",
    "original_run",
    "original_manifest_sha256",
    "calibration_samples_per_prompt",
    "validation_samples_per_prompt",
    "calibration_seed",
    "validation_seed",
    "batch_size",
    "cpu_threads",
    "paddle_batch_size",
    "paddle_cpu_threads",
    "calibration_settings",
}


def validate_config(config):
    """Reject ambiguous budgets or seeds before any source/model inspection."""
    from .uncertainty_calibration import validate_settings

    if set(config) != CONFIG_KEYS:
        raise ValueError("Calibration config has missing or unknown fields")
    if not isinstance(config["study"], str) or not config["study"]:
        raise ValueError("A study name is required")
    for key in (
        "calibration_samples_per_prompt",
        "validation_samples_per_prompt",
        "batch_size",
        "cpu_threads",
        "paddle_batch_size",
        "paddle_cpu_threads",
    ):
        if type(config[key]) is not int or config[key] < 1:
            raise ValueError(f"{key} must be a positive integer")
    seeds = [config["calibration_seed"], config["validation_seed"]]
    if (
        any(type(seed) is not int or not 0 <= seed < 2**64 for seed in seeds)
        or seeds[0] == seeds[1]
    ):
        raise ValueError(
            "Require distinct calibration and validation seeds in [0, 2**64)"
        )
    if not isinstance(config["calibration_settings"], dict):
        raise ValueError("calibration_settings must be a plain settings object")
    validate_settings(config["calibration_settings"])
    if (
        min(
            config["calibration_samples_per_prompt"],
            config["validation_samples_per_prompt"],
        )
        < 2
    ):
        raise ValueError(
            "Confidence bounds require at least two draws per prompt in each phase"
        )
    digest = config["original_manifest_sha256"]
    if (
        not isinstance(digest, str)
        or len(digest) != 64
        or set(digest) - set("0123456789abcdef")
    ):
        raise ValueError("Pin the original final manifest SHA256")


def load_original_inputs(config):
    """Read only frozen calibration inputs and model metadata, never outcomes."""
    validate_config(config)
    run = project_path(config["original_run"]).resolve()
    manifest_path = run / "final_manifest.json"
    if file_hash(manifest_path) != config["original_manifest_sha256"]:
        raise ValueError("Original final manifest does not match the configured SHA256")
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
        raise ValueError("Invalid original final manifest")
    inputs = {"paths": {}, "hashes": {"final_manifest.json": file_hash(manifest_path)}}
    for label, filename in ORIGINAL_INPUTS.items():
        entry = manifest["artifacts"][label]
        path = run / filename
        if (run / entry["path"]).resolve() != path.resolve():
            raise ValueError(f"Unexpected original input path: {label}")
        actual = file_hash(path)
        if actual != entry["sha256"] or path.stat().st_size != entry["bytes"]:
            raise ValueError(f"Original frozen input changed: {label}")
        inputs["paths"][filename] = path
        inputs["hashes"][filename] = actual
        inputs[label] = (
            [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
            if path.suffix == ".jsonl"
            else json.loads(path.read_text())
        )
    inputs["paths"]["final_manifest.json"] = manifest_path
    for filename in ("config.json", "calibration.json", "development_bank.jsonl"):
        if (
            inputs["target_freeze"]["sha256"].get(filename)
            != inputs["hashes"][filename]
        ):
            raise ValueError(f"Original target freeze disagrees: {filename}")
    original = inputs["config"]
    if (
        original.get("reward_formulation") != "constrained_activation_v1"
        or len(inputs["prompts"]) != 8
    ):
        raise ValueError(
            "Expected the completed constrained target and original eight prompts"
        )
    if (
        original["prefix_length"],
        original["length"],
        original["precision"],
        original["temperature"],
    ) != (16, 69, "float32", 1.0):
        raise ValueError("Original generation support changed")
    settings = ConstrainedRewardConfig(**original["reward"])
    if inputs["calibration"].get("settings") != original["reward"]:
        raise ValueError("Original calibration and reward settings disagree")
    validate_prior_rows(
        inputs["development_bank"],
        inputs["prompts"],
        settings,
        _expected_ids(original, 8, "train"),
        "train",
    )
    old_seeds = {original["bank_generation_seed"]}
    for replicate in original["replicates"]:
        old_seeds.update(replicate["training_seed"] + offset for offset in range(4))
        old_seeds.update(replicate["evaluation_seed"] + offset for offset in range(3))
        old_seeds.add(replicate["bank_sampling_seed"])
    if {config["calibration_seed"], config["validation_seed"]} & old_seeds:
        raise ValueError("New phase seeds overlap an original experiment stream")
    return inputs


def preflight(config):
    """Hash pinned files and build the fixed design, without model imports."""
    from .uncertainty_calibration import prepare_design

    inputs = load_original_inputs(config)
    design = prepare_design(
        inputs["calibration"],
        inputs["development_bank"],
        config["calibration_settings"],
    )
    original = inputs["config"]
    old_provenance = inputs["provenance"]
    versions = {
        name: importlib.metadata.version(name)
        for name in ("numpy", "torch", "transformers", "tokenizers", "metapredict")
    }
    if versions != {name: old_provenance["versions"][name] for name in versions}:
        raise ValueError(
            "Model/runtime package versions differ from the original study"
        )
    checkpoint = project_path(original["checkpoint"])
    model_hashes = {}
    for name in ("config.json", "pytorch_model.bin"):
        model_hashes[name] = file_hash(checkpoint / name)
    if model_hashes != old_provenance["checkpoint"]:
        raise ValueError("Original ProGen checkpoint identity changed")
    tokenizer = ROOT / "src/stability_gfn/vendor/progen/tokenizer.json"
    if file_hash(tokenizer) != old_provenance["tokenizer_sha256"]:
        raise ValueError("Original tokenizer identity changed")
    if importlib.metadata.version("metapredict") != "3.0.2":
        raise ValueError("Use pinned metapredict 3.0.2")
    for path, expected in old_provenance["metapredict_files"].items():
        if file_hash(path) != expected:
            raise ValueError(f"Disorder scorer asset changed: {path}")
    _, _, paddle = verify_paddle_inputs()
    if paddle != old_provenance["paddle"]:
        raise ValueError("PADDLE asset provenance differs from the original study")
    provenance = {
        "status": "ready",
        "real_models_executed": False,
        "scope": "Metadata-only preflight before any acquisition; execution status is recorded separately.",
        "original_input_sha256": inputs["hashes"],
        "checkpoint": model_hashes,
        "tokenizer_sha256": file_hash(tokenizer),
        "metapredict_files": old_provenance["metapredict_files"],
        "paddle": paddle,
        "versions": versions,
        "prompts": len(inputs["prompts"]),
        "maximum_new_sequences": len(inputs["prompts"])
        * (
            config["calibration_samples_per_prompt"]
            + config["validation_samples_per_prompt"]
        ),
        "calibration_only_sequences": len(inputs["prompts"])
        * config["calibration_samples_per_prompt"],
    }
    return inputs, design, provenance


def _phase_ids(config, prompt_count, phase):
    count = config[f"{phase}_samples_per_prompt"] * prompt_count
    expected = {}
    for start in range(0, count, config["batch_size"]):
        for offset in range(min(config["batch_size"], count - start)):
            identity = f"development-prior-{phase}-{start}-{offset}"
            expected[identity] = ("development", (start + offset) % prompt_count)
    return expected


def _write_rows(path, rows):
    with path.open("x") as handle:
        for row in rows:
            handle.write(json.dumps(row, allow_nan=False) + "\n")


def _verify_hashes(output, hashes, sources):
    for filename, expected in hashes.items():
        if file_hash(output / filename) != expected:
            raise ValueError(f"Frozen calibration input changed: {filename}")
    if any(file_hash(source) != hashes[label] for label, source in sources.items()):
        raise ValueError("Running source differs from the pre-acquisition snapshot")


def report_markdown(status, target, validation):
    """Make the stopping decision and each prompt's evidence easy to inspect."""
    phase_summary = (
        "The target was frozen before validation acquisition. "
        if validation is not None
        else "Calibration did not pass, so validation was not acquired. "
    )
    lines = [
        "# Activation calibration and independent prior validation",
        "",
        f"Study outcome: **{status['status']}**.",
        "",
        phase_summary + "No generator training or "
        "ADhunter evaluation is performed, and this result does not automatically authorize training.",
        "",
        "| Prompt | Selected beta | Failure penalty | Calibration quality lower bound |",
        "|---|---:|---:|---:|",
    ]
    for point in target.get("per_prompt", {}).values():
        selected = point.get("selected")
        if selected is None:
            lines.append(f"| {point['prompt_id']} | no feasible target | — | — |")
        else:
            lines.append(
                f"| {point['prompt_id']} | {selected['beta']:.5g} | "
                f"{selected['penalty']:.5g} | {selected['quality_lower_bound']:.2%} |"
            )
    if validation is not None:
        lines.extend(
            [
                "",
                "| Prompt | Outcome | Quality interval | ESS | KL | Utility gain | Failed empirical checks |",
                "|---|---|---:|---:|---:|---:|---|",
            ]
        )
        for point in validation.get("per_prompt", {}).values():
            metrics = point["metrics"]
            low, high = point["quality_interval"]
            failures = (
                ", ".join(
                    name
                    for name, passed in metrics["empirical_checks"].items()
                    if not passed
                )
                or "none"
            )
            lines.append(
                f"| {point['prompt_id']} | {point['status']} | [{low:.2%}, {high:.2%}] | "
                f"{metrics['ess']:.2f} | {metrics['kl']:.3f} | "
                f"{metrics['clipped_utility_gain']:.3f} | {failures} |"
            )
    else:
        lines.extend(
            ["", "Validation was not acquired because calibration did not pass."]
        )
    lines.extend(
        [
            "",
            "Quality bounds concern predictor-defined disorder under the fixed prior sampling assumptions. "
            "KL, ESS and activation gain checks are empirical, and no biological activity is experimentally established.",
            "",
        ]
    )
    lines.extend(f"- {reason}" for reason in status.get("reasons", []))
    return "\n".join(lines) + "\n"


def execute_study(config, output, inputs, design, provenance, collect_phase, sources):
    """Run the fixed phase order; only collection is injected for CPU fixtures.

    collect_phase(phase, count, seed) returns (complete scored rows, costs). It is
    never called for validation if calibration fails or a frozen input changes.
    """
    from .uncertainty_calibration import calibrate_target, validate_target

    validate_config(config)
    output = Path(output).resolve()
    if output.is_relative_to(project_path(config["original_run"]).resolve()):
        raise ValueError("New study must be outside the completed original run")
    output = new_run(output, config)
    started = time.monotonic()
    status = {
        "status": "preparing",
        "phase": "setup",
        "policy_updates": 0,
        "adhunter_executed": False,
        "automatic_training_approval": False,
        "real_model_acquisition_started": False,
        "recovery": "No automatic resume; preserve this directory and inspect its status before deciding any new run.",
    }
    costs = {}
    report = None
    try:
        frozen = {"config.json": file_hash(output / "config.json")}
        for filename, source in inputs["paths"].items():
            if file_hash(source) != inputs["hashes"][filename]:
                raise ValueError(f"Original input changed after preflight: {filename}")
            destination = output / "original" / filename
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
            frozen[str(destination.relative_to(output))] = file_hash(destination)
        for label, source in sources.items():
            destination = output / label
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
            frozen[label] = file_hash(destination)
        write_json(output / "provenance.json", provenance)
        write_json(output / "design.json", design)
        frozen["provenance.json"] = file_hash(output / "provenance.json")
        frozen["design.json"] = file_hash(output / "design.json")
        write_json(output / "design_freeze.json", {"sha256": frozen})
        frozen["design_freeze.json"] = file_hash(output / "design_freeze.json")
        settings = ConstrainedRewardConfig(**inputs["config"]["reward"])
        for phase in ("calibration", "validation"):
            _verify_hashes(output, frozen, sources)
            status.update(status="running", phase=phase)
            status["real_model_acquisition_started"] = not provenance.get(
                "synthetic", False
            )
            if phase == "validation":
                status["validation_started"] = True
            write_json(output / "status.json", status)
            rows, phase_cost = collect_phase(
                phase, config[f"{phase}_samples_per_prompt"], config[f"{phase}_seed"]
            )
            costs[phase] = phase_cost
            validate_prior_rows(
                rows,
                inputs["prompts"],
                settings,
                _phase_ids(config, len(inputs["prompts"]), phase),
                phase,
            )
            if any(
                row.get("split") != phase or "disorder_scores" not in row
                for row in rows
            ):
                raise ValueError(
                    "Fresh rows must preserve their phase and full residue predictions"
                )
            _verify_hashes(output, frozen, sources)
            _write_rows(output / f"{phase}_rows.jsonl", rows)
            frozen[f"{phase}_rows.jsonl"] = file_hash(output / f"{phase}_rows.jsonl")
            if phase == "calibration":
                target = calibrate_target(rows, design, config["calibration_settings"])
                write_json(output / "target.json", target)
                frozen["target.json"] = file_hash(output / "target.json")
                if target["screen_passed"] is not True:
                    status.update(
                        status="calibration_failed",
                        reasons=target["reasons"],
                        validation_started=False,
                    )
                    break
                write_json(output / "target_freeze.json", {"sha256": frozen})
                frozen["target_freeze.json"] = file_hash(output / "target_freeze.json")
                status["validation_started"] = False
            else:
                # Load the exact frozen target, rather than retaining a mutable fit object.
                target = json.loads((output / "target.json").read_text())
                report = validate_target(rows, target, config["calibration_settings"])
                write_json(output / "validation_report.json", report)
                status.update(
                    status=f"validation_{report['status']}",
                    reasons=report["reasons"],
                    validation_started=True,
                )
        _verify_hashes(output, frozen, sources)
        status["elapsed_seconds"] = time.monotonic() - started
        write_json(output / "costs.json", costs)
        write_json(output / "status.json", status)
        (output / "report.md").write_text(report_markdown(status, target, report))
        artifacts = {
            str(path.relative_to(output)): file_hash(path)
            for path in output.rglob("*")
            if path.is_file()
        }
        write_json(
            output / "study_manifest.json",
            {"status": status["status"], "sha256": artifacts},
        )
    except BaseException as error:
        status.update(
            status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed",
            error_type=type(error).__name__,
            error=str(error),
            elapsed_seconds=time.monotonic() - started,
            partial_phase_costs_may_be_missing=True,
        )
        write_json(output / "costs.json", costs)
        write_json(output / "status.json", status)
        raise
    return output


def run_study(config, output, device="cuda"):
    """Only the human launches this path; models load lazily after setup freezes."""
    output = project_path(output).resolve()
    if output.exists():
        raise FileExistsError(
            f"Preserving existing run {output}; automatic resume is unsupported"
        )
    if device not in ("cpu", "cuda"):
        raise ValueError("Use cpu or cuda")
    # This standalone entry point bypasses the root CLI's deterministic CUDA setup.
    # Set it before the lazy torch import or any CUDA context can be initialized.
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    inputs, design, provenance = preflight(config)
    sampling = {**inputs["config"], "batch_size": config["batch_size"]}
    sources = source_paths()
    provenance["cuda_visible_devices"] = os.environ.get("CUDA_VISIBLE_DEVICES")
    provenance["requested_device"] = device
    provenance["cublas_workspace_config"] = os.environ["CUBLAS_WORKSPACE_CONFIG"]
    reference = None
    scorers = None
    setup_costs = {}
    with ExitStack() as stack:

        def collect(phase, per_prompt, seed):
            nonlocal reference, scorers
            import torch

            from ..backbone import FrozenProGen
            from ..idr.scoring import predict_disorder
            from .generation_experiment import TrainingScorers, generate_panel
            from .paddle_client import PaddleClient

            if reference is None:
                torch.set_num_threads(config["cpu_threads"])
                torch.use_deterministic_algorithms(True)
                torch.backends.cuda.matmul.allow_tf32 = False
                torch.backends.cudnn.allow_tf32 = False
                started = time.monotonic()
                reference = FrozenProGen.from_checkpoint(
                    project_path(sampling["checkpoint"]),
                    device=device,
                    precision="float32",
                )
                setup_costs["progen_load_seconds"] = time.monotonic() - started
                started = time.monotonic()
                paddle = stack.enter_context(
                    PaddleClient(
                        batch_size=config["paddle_batch_size"],
                        cpu_threads=config["paddle_cpu_threads"],
                    )
                )
                setup_costs["paddle_startup_seconds"] = time.monotonic() - started
                scorers = TrainingScorers(
                    paddle,
                    predict_disorder,
                    ConstrainedRewardConfig(**sampling["reward"]),
                )
            started = time.monotonic()
            rows = generate_panel(
                reference,
                None,
                inputs["prompts"],
                sampling,
                torch.Generator(device=reference.device).manual_seed(seed),
                per_prompt,
                arm="prior",
                replicate="development",
                stage=phase,
            )
            generation_seconds = time.monotonic() - started
            paddle_scores, disorder_scores = scorers.predict(rows, phase)
            for index, row in enumerate(rows):
                values = np.asarray(disorder_scores[index], dtype=float)
                fraction = float((values > scorers.settings.disorder_cutoff).mean())
                row.update(
                    split=phase,
                    paddle_score=float(paddle_scores[index]),
                    disorder_scores=values.tolist(),
                    disorder_mean=float(values.mean()),
                    disorder_fraction=fraction,
                    disorder_pass=fraction
                    >= scorers.settings.minimum_disordered_fraction,
                )
            return rows, {
                "sequences": len(rows),
                "generation_seconds": generation_seconds,
                "scoring": dict(scorers.costs[phase]),
                "setup": setup_costs if phase == "calibration" else {},
                "cumulative_reference_work": dict(reference.work),
                "cumulative_paddle_runtime": scorers.paddle.provenance(),
            }

        return execute_study(
            config, output, inputs, design, provenance, collect, sources
        )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="configs/activation-calibration.json")
    parser.add_argument("--output")
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args(argv)
    config = json.loads(project_path(args.config).read_text())
    if args.check_only:
        _, _, provenance = preflight(config)
        print(json.dumps(provenance, indent=2))
    else:
        if args.output is None:
            parser.error("--output is required unless --check-only")
        print(run_study(config, args.output, args.device))


if __name__ == "__main__":
    main()
