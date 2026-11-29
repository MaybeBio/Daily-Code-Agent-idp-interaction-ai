"""Train in a child process, then evaluate immutable outputs with ADhunter.

The training process exits before the ESM evaluator is loaded, releasing ProGen
GPU memory. Evaluation recovery never launches training or chooses new samples.
"""

import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from ..artifacts import file_hash, write_json
from .assets import project_path
from .generation_evaluation import (
    ARMS,
    evaluate_generation,
    load_frozen_candidates,
    verify_generation_freeze,
)


def _artifact_path(manifest_path, manifest, name):
    entry = manifest["artifacts"].get(name)
    if entry is None:
        raise ValueError(f"Required final-report input was not frozen: {name}")
    return (manifest_path.parent / entry["path"]).resolve()


def _verify_aggregation_source(manifest):
    """Do not aggregate with metric/report code changed after final freezing."""
    hashes = {}
    for name in ("generation_evaluation.py", "generation_cli.py"):
        expected = manifest["artifacts"].get(f"source/{name}")
        actual = file_hash(Path(__file__).parent / name)
        if expected is None or expected["sha256"] != actual:
            raise ValueError(
                f"Final aggregation source differs from frozen code: {name}"
            )
        hashes[name] = actual
    return hashes


def _read_frozen_inputs(run):
    manifest_path = run / "final_manifest.json"
    rows, manifest = load_frozen_candidates(manifest_path)
    source_hashes = _verify_aggregation_source(manifest)
    inputs = {}
    for name in ("config", "training_tails", "reference_tails", "prompts", "costs"):
        path = _artifact_path(manifest_path, manifest, name)
        inputs[name] = json.loads(path.read_text())
    config = inputs["config"]
    expected_replicates = sorted(item["name"] for item in config["replicates"])
    if sorted({row["replicate"] for row in rows}) != expected_replicates:
        raise ValueError(
            "Frozen candidates do not retain the configured training repeats"
        )
    expected_prompts = {prompt["id"] for prompt in inputs["prompts"]}
    if {row["prompt_id"] for row in rows} != expected_prompts:
        raise ValueError("Frozen candidate prompts differ from the fixed prompt panel")
    count = config["evaluation_samples_per_prompt"]
    if type(count) is not int or count <= 0:
        raise ValueError("The evaluation sample budget must be a positive integer")
    for replicate in expected_replicates:
        for prompt in expected_prompts:
            for arm in ARMS:
                observed = sum(
                    row["replicate"] == replicate
                    and row["prompt_id"] == prompt
                    and row["arm"] == arm
                    for row in rows
                )
                if (arm != "selected" and observed != count) or observed > count:
                    raise ValueError(
                        "Frozen candidates violate the prespecified sample budget"
                    )
    return manifest_path, manifest, rows, inputs, source_hashes


def _load_adhunter_outputs(folder, manifest_path, manifest, rows):
    """Require complete score provenance and an exact ID join before aggregation."""
    if not (folder / "status.json").is_file():
        raise ValueError(
            "ADhunter scoring is incomplete; use a new evaluation output folder"
        )
    status = json.loads((folder / "status.json").read_text())
    if status.get("status") != "complete":
        raise ValueError(
            "ADhunter scoring is incomplete; use a new evaluation output folder"
        )
    provenance = json.loads((folder / "provenance.json").read_text())
    required = {
        "final_manifest_sha256": file_hash(manifest_path),
        "frozen_payload_sha256": manifest["manifest_sha256"],
        "candidates_sha256": manifest["artifacts"]["candidates"]["sha256"],
        "predictions_sha256": file_hash(folder / "predictions.jsonl"),
        "rows_requested": len(rows),
        "outputs_selected_using_adhunter": False,
        "activity_threshold": None,
    }
    for key, expected in required.items():
        if key not in provenance or provenance[key] != expected:
            raise ValueError(
                f"ADhunter result provenance does not match frozen inputs: {key}"
            )
    scores = {}
    for line in (folder / "predictions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        identifier = row["id"]
        if identifier in scores:
            raise ValueError("Duplicate IDs in final ADhunter predictions")
        value = row["adhunter_score"]
        variance = row["ensemble_variance"]
        if (
            isinstance(value, bool)
            or isinstance(variance, bool)
            or not isinstance(value, (int, float))
            or not isinstance(variance, (int, float))
            or not np.isfinite(value)
            or not np.isfinite(variance)
            or variance < 0
        ):
            raise ValueError("Invalid final ADhunter score or ensemble variance")
        scores[identifier] = value
    if set(scores) != {row["id"] for row in rows}:
        raise ValueError("Final ADhunter prediction IDs differ from frozen candidates")
    return scores, provenance


def _number(value):
    return "undefined" if value is None else f"{value:.3f}"


def _across_repeats(values):
    if any(value is None for value in values):
        return "undefined (missing outputs)"
    center = float(np.mean(values))
    spread = float(np.std(values, ddof=1)) if len(values) > 1 else None
    return _number(center) + (f" ± {_number(spread)}" if spread is not None else "")


def _cost_lines(value, prefix=""):
    """Display every saved scalar cost without guessing the trainer's schema."""
    lines = []
    for key, item in value.items():
        label = f"{prefix}.{key}" if prefix else key
        if isinstance(item, dict):
            lines.extend(_cost_lines(item, label))
        elif isinstance(item, (int, float)) and not isinstance(item, bool):
            lines.append(f"| {label} | {item:g} |")
    return lines


def report_markdown(result):
    """Present predicted strength, independent repeats and all requested slots."""
    metrics = result["metrics"]
    repeats = metrics["replicate_order"]
    lines = [
        "# Activation-guided generation: final computational evaluation",
        "",
        "The headline evaluator is withheld **ADhunter predicted activation strength**. "
        "PADDLE supplied training and selection scores. All candidates, checkpoints "
        "and selection decisions were frozen before ADhunter scoring.",
        "",
        "Values below average equal-prompt summaries over independent training repeats. "
        "The ± value is the sample standard deviation across repeats, not a confidence "
        "interval over thousands of generated sequences.",
        "",
        "| Arm | ADhunter mean ± seed SD | ADhunter means by seed | Disorder passes / requested | Distinct noncopy / requested* | Emitted / requested |",
        "|---|---:|---|---:|---:|---:|",
    ]
    for arm in ARMS:
        points = [
            metrics["replicates"][repeat][arm]["equal_prompt"] for repeat in repeats
        ]
        strength = [point["mean_adhunter_score"] for point in points]
        disorder = np.mean(
            [point["disorder_pass_fraction_of_requested"] for point in points]
        )
        noncopy = np.mean(
            [point["distinct_noncopy_fraction_of_requested"] for point in points]
        )
        emitted = sum(point["emitted"] for point in points)
        requested = sum(point["requested"] for point in points)
        lines.append(
            f"| {arm} | {_across_repeats(strength)} | "
            f"{', '.join(_number(value) for value in strength)} | {disorder:.1%} | "
            f"{noncopy:.1%} | {emitted:,} / {requested:,} |"
        )
    lines.extend(
        [
            "",
            "*Distinct noncopy tails are counted within each prompt against the common "
            "training-tail union. This does not establish absence from PLM pretraining "
            "or biological novelty. No ADhunter activity-success threshold is defined.",
            "",
            "Generate-and-select uses only fixed disorder eligibility and PADDLE ranking. "
            "Its ADhunter means condition on emitted eligible candidates; shortfalls stay "
            "in requested-slot denominators. A completely empty prompt makes its equal-prompt "
            "strength mean undefined rather than dropping that prompt.",
            "",
            "| GFN minus comparator | ADhunter differences by seed | Mean ± seed SD | Range |",
            "|---|---|---:|---|",
        ]
    )
    for comparison, values in metrics["paired_differences"].items():
        point = values["mean_adhunter_score"]
        bounds = point["range"]
        lines.append(
            f"| {comparison.removeprefix('gfn_minus_')} | "
            f"{', '.join(_number(value) for value in point['values'])} | "
            f"{_across_repeats(point['values'])} | "
            f"{('[' + _number(bounds[0]) + ', ' + _number(bounds[1]) + ']') if bounds else 'undefined'} |"
        )
    lines.extend(
        [
            "",
            "Positive paired differences favor GFN on this predictor. They do not by "
            "themselves establish a practically sufficient improvement; read disorder, "
            "copying, diversity, selection shortfalls and cost together. No automatic winner is selected.",
            "",
            "| Arm | Optimized PADDLE mean by seed | Exact training-copy fraction by seed |",
            "|---|---|---|",
        ]
    )
    for arm in ARMS:
        paddle = []
        copying = []
        for repeat in repeats:
            values = metrics["replicates"][repeat][arm]
            paddle.append(
                values["emitted_row_distributions"]["paddle_optimized_diagnostic"][
                    "mean"
                ]
            )
            prompts = list(values["per_prompt"].values())
            emitted = sum(point["emitted"] for point in prompts)
            copies = sum(
                (point["exact_training_copy_fraction_of_emitted"] or 0)
                * point["emitted"]
                for point in prompts
            )
            copying.append(copies / emitted if emitted else None)
        lines.append(
            f"| {arm} | {', '.join(_number(value) for value in paddle)} | "
            f"{', '.join('undefined' if value is None else f'{value:.1%}' for value in copying)} |"
        )
    lines.extend(
        [
            "",
            "PADDLE and predicted disorder were optimized; they are diagnostics, not "
            "independent biological verification. ADhunter operates on its own model scale. "
            "Shared training sources and assay biases limit predictor independence.",
            "",
            "Full score distributions, every prompt/seed, near-copy checks (at most five "
            "aligned differences in 53 residues), nearest-reference identity and within-prompt "
            "80%-identity connected components are retained in `metrics.json`. Aligned "
            "identity is a descriptive comparison, not an exhaustive homology search.",
            "",
            "| Recorded cost | Value |",
            "|---|---:|",
        ]
    )
    lines.extend(_cost_lines(result["costs"]))
    lines.extend(_cost_lines(result["evaluator_cost"], "final_adhunter"))
    lines.extend(
        [
            "",
            "Count rejected proposals and scoring/training costs when comparing practical "
            "efficiency. Shared GFN/supervised acquisition does not establish separately "
            "operated method efficiency. These findings concern computational predictions; "
            "no experimental activity of generated IDRs is established.",
            "",
        ]
    )
    return "\n".join(lines)


def _mark_study_complete(run, report, manifest_path):
    """Advance the unfrozen run status only after verified evaluation succeeds."""
    status_path = run / "status.json"
    status = json.loads(status_path.read_text()) if status_path.exists() else {}
    status.update(
        status="complete",
        evaluation_report=str(report.resolve()),
        final_manifest_sha256=file_hash(manifest_path),
    )
    write_json(status_path, status)


def evaluate_run(run, output, device="cuda"):
    """Score frozen candidates, or recover aggregation from completed scores."""
    import fcntl

    if device not in ("cpu", "cuda"):
        raise ValueError("device must be cpu or cuda")
    run = project_path(run).resolve()
    output = project_path(output).resolve()
    if run == output:
        raise ValueError(
            "Evaluation output must be separate from the frozen training folder"
        )
    manifest_path, manifest, rows, inputs, source_hashes = _read_frozen_inputs(run)
    config = inputs["config"]
    identity = {
        "final_manifest_sha256": file_hash(manifest_path),
        "source_sha256": source_hashes,
        "python": platform.python_version(),
        "numpy": np.__version__,
    }
    identity_path = output / "evaluation_identity.json"
    if output.exists():
        if (
            not identity_path.is_file()
            or json.loads(identity_path.read_text()) != identity
        ):
            raise ValueError(
                "Existing evaluation output has a different or missing frozen identity"
            )
    else:
        output.mkdir(parents=True, exist_ok=False)
        write_json(identity_path, identity)
    with (output / ".lock").open("w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(
                "This final evaluation folder is already in use"
            ) from error
        status_path = output / "status.json"
        status = json.loads(status_path.read_text()) if status_path.exists() else {}
        if status.get("status") == "complete":
            for name in ("metrics.json", "report.md"):
                if file_hash(output / name) != status["result_sha256"][name]:
                    raise ValueError("Completed final report changed after saving")
            _load_adhunter_outputs(output / "adhunter", manifest_path, manifest, rows)
            _mark_study_complete(run, output / "report.md", manifest_path)
            return output / "report.md"
        started = time.monotonic()
        try:
            scorer_folder = output / "adhunter"
            if not scorer_folder.exists():
                write_json(
                    status_path, {"status": "running", "stage": "withheld_adhunter"}
                )
                command = [
                    sys.executable,
                    "-m",
                    "stability_gfn.activation.adhunter_cli",
                    "--manifest",
                    str(manifest_path),
                    "--output",
                    str(scorer_folder),
                    "--device",
                    device,
                    "--batch-size",
                    str(config["adhunter_batch_size"]),
                    "--assets",
                    str(_artifact_path(manifest_path, manifest, "evaluator_manifest")),
                ]
                subprocess.run(command, check=True)
            scores, provenance = _load_adhunter_outputs(
                scorer_folder, manifest_path, manifest, rows
            )
            verify_generation_freeze(manifest_path)
            _verify_aggregation_source(manifest)
            write_json(
                status_path, {"status": "running", "stage": "frozen_score_summary"}
            )
            aggregation_started = time.monotonic()
            metrics = evaluate_generation(
                rows,
                scores,
                inputs["training_tails"],
                expected_per_prompt=config["evaluation_samples_per_prompt"],
                expected_replicates=len(config["replicates"]),
                reference_tails=inputs["reference_tails"],
            )
            result = {
                "metrics": metrics,
                "costs": inputs["costs"],
                "evaluator_cost": {
                    key: provenance[key]
                    for key in (
                        "rows_requested",
                        "unique_tails_scored",
                        "esm_forward_batches",
                        "head_sequence_evaluations",
                        "elapsed_seconds",
                    )
                },
                "final_manifest_sha256": file_hash(manifest_path),
                "adhunter_predictions_sha256": provenance["predictions_sha256"],
                "aggregation_seconds": time.monotonic() - aggregation_started,
                "outcomes_used_for_selection": False,
            }
            verify_generation_freeze(manifest_path)
            write_json(output / "metrics.json", result)
            (output / "report.md").write_text(report_markdown(result))
            write_json(
                status_path,
                {
                    "status": "complete",
                    "result_sha256": {
                        name: file_hash(output / name)
                        for name in ("metrics.json", "report.md")
                    },
                    "elapsed_seconds_this_invocation": time.monotonic() - started,
                },
            )
        except Exception as error:
            write_json(status_path, {"status": "failed", "error": str(error)})
            raise
        _mark_study_complete(run, output / "report.md", manifest_path)
    return output / "report.md"


def run_study(config_path, output, device="cuda"):
    """Release the training process before loading the withheld ESM evaluator."""
    config_path = project_path(config_path).resolve()
    output = project_path(output).resolve()
    if device not in ("cpu", "cuda"):
        raise ValueError("device must be cpu or cuda")
    if not config_path.is_file():
        raise FileNotFoundError(config_path)
    if output.exists():
        raise FileExistsError(
            f"Training output already exists: {output}; recover evaluation separately"
        )
    subprocess.run(
        [
            sys.executable,
            "-m",
            "stability_gfn.activation.generation_cli",
            "fit",
            "--config",
            str(config_path),
            "--output",
            str(output),
            "--device",
            device,
        ],
        check=True,
    )
    return evaluate_run(output, output / "evaluation", device)


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("run", "fit"):
        command = commands.add_parser(name)
        command.add_argument("--config", default="configs/activation-generation.json")
        command.add_argument("--output", required=True)
        command.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    evaluate = commands.add_parser("evaluate")
    evaluate.add_argument("--run", required=True)
    evaluate.add_argument("--output", required=True)
    evaluate.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.command == "fit":
        # Only this explicitly invoked child imports the generation/training code.
        from .generation_experiment import run_generation

        config = json.loads(project_path(args.config).read_text())
        result = run_generation(config, project_path(args.output), args.device)
    elif args.command == "run":
        result = run_study(args.config, args.output, args.device)
    else:
        result = evaluate_run(args.run, args.output, args.device)
    print(result)


if __name__ == "__main__":
    main()
