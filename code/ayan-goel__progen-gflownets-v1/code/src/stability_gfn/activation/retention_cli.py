"""Launch the paired retention study and recover only its frozen final evaluation."""

import argparse
import fcntl
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from ..artifacts import file_hash, write_json
from .assets import project_path
from .generation_cli import (
    _across_repeats,
    _artifact_path,
    _cost_lines,
    _load_adhunter_outputs,
    _mark_study_complete,
    _number,
)
from .generation_evaluation import (
    ARMS,
    load_frozen_candidates,
    verify_generation_freeze,
)
from .retention_evaluation import (
    CONDITIONS,
    OBJECTIVES,
    evaluate_retention,
    validate_retention_rows,
)

AGGREGATION_SOURCES = (
    "generation_evaluation.py",
    "generation_cli.py",
    "retention_evaluation.py",
    "retention_cli.py",
)


def _verify_aggregation_source(manifest):
    """Refuse a changed reporting implementation before reading final outcomes."""
    hashes = {}
    for name in AGGREGATION_SOURCES:
        expected = manifest["artifacts"].get(f"source/{name}")
        actual = file_hash(Path(__file__).parent / name)
        if expected is None or expected["sha256"] != actual:
            raise ValueError(
                f"Final aggregation source differs from frozen code: {name}"
            )
        hashes[name] = actual
    return hashes


def _read_frozen_inputs(run):
    """Require the full two-condition panel before launching ADhunter."""
    manifest_path = Path(run) / "final_manifest.json"
    rows, manifest = load_frozen_candidates(manifest_path)
    source_hashes = _verify_aggregation_source(manifest)
    inputs = {
        name: json.loads(_artifact_path(manifest_path, manifest, name).read_text())
        for name in (
            "config",
            "calibration",
            "training_tails",
            "reference_tails",
            "prompts",
            "costs",
        )
    }
    validate_retention_rows(
        rows, inputs["config"], [prompt["id"] for prompt in inputs["prompts"]]
    )
    return manifest_path, manifest, rows, inputs, source_hashes


def report_markdown(result):
    """Keep raw strength, quality, retention effects and costs visible together."""
    metrics = result["metrics"]
    repeats = metrics["replicate_order"]
    lines = [
        "# Activation retention: final computational evaluation",
        "",
        "The primary endpoint is raw **ADhunter predicted activation strength**. "
        "The validated reward is fixed; all conditions, repeats, checkpoints and "
        "candidate identities were frozen before ADhunter scoring. PADDLE and "
        "disorder supplied training and selection feedback.",
        "",
        "Each number averages fixed prompts equally. The ± value is the sample "
        "standard deviation across three paired training seeds, not a confidence "
        "interval across generated sequences. GFN and supervision share acquisition "
        "within each condition; retention may change later discoveries across conditions.",
        "",
        "| Condition | Arm | ADhunter mean ± seed SD | ADhunter by seed | Disorder / requested | Distinct eligible noncopy / requested |",
        "|---|---|---:|---|---:|---:|",
    ]
    for condition in CONDITIONS:
        for arm in ARMS:
            points = [
                metrics["conditions"][condition]["replicates"][repeat][arm][
                    "equal_prompt"
                ]
                for repeat in repeats
            ]
            strength = [point["mean_adhunter_score"] for point in points]
            disorder = np.mean(
                [point["disorder_pass_fraction_of_requested"] for point in points]
            )
            noncopy = np.mean(
                [
                    point["distinct_disorder_noncopy_fraction_of_requested"]
                    for point in points
                ]
            )
            lines.append(
                f"| {condition} | {arm} | {_across_repeats(strength)} | "
                f"{', '.join(_number(value) for value in strength)} | {disorder:.1%} | {noncopy:.1%} |"
            )
    lines.extend(
        [
            "",
            "Distinct eligible noncopy tails are counted within each prompt against "
            "one common training-tail union across every condition and repeat. They "
            "are not proven novel sequence families or biologically active sequences.",
            "",
            "| Raw ADhunter contrast | Paired differences by seed | Mean ± seed SD |",
            "|---|---|---:|",
        ]
    )
    comparisons = [
        (
            f"{arm}: retention minus no retention",
            metrics["paired_retention_effects"][arm]["mean_adhunter_score"],
        )
        for arm in OBJECTIVES
    ]
    comparisons.extend(
        (
            f"{condition}: GFN minus supervision",
            metrics["conditions"][condition]["paired_differences"][
                "gfn_minus_supervised"
            ]["mean_adhunter_score"],
        )
        for condition in CONDITIONS
    )
    comparisons.append(
        (
            "Interaction: GFN retention gain minus supervised retention gain",
            metrics["retention_by_objective_interaction"]["mean_adhunter_score"],
        )
    )
    for label, point in comparisons:
        lines.append(
            f"| {label} | {', '.join(_number(value) for value in point['values'])} | {_across_repeats(point['values'])} |"
        )
    screen = metrics["prospective_engineering_screen"]
    lines.extend(
        [
            "",
            f"The prospective descriptive screen requires a raw ADhunter retention gain "
            f"of at least {screen['minimum_raw_adhunter_advantage']:g}, retained-policy "
            f"disorder eligibility of at least {screen['minimum_equal_prompt_disorder']:.0%}, "
            "and no reduction in distinct eligible noncopy yield, in every paired repeat. "
            "A GFN-specific screen additionally requires the same minimum raw advantage "
            "over retained supervision, no lower distinct eligible noncopy yield than "
            "retained supervision, and a positive retention interaction in every repeat.",
            "",
            "| Screen | All three repeats pass |",
            "|---|---|",
        ]
    )
    for name, passed in screen["all_replicates_pass"].items():
        lines.append(f"| {name} | {'yes' if passed else 'no'} |")
    lines.extend(
        [
            "",
            "These are descriptive point thresholds, not statistical significance or "
            "biological validation. A positive interaction alone does not establish "
            "higher absolute GFN performance. No automatic continuation follows.",
            "",
            "`metrics.json` retains every fixed prompt and seed, conditional eligible "
            "and eligible-noncopy ADhunter means, prompt-specific fractions below and "
            "above the frozen PADDLE clipping range, sampled KL diagnostics, exact/near "
            "training copies, nearest-reference identities, 80%-identity connected "
            "components, selection shortfalls and all prospective screen checks. "
            "Conditional means remain undefined if any fixed prompt has no qualifying "
            "outputs. Connected components are descriptive sequence groups, not evolutionary families.",
            "",
            "Generate-and-select ranks only disorder-eligible prior proposals by PADDLE. "
            "Its score means condition on emitted candidates; requested-slot shortfalls "
            "remain in yield denominators. Selected distributions have no normalized "
            "policy probability and therefore no KL estimate.",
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
            "All discovery proposals and rejected candidates count toward acquisition "
            "cost. Shared acquisition within each condition does not establish standalone "
            "method efficiency. The repeated plain-prior baseline is not an additional "
            "independent training repeat.",
            "",
            "PADDLE and disorder are optimized diagnostics. ADhunter retains its own "
            "quantitative scale; no activity-success threshold is defined. Earlier "
            "inspected evaluator outcomes make this research sequence development evidence. "
            "Predictor agreement does not establish experimental activity, and no experimental "
            "activity of generated IDRs has been measured here.",
            "",
        ]
    )
    return "\n".join(lines)


def evaluate_run(run, output, device="cuda"):
    """Score the complete frozen panel, or aggregate already completed scores."""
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
                subprocess.run(
                    [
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
                        str(
                            _artifact_path(
                                manifest_path, manifest, "evaluator_manifest"
                            )
                        ),
                    ],
                    check=True,
                )
            scores, provenance = _load_adhunter_outputs(
                scorer_folder, manifest_path, manifest, rows
            )
            verify_generation_freeze(manifest_path)
            _verify_aggregation_source(manifest)
            write_json(
                status_path, {"status": "running", "stage": "frozen_score_summary"}
            )
            aggregation_started = time.monotonic()
            metrics = evaluate_retention(
                rows,
                scores,
                inputs["training_tails"],
                config=config,
                reference_tails=inputs["reference_tails"],
                target=inputs["calibration"],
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
            _verify_aggregation_source(manifest)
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


def run_study(config_path, output, device="cuda", *, gpus=None):
    """Finish the training process before loading the withheld ESM evaluator."""
    if gpus is not None:
        if device != "cuda":
            raise ValueError("--gpus requires --device cuda")
        from .retention_parallel import run_parallel

        return run_parallel(config_path, output, gpus)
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
            "stability_gfn.activation.retention_cli",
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


def check_study(config_path, output=None, *, gpus=None):
    """Run metadata preflight without loading any model or executing a scorer."""
    from .retention_experiment import preflight

    config = json.loads(project_path(config_path).read_text())
    plan = None
    if gpus is not None:
        from .retention_parallel import make_parallel_plan

        plan = make_parallel_plan(config, gpus)
    report = preflight(config)
    if plan is not None:
        report["parallel_plan"] = plan
    if output is not None:
        path = project_path(output)
        path.parent.mkdir(parents=True, exist_ok=True)
        write_json(path, report)
    return report


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("run", "fit"):
        command = commands.add_parser(name)
        command.add_argument("--config", default="configs/activation-retention.json")
        command.add_argument("--output", required=True)
        command.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
        if name == "fit":
            command.add_argument(
                "--replicate", help="Internal worker: fit one configured repeat"
            )
        else:
            command.add_argument("--gpus", help="Two or three GPU numbers, e.g. 0,1")
    evaluate = commands.add_parser("evaluate")
    evaluate.add_argument("--run", required=True)
    evaluate.add_argument("--output", required=True)
    evaluate.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    check = commands.add_parser("check")
    check.add_argument("--config", default="configs/activation-retention.json")
    check.add_argument("--output")
    check.add_argument(
        "--gpus", help="Validate the two- or three-GPU mapping without running models"
    )
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.command == "fit":
        from .retention_experiment import run_generation

        result = run_generation(
            json.loads(project_path(args.config).read_text()),
            project_path(args.output),
            args.device,
            replicate_name=args.replicate,
        )
    elif args.command == "run":
        result = run_study(args.config, args.output, args.device, gpus=args.gpus)
    elif args.command == "check":
        result = json.dumps(
            check_study(args.config, args.output, gpus=args.gpus), indent=2
        )
    else:
        result = evaluate_run(args.run, args.output, args.device)
    print(result)


if __name__ == "__main__":
    main()
