"""Prepare and run the bounded activation-scorer audit on published measurements."""

import importlib.metadata
import importlib.util
import json
import shutil
import time
from pathlib import Path

import numpy as np

from .assets import ROOT, project_path, sha256, verify_assets
from .data import load_sanborn_references, prepare_data
from .metrics import composition_ridge_oof, evaluate_scores
from .scorer import PaddleNoSS


def write_json(path, value):
    """Reject nonfinite results rather than emitting nonstandard JSON."""
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def inspect_inputs(config, fetch=False):
    """Check inputs and known exposure without scoring or fitting any sequence."""
    assets = verify_assets(config, fetch=fetch)
    data_root = project_path(config["data_root"])
    training, protein_windows, broader_study, reference_audit = load_sanborn_references(
        data_root / "raw/sanborn2021_figure1_source_data1.xlsx"
    )
    rows, data_audit = prepare_data(
        data_root / "raw/hummel2024_table_s4.xlsx",
        reference_sequences=training,
        reference_protein_windows=protein_windows,
    )
    if len({row["sequence"] for row in rows}) != len(rows):
        raise ValueError("Duplicate peptides require an explicit grouping revision.")
    if len({row["parent_id"] for row in rows}) < config["composition_folds"]:
        raise ValueError("Too few parent groups for the declared composition folds.")
    if config["activity_field"] != "log2_activity":
        raise ValueError("This protocol uses source log2 measured activity.")
    if config["batch_size"] < 1 or config["cpu_threads"] < 1:
        raise ValueError("CPU thread and batch counts must be positive.")
    if not 0 < config["top_fraction"] <= 1 or config["bootstrap_repeats"] < 1:
        raise ValueError(
            "Specify a valid selection fraction and positive bootstrap count."
        )
    data_audit["broader_study_reference_matches_retained"] = sum(
        row["sequence"] in broader_study for row in rows
    )
    data_audit["broader_study_reference_interpretation"] = (
        "Later study measurements are not all model-training examples; these matches "
        "are reported separately, not treated as proven training exposure."
    )
    audit = {
        "assets": assets,
        "reference_exposure": reference_audit,
        "dataset": data_audit,
        "real_model_executed": False,
        "biological_reward_adopted": False,
    }
    return rows, audit


def check_upstream_equivalence(scorer, sequences, upstream_path):
    """On user execution, compare our adapter with pinned upstream predict().

    Reuse the already loaded ensemble through the upstream loader hook, preserving
    its constructor's independent offset and avoiding a second weight copy.
    This executes real predictions only inside the user-run audit.
    """
    spec = importlib.util.spec_from_file_location(
        "paddle_audit_upstream", upstream_path
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load the pinned upstream adapter: {upstream_path}")
    upstream = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(upstream)
    upstream.load_models = lambda model_name: scorer.models
    reference = upstream.PADDLE_noSS()
    expected = np.asarray(reference.predict(sequences), dtype=float).reshape(-1)
    actual = np.asarray(scorer.predict(sequences), dtype=float)
    if not np.allclose(actual, expected, rtol=1e-5, atol=1e-5):
        raise ValueError("Native PADDLE adapter disagrees with upstream predictions.")
    return {
        "sequences_checked": len(sequences),
        "maximum_absolute_difference": float(np.max(np.abs(actual - expected))),
        "relative_tolerance": 1e-5,
        "absolute_tolerance": 1e-5,
        "passed": True,
    }


def format_number(value):
    return "undefined" if value is None else f"{value:.4f}"


def report_markdown(result):
    """Explain screening utility while keeping prediction and function distinct."""
    lines = [
        "# Activation scorer audit",
        "",
        "Frozen PADDLE-noSS on an external, PADDLE-selected library measured in a "
        "yeast reporter assay. No ProGen or GFN was trained or sampled.",
        "",
        "| Sequence origin | Tiles | Parents | PADDLE Spearman | Composition Spearman | "
        "PADDLE top-10% uplift | Composition top-10% uplift |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    fraction = result["metrics"]["top_fraction"]
    lines[4] = lines[4].replace("top-10%", f"top-{100 * fraction:g}%")
    for name, values in result["metrics"]["strata"].items():
        paddle = values["paddle"]
        composition = values["composition"]
        lines.append(
            f"| {name} | {values['rows']} | {values['parent_groups']} | "
            f"{format_number(paddle['spearman'])} | "
            f"{format_number(composition['spearman'])} | "
            f"{format_number(paddle['selection_uplift'])} | "
            f"{format_number(composition['selection_uplift'])} |"
        )
    lines.extend(
        [
            "",
            "Uplift is the selected candidates' mean measured **log2 activity** minus "
            "the candidate library mean; it is not a success probability. Composition "
            "predictions use parent-held-out folds, not in-sample fits.",
            "",
            "## Equal-parent selection evidence",
            "",
            "Each parent contributes equal total weight. Intervals resample whole "
            "parents, keeping overlapping tiles together; the composition predictions "
            "are fixed during resampling.",
            "",
            "| Origin | PADDLE uplift, 95% CI | PADDLE minus composition, 95% CI |",
            "|---|---|---|",
        ]
    )
    for name, values in result["metrics"]["strata"].items():
        intervals = values["parent_bootstrap"]
        displayed = []
        for method, metric in (
            ("paddle", "equal_parent_selection_uplift"),
            ("paddle_minus_composition", "equal_parent_selection_mean"),
        ):
            interval = intervals[method][metric]
            bounds = interval["ci95"]
            displayed.append(
                f"{format_number(interval['estimate'])} "
                f"[{format_number(bounds[0])}, {format_number(bounds[1])}]"
                if bounds is not None
                else "insufficient parent groups"
            )
        lines.append(f"| {name} | {displayed[0]} | {displayed[1]} |")
    lines.extend(
        [
            "",
            "## Decision boundary",
            "",
            "Review ranking and selection together, including both species and the "
            "composition comparison. Reproducible positive selection beyond composition "
            "can justify a bounded generation pilot. No enrichment, a composition "
            "baseline that matches/exceeds PADDLE, or conflicting species results argue "
            "against using PADDLE as the sole quantitative reward. Uncertain evidence "
            "stays inconclusive; this audit never automatically launches training.",
            "",
            "The library was selected by a PADDLE predictor, so these results do not "
            "estimate accuracy or yield on arbitrary newly generated sequences. "
            "Exact exposure filtering does not establish a homology-free holdout. "
            "Plant-origin labels were measured in yeast, not plant cells. "
            "Higher predicted activation is not experimental confirmation on new IDRs.",
            "",
            "Raw predictions, exposure checks, protocol settings, source snapshots, "
            "package versions and timing accompany this report. Existing charge results "
            "and all generation models remain unchanged.",
            "",
        ]
    )
    return "\n".join(lines)


def run_audit(config, output):
    """Execute real frozen scoring only when explicitly invoked by the user."""
    started = time.monotonic()
    rows, input_audit = inspect_inputs(config)
    output = project_path(output)
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / "config.json", config)
    write_json(output / "input_audit.json", input_audit)
    write_json(output / "status.json", {"status": "running", "stage": "loading_scorer"})
    snapshots = output / "source"
    snapshots.mkdir()
    for source in sorted(Path(__file__).parent.glob("*.py")):
        shutil.copyfile(source, snapshots / source.name)
    for source in (
        ROOT / "scripts/run_activation_audit.sh",
        ROOT / "requirements/activation-audit.txt",
        project_path(config["assets"]),
    ):
        shutil.copyfile(source, snapshots / source.name)
    write_json(
        output / "provenance.json",
        {
            "source_sha256": {
                path.name: sha256(path) for path in sorted(snapshots.iterdir())
            },
            "packages": {
                distribution.metadata["Name"]: distribution.version
                for distribution in importlib.metadata.distributions()
            },
            "device": "cpu",
            "phase": "frozen_scorer_validation_only",
        },
    )
    try:
        data_root = project_path(config["data_root"])
        print(
            f"Loading ten frozen PADDLE-noSS models; {len(rows):,} native 53-mers",
            flush=True,
        )
        scorer_started = time.monotonic()
        scorer = PaddleNoSS.from_directory(
            data_root / "paddle/models",
            batch_size=config["batch_size"],
            cpu_threads=config["cpu_threads"],
        )
        compatibility = check_upstream_equivalence(
            scorer,
            [row["sequence"] for row in rows[:16]],
            data_root / "paddle/paddle.py",
        )
        write_json(output / "upstream_equivalence.json", compatibility)
        predictions = []
        # Progress chunks do not alter the ensemble's bounded inference batches.
        chunk_size = config["batch_size"] * 4
        for start in range(0, len(rows), chunk_size):
            chunk = rows[start : start + chunk_size]
            predictions.extend(
                scorer.predict([row["sequence"] for row in chunk]).tolist()
            )
            print(f"Scored {len(predictions):,}/{len(rows):,} peptides", flush=True)
        scorer_seconds = time.monotonic() - scorer_started
        write_json(
            output / "status.json",
            {"status": "running", "stage": "composition_control"},
        )
        print("Fitting the parent-held-out composition control", flush=True)
        baseline_started = time.monotonic()
        composition = composition_ridge_oof(
            rows,
            folds=config["composition_folds"],
            alpha=config["composition_ridge_alpha"],
            seed=config["seed"],
        )
        baseline_seconds = time.monotonic() - baseline_started
        with (output / "predictions.jsonl").open("w") as handle:
            for row, score, baseline in zip(rows, predictions, composition):
                handle.write(
                    json.dumps(
                        {
                            **row,
                            "paddle_noSS_score": score,
                            "composition_oof_prediction": float(baseline),
                        },
                        allow_nan=False,
                    )
                    + "\n"
                )
        write_json(
            output / "status.json", {"status": "running", "stage": "parent_bootstrap"}
        )
        print(
            f"Computing {config['bootstrap_repeats']} paired parent bootstraps per stratum",
            flush=True,
        )
        metrics_started = time.monotonic()
        metrics = evaluate_scores(
            rows,
            predictions,
            composition,
            bootstrap_repeats=config["bootstrap_repeats"],
            seed=config["seed"],
            top_fraction=config["top_fraction"],
        )
        # Recheck all pinned input bytes before declaring this run complete.
        verified_after = verify_assets(config)
        if verified_after != input_audit["assets"]:
            raise ValueError("Inputs changed during the scorer audit.")
        result = {
            "metrics": metrics,
            "compatibility": compatibility,
            "decision": "review_required_no_automatic_training",
            "scope": config["scope"],
            "timing_seconds": {
                "loading_equivalence_and_scoring": scorer_seconds,
                "composition_control": baseline_seconds,
                "metrics": time.monotonic() - metrics_started,
                "total": time.monotonic() - started,
            },
        }
        write_json(output / "metrics.json", result)
        (output / "report.md").write_text(report_markdown(result))
        write_json(
            output / "status.json",
            {"status": "complete", "total_seconds": time.monotonic() - started},
        )
    except Exception as error:
        write_json(
            output / "status.json",
            {
                "status": "failed",
                "error_type": type(error).__name__,
                "error": str(error),
            },
        )
        raise
    return output / "report.md"
