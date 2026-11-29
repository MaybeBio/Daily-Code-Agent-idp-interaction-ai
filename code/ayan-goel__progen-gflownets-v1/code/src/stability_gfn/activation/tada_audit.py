"""Measured-data suitability check for a frozen TADA reward candidate.

PADDLE predictions are neither inputs nor comparison targets. This audit uses
measured development labels and never launches generation or adopts a reward.
"""

import hashlib
import importlib.metadata
import json
import os
import platform
import shutil
import time
from pathlib import Path

import numpy as np

from .assets import ROOT, project_path, sha256
from .metrics import composition_ridge_oof, evaluate_scores
from .tada_assets import verify_installed_tada, verify_tada_assets
from .tada_data import prepare_tada_data
from .tada_scorer import TadaScorer


def write_json(path, value):
    """Replace one complete artifact atomically; interrupted chunks are reusable."""
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    os.replace(temporary, path)


def fingerprint(value):
    serialized = json.dumps(value, sort_keys=True, allow_nan=False).encode()
    return hashlib.sha256(serialized).hexdigest()


def read_config(path="configs/tada-audit.json"):
    config = json.loads(project_path(path).read_text())
    if (
        config["scorer"] != "TADA_T2"
        or config["sequence_length"] != 53
        or config["aggregation"] != "maximum_native_40mer"
        or config["activity_field"] != "log2_activity"
    ):
        raise ValueError(
            "This protocol fixes TADA, native 53-mers and maximum aggregation"
        )
    for key in ("batch_size", "chunk_size", "cpu_threads", "bootstrap_repeats"):
        if (
            not isinstance(config[key], int)
            or isinstance(config[key], bool)
            or config[key] < 1
        ):
            raise ValueError(f"{key} must be a positive integer")
    if not 0 < config["top_fraction"] <= 1:
        raise ValueError("top_fraction must lie in (0, 1]")
    if config["composition_folds"] < 2 or config["composition_ridge_alpha"] <= 0:
        raise ValueError("Invalid composition-control settings")
    return config


def inspect_inputs(config, fetch=False):
    """Hash inputs and recompute parent exclusions without loading any model."""
    assets = verify_tada_assets(config, fetch=fetch)
    installed = verify_installed_tada(config["assets"])
    rows, dataset = prepare_tada_data(config, fetch=fetch)
    if len({row["parent_id"] for row in rows}) < config["composition_folds"]:
        raise ValueError("Insufficient parent groups for the declared folds")
    return rows, {
        "assets": assets,
        "installed_scorer": installed,
        "dataset": dataset,
        "rows_sha256": fingerprint(rows),
        "real_model_executed": False,
        "paddle_predictions_used": False,
    }


def aggregate_windows(values, expected_rows):
    """Presence of an active core: max over ALL 14 fixed 40-residue windows.

    This is a prospectively defined classifier summary, not calibrated activity.
    We keep the whole 53-mer as the candidate; no favorable crop is substituted.
    """
    windows = np.asarray(values, dtype=float)
    if windows.shape != (expected_rows, 14):
        raise ValueError("Expected exactly 14 window scores per 53-residue peptide")
    if not np.isfinite(windows).all() or np.any((windows < 0) | (windows > 1)):
        raise ValueError("TADA classifier scores must be finite and within [0, 1]")
    return windows.max(axis=1)


def source_files(config):
    """Pin only the data, metric and TADA implementation actually used here."""
    module = Path(__file__).parent
    return [
        module / name
        for name in (
            "assets.py",
            "data.py",
            "metrics.py",
            "tada_assets.py",
            "tada_data.py",
            "tada_scorer.py",
            "tada_audit.py",
            "tada_cli.py",
        )
    ] + [
        ROOT / "scripts/run_tada_audit.sh",
        ROOT / "scripts/setup_tada_audit.sh",
        ROOT / "requirements/tada-audit.txt",
        project_path(config["assets"]),
    ]


def parity_sequences(rows):
    """Select two identities per origin before looking at any prediction."""
    chosen = []
    for origin in ("plant", "yeast"):
        candidates = sorted(
            (row for row in rows if row["species"] == origin),
            key=lambda row: row["id"],
        )
        chosen.extend(row["sequence"] for row in candidates[:2])
    return chosen


def score_chunks(rows, scorer, output, chunk_size):
    """Cache completed inference batches; validate identities when resuming."""
    folder = output / "score_chunks"
    folder.mkdir(exist_ok=True)
    all_windows = []
    new_rows = 0
    started = time.monotonic()
    for start in range(0, len(rows), chunk_size):
        chunk = rows[start : start + chunk_size]
        path = folder / f"{start:06d}.json"
        identity = fingerprint(chunk)
        if path.exists():
            saved = json.loads(path.read_text())
            if saved["rows_sha256"] != identity:
                raise ValueError("Cached score identities differ from current inputs")
            windows = np.asarray(saved["window_scores"], dtype=float)
        else:
            if scorer is None:
                raise ValueError("Missing score chunk requires the frozen scorer")
            windows = scorer.score_windows([row["sequence"] for row in chunk])
            aggregate_windows(windows, len(chunk))
            write_json(
                path,
                {
                    "rows_sha256": identity,
                    "ids": [row["id"] for row in chunk],
                    "window_scores": np.asarray(windows).tolist(),
                },
            )
            new_rows += len(chunk)
        aggregate_windows(windows, len(chunk))
        all_windows.extend(windows.tolist())
        completed = start + len(chunk)
        elapsed = time.monotonic() - started
        estimate = (len(rows) - completed) * elapsed / new_rows if new_rows else None
        write_json(
            output / "status.json",
            {
                "status": "running",
                "stage": "scoring",
                "scored": completed,
                "total": len(rows),
                "estimated_scoring_seconds_remaining": estimate,
            },
        )
        suffix = f"; roughly {estimate / 60:.1f} min remaining" if estimate else ""
        print(f"TADA: {completed:,}/{len(rows):,} peptides{suffix}", flush=True)
    return np.asarray(all_windows)


def suitability_screen(metrics):
    """A prospective development screen, never automatic reward adoption.

    Require positive equal-parent selection over the library and composition in
    pooled data, and no supported reversal in either origin. Uncertain results
    remain inconclusive. We do not search thresholds or aggregation rules.
    """
    pooled = metrics["strata"]["pooled"]
    uncertainty = pooled["parent_bootstrap"]
    library = uncertainty["tada"]["equal_parent_selection_uplift"]["ci95"]
    comparison = uncertainty["tada_minus_composition"]["equal_parent_selection_mean"][
        "ci95"
    ]
    positive = (
        library is not None
        and comparison is not None
        and min(library[0], comparison[0]) > 0
    )
    reversal = any(
        stratum["parent_bootstrap"]["tada"]["equal_parent_selection_uplift"]["ci95"]
        is not None
        and stratum["parent_bootstrap"]["tada"]["equal_parent_selection_uplift"][
            "ci95"
        ][1]
        < 0
        for stratum in metrics["strata"].values()
    )
    return {
        "outcome": "candidate_supported_for_bounded_pilot"
        if positive and not reversal
        else "not_established",
        "automatic_adoption": False,
        "interpretation": "Development selection evidence only; review magnitude, saturation, origin results and assay limits before reward design.",
    }


def format_value(value):
    return "undefined" if value is None else f"{value:.4f}"


def report_markdown(result):
    lines = [
        "# TADA reward-candidate audit",
        "",
        "Frozen TADA against **measured activity** in an exposure-filtered, previously "
        "inspected Hummel development library. No PADDLE scores are used. "
        "No ProGen/GFN fitting or sequence generation occurs.",
        "",
        "Score: maximum over all 14 native 40-residue windows of each 53-mer. "
        "This tests presence of a predicted active core, not calibrated whole-region activity.",
        "",
        "| Origin | Peptides | Parents | TADA Spearman | Composition Spearman | TADA selection uplift | Composition uplift |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for label, values in result["metrics"]["strata"].items():
        lines.append(
            f"| {label} | {values['rows']} | {values['parent_groups']} | "
            f"{format_value(values['tada']['spearman'])} | "
            f"{format_value(values['composition']['spearman'])} | "
            f"{format_value(values['tada']['selection_uplift'])} | "
            f"{format_value(values['composition']['selection_uplift'])} |"
        )
    lines.extend(
        [
            "",
            f"Selection uses the top {100 * result['metrics']['top_fraction']:g}% by score. "
            "Uplift is selected minus library mean measured log2 activity, not success probability.",
            "",
            "| Origin | Equal-parent TADA uplift [95% CI] | TADA minus composition [95% CI] |",
            "|---|---|---|",
        ]
    )
    for label, values in result["metrics"]["strata"].items():
        cells = []
        for method, metric in (
            ("tada", "equal_parent_selection_uplift"),
            ("tada_minus_composition", "equal_parent_selection_mean"),
        ):
            interval = values["parent_bootstrap"][method][metric]
            bounds = interval["ci95"]
            cells.append(
                f"{format_value(interval['estimate'])} [{format_value(bounds[0])}, {format_value(bounds[1])}]"
                if bounds is not None
                else "insufficient groups"
            )
        lines.append(f"| {label} | {' | '.join(cells)} |")
    lines.extend(
        [
            "",
            "Whole parents are resampled together. Composition uses parent-held-out "
            "predictions with train-only standardization; intervals condition on these predictions.",
            "",
            f"Development screen: **{result['screen']['outcome']}**. No automatic reward adoption.",
            "",
            "Score quantiles and endpoint saturation appear in `metrics.json`; all 14 "
            "window scores remain in `predictions.jsonl` for diagnosis, not post-hoc "
            "aggregation selection.",
            "",
            "The library was originally PADDLE-selected and all labels are from a yeast "
            "reporter. Known exact/parent exposure was excluded; homology and unknown "
            "pretraining exposure remain unresolved. TADA and PADDLE share some source "
            "controls. Released TADA preprocessing has a documented train/validation "
            "scaling concern; this audit preserves its fixed published parameters. "
            "Neither a useful result nor later predictor agreement proves new IDRs function.",
            "",
        ]
    )
    return "\n".join(lines)


def run_audit(config, output, resume=False):
    """Run the CPU experiment only from an explicit user invocation."""
    import fcntl

    started = time.monotonic()
    rows, input_audit = inspect_inputs(config)
    output = project_path(output)
    output.mkdir(parents=True, exist_ok=resume)
    with (output / ".lock").open("w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError("This audit folder is already in use") from error
        return _run_locked(config, output, rows, input_audit, started, resume)


def _run_locked(config, output, rows, input_audit, started, resume):
    sources = source_files(config)
    provenance = {
        "source_sha256": {
            str(path.relative_to(ROOT))
            if path.is_relative_to(ROOT)
            else str(path): sha256(path)
            for path in sources
        },
        "packages": {
            item.metadata["Name"]: item.version
            for item in importlib.metadata.distributions()
        },
        "python": platform.python_version(),
        "runtime_flags": {
            name: os.environ.get(name)
            for name in (
                "CUDA_VISIBLE_DEVICES", "TF_ENABLE_ONEDNN_OPTS", "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            )
        },
        "device": "cpu",
        "phase": "frozen_tada_measured_development_audit",
    }
    identity = fingerprint(
        {"config": config, "inputs": input_audit, "provenance": provenance}
    )
    identity_path = output / "identity.json"
    if resume:
        if (
            not identity_path.is_file()
            or json.loads(identity_path.read_text())["sha256"] != identity
        ):
            raise ValueError(
                "Resume requires unchanged config, data, assets, source and environment"
            )
        status = (
            json.loads((output / "status.json").read_text())
            if (output / "status.json").exists()
            else {}
        )
        if status.get("status") == "complete":
            return output / "report.md"
    else:
        write_json(identity_path, {"sha256": identity})
        write_json(output / "config.json", config)
        write_json(output / "input_audit.json", input_audit)
        write_json(output / "provenance.json", provenance)
        folder = output / "source"
        folder.mkdir()
        for path in sources:
            shutil.copyfile(path, folder / path.name)
    try:
        write_json(
            output / "status.json", {"status": "running", "stage": "loading_scorer"}
        )
        expected_chunks = [
            output / "score_chunks" / f"{start:06d}.json"
            for start in range(0, len(rows), config["chunk_size"])
        ]
        parity_path = output / "upstream_equivalence.json"
        cached = (
            all(path.is_file() for path in expected_chunks) and parity_path.is_file()
        )
        scorer_started = time.monotonic()
        scorer = None
        if not cached:
            print(
                f"Loading frozen TADA on CPU; {len(rows):,} peptides, 14 windows each",
                flush=True,
            )
            scorer = TadaScorer.from_assets(
                project_path(config["data_root"]),
                batch_size=config["batch_size"],
                cpu_threads=config["cpu_threads"],
                assets=config["assets"],
            )
            fixtures = scorer.verify_published_fixtures()
            if not fixtures.get("passed"):
                raise ValueError("TADA published fixtures did not pass")
            parity = scorer.verify_upstream_parity(parity_sequences(rows))
            if not parity.get("passed"):
                raise ValueError("TADA upstream parity did not pass")
            write_json(parity_path, {**parity, "published_fixtures": fixtures})
            write_json(output / "scorer_provenance.json", scorer.provenance())
        compatibility = json.loads(parity_path.read_text())
        if not compatibility.get("passed") or not compatibility.get(
            "published_fixtures", {}
        ).get("passed"):
            raise ValueError("Cached upstream parity did not pass")
        window_scores = score_chunks(rows, scorer, output, config["chunk_size"])
        if scorer is not None:
            write_json(output / "scorer_provenance.json", scorer.provenance())
        scores = aggregate_windows(window_scores, len(rows))
        scoring_seconds = time.monotonic() - scorer_started
        write_json(
            output / "status.json",
            {"status": "running", "stage": "composition_control"},
        )
        print("Fitting the parent-held-out composition control", flush=True)
        composition = composition_ridge_oof(
            rows,
            folds=config["composition_folds"],
            alpha=config["composition_ridge_alpha"],
            seed=config["seed"],
        )
        with (output / "predictions.jsonl.tmp").open("w") as handle:
            for row, windows, score, baseline in zip(
                rows, window_scores, scores, composition
            ):
                handle.write(
                    json.dumps(
                        {
                            **row,
                            "tada_window_scores": windows.tolist(),
                            "tada_max_score": float(score),
                            "composition_oof_prediction": float(baseline),
                        },
                        allow_nan=False,
                    )
                    + "\n"
                )
        os.replace(output / "predictions.jsonl.tmp", output / "predictions.jsonl")
        write_json(
            output / "status.json", {"status": "running", "stage": "parent_bootstrap"}
        )
        print("Computing paired parent-bootstrap uncertainty", flush=True)
        metrics = evaluate_scores(
            rows,
            scores,
            composition,
            bootstrap_repeats=config["bootstrap_repeats"],
            seed=config["seed"],
            top_fraction=config["top_fraction"],
            scorer_name="tada",
        )
        _, final_audit = inspect_inputs(config)
        if final_audit != input_audit:
            raise ValueError("Pinned inputs changed during the audit")
        result = {
            "metrics": metrics,
            "screen": suitability_screen(metrics),
            "score_diagnostics": {
                "quantiles_0_01_10_50_90_99_100": np.quantile(
                    scores, [0, 0.01, 0.1, 0.5, 0.9, 0.99, 1]
                ).tolist(),
                "fraction_at_least_0_99": float(np.mean(scores >= 0.99)),
                "fraction_at_most_0_01": float(np.mean(scores <= 0.01)),
                "unique_scores": len(np.unique(scores)),
            },
            "compatibility": compatibility,
            "aggregation": config["aggregation"],
            "paddle_predictions_used": False,
            "timing_seconds_this_invocation": {
                "loading_parity_scoring": scoring_seconds,
                "total": time.monotonic() - started,
            },
            "resumed": resume,
        }
        write_json(output / "metrics.json", result)
        (output / "report.md").write_text(report_markdown(result))
        write_json(
            output / "status.json",
            {
                "status": "complete",
                "total_seconds_this_invocation": time.monotonic() - started,
            },
        )
    except BaseException as error:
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
