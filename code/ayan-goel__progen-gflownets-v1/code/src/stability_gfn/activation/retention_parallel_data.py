"""Seal independent repeats and combine their inputs before withheld evaluation.

A worker manifest deliberately has a different status from a final study
manifest. Only the complete three-repeat merge can unlock ADhunter evaluation.
No model, checkpoint deserialization or biological predictor is used here.
"""

import json
import os
import tempfile
from collections import Counter
from pathlib import Path

from ..artifacts import file_hash, write_json
from .generation_evaluation import (
    ARMS,
    _digest,
    freeze_generation_inputs,
    select_paddle_candidates,
    validate_generation_rows,
)
from .retention_evaluation import CONDITIONS, validate_retention_rows

COMMON_ARTIFACTS = (
    "config",
    "calibration",
    "development_bank",
    "prompts",
    "references",
    "reference_tails",
    "evaluator_manifest",
    "target_freeze",
)
REPEAT_ARTIFACTS = (
    *COMMON_ARTIFACTS,
    "candidates",
    "training_tails",
    "prior_proposals",
    "selection",
    "costs",
    "provenance",
    "paddle_runtime",
)


def _read_json(path):
    return json.loads(Path(path).read_text())


def _read_rows(path):
    return [
        json.loads(line) for line in Path(path).read_text().splitlines() if line.strip()
    ]


def _contained_path(folder, relative):
    """Worker and launcher artifacts must stay inside their owning directory."""
    path = (folder / relative).resolve()
    if Path(relative).is_absolute() or not path.is_relative_to(folder):
        raise ValueError(f"Frozen artifact escapes its directory: {relative}")
    return path


def _metadata_matches(metadata, config, replicate):
    expected = {
        "kind": "retention_repeat",
        "replicate": replicate,
        "study": config["study"],
        "conditions": list(CONDITIONS),
        "replicates": [item["name"] for item in config["replicates"]],
        "final_step": config["steps"],
        "expected_per_prompt": config["evaluation_samples_per_prompt"],
        "reward_formulation": config["reward_formulation"],
        "evaluator_feedback_used": False,
    }
    if replicate not in expected["replicates"] or any(
        metadata.get(key) != value for key, value in expected.items()
    ):
        raise ValueError(
            "Repeat metadata differs from the complete scientific configuration"
        )


def freeze_repeat_inputs(output, artifact_paths, *, metadata):
    """Atomically seal a single repeat without creating a final study manifest."""
    output = Path(output).resolve()
    if (output / "final_manifest.json").exists():
        raise ValueError("A repeat worker must never contain a final study manifest")
    manifest_path = output / "repeat_manifest.json"
    if manifest_path.exists():
        raise FileExistsError(f"Repeat inputs already frozen: {manifest_path}")
    if not set(REPEAT_ARTIFACTS) <= set(artifact_paths):
        raise ValueError("Missing required repeat artifacts")
    config = _read_json(artifact_paths["config"])
    _metadata_matches(metadata, config, metadata.get("replicate"))
    artifacts = {}
    for label, supplied in sorted(artifact_paths.items()):
        path = Path(supplied).resolve()
        if (
            not path.is_relative_to(output)
            or not path.is_file()
            or path == manifest_path
        ):
            raise ValueError(f"Repeat artifact must be a regular local file: {label}")
        artifacts[label] = {
            "path": str(path.relative_to(output)),
            "sha256": file_hash(path),
            "bytes": path.stat().st_size,
        }
    rows = _read_rows(artifact_paths["candidates"])
    repeats, _ = validate_generation_rows(rows)
    if repeats != [metadata["replicate"]]:
        raise ValueError("Repeat worker contains another repeat's candidates")
    manifest = {
        "schema_version": 1,
        "status": "repeat_frozen",
        "artifacts": artifacts,
        "metadata": metadata,
    }
    manifest["manifest_sha256"] = _digest(manifest)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", dir=output, delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
        os.link(temporary, manifest_path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return manifest


def verify_repeat_freeze(manifest_path):
    """Verify the repeat seal and every artifact, without loading model weights."""
    manifest_path = Path(manifest_path).resolve()
    manifest = _read_json(manifest_path)
    if manifest.get("schema_version") != 1 or manifest.get("status") != "repeat_frozen":
        raise ValueError("Expected a version-1 frozen retention-repeat manifest")
    payload = {
        key: value for key, value in manifest.items() if key != "manifest_sha256"
    }
    if _digest(payload) != manifest.get("manifest_sha256"):
        raise ValueError("Repeat manifest contents changed after freezing")
    artifacts = manifest.get("artifacts", {})
    if not set(REPEAT_ARTIFACTS) <= set(artifacts):
        raise ValueError("Missing required repeat artifacts")
    for label, entry in artifacts.items():
        path = _contained_path(manifest_path.parent, entry["path"])
        if (
            not path.is_file()
            or path.stat().st_size != entry["bytes"]
            or file_hash(path) != entry["sha256"]
        ):
            raise ValueError(f"Frozen repeat artifact missing or changed: {label}")
    config = _read_json(manifest_path.parent / artifacts["config"]["path"])
    _metadata_matches(
        manifest["metadata"], config, manifest["metadata"].get("replicate")
    )
    return manifest


def _check_rows(rows, replicate, prompts, *, arms):
    """Check row support and map it to the exact frozen prompt panel."""
    validate_generation_rows(rows)
    for row in rows:
        index = row["prompt_index"]
        if (
            row["replicate"] != replicate
            or row.get("condition") not in CONDITIONS
            or row["arm"] not in arms
            or index >= len(prompts)
            or row["prompt_id"] != prompts[index]["id"]
            or row["sequence"][:16] != prompts[index]["sequence"][:16]
        ):
            raise ValueError("Repeat row identities disagree with the frozen panel")


def _check_repeat(paths, config, replicate, prompts):
    """Validate panels, final-step logs, selection and actual acquisition counts."""
    rows = _read_rows(paths["candidates"])
    proposals = _read_rows(paths["prior_proposals"])
    _check_rows(rows, replicate, prompts, arms=ARMS)
    _check_rows(proposals, replicate, prompts, arms=("prior",))
    requested = config["evaluation_samples_per_prompt"]
    proposal_count = requested * config["selection_factor"]
    candidate_counts = Counter(
        (r["condition"], r["prompt_index"], r["arm"]) for r in rows
    )
    proposal_counts = Counter((r["condition"], r["prompt_index"]) for r in proposals)
    audits = []
    training_tails = {row["tail"] for row in _read_rows(paths["development_bank"])}
    bank_ids = {row["id"] for row in _read_rows(paths["development_bank"])}
    costs = _read_json(paths["costs"])
    refresh_steps = list(range(1, config["steps"] + 1, config["refresh_every"]))
    prompt_count = len(prompts)
    expected_generation = {}
    expected_scoring = {}
    if set(costs["replicates"]) != {f"{c}/{replicate}" for c in CONDITIONS}:
        raise ValueError("Repeat cost records contain missing or unrelated fits")
    for condition in CONDITIONS:
        for index in range(prompt_count):
            if proposal_counts[(condition, index)] != proposal_count:
                raise ValueError("Repeat prior-proposal budget is incomplete")
            for arm in ARMS[:3]:
                if candidate_counts[(condition, index, arm)] != requested:
                    raise ValueError("Repeat raw candidate panel is incomplete")
        condition_proposals = [r for r in proposals if r["condition"] == condition]
        selected, audit = select_paddle_candidates(condition_proposals, requested)
        audits.append({"condition": condition, **audit})
        actual_selected = [
            r for r in rows if r["condition"] == condition and r["arm"] == "selected"
        ]
        if sorted(selected, key=lambda r: r["id"]) != sorted(
            actual_selected, key=lambda r: r["id"]
        ):
            raise ValueError(
                "Frozen selection differs from the declared PADDLE-only rule"
            )
        expected_prior = []
        counts = Counter()
        for row in condition_proposals:
            if counts[row["prompt_index"]] < requested:
                expected_prior.append(row)
                counts[row["prompt_index"]] += 1
        actual_prior = [
            r for r in rows if r["condition"] == condition and r["arm"] == "prior"
        ]
        if actual_prior != expected_prior:
            raise ValueError(
                "Raw prior control differs from the first unselected proposals"
            )
        label = f"{condition}/{replicate}"
        training = _read_rows(paths[f"training/{label}/training_rows"])
        _check_rows(training, replicate, prompts, arms=ARMS[:3])
        if any(
            row["condition"] != condition or row.get("split") != "train"
            for row in training
        ):
            raise ValueError("Training rows cross retention conditions or data roles")
        counts = Counter((row["prompt_index"], row["arm"]) for row in training)
        if any(
            counts[(index, arm)] != len(refresh_steps)
            for index in range(prompt_count)
            for arm in ARMS[:3]
        ):
            raise ValueError(
                "Repeat acquisition budget differs from the declared refresh count"
            )
        training_tails.update(row["tail"] for row in training)
        logs = _read_rows(paths[f"training/{label}/training_log"])
        replay = _read_rows(paths[f"training/{label}/replay_log"])
        if [row["step"] for row in logs] != list(range(1, config["steps"] + 1)):
            raise ValueError("Repeat did not finish every declared training update")
        if [row["step"] for row in replay] != refresh_steps:
            raise ValueError(
                "Repeat replay log does not cover every acquisition refresh"
            )
        known_ids = bank_ids | {row["id"] for row in training}
        for row in logs:
            left, right = row["gfn"], row["supervised"]
            if (
                left["examples"] != 4 * prompt_count
                or right["examples"] != 4 * prompt_count
                or len(left["example_ids"]) != 4 * prompt_count
                or left["example_ids"] != right["example_ids"]
                or not set(left["example_ids"]) <= known_ids
            ):
                raise ValueError("Objectives did not share the declared training batch")
        for row in replay:
            if len(row["draws"]) != prompt_count or {
                draw["prompt_index"] for draw in row["draws"]
            } != set(range(prompt_count)):
                raise ValueError(
                    "Repeat replay budget does not match the fixed prompt panel"
                )
        for arm in ARMS[:2]:
            path = paths[f"checkpoint/{label}/{arm}"]
            if path.stat().st_size == 0:
                raise ValueError("Final checkpoint is empty")
        fit_costs = costs["replicates"][label]
        if (
            fit_costs["updates_per_arm"] != config["steps"]
            or fit_costs["examples_per_update"] != 4 * prompt_count
        ):
            raise ValueError("Reported updates differ from the frozen final-step logs")
        expected_scoring[f"{label}/training"] = 3 * prompt_count * len(refresh_steps)
        for arm in ARMS[:3]:
            expected_generation[f"{label}/training/{arm}"] = prompt_count * len(
                refresh_steps
            )
            count = prompt_count * (proposal_count if arm == "prior" else requested)
            expected_generation[f"{label}/final/{arm}"] = count
            expected_scoring[f"{label}/final/{arm}"] = count
    if _read_json(paths["selection"]) != audits:
        raise ValueError("Selection audit differs from the frozen proposal panel")
    if set(_read_json(paths["training_tails"])) != training_tails:
        raise ValueError("Repeat copy-reference union omits or adds training tails")
    for key, expected in (
        ("generation", expected_generation),
        ("training_scorers", expected_scoring),
    ):
        actual = {stage: point["sequences"] for stage, point in costs[key].items()}
        if actual != expected:
            raise ValueError(f"Repeat {key} counts disagree with actual frozen rows")
    bank_count = len(_read_rows(paths["development_bank"]))
    if costs["reused_bank_rows"] != bank_count or costs["new_bank_queries"] != 0:
        raise ValueError("Original bank must be reused without new scoring queries")
    return rows, proposals, audits, training_tails, costs


def merge_repeats(output, *, expected_sources=None):
    """Merge exactly three completed repeats and seal one evaluable study."""
    output = Path(output).resolve()
    generated = (
        "final_manifest.json",
        "candidates.jsonl",
        "prior_proposals.jsonl",
        "selection.json",
        "training_tails.json",
        "costs.json",
    )
    if any((output / name).exists() for name in generated):
        raise FileExistsError(
            "Preserving existing merged artifacts; this directory cannot be merged again"
        )
    config = _read_json(output / "config.json")
    provenance = _read_json(output / "provenance.json")
    plan = _read_json(output / "parallel_plan.json")
    launch_freeze = _read_json(output / "launch_freeze.json")
    artifacts = {"launch_freeze": output / "launch_freeze.json"}
    for name, digest in launch_freeze["sha256"].items():
        path = _contained_path(output, name)
        if not path.is_file() or file_hash(path) != digest:
            raise ValueError(f"Parent launch artifact changed: {name}")
        artifacts[f"launch/{name}"] = path
    if not {"config.json", "provenance.json", "parallel_plan.json"} <= set(
        launch_freeze["sha256"]
    ):
        raise ValueError("Parent launch freeze omits its scientific configuration")
    names = [item["name"] for item in config["replicates"]]
    if (
        len(names) != 3
        or len(set(names)) != 3
        or config["conditions"] != list(CONDITIONS)
    ):
        raise ValueError("Parallel execution requires the unchanged three-repeat study")
    assignments = plan["assignments"]
    if len(assignments) != 3 or Counter(
        item["replicate"] for item in assignments
    ) != Counter(names):
        raise ValueError(
            "Parallel plan must assign each configured repeat exactly once"
        )
    # Older three-GPU plans stored only assignments. New queued plans explicitly
    # declare the two devices; a repeated assignment is not an extra GPU.
    selected_gpus = plan.get("gpus", [item["gpu"] for item in assignments])
    if (
        not isinstance(selected_gpus, list)
        or len(selected_gpus) not in (2, 3)
        or any(
            not isinstance(gpu, str) or not gpu.isdecimal() or str(int(gpu)) != gpu
            for gpu in selected_gpus
        )
        or len(set(selected_gpus)) != len(selected_gpus)
    ):
        raise ValueError("Parallel plan must select two or three distinct GPU numbers")
    mode = "queued_repeats" if len(selected_gpus) == 2 else "one_repeat_per_gpu"
    if plan.get("mode", "one_repeat_per_gpu") != mode:
        raise ValueError("Parallel plan execution mode disagrees with its GPU count")
    if [item["replicate"] for item in assignments] != names or any(
        item["gpu"] != selected_gpus[index % len(selected_gpus)]
        for index, item in enumerate(assignments)
    ):
        raise ValueError(
            "Parallel assignments must follow the configured round-robin order"
        )
    planned = {item["replicate"]: item for item in assignments}
    parent_sources = provenance["sources"]
    if expected_sources is not None and expected_sources != parent_sources:
        raise ValueError("Parent source hashes changed after launch")
    candidates, proposals, selections = [], [], []
    training_tails = set()
    common_hashes = None
    costs_by_worker = {}
    first_paths = None
    for name in names:
        assignment = planned[name]
        if assignment["directory"] != f"workers/{name}":
            raise ValueError(
                "Worker directory differs from its declared repeat identity"
            )
        folder = _contained_path(output, assignment["directory"])
        if (folder / "final_manifest.json").exists():
            raise ValueError("A worker prematurely created a final study manifest")
        manifest_path = folder / "repeat_manifest.json"
        manifest = verify_repeat_freeze(manifest_path)
        _metadata_matches(manifest["metadata"], config, name)
        paths = {
            label: _contained_path(folder, entry["path"])
            for label, entry in manifest["artifacts"].items()
        }
        if _read_json(paths["config"]) != config:
            raise ValueError(
                "Worker configuration differs from the complete parent configuration"
            )
        worker_provenance = _read_json(paths["provenance"])
        for key in (
            "checkpoint",
            "tokenizer_sha256",
            "metapredict_files",
            "paddle",
            "adhunter",
            "versions",
            "paddle_worker_versions",
            "retention",
            "sources",
            "prompts",
            "references",
        ):
            if key in provenance and worker_provenance.get(key) != provenance[key]:
                raise ValueError(f"Worker preflight inputs differ from parent: {key}")
        if "cuda_visible_devices" in worker_provenance and worker_provenance[
            "cuda_visible_devices"
        ] != str(assignment["gpu"]):
            raise ValueError("Worker CUDA assignment differs from the launch plan")
        sources = {
            label: entry["sha256"]
            for label, entry in manifest["artifacts"].items()
            if label.startswith("source/")
        }
        if sources != parent_sources:
            raise ValueError("Worker source snapshots differ from parent preflight")
        common = {
            label: entry["sha256"]
            for label, entry in manifest["artifacts"].items()
            if label in COMMON_ARTIFACTS or label.startswith(("source/", "inputs/"))
        }
        if common_hashes is not None and common != common_hashes:
            raise ValueError(
                "Worker target, bank, references or input/source snapshots differ"
            )
        common_hashes = common
        if common["calibration"] != provenance["retention"]["target_sha256"]:
            raise ValueError("Worker target differs from the validated parent target")
        expected_training = {
            f"training/{condition}/{name}/{key}"
            for condition in CONDITIONS
            for key in (
                "training_rows",
                "training_log",
                "replay_log",
                "archive_initial",
                "archive_final",
            )
        }
        expected_checkpoints = {
            f"checkpoint/{condition}/{name}/{arm}"
            for condition in CONDITIONS
            for arm in ARMS[:2]
        }
        actual_training = {label for label in paths if label.startswith("training/")}
        actual_checkpoints = {
            label for label in paths if label.startswith("checkpoint/")
        }
        if (
            actual_training != expected_training
            or actual_checkpoints != expected_checkpoints
        ):
            raise ValueError(
                "Worker training/checkpoint artifacts do not match both conditions"
            )
        rows, prior, audit, tails, costs = _check_repeat(
            paths, config, name, _read_json(paths["prompts"])
        )
        candidates.extend(rows)
        proposals.extend(prior)
        selections.extend(audit)
        training_tails.update(tails)
        costs_by_worker[name] = costs
        artifacts[f"worker/{name}/repeat_manifest"] = manifest_path
        artifacts.update(
            {f"worker/{name}/{label}": path for label, path in paths.items()}
        )
        artifacts.update({label: paths[label] for label in expected_checkpoints})
        if first_paths is None:
            first_paths = paths
    prompts = _read_json(first_paths["prompts"])
    validate_retention_rows(candidates, config, [prompt["id"] for prompt in prompts])
    validate_generation_rows(proposals)
    artifacts.update({label: first_paths[label] for label in common_hashes})
    artifacts["config"] = output / "config.json"
    artifacts["provenance"] = output / "provenance.json"
    artifacts["parallel_plan"] = output / "parallel_plan.json"
    runtime_path = output / "parallel_runtime.json"
    runtime = _read_json(runtime_path) if runtime_path.exists() else {}
    if runtime:
        if set(runtime.get("workers", {})) != set(names) or any(
            point.get("returncode") != 0 for point in runtime["workers"].values()
        ):
            raise ValueError(
                "Parallel runtime does not record three successful workers"
            )
        artifacts["parallel_runtime"] = runtime_path
    costs = {
        "worker_fit_and_generation_seconds_sum": sum(
            point["total_fit_and_generation_seconds"]
            for point in costs_by_worker.values()
        ),
        "generation_parallel_wall_seconds": runtime.get(
            "generation_parallel_wall_seconds"
        ),
        "worker_wall_seconds": {
            name: runtime.get("workers", {}).get(name, {}).get("wall_seconds")
            for name in names
        },
        "setup_seconds_by_worker": {
            name: point.get("setup_seconds", {})
            for name, point in costs_by_worker.items()
        },
        "original_reference_work_by_worker": {
            name: point["original_reference_work"]
            for name, point in costs_by_worker.items()
        },
        "reused_bank_rows": len(_read_rows(first_paths["development_bank"])),
        "new_bank_queries": 0,
        "replicates": {},
        "training_scorers": {},
        "generation": {},
        "execution_note": "Summed worker time is work, not parallel elapsed time. The unchanged original bank is counted once; all fresh, rejected and repeated prior proposals remain charged.",
    }
    for point in costs_by_worker.values():
        for key in ("replicates", "training_scorers", "generation"):
            if set(costs[key]) & set(point[key]):
                raise ValueError("Overlapping worker cost stages")
            costs[key].update(point[key])
    costs["new_scored_sequences"] = sum(
        point["sequences"] for point in costs["training_scorers"].values()
    )
    costs["objective_updates"] = sum(
        2 * point["updates_per_arm"] for point in costs["replicates"].values()
    )
    for filename, rows in (
        ("candidates.jsonl", candidates),
        ("prior_proposals.jsonl", proposals),
    ):
        with (output / filename).open("x") as handle:
            for row in rows:
                handle.write(json.dumps(row, allow_nan=False) + "\n")
    write_json(output / "selection.json", selections)
    write_json(output / "training_tails.json", sorted(training_tails))
    write_json(output / "costs.json", costs)
    for label in (
        "candidates",
        "prior_proposals",
        "selection",
        "training_tails",
        "costs",
    ):
        extension = "jsonl" if label in ("candidates", "prior_proposals") else "json"
        artifacts[label] = output / f"{label}.{extension}"
    metadata = {
        key: value
        for key, value in manifest["metadata"].items()
        if key not in ("kind", "replicate")
    }
    metadata["execution"] = (
        "queued_independent_repeats"
        if mode == "queued_repeats"
        else "one_independent_repeat_per_gpu"
    )
    freeze_generation_inputs(output, artifacts, metadata=metadata)
    write_json(
        output / "status.json",
        {"status": "generation_frozen_awaiting_withheld_evaluation"},
    )
    return output
