"""Matched paired training with and without a persistent discovery archive.

Each condition shares its fresh and replayed trajectories between the two
objectives. Conditions share initialization and RNG seeds, but never discoveries.
Only the replay source changes; reward, batch size and acquisition budgets stay
fixed. All conditions and repeats finish before the separate ADhunter process.
"""

import copy
import json
import os
import shutil
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

from ..artifacts import file_hash, new_run, write_json
from ..backbone import FrozenProGen
from ..idr.lastblock_backbone import LastBlockProGen
from ..idr.objective_training import ARMS, make_objective_optimizer, objective_update
from ..idr.scoring import predict_disorder
from .assets import project_path
from .generation_data import load_references, source_paths
from .generation_data import preflight as generation_preflight
from .generation_data import validate_config as validate_generation_config
from .generation_evaluation import freeze_generation_inputs, select_paddle_candidates
from .generation_experiment import (
    TrainingScorers,
    _normalizer,
    _snapshot_sources,
    _verify_target_inputs,
    append_rows,
    generate_panel,
    save_policy,
    write_rows,
)
from .paddle_client import PaddleClient
from .policy import make_head, sample_batch, trajectory_terms
from .retention_core import (
    RetentionArchive,
    attach_target,
    load_retention_inputs,
    validate_current_provenance,
)
from .retention_parallel_data import freeze_repeat_inputs

CONDITIONS = ("no_retention", "retention")


def _inherited_config(config):
    """Reuse asset/support checks without extending historical reward dispatch."""
    return {**config, "reward_formulation": "constrained_activation_v1"}


def validate_config(config):
    """Validate the fixed intervention and disjoint derived RNG streams."""
    if config.get("reward_formulation") != "validated_activation_retention_v1":
        raise ValueError("Expected the validated activation retention formulation")
    validate_generation_config(_inherited_config(config))
    if config.get("conditions") != list(CONDITIONS):
        raise ValueError("Require both declared retention conditions in fixed order")
    settings = config["retention"]
    capacity = settings["capacity_per_prompt"]
    mismatches = settings["minimum_mismatches"]
    if type(capacity) is not int or capacity < 1:
        raise ValueError("Archive capacity must be a positive integer")
    if type(mismatches) is not int or not 1 <= mismatches <= 53:
        raise ValueError("Archive separation must be between 1 and 53 mismatches")
    if settings["archive_replay_fraction"] != 0.5:
        raise ValueError("Retention replaces half of the existing replay slots")
    # Conditions intentionally pair their training/replay seeds. Final learned
    # policies have separate evaluation streams; the prior control is paired.
    streams = [config["bank_generation_seed"]]
    for repeat in config["replicates"]:
        streams.extend(repeat["training_seed"] + offset for offset in range(4))
        streams.append(repeat["bank_sampling_seed"])
        streams.extend(
            repeat["evaluation_seed"] + offset for offset in (0, 1, 2, 10, 11)
        )
    if len(set(streams)) != len(streams):
        raise ValueError("Derived retention RNG streams overlap")


def preflight(config):
    """Verify the saved target, training-only bank and assets without inference."""
    validate_config(config)
    inputs = load_retention_inputs(config)
    provenance = generation_preflight(_inherited_config(config))
    worker = project_path(".venv-activation/bin/python")
    # Check distribution metadata in the separate worker environment. Importing
    # TensorFlow or loading a SavedModel is neither needed nor allowed here.
    checked = subprocess.run(
        [
            str(worker),
            "-c",
            "import importlib.metadata as m, json; "
            "print(json.dumps({name:m.version(name) for name in "
            "('tensorflow-cpu','numpy')}))",
        ],
        check=True,
        capture_output=True,
        text=True,
        env={**os.environ, "CUDA_VISIBLE_DEVICES": ""},
    )
    worker_versions = json.loads(checked.stdout)
    if worker_versions != {"tensorflow-cpu": "2.15.1", "numpy": "1.26.4"}:
        raise ValueError(
            "Restore pinned PADDLE dependencies with scripts/setup_activation_audit.sh"
        )
    provenance["paddle_worker_versions"] = worker_versions
    validate_current_provenance(inputs, provenance)
    _, prompts = load_references(config)
    if prompts != inputs["prompts"]:
        raise ValueError("Retention prompt panel differs from the frozen calibration")
    original = inputs["original_config"]
    for key in (
        "manifest_sha256",
        "precision",
        "temperature",
        "prefix_length",
        "length",
        "reward",
    ):
        if config[key] != original[key]:
            raise ValueError(f"Retention changes the fixed calibration support: {key}")
    counts = [
        sum(row["prompt_index"] == index for row in inputs["bank"])
        for index in range(len(prompts))
    ]
    if counts != [config["bank_samples_per_prompt"]] * len(prompts):
        raise ValueError("Retained original training bank has an unexpected size")
    provenance["retention"] = {
        "calibration_manifest_sha256": config["calibration_manifest_sha256"],
        "target_sha256": file_hash(inputs["input_paths"]["target.json"]),
        "original_bank_rows": len(inputs["bank"]),
        "calibration_or_validation_draws_used_for_training": False,
        "conditions": list(CONDITIONS),
    }
    return provenance


def draw_replay(bank_by_prompt, archive, generator, refresh_index):
    """Alternate archive prompts; consume one RNG draw per prompt in both arms.

    Replay is drawn before admitting the current fresh batch. The fixed-prior half
    preserves broad replay support; an empty archive slot falls back to that bank.
    """
    rows = []
    audit = []
    for index, bank in sorted(bank_by_prompt.items()):
        use_archive = archive is not None and (index + refresh_index) % 2 == 0
        row = archive.draw(index, generator) if use_archive else None
        origin = "archive" if row is not None else "fixed_bank"
        if row is None:
            row = bank[int(generator.integers(len(bank)))]
        rows.append(row)
        audit.append(
            {
                "prompt_index": index,
                "source": origin,
                "id": row["id"],
                "archive_slot": use_archive,
            }
        )
    return rows, audit


def _identify(rows, condition):
    """Keep canonical objective labels while making identities globally unique."""
    for row in rows:
        row["id"] = f"{condition}:{row['id']}"
        row["condition"] = condition
    return rows


def _selected_replicates(config, replicate_name):
    """Select work without changing the full study configuration or RNG streams."""
    if replicate_name is None:
        return config["replicates"]
    selected = [
        repeat for repeat in config["replicates"] if repeat["name"] == replicate_name
    ]
    if len(selected) != 1:
        raise ValueError(f"Unknown retention replicate: {replicate_name}")
    return selected


def fit_and_generate(
    config,
    output,
    reference,
    paddle,
    disorder,
    prompts,
    references,
    *,
    inputs,
    provenance,
    sources,
    replicate_name=None,
):
    """Exercise the production orchestration with real or tiny synthetic models."""
    validate_config(config)
    selected_replicates = _selected_replicates(config, replicate_name)
    if len(prompts) % 2:
        raise ValueError(
            "The alternating half-replay design requires an even prompt count"
        )
    output = new_run(output, config)
    started = time.monotonic()
    artifacts = _snapshot_sources(output, sources)
    # Store the exact target byte-for-byte when available. Never rewrite the
    # historical production_supported flag; this versioned adapter owns support.
    input_artifacts = _snapshot_sources(
        output, {f"inputs/{name}": path for name, path in inputs["input_paths"].items()}
    )
    artifacts.update(input_artifacts)
    for name, expected in inputs.get("input_hashes", {}).items():
        if file_hash(output / "inputs" / name) != expected:
            raise ValueError(
                f"Verified calibration input changed before snapshot: {name}"
            )
    for label, expected in provenance.get("sources", {}).items():
        if label not in artifacts or file_hash(artifacts[label]) != expected:
            raise ValueError(f"Source changed between preflight and snapshot: {label}")
    target = inputs["target"]
    bank = copy.deepcopy(inputs["bank"])
    if "target.json" in inputs["input_paths"]:
        shutil.copy2(output / "inputs" / "target.json", output / "calibration.json")
    else:
        write_json(output / "calibration.json", target)
    write_rows(output / "development_bank.jsonl", bank)
    write_json(output / "provenance.json", provenance)
    write_json(output / "prompts.json", prompts)
    write_json(output / "references.json", references)
    shutil.copy2(
        project_path(config["adhunter_assets"]), output / "evaluator_manifest.json"
    )
    reference_tails = sorted(
        {
            row["sequence"][offset : offset + 53]
            for row in references
            for offset in range(len(row["sequence"]) - 52)
        }
    )
    write_json(output / "reference_tails.json", reference_tails)
    target_hashes = {
        name: file_hash(output / name)
        for name in (
            "config.json",
            "calibration.json",
            "development_bank.jsonl",
            "prompts.json",
        )
    }
    target_hashes.update(
        {
            str(path.relative_to(output)): file_hash(path)
            for path in input_artifacts.values()
        }
    )
    write_json(output / "target_freeze.json", {"sha256": target_hashes})
    target_hashes["target_freeze.json"] = file_hash(output / "target_freeze.json")
    bank_by_prompt = {
        index: [row for row in bank if row["prompt_index"] == index]
        for index in range(len(prompts))
    }
    if any(not rows for rows in bank_by_prompt.values()):
        raise ValueError("Each prompt needs its original training bank")
    # Only predict() is reused: the historical attach() dispatch never sees this
    # new target format. No calibration, validation or withheld scorer is called.
    scorers = TrainingScorers(paddle, disorder, None)
    training_tails = {row["tail"] for row in bank}
    generation_costs = {}
    replicate_costs = {}
    candidates = []
    proposal_rows = []
    selection_audits = []

    for repeat in selected_replicates:
        name = repeat["name"]
        for condition in CONDITIONS:
            label = f"{condition}/{name}"
            folder = output / label
            folder.mkdir(parents=True)
            initial_head = make_head(
                reference, len(prompts), config, repeat["training_seed"]
            )
            heads = {arm: copy.deepcopy(initial_head) for arm in ARMS}
            del initial_head
            policies = {arm: LastBlockProGen(reference) for arm in ARMS}
            normalizer = _normalizer(bank, len(prompts), reference.device)
            optimizers = {
                arm: make_objective_optimizer(
                    heads[arm],
                    config,
                    config,
                    policies[arm].last_block,
                    normalizer if arm == "gfn" else None,
                )
                for arm in ARMS
            }
            generators = {
                arm: torch.Generator(device=reference.device).manual_seed(
                    repeat["training_seed"] + index + 1
                )
                for index, arm in enumerate((*ARMS, "prior"))
            }
            replay_generator = np.random.default_rng(repeat["bank_sampling_seed"])
            archive_started = time.monotonic()
            archive = (
                RetentionArchive(
                    bank,
                    len(prompts),
                    capacity=config["retention"]["capacity_per_prompt"],
                    min_mismatches=config["retention"]["minimum_mismatches"],
                )
                if condition == "retention"
                else None
            )
            archive_seconds = (
                time.monotonic() - archive_started if archive is not None else 0.0
            )
            write_rows(
                folder / "archive_initial.jsonl",
                archive.rows() if archive is not None else [],
            )
            update_seconds = {arm: 0.0 for arm in ARMS}
            training_started = time.monotonic()
            with (
                (folder / "training_rows.jsonl").open("w") as training_file,
                (folder / "training_log.jsonl").open("w") as log_file,
                (folder / "replay_log.jsonl").open("w") as replay_file,
            ):
                for step in range(1, config["steps"] + 1):
                    if (step - 1) % config["refresh_every"] == 0:
                        fresh = []
                        for arm in (*ARMS, "prior"):
                            generation_started = time.monotonic()
                            batch = sample_batch(
                                reference if arm == "prior" else policies[arm],
                                None if arm == "prior" else heads[arm],
                                prompts,
                                list(range(len(prompts))),
                                config,
                                generators[arm],
                                arm=arm,
                                replicate=name,
                                batch_id=f"train-{step}",
                            )
                            cost = generation_costs.setdefault(
                                f"{label}/training/{arm}",
                                {"sequences": 0, "seconds": 0.0},
                            )
                            cost["sequences"] += len(batch)
                            cost["seconds"] += time.monotonic() - generation_started
                            fresh.extend(_identify(batch, condition))
                        paddle_scores, disorder_scores = scorers.predict(
                            fresh, f"{label}/training"
                        )
                        fresh = attach_target(
                            fresh,
                            paddle_scores,
                            disorder_scores,
                            target,
                            prompts=prompts,
                        )
                        for row in fresh:
                            row["split"] = "train"
                        append_rows(training_file, fresh)
                        training_tails.update(row["tail"] for row in fresh)
                        replay_started = time.monotonic()
                        replay, replay_audit = draw_replay(
                            bank_by_prompt,
                            archive,
                            replay_generator,
                            (step - 1) // config["refresh_every"],
                        )
                        # The present discoveries become available only at the
                        # next refresh, never as extra current-batch duplicates.
                        archive_audit = (
                            archive.update(fresh) if archive is not None else None
                        )
                        if archive is not None:
                            archive_seconds += time.monotonic() - replay_started
                        append_rows(
                            replay_file,
                            [
                                {
                                    "step": step,
                                    "draws": replay_audit,
                                    "archive_update": archive_audit,
                                }
                            ],
                        )
                        shared = fresh + replay
                    stats = objective_update(
                        policies,
                        heads,
                        normalizer,
                        optimizers,
                        shared,
                        config,
                        config,
                        step,
                        trajectory_function=trajectory_terms,
                    )
                    append_rows(log_file, [{"step": step, **stats}])
                    for arm in ARMS:
                        update_seconds[arm] += stats[arm]["update_seconds"]
                    if step == 1 or step % config["log_every"] == 0:
                        print(
                            f"{label} step {step}/{config['steps']}: GFN TB {stats['gfn']['tb_loss']:.4g}, supervised NLL {stats['supervised']['weighted_nll']:.4g}; fresh disorder {sum(row['disorder_pass'] for row in fresh)}/{len(fresh)}",
                            flush=True,
                        )
                    if (
                        step % config["checkpoint_every"] == 0
                        or step == config["steps"]
                    ):
                        for arm in ARMS:
                            save_policy(
                                folder / f"{arm}.pt",
                                policies[arm],
                                heads[arm],
                                normalizer,
                                config,
                                step,
                                f"{condition}/{name}",
                                arm,
                            )
            write_rows(
                folder / "archive_final.jsonl",
                archive.rows() if archive is not None else [],
            )
            replicate_costs[label] = {
                "training_seconds": time.monotonic() - training_started,
                "objective_update_seconds": update_seconds,
                "updates_per_arm": config["steps"],
                "examples_per_update": len(shared),
                "policy_work": {arm: dict(policies[arm].work) for arm in ARMS},
                "archive_final_rows": len(archive.rows()) if archive is not None else 0,
                "archive_initialization_replay_update_seconds": archive_seconds,
            }
            for index, arm in enumerate((*ARMS, "prior")):
                offset = index + (
                    10 if condition == "retention" and arm != "prior" else 0
                )
                generator = torch.Generator(device=reference.device).manual_seed(
                    repeat["evaluation_seed"] + offset
                )
                per_prompt = config["evaluation_samples_per_prompt"] * (
                    config["selection_factor"] if arm == "prior" else 1
                )
                generation_started = time.monotonic()
                rows = generate_panel(
                    reference if arm == "prior" else policies[arm],
                    None if arm == "prior" else heads[arm],
                    prompts,
                    config,
                    generator,
                    per_prompt,
                    arm=arm,
                    replicate=name,
                    stage=f"{condition}-final",
                )
                rows = _identify(rows, condition)
                generation_costs[f"{label}/final/{arm}"] = {
                    "sequences": len(rows),
                    "seconds": time.monotonic() - generation_started,
                }
                paddle_scores, disorder_scores = scorers.predict(
                    rows, f"{label}/final/{arm}"
                )
                rows = attach_target(
                    rows, paddle_scores, disorder_scores, target, prompts=prompts
                )
                if arm == "prior":
                    proposal_rows.extend(rows)
                    counts = defaultdict(int)
                    for row in rows:
                        if (
                            counts[row["prompt_index"]]
                            < config["evaluation_samples_per_prompt"]
                        ):
                            candidates.append(row)
                            counts[row["prompt_index"]] += 1
                    selected, audit = select_paddle_candidates(
                        rows, config["evaluation_samples_per_prompt"]
                    )
                    candidates.extend(selected)
                    selection_audits.append({"condition": condition, **audit})
                else:
                    candidates.extend(rows)
            for arm in ARMS:
                artifacts[f"checkpoint/{label}/{arm}"] = folder / f"{arm}.pt"
            for key in (
                "training_rows",
                "training_log",
                "replay_log",
                "archive_initial",
                "archive_final",
            ):
                artifacts[f"training/{label}/{key}"] = folder / f"{key}.jsonl"
            write_rows(output / "candidates.jsonl", candidates)
            write_rows(output / "prior_proposals.jsonl", proposal_rows)
            write_json(output / "selection.json", selection_audits)
            del optimizers, policies, heads, normalizer, archive

    costs = {
        "total_fit_and_generation_seconds": time.monotonic() - started,
        "setup_seconds": provenance.get("setup_seconds", {}),
        "training_scorers": dict(scorers.costs),
        "generation": generation_costs,
        "replicates": replicate_costs,
        "original_reference_work": dict(reference.work),
        "reused_bank_rows": len(bank),
        "new_bank_queries": 0,
        "shared_training_cost_note": "Within each condition both objectives share acquisition. Conditions match counts, not evolving sequence identities. Equal updates do not imply equal compute or standalone method efficiency.",
        "selection_cost_note": "All fourfold prior proposals are counted. Paired prior controls are regenerated under the same seed in each condition; duplicate work remains charged.",
    }
    write_json(output / "costs.json", costs)
    write_json(output / "training_tails.json", sorted(training_tails))
    write_json(output / "paddle_runtime.json", paddle.provenance())
    for label, source in sources.items():
        if file_hash(source) != file_hash(artifacts[label]):
            raise ValueError(f"Source changed during the experiment: {label}")
    _verify_target_inputs(output, target_hashes)
    for label, filename in {
        "config": "config.json",
        "candidates": "candidates.jsonl",
        "prompts": "prompts.json",
        "training_tails": "training_tails.json",
        "reference_tails": "reference_tails.json",
        "evaluator_manifest": "evaluator_manifest.json",
        "provenance": "provenance.json",
        "calibration": "calibration.json",
        "development_bank": "development_bank.jsonl",
        "prior_proposals": "prior_proposals.jsonl",
        "selection": "selection.json",
        "costs": "costs.json",
        "paddle_runtime": "paddle_runtime.json",
        "references": "references.json",
        "target_freeze": "target_freeze.json",
    }.items():
        artifacts[label] = output / filename
    metadata = {
        "study": config["study"],
        "conditions": list(CONDITIONS),
        "replicates": [repeat["name"] for repeat in config["replicates"]],
        "final_step": config["steps"],
        "expected_per_prompt": config["evaluation_samples_per_prompt"],
        "reward": "PADDLE-noSS",
        "reward_formulation": config["reward_formulation"],
        "withheld_primary_evaluator": "ADhunter quantitative ESM ensemble",
        "evaluator_feedback_used": False,
    }
    if replicate_name is None:
        freeze_generation_inputs(output, artifacts, metadata=metadata)
        status = "generation_frozen_awaiting_withheld_evaluation"
        manifest = output / "final_manifest.json"
    else:
        freeze_repeat_inputs(
            output,
            artifacts,
            metadata={
                **metadata,
                "kind": "retention_repeat",
                "replicate": replicate_name,
            },
        )
        status = "repeat_frozen_awaiting_merge"
        manifest = output / "repeat_manifest.json"
    write_json(output / "status.json", {"status": status})
    print(f"Retention generation frozen: {manifest}", flush=True)
    return output


def run_generation(config, output, device, *, replicate_name=None):
    """Real execution entry point, launched only by the user."""
    validate_config(config)
    _selected_replicates(config, replicate_name)
    output = Path(output).resolve()
    if output.exists():
        raise FileExistsError(
            f"Preserving existing run {output}; use a new output directory"
        )
    setup_started = time.monotonic()
    provenance = preflight(config)
    inputs = load_retention_inputs(config)
    references, prompts = load_references(config)
    provenance["setup_seconds"] = {"preflight": time.monotonic() - setup_started}
    provenance["cuda_visible_devices"] = os.environ.get("CUDA_VISIBLE_DEVICES")
    torch.set_num_threads(config["cpu_threads"])
    torch.use_deterministic_algorithms(True)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    print("Loading original ProGen for matched retention/no-retention fits", flush=True)
    load_started = time.monotonic()
    reference = FrozenProGen.from_checkpoint(
        project_path(config["checkpoint"]), device=device, precision=config["precision"]
    )
    provenance["setup_seconds"]["progen_load"] = time.monotonic() - load_started
    try:
        worker_started = time.monotonic()
        with PaddleClient(
            batch_size=config["paddle_batch_size"],
            cpu_threads=config["paddle_cpu_threads"],
        ) as paddle:
            provenance["setup_seconds"]["paddle_startup"] = (
                time.monotonic() - worker_started
            )
            return fit_and_generate(
                config,
                output,
                reference,
                paddle,
                predict_disorder,
                prompts,
                references,
                inputs=inputs,
                provenance=provenance,
                sources=source_paths(),
                replicate_name=replicate_name,
            )
    except BaseException as error:
        if output.is_dir() and not any(
            (output / filename).exists()
            for filename in ("final_manifest.json", "repeat_manifest.json")
        ):
            write_json(
                output / "status.json",
                {
                    "status": "failed",
                    "error_type": type(error).__name__,
                    "error": str(error),
                },
            )
        raise
