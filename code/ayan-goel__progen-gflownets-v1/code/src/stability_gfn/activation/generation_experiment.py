"""User-run, paired activation training and generation before withheld scoring.

This module never imports or invokes ADhunter inference. Its only evaluator access
is metadata verification. The separate evaluation process starts after all seeds'
checkpoints, candidates, and PADDLE-only selection decisions are frozen.
"""

import copy
import json
import os
import shutil
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

from ..artifacts import file_hash, new_run, write_json
from ..backbone import FrozenProGen
from ..idr.idiom_backbone import FrozenIDiom, LastBlockIDiom
from ..idr.lastblock_backbone import LastBlockProGen
from ..idr.objective_training import ARMS, make_objective_optimizer, objective_update
from ..idr.scoring import predict_disorder
from .assets import project_path
from .constrained_reward import (
    ConstrainedRewardConfig,
    calibrate_constrained_activation,
    constrained_activation_reward,
)
from .generation_data import (
    load_references,
    preflight,
    reward_settings,
    source_paths,
    validate_config,
)
from .generation_evaluation import freeze_generation_inputs, select_paddle_candidates
from .paddle_client import PaddleClient
from .policy import make_head, sample_batch, trajectory_terms
from .retention_core import attach_target
from .reward import activation_reward, calibrate_activation


def write_rows(path, rows):
    """Keep raw identities and scores in a simple, strict JSON-lines artifact."""
    with Path(path).open("w") as handle:
        append_rows(handle, rows)


def append_rows(handle, rows):
    for row in rows:
        handle.write(json.dumps(row, allow_nan=False) + "\n")
    handle.flush()


class TrainingScorers:
    """Detached training predictions and explicit query/time accounting."""

    def __init__(self, paddle, disorder, reward_settings):
        self.paddle = paddle
        self.disorder = disorder
        self.settings = reward_settings
        self.costs = defaultdict(
            lambda: dict(sequences=0, paddle_seconds=0.0, disorder_seconds=0.0)
        )

    def predict(self, rows, stage):
        tails = [row["tail"] for row in rows]
        started = time.monotonic()
        paddle = self.paddle.predict(tails)
        middle = time.monotonic()
        disorder = self.disorder(tails, "V3")
        ended = time.monotonic()
        cost = self.costs[stage]
        cost["sequences"] += len(tails)
        cost["paddle_seconds"] += middle - started
        cost["disorder_seconds"] += ended - middle
        return paddle, disorder

    def attach(self, rows, calibration, stage, predictions=None):
        paddle, disorder = (
            predictions if predictions is not None else self.predict(rows, stage)
        )
        tails = [row["tail"] for row in rows]
        if isinstance(self.settings, ConstrainedRewardConfig):
            metrics = constrained_activation_reward(
                tails,
                paddle,
                disorder,
                [row["prompt_index"] for row in rows],
                calibration,
                self.settings,
            )
        else:
            metrics = activation_reward(
                tails, paddle, disorder, calibration, self.settings
            )
        for index, row in enumerate(rows):
            row["paddle_score"] = float(paddle[index])
            for name, values in metrics.items():
                row[name] = (
                    bool(values[index])
                    if name == "disorder_pass"
                    else float(values[index])
                )
        return rows


def generate_panel(
    backbone, head, prompts, config, generator, per_prompt, *, arm, replicate, stage
):
    """Interleave prompt identities; a prefix of each prompt's pool is unbiased."""
    rows = []
    indices = list(range(len(prompts))) * per_prompt
    for start in range(0, len(indices), config["batch_size"]):
        batch = sample_batch(
            backbone,
            head,
            prompts,
            indices[start : start + config["batch_size"]],
            config,
            generator,
            arm=arm,
            replicate=replicate,
            batch_id=f"{stage}-{start}",
        )
        rows.extend(batch)
        if (start + len(batch)) % (len(prompts) * 32) == 0 or start + len(batch) == len(
            indices
        ):
            print(
                f"{replicate} {stage} {arm}: {len(rows)}/{len(indices)} tails",
                flush=True,
            )
    return rows


def save_policy(path, policy, head, normalizer, config, step, replicate, arm):
    """Atomically replace one bounded checkpoint per arm, excluding frozen weights.

    These are inference/provenance checkpoints, not a training-resume interface.
    A failed write preserves the preceding complete checkpoint.
    """
    payload = {
        "step": step,
        "replicate": replicate,
        "arm": arm,
        "head": {key: value.detach().cpu() for key, value in head.state_dict().items()},
        "last_block": {
            key: value.detach().cpu()
            for key, value in policy.last_block.state_dict().items()
        },
        "log_z": normalizer.detach().cpu() if arm == "gfn" else None,
        "config": config,
    }
    temporary = path.with_suffix(".pt.tmp")
    try:
        torch.save(payload, temporary)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _normalizer(bank, prompt_count, device):
    """At initial q=p0, estimate each Z from the training-only prior pool."""
    values = []
    for prompt_index in range(prompt_count):
        factors = torch.tensor(
            [r["log_factor"] for r in bank if r["prompt_index"] == prompt_index],
            dtype=torch.float64,
        )
        values.append(torch.logsumexp(factors, 0) - np.log(len(factors)))
    return torch.nn.Parameter(
        torch.stack(values).to(device=device, dtype=torch.float32)
    )


def _snapshot_sources(output, supplied_sources):
    paths = {}
    for label, source in supplied_sources.items():
        destination = output / label
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        paths[label] = destination
    return paths


def _freeze_target_inputs(output):
    """Record the actual target definition before the first policy update."""
    hashes = {
        name: file_hash(output / name)
        for name in ("config.json", "calibration.json", "development_bank.jsonl")
    }
    write_json(output / "target_freeze.json", {"sha256": hashes})
    hashes["target_freeze.json"] = file_hash(output / "target_freeze.json")
    return hashes


def _verify_target_inputs(output, hashes):
    """Refuse final evaluation if saved calibration no longer describes training."""
    for name, expected in hashes.items():
        if file_hash(output / name) != expected:
            raise ValueError(
                f"Target input changed during training: {name}; final evaluation refused"
            )


def fit_and_generate(
    config,
    output,
    reference,
    paddle,
    disorder,
    prompts,
    references,
    *,
    provenance,
    sources,
    frozen_target=None,
):
    """Run the same orchestration with either user models or tiny test fixtures.

    Dependency injection is confined to this entry point: smoke tests exercise
    real causal sampling and both objectives with random tiny ProGen weights and
    synthetic scores. The public run_generation entry point always checks assets.
    """
    idiom = config.get("reward_formulation") == "idiom_validated_v1"
    if idiom != isinstance(reference, FrozenIDiom) or idiom != (
        frozen_target is not None
    ):
        raise ValueError(
            "IDiom comparison requires its frozen reference and validated reward together"
        )
    checked_config = (
        {**config, "reward_formulation": "constrained_activation_v1"}
        if idiom
        else config
    )
    validate_config(checked_config)
    output = new_run(output, config)
    started = time.monotonic()
    artifacts = _snapshot_sources(output, sources)
    write_json(output / "provenance.json", provenance)
    write_json(output / "prompts.json", prompts)
    write_json(output / "references.json", references)
    evaluator_manifest = project_path(config["adhunter_assets"])
    shutil.copy2(evaluator_manifest, output / "evaluator_manifest.json")
    reference_tails = sorted(
        {
            r["sequence"][start : start + 53]
            for r in references
            for start in range(len(r["sequence"]) - 53 + 1)
        }
    )
    write_json(output / "reference_tails.json", reference_tails)
    scorers = TrainingScorers(paddle, disorder, reward_settings(checked_config))

    def score(rows, target, stage, predictions=None):
        if idiom:
            activity, profiles = (
                predictions if predictions is not None else scorers.predict(rows, stage)
            )
            rows[:] = attach_target(rows, activity, profiles, target, prompts=prompts)
        else:
            scorers.attach(rows, target, stage, predictions=predictions)

    generation_costs = {}

    bank_generator = torch.Generator(device=reference.device).manual_seed(
        config["bank_generation_seed"]
    )
    bank_started = time.monotonic()
    bank = generate_panel(
        reference,
        None,
        prompts,
        config,
        bank_generator,
        config["bank_samples_per_prompt"],
        arm="prior",
        replicate="development",
        stage="bank",
    )
    generation_costs["development_bank"] = dict(
        sequences=len(bank), seconds=time.monotonic() - bank_started
    )
    predictions = scorers.predict(bank, "development_bank")
    if idiom:
        calibration = frozen_target
    elif isinstance(scorers.settings, ConstrainedRewardConfig):
        # Calibration sees only this newly generated training-prior pool. Save its
        # raw scorer inputs, including a failed screen, before any learned update.
        calibration = calibrate_constrained_activation(
            predictions[0],
            predictions[1],
            [row["prompt_index"] for row in bank],
            scorers.settings,
            iqr_floor=config["calibration_iqr_floor"],
        )
        for index, row in enumerate(bank):
            disorder_values = np.asarray(predictions[1][index], dtype=np.float64)
            fraction = float(
                (disorder_values > scorers.settings.disorder_cutoff).mean()
            )
            row.update(
                split="train",
                paddle_score=float(predictions[0][index]),
                disorder_scores=disorder_values.tolist(),
                disorder_mean=float(disorder_values.mean()),
                disorder_fraction=fraction,
                disorder_pass=fraction >= scorers.settings.minimum_disordered_fraction,
            )
        # Keep iid multiplicities for calibration, but expose sequence support
        # separately: importance ESS is not a count of distinct useful tails.
        for prompt_index, record in calibration.get("per_prompt", {}).items():
            group = [r for r in bank if r["prompt_index"] == int(prompt_index)]
            record["prompt_id"] = group[0]["prompt_id"]
            record["distinct_tails"] = len({r["tail"] for r in group})
            record["eligible_distinct_tails"] = len(
                {r["tail"] for r in group if r["disorder_pass"]}
            )
        write_rows(output / "development_bank.jsonl", bank)
        write_json(output / "calibration.json", calibration)
        if not calibration["screen_passed"]:
            write_json(
                output / "costs.json",
                dict(
                    total_fit_and_generation_seconds=time.monotonic() - started,
                    training_scorers=dict(scorers.costs),
                    generation=generation_costs,
                    original_reference_work=dict(reference.work),
                ),
            )
            write_json(output / "paddle_runtime.json", paddle.provenance())
            write_json(
                output / "status.json",
                dict(
                    status="target_screen_failed",
                    reasons=calibration.get("reasons", []),
                    policy_updates=0,
                    withheld_evaluation_started=False,
                ),
            )
            raise ValueError(
                "Training-only activation target screen failed; no policies were "
                f"trained or evaluated. Inspect {output / 'calibration.json'}"
            )
        print(
            "Training-only target screen passed for every prompt; freezing "
            f"coefficients in {output / 'calibration.json'}",
            flush=True,
        )
    else:
        calibration = calibrate_activation(
            predictions[0], config["calibration_iqr_floor"]
        )
    score(bank, calibration, "development_bank", predictions=predictions)
    for row in bank:
        row["split"] = "train"
    write_rows(output / "development_bank.jsonl", bank)
    write_json(output / "calibration.json", calibration)
    if idiom and file_hash(output / "calibration.json") != config["target_sha256"]:
        raise ValueError("Reward snapshot differs from validated IDiom target")
    target_hashes = (
        _freeze_target_inputs(output)
        if isinstance(scorers.settings, ConstrainedRewardConfig)
        else {}
    )
    bank_by_prompt = {
        i: [row for row in bank if row["prompt_index"] == i]
        for i in range(len(prompts))
    }
    training_tails = {row["tail"] for row in bank}
    candidates = []
    proposal_rows = []
    selection_audits = []
    replicate_costs = {}

    for replicate in config["replicates"]:
        name = replicate["name"]
        folder = output / name
        folder.mkdir()
        initial_head = make_head(
            reference, len(prompts), config, replicate["training_seed"]
        )
        heads = {arm: copy.deepcopy(initial_head) for arm in ARMS}
        del initial_head
        adapter = LastBlockIDiom if idiom else LastBlockProGen
        policies = {arm: adapter(reference) for arm in ARMS}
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
        # Each policy and the prior get separate deterministic RNG streams. Replay
        # and final generation never consume these streams.
        generators = {
            arm: torch.Generator(device=reference.device).manual_seed(
                replicate["training_seed"] + index + 1
            )
            for index, arm in enumerate((*ARMS, "prior"))
        }
        replay_generator = np.random.default_rng(replicate["bank_sampling_seed"])
        update_seconds = {arm: 0.0 for arm in ARMS}
        training_started = time.monotonic()
        with (
            (folder / "training_rows.jsonl").open("w") as training_file,
            (folder / "training_log.jsonl").open("w") as log_file,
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
                        cost_key = f"{name}/training/{arm}"
                        cost = generation_costs.setdefault(
                            cost_key, dict(sequences=0, seconds=0.0)
                        )
                        cost["sequences"] += len(batch)
                        cost["seconds"] += time.monotonic() - generation_started
                        fresh.extend(batch)
                    score(fresh, calibration, f"{name}/training")
                    for row in fresh:
                        row["split"] = "train"
                    append_rows(training_file, fresh)
                    training_tails.update(row["tail"] for row in fresh)
                    replay = [
                        bank_by_prompt[i][
                            int(replay_generator.integers(len(bank_by_prompt[i])))
                        ]
                        for i in range(len(prompts))
                    ]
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
                append_rows(log_file, [dict(step=step, **stats)])
                for arm in ARMS:
                    update_seconds[arm] += stats[arm]["update_seconds"]
                if step == 1 or step % config["log_every"] == 0:
                    print(
                        f"{name} step {step}/{config['steps']}: GFN TB {stats['gfn']['tb_loss']:.4g}, supervised NLL {stats['supervised']['weighted_nll']:.4g}; fresh disorder {sum(r['disorder_pass'] for r in fresh)}/{len(fresh)}",
                        flush=True,
                    )
                if step % config["checkpoint_every"] == 0 or step == config["steps"]:
                    for arm in ARMS:
                        save_policy(
                            folder / f"{arm}.pt",
                            policies[arm],
                            heads[arm],
                            normalizer,
                            config,
                            step,
                            name,
                            arm,
                        )
        replicate_costs[name] = dict(
            training_seconds=time.monotonic() - training_started,
            objective_update_seconds=update_seconds,
            updates_per_arm=config["steps"],
            examples_per_update=len(shared),
            policy_work={arm: dict(policies[arm].work) for arm in ARMS},
        )
        # No checkpoint selection: evaluate only the fixed final update.
        for index, arm in enumerate((*ARMS, "prior")):
            generator = torch.Generator(device=reference.device).manual_seed(
                replicate["evaluation_seed"] + index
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
                stage="final",
            )
            generation_costs[f"{name}/final/{arm}"] = dict(
                sequences=len(rows), seconds=time.monotonic() - generation_started
            )
            score(rows, calibration, f"{name}/final/{arm}")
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
                selection_audits.append(audit)
            else:
                candidates.extend(rows)
        for arm in ARMS:
            artifacts[f"checkpoint/{name}/{arm}"] = folder / f"{arm}.pt"
        artifacts[f"training/{name}/rows"] = folder / "training_rows.jsonl"
        artifacts[f"training/{name}/log"] = folder / "training_log.jsonl"
        # Make a long run inspectable without exposing withheld outcomes. These
        # partial files are not evaluator inputs until final_manifest.json exists.
        write_rows(output / "candidates.jsonl", candidates)
        write_rows(output / "prior_proposals.jsonl", proposal_rows)
        write_json(output / "selection.json", selection_audits)
        del optimizers, policies, heads, normalizer

    if idiom:
        # Unfiltered final draws estimate realized KL(q || p0) on the validated support.
        groups = defaultdict(list)
        for row in candidates:
            if row["arm"] in ARMS:
                groups[(row["replicate"], row["arm"], row["prompt_id"])].append(row)
        diagnostics = [
            {
                "replicate": repeat,
                "arm": arm,
                "prompt_id": prompt,
                "count": len(group),
                "mean_log_q_minus_log_p0": float(
                    np.mean([r["log_policy"] - r["log_prior"] for r in group])
                ),
                "disorder_eligible_fraction": float(
                    np.mean([r["disorder_pass"] for r in group])
                ),
            }
            for (repeat, arm, prompt), group in sorted(groups.items())
        ]
        artifacts["learned_policy_diagnostics"] = (
            output / "learned_policy_diagnostics.json"
        )
        write_json(artifacts["learned_policy_diagnostics"], diagnostics)
    costs = dict(
        total_fit_and_generation_seconds=time.monotonic() - started,
        setup_seconds=provenance.get("setup_seconds", {}),
        timing_scope="Fit/generation wall time excludes setup; startup and preflight are reported separately.",
        training_scorers=dict(scorers.costs),
        generation=generation_costs,
        replicates=replicate_costs,
        original_reference_work=dict(reference.work),
        shared_training_cost_note="Both objectives share all scored training examples; shared costs must be charged to either standalone method. Equal updates are not equal compute.",
        selection_cost_note="Each selected arm proposes four times the requested outputs. Plain prior uses the predetermined first quarter; all proposals and PADDLE queries remain counted.",
    )
    write_json(output / "costs.json", costs)
    write_json(output / "training_tails.json", sorted(training_tails))
    write_json(output / "paddle_runtime.json", paddle.provenance())
    for label, source in sources.items():
        if file_hash(source) != file_hash(artifacts[label]):
            raise ValueError(
                f"Source changed during the experiment: {label}; final evaluation refused"
            )
    _verify_target_inputs(output, target_hashes)
    if target_hashes:
        artifacts["target_freeze"] = output / "target_freeze.json"
    for label, name in {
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
    }.items():
        artifacts[label] = output / name
    freeze_generation_inputs(
        output,
        artifacts,
        metadata={
            "study": config["study"],
            "replicates": [r["name"] for r in config["replicates"]],
            "final_step": config["steps"],
            "expected_per_prompt": config["evaluation_samples_per_prompt"],
            "reward": "PADDLE-noSS",
            **(
                {"reward_formulation": config["reward_formulation"]}
                if "reward_formulation" in config
                else {}
            ),
            "withheld_primary_evaluator": "ADhunter quantitative ESM ensemble",
            "evaluator_feedback_used": False,
        },
    )
    write_json(
        output / "status.json",
        dict(status="generation_frozen_awaiting_withheld_evaluation"),
    )
    print(f"All outputs frozen: {output / 'final_manifest.json'}", flush=True)
    return output


def run_generation(config, output, device):
    """Public real-run entry point. Only the human launches this command."""
    output = Path(output).resolve()
    if output.exists():
        raise FileExistsError(
            f"Preserving existing run {output}; use a new output directory"
        )
    setup_started = time.monotonic()
    provenance = preflight(config)
    references, prompts = load_references(config)
    provenance["setup_seconds"] = {"preflight": time.monotonic() - setup_started}
    torch.set_num_threads(config["cpu_threads"])
    torch.use_deterministic_algorithms(True)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    provenance["cuda_visible_devices"] = os.environ.get("CUDA_VISIBLE_DEVICES")
    print(
        "Loading original ProGen; paired activation GFN/supervised final-block copies",
        flush=True,
    )
    load_started = time.monotonic()
    reference = FrozenProGen.from_checkpoint(
        project_path(config["checkpoint"]), device=device, precision=config["precision"]
    )
    provenance["setup_seconds"]["progen_load"] = time.monotonic() - load_started
    try:
        worker_started = time.monotonic()
        # The worker is CPU-only. The parent keeps the user's CUDA selection.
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
                provenance=provenance,
                sources=source_paths(),
            )
    except BaseException as error:
        if output.is_dir() and not (output / "final_manifest.json").exists():
            status = dict(status="failed")
            status_path = output / "status.json"
            if status_path.exists():
                saved = json.loads(status_path.read_text())
                if saved.get("status") == "target_screen_failed":
                    # A rejected training-only target is an intentional stop,
                    # distinct from a crash after training began.
                    status = saved
            status.update(error_type=type(error).__name__, error=str(error))
            write_json(status_path, status)
        raise
