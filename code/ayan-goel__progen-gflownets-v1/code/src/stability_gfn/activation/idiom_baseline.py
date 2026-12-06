"""User-run frozen IDiom baseline, followed by prior-specific reward calibration."""

import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
import torch
from safetensors.torch import load_model

from ..artifacts import file_hash, new_run, write_json
from ..idr.scoring import predict_disorder
from ..vendor.idiom.attention import KVCache
from ..vendor.idiom.config import ModelConfig
from ..vendor.idiom.tokenizer import Tokenizer
from ..vendor.idiom.transformer import IDiomTransformer
from .assets import ROOT, project_path
from .constrained_reward import ConstrainedRewardConfig
from .generation_experiment import TrainingScorers
from .paddle_client import PaddleClient, verify_paddle_inputs
from .reward import calibrate_activation
from .uncertainty_calibration import calibrate_target, prepare_design, validate_target

# Upstream checkpoint revision 5f597c432c921f47935342d70b28532d22f9c4e6.
CHECKPOINT_HASHES = {
    "model.safetensors": "5e56ca3cbe20779f79079b70793342f9679cef499d3c274e0c016086ec7602ee",
    "config.json": "d9e69708ac7f7b23bae3608326d9741d6f8ea479cfdf722d2a5bd2b5c54156c5",
}
PROGEN = ROOT / "runs/activation-calibration-v1"


def read_json(path):
    return json.loads(path.read_text())


def preflight(config):
    """Verify assets and fixed development-only inputs without executing a scorer."""
    for key in (
        "fixed_baseline_per_prompt",
        "stop_baseline_per_prompt",
        "calibration_per_prompt",
        "validation_per_prompt",
        "batch_size",
        "stop_cap",
    ):
        if type(config[key]) is not int or config[key] < 1:
            raise ValueError(f"Expected a positive integer for {key}")
    if (
        min(
            config[key]
            for key in (
                "fixed_baseline_per_prompt",
                "calibration_per_prompt",
                "validation_per_prompt",
            )
        )
        < 2
    ):
        raise ValueError("Reward checks need at least two draws per prompt per phase")
    seeds = config["seeds"]
    if (
        set(seeds) != {"baseline", "stop", "calibration", "validation"}
        or any(
            type(seed) is not int or not 0 <= seed < 2**63 for seed in seeds.values()
        )
        or len(set(seeds.values())) != 4
    ):
        raise ValueError("Each phase requires a distinct seed")
    if not 1 <= config["stop_cap"] <= 1005:
        raise ValueError("Stop cap exceeds available context after prefix and markers")
    checkpoint = project_path(config["checkpoint"])
    for name, expected in CHECKPOINT_HASHES.items():
        if file_hash(checkpoint / name) != expected:
            raise ValueError(f"Unexpected IDiom checkpoint file {name}")
    manifest_path = PROGEN / "study_manifest.json"
    if (
        file_hash(manifest_path)
        != "315d4448427527c3213f25957706e65bd9951358eeea529bd8e461dd7a417c35"
    ):
        raise ValueError("Historical baseline manifest changed")
    hashes = read_json(manifest_path)["sha256"]
    for name in (
        "original/prompts.json",
        "provenance.json",
        "target.json",
        "validation_report.json",
    ):
        if file_hash(PROGEN / name) != hashes[name]:
            raise ValueError(f"Frozen historical input changed {name}")
    old = read_json(PROGEN / "provenance.json")
    if any(
        file_hash(path) != digest for path, digest in old["metapredict_files"].items()
    ):
        raise ValueError("Disorder scorer assets changed")
    if version("metapredict") != "3.0.2" or verify_paddle_inputs()[2] != old["paddle"]:
        raise ValueError("Scorer versions or assets differ from ProGen baseline")
    return {
        "checkpoint_sha256": CHECKPOINT_HASHES,
        "progen_manifest_sha256": file_hash(manifest_path),
        "versions": {
            key: version(key)
            for key in ("numpy", "torch", "safetensors", "metapredict")
        },
        "source_sha256": {
            str(path.relative_to(ROOT)): file_hash(path)
            for path in [
                Path(__file__),
                *sorted((ROOT / "src/stability_gfn/vendor/idiom").glob("*.py")),
                Path(prepare_design.__code__.co_filename),
                Path(calibrate_activation.__code__.co_filename),
            ]
        },
    }


@torch.inference_mode()
def draw_batch(model, prefixes, limit, allow_stop, rng):
    """Draw from canonical actions with optional EOS. Include EOS in path log probability."""
    tok = Tokenizer()
    device = rng.device
    tokens = torch.tensor(
        [[tok.start_id, *tok.encode("132" + prefix)] for prefix in prefixes],
        device=device,
    )
    allowed = list(range(tok.n_residues))
    if allow_stop:
        allowed.append(tok.stop_id)
    actions = torch.tensor(allowed, device=device)
    cache = KVCache(model.cfg.n_layers)
    active = torch.ones(len(prefixes), dtype=torch.bool, device=device)
    log_path = torch.zeros(len(prefixes), dtype=torch.float64, device=device)
    history = []
    for _ in range(limit):
        logits = model(tokens, cache=cache)[:, -1].index_select(1, actions)
        logp = torch.log_softmax(logits.float(), dim=-1)
        sampled = torch.multinomial(logp.exp(), 1, generator=rng)
        log_path += torch.where(active, logp.gather(1, sampled).flatten(), 0.0)
        tokens = actions[sampled]
        history.append(tokens.flatten())
        active = active & (tokens.flatten() != tok.stop_id)
        if allow_stop and not active.any():
            break
    rows = []
    for ids, logp in zip(
        torch.stack(history, dim=1).tolist(), log_path.tolist(), strict=True
    ):
        stopped = tok.stop_id in ids
        residues = ids[: ids.index(tok.stop_id)] if stopped else ids
        rows.append(
            {
                "tail": tok.decode(residues),
                "log_prior": logp,
                "log_policy": logp,
                "termination": "eos" if stopped else ("cap" if allow_stop else "fixed"),
            }
        )
    return rows


def collect(output, config, phase, model, prompts, scorers, per_prompt, device):
    """Write all draws including duplicates and censored lengths."""
    stop = phase == "stop"
    rng = torch.Generator(device=device).manual_seed(config["seeds"][phase])
    rows = []
    with (output / f"{phase}.jsonl").open("x") as handle:
        for start in range(0, len(prompts) * per_prompt, config["batch_size"]):
            indices = [
                i % len(prompts)
                for i in range(
                    start, min(start + config["batch_size"], len(prompts) * per_prompt)
                )
            ]
            prefixes = [prompts[i]["sequence"][:16] for i in indices]
            batch = draw_batch(
                model, prefixes, config["stop_cap"] if stop else 53, stop, rng
            )
            for offset, (row, index, prefix) in enumerate(
                zip(batch, indices, prefixes, strict=True)
            ):
                row.update(
                    id=f"{phase}-{start + offset}",
                    prefix=prefix,
                    prompt_index=index,
                    prompt_id=prompts[index]["id"],
                    arm="prior",
                    split="train" if phase == "baseline" else phase,
                )
            if not stop:
                activity, disorder = scorers.predict(batch, phase)
                for row, score, profile in zip(batch, activity, disorder, strict=True):
                    values = np.asarray(profile, dtype=float)
                    if (
                        values.shape != (53,)
                        or not np.isfinite(values).all()
                        or not np.isfinite(score)
                    ):
                        raise ValueError("Invalid scorer output")
                    row.update(
                        paddle_score=float(score),
                        disorder_scores=values.tolist(),
                        disorder_pass=bool(
                            (values > scorers.settings.disorder_cutoff).mean()
                            >= scorers.settings.minimum_disordered_fraction
                        ),
                    )
            for row in batch:
                handle.write(json.dumps(row, allow_nan=False) + "\n")
            rows.extend(batch)
    print(f"{phase} completed with {len(rows)} draws", flush=True)
    return rows


def load_frozen_idiom(config, device):
    """Use the baseline precision and deterministic sampling settings."""
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    checkpoint = project_path(config["checkpoint"])
    model = IDiomTransformer(ModelConfig(**read_json(checkpoint / "config.json")))
    load_model(model, str(checkpoint / "model.safetensors"), strict=True)
    model.requires_grad_(False).eval().to(device)
    return model


def run(config, destination, device):
    provenance = preflight(config)
    output = new_run(project_path(destination), config)
    try:
        write_json(output / "provenance.json", provenance)
        prompts = read_json(PROGEN / "original/prompts.json")
        old_target = read_json(PROGEN / "target.json")
        historical = read_json(PROGEN / "validation_report.json")["per_prompt"]
        reward_settings = old_target["design"]["reward_settings"]
        grid = old_target["design"]["calibration_settings"]
        model = load_frozen_idiom(config, device)
        with PaddleClient() as paddle:
            scorers = TrainingScorers(
                paddle, predict_disorder, ConstrainedRewardConfig(**reward_settings)
            )

            def phase(name, count):
                write_json(output / "status.json", {"status": "running", "phase": name})
                return collect(
                    output, config, name, model, prompts, scorers, count, device
                )

            baseline = phase("baseline", config["fixed_baseline_per_prompt"])
            lengths = phase("stop", config["stop_baseline_per_prompt"])
            summary = {}
            for i, prompt in enumerate(prompts):
                fixed = [row for row in baseline if row["prompt_index"] == i]
                variable = [row for row in lengths if row["prompt_index"] == i]
                metrics = historical[str(i)]["metrics"]
                summary[prompt["id"]] = {
                    "idiom_paddle": float(np.mean([r["paddle_score"] for r in fixed])),
                    "progen_paddle": metrics["prior_raw_paddle"],
                    "idiom_disorder_pass": float(
                        np.mean([r["disorder_pass"] for r in fixed])
                    ),
                    "progen_disorder_pass": metrics["prior_quality"],
                    "idiom_fixed_tail_perplexity": float(
                        np.exp(-np.mean([r["log_prior"] for r in fixed]) / 53)
                    ),
                    "median_observed_new_residues": float(
                        np.median([len(r["tail"]) for r in variable])
                    ),
                    "eos_fraction": float(
                        np.mean([r["termination"] == "eos" for r in variable])
                    ),
                }
            write_json(output / "baseline.json", summary)
            write_json(
                output / "progen_reward_on_idiom.json",
                validate_target(baseline, old_target, grid),
            )
            transform = calibrate_activation([row["paddle_score"] for row in baseline])
            transform.update(
                settings=reward_settings, per_prompt=old_target["design"]["per_prompt"]
            )
            design = prepare_design(transform, baseline, grid)
            design["clip_source"] = "idiom_fixed_baseline"
            write_json(output / "design.json", design)
            calibration = phase("calibration", config["calibration_per_prompt"])
            target = calibrate_target(calibration, design, grid)
            write_json(output / "target.json", target)
            frozen = file_hash(output / "target.json")
            status = "calibration_failed"
            if target["screen_passed"]:
                validation = phase("validation", config["validation_per_prompt"])
                if file_hash(output / "target.json") != frozen:
                    raise ValueError("Target changed after calibration")
                report = validate_target(
                    validation, read_json(output / "target.json"), grid
                )
                write_json(output / "validation.json", report)
                status = "validation_" + report["status"]
            write_json(output / "costs.json", dict(scorers.costs))
        write_json(
            output / "manifest.json",
            {
                path.name: file_hash(path)
                for path in sorted(output.iterdir())
                if path.name != "status.json"
            },
        )
        write_json(
            output / "status.json",
            {"status": status, "target_sha256": frozen, "policy_updates": 0},
        )
        print(status, output)
    except BaseException as error:
        write_json(
            output / "status.json",
            {
                "status": "interrupted"
                if isinstance(error, KeyboardInterrupt)
                else "failed",
                "error": repr(error),
            },
        )
        raise
