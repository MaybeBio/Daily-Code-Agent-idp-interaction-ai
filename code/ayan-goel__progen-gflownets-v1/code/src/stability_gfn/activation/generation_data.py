"""Fixed activation study inputs, provenance, and model-free preflight."""

import importlib.metadata
import json
import math

from ..artifacts import file_hash
from .assets import ROOT, project_path, read_config, verify_assets
from .constrained_reward import ConstrainedRewardConfig
from .reward import ActivationRewardConfig


def reward_settings(config):
    """Select the declared target without changing historical configurations."""
    formulation = config.get("reward_formulation", "activation_v1")
    if formulation == "activation_v1":
        return ActivationRewardConfig(**config["reward"])
    if formulation == "constrained_activation_v1":
        return ConstrainedRewardConfig(**config["reward"])
    raise ValueError(f"Unknown activation reward formulation: {formulation}")


def validate_config(config):
    """Reject incompatible support/scorers before any expensive model is loaded."""
    if (config["prefix_length"], config["length"]) != (16, 69):
        raise ValueError(
            "Activation study requires a 16-residue prefix and 53-residue tail"
        )
    if config["precision"] != "float32" or config["temperature"] != 1.0:
        raise ValueError("Use float32 and untempered full canonical support")
    positive_integers = (
        "batch_size",
        "cpu_threads",
        "hidden_size",
        "steps",
        "refresh_every",
        "microbatch_size",
        "log_every",
        "checkpoint_every",
        "bank_samples_per_prompt",
        "evaluation_samples_per_prompt",
        "selection_factor",
        "paddle_batch_size",
        "paddle_cpu_threads",
        "adhunter_batch_size",
    )
    for name in positive_integers:
        if type(config[name]) is not int or config[name] <= 0:
            raise ValueError(f"{name} must be a positive integer")
    for name in (
        "learning_rate",
        "normalizer_learning_rate",
        "last_block_learning_rate",
        "gradient_clip",
        "block_gradient_clip",
        "calibration_iqr_floor",
    ):
        if not math.isfinite(config[name]) or config[name] <= 0:
            raise ValueError(f"{name} must be finite and positive")
    for name in ("decay_fraction", "final_lr_factor"):
        if not 0 < config[name] <= 1:
            raise ValueError(f"{name} must lie in (0, 1]")
    reward_settings(config)
    if config.get("reward_formulation") == "constrained_activation_v1":
        minimum_advantage = config.get("evaluation_screen", {}).get(
            "minimum_raw_adhunter_advantage"
        )
        if (
            isinstance(minimum_advantage, bool)
            or not isinstance(minimum_advantage, (int, float))
            or not math.isfinite(minimum_advantage)
            or minimum_advantage <= 0
        ):
            raise ValueError(
                "Declare a finite positive minimum_raw_adhunter_advantage before fitting"
            )
    replicates = config["replicates"]
    if len(replicates) != 3 or len({r["name"] for r in replicates}) != 3:
        raise ValueError("Require exactly three distinctly named paired replicates")
    seeds = [config["bank_generation_seed"]]
    for replicate in replicates:
        if not replicate["name"].replace("-", "").isalnum():
            raise ValueError("Replicate names must be simple directory names")
        seeds.extend(
            replicate[name]
            for name in ("training_seed", "bank_sampling_seed", "evaluation_seed")
        )
    if any(type(seed) is not int or seed < 0 for seed in seeds) or len(
        set(seeds)
    ) != len(seeds):
        raise ValueError("Require distinct nonnegative seeds for each declared stream")
    actual_streams = [config["bank_generation_seed"]]
    for replicate in replicates:
        actual_streams.extend(
            replicate["training_seed"] + offset for offset in range(4)
        )
        actual_streams.append(replicate["bank_sampling_seed"])
        actual_streams.extend(
            replicate["evaluation_seed"] + offset for offset in range(3)
        )
    if len(set(actual_streams)) != len(actual_streams):
        raise ValueError("Derived policy, replay, and evaluation RNG streams overlap")


def load_references(config):
    """Reuse the fixed DisProt panel without consulting activation scores."""
    folder = project_path(config["data"])
    manifest_path = folder / "manifest.json"
    if file_hash(manifest_path) != config["manifest_sha256"]:
        raise ValueError("DisProt reference manifest changed")
    manifest = json.loads(manifest_path.read_text())
    reference_path = folder / "references.json"
    if file_hash(reference_path) != manifest["references_sha256"]:
        raise ValueError("DisProt reference panel changed")
    references = json.loads(reference_path.read_text())
    alphabet = set("ACDEFGHIKLMNPQRSTVWY")
    if (
        len(references) != manifest["count"]
        or len({r["id"] for r in references}) != len(references)
        or any(
            len(r["sequence"]) != manifest["length"] or set(r["sequence"]) - alphabet
            for r in references
        )
    ):
        raise ValueError("Invalid fixed reference panel")
    prompts = [r for r in references if r["role"] == "prompt"]
    if len(prompts) != manifest["prompt_count"] or len(prompts) != 8:
        raise ValueError("Expected the eight original prompts")
    return references, prompts


def source_paths():
    """Snapshot code defining this experiment, including reused numerical kernels."""
    package = ROOT / "src/stability_gfn"
    paths = {
        f"source/{path.name}": path
        for path in (package / "activation").glob("*.py")
        if not path.name.startswith("tada") and path.name != "__main__.py"
    }
    for relative in (
        "backbone.py",
        "guidance.py",
        "artifacts.py",
        "idr/objective_training.py",
        "idr/lastblock_backbone.py",
        "idr/lastblock_training.py",
        "idr/scoring.py",
        "idr/data.py",
    ):
        paths[f"source/{relative}"] = package / relative
    paths["source/cli.py"] = package / "__main__.py"
    vendor = package / "vendor/progen"
    for path in vendor.rglob("*.py"):
        paths[f"source/vendor/{path.relative_to(vendor)}"] = path
    return paths


def preflight(config):
    """Verify local assets and provenance, without CUDA checks or model inference."""
    from ..backbone import TOKENIZER_PATH
    from ..idr.baseline import scorer_files
    from .adhunter_assets import check_assets

    validate_config(config)
    references, prompts = load_references(config)
    checkpoint = project_path(config["checkpoint"])
    model_files = {
        name: checkpoint / name for name in ("config.json", "pytorch_model.bin")
    }
    for path in model_files.values():
        if not path.is_file():
            raise FileNotFoundError(path)
    model_config = json.loads(model_files["config.json"].read_text())
    if model_config["n_positions"] < config["length"]:
        raise ValueError("Generation exceeds reference model context")
    if importlib.metadata.version("metapredict") != "3.0.2":
        raise ValueError("Use pinned metapredict 3.0.2")
    worker = ROOT / ".venv-activation/bin/python"
    if not worker.is_file():
        raise FileNotFoundError("Run scripts/setup_activation_audit.sh first")
    paddle = verify_assets(read_config(), fetch=False)
    evaluator = check_assets(assets=config["adhunter_assets"], fetch=False)
    return {
        "status": "ready",
        "real_models_executed": False,
        "prompts": len(prompts),
        "references": len(references),
        "checkpoint": {name: file_hash(path) for name, path in model_files.items()},
        "tokenizer_sha256": file_hash(TOKENIZER_PATH),
        "metapredict_files": {
            str(path): file_hash(path) for path in scorer_files() if path.is_file()
        },
        "paddle": paddle,
        "adhunter": evaluator,
        "sources": {label: file_hash(path) for label, path in source_paths().items()},
        "versions": {
            name: importlib.metadata.version(name)
            for name in ("torch", "numpy", "transformers", "tokenizers", "metapredict")
        },
    }
