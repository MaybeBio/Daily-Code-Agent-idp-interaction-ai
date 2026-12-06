"""Matched fixed-length IDiom fits using the reward frozen before validation."""

import torch

from ..artifacts import file_hash, write_json
from ..idr.idiom_backbone import FrozenIDiom
from ..idr.scoring import predict_disorder
from .adhunter_assets import check_assets
from .assets import ROOT, project_path
from .generation_cli import evaluate_run
from .generation_data import load_references, source_paths, validate_config
from .generation_experiment import fit_and_generate
from .idiom_baseline import PROGEN, load_frozen_idiom, preflight, read_json
from .paddle_client import PaddleClient
from .retention_core import _validate_target

MARGIN = ROOT / "runs/idiom-kl-margin-v1"
MANIFEST_SHA256 = "7ddaa68a82cfc92ed661abed64a86a62493b92b0608e0c86631ac51ac1b11d5c"


def prepare(config):
    """Verify training metadata without loading evaluation or validation sequences."""
    if config["reward_formulation"] != "idiom_validated_v1":
        raise ValueError("Expected an IDiom comparison configuration")
    validate_config({**config, "reward_formulation": "constrained_activation_v1"})
    if file_hash(MARGIN / "manifest.json") != MANIFEST_SHA256:
        raise ValueError("IDiom validation manifest changed")
    hashes = read_json(MARGIN / "manifest.json")
    for filename in (
        "config.json",
        "target.json",
        "target_freeze.json",
        "validation.json",
    ):
        if file_hash(MARGIN / filename) != hashes[filename]:
            raise ValueError(f"IDiom validation artifact changed: {filename}")
    if (
        hashes["target.json"] != config["target_sha256"]
        or read_json(MARGIN / "target_freeze.json")["sha256"] != hashes["target.json"]
    ):
        raise ValueError("Requested target differs from the frozen validated reward")
    target = read_json(MARGIN / "target.json")
    _validate_target(target)
    references, prompts = load_references(config)
    validation = read_json(MARGIN / "validation.json")
    if (
        prompts != read_json(PROGEN / "original/prompts.json")
        or validation["status"] != "passed"
        or validation["screen_passed"] is not True
        or [validation["per_prompt"][str(i)]["prompt_id"] for i in range(8)]
        != [p["id"] for p in prompts]
        or any(r["status"] != "passed" for r in validation["per_prompt"].values())
        or config["reward"] != target["design"]["reward_settings"]
    ):
        raise ValueError(
            "Training requires the successful eight-prompt validation and matching settings"
        )
    previous = read_json(MARGIN / "config.json")
    baseline = read_json(ROOT / "configs/idiom-baseline.json")
    if (
        config["checkpoint"] != previous["checkpoint"]
        or baseline["checkpoint"] != previous["checkpoint"]
    ):
        raise ValueError("Use the validated IDiom checkpoint")
    used = set(previous["seeds"].values()) | set(baseline["seeds"].values())
    streams = {config["bank_generation_seed"]}
    for repeat in config["replicates"]:
        streams.update(repeat["training_seed"] + i for i in range(4))
        streams.update(repeat["evaluation_seed"] + i for i in range(3))
        streams.add(repeat["bank_sampling_seed"])
    if streams & used:
        raise ValueError("Training and evaluation seeds must be fresh")
    provenance = preflight(previous)
    provenance["validated_target_sha256"] = hashes["target.json"]
    provenance["margin_manifest_sha256"] = MANIFEST_SHA256
    provenance["adhunter"] = check_assets(assets=config["adhunter_assets"], fetch=False)
    sources = source_paths()
    package = ROOT / "src/stability_gfn"
    for path in [
        package / "idr/idiom_backbone.py",
        *sorted((package / "vendor/idiom").glob("*.py")),
    ]:
        sources[f"source/{path.relative_to(package)}"] = path
    return references, prompts, target, provenance, sources


def run(config_path, destination, device, check_only):
    config = read_json(project_path(config_path))
    references, prompts, target, provenance, sources = prepare(config)
    if check_only:
        print(
            "Verified frozen IDiom checkpoint, eight prompts, reward, scorers and final evaluator assets."
        )
        return
    output = project_path(destination).resolve()
    if output.exists() or any(
        output.is_relative_to(path.resolve())
        for path in (MARGIN, PROGEN, ROOT / "runs/idiom-baseline-v1")
    ):
        raise FileExistsError(
            "Use a new study directory outside the completed input runs"
        )
    reference = FrozenIDiom(load_frozen_idiom(config, device))
    try:
        with PaddleClient(
            batch_size=config["paddle_batch_size"],
            cpu_threads=config["paddle_cpu_threads"],
        ) as paddle:
            fit_and_generate(
                config,
                output,
                reference,
                paddle,
                predict_disorder,
                prompts,
                references,
                provenance=provenance,
                sources=sources,
                frozen_target=target,
            )
    except BaseException as error:
        if (
            output.is_dir()
            and not (output / "final_manifest.json").exists()
            and (output / "config.json").is_file()
            and not isinstance(error, FileExistsError)
        ):
            write_json(
                output / "status.json",
                {"status": "fit_interrupted", "error": repr(error)},
            )
        raise
    del reference
    if device == "cuda":
        torch.cuda.empty_cache()
    print(evaluate_run(output, output / "evaluation", device))
