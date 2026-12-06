"""Select from the saved calibration grid, then independently assess the frozen target."""

import copy
from pathlib import Path

from ..artifacts import file_hash, new_run, write_json
from ..idr.scoring import predict_disorder
from .assets import ROOT, project_path
from .constrained_reward import ConstrainedRewardConfig
from .generation_experiment import TrainingScorers
from .idiom_baseline import PROGEN, collect, load_frozen_idiom, preflight, read_json
from .paddle_client import PaddleClient
from .uncertainty_calibration import validate_target

BASELINE = ROOT / "runs/idiom-baseline-v1"
BASELINE_MANIFEST = "414998ca70c336d6aa19ef39ddf6b703c46de6b2e915a9cbc84c50d767c05f11"
SELECTION_KL = 0.80
VALIDATION_SEED = 6120311


def select_with_margin(original):
    """Use the original passing grid points and record the extra selection criterion."""
    target = copy.deepcopy(original)
    if target["design"]["reward_settings"]["max_kl"] != 1.0:
        raise ValueError("Expected the original one-nat validation budget")
    target.update(selection_max_kl=SELECTION_KL, reasons=[], screen_passed=True)
    for record in target["per_prompt"].values():
        eligible = []
        for point in record["candidates"]:
            if point["screen_passed"] and point["metrics"]["kl"] > SELECTION_KL:
                point["screen_passed"] = False
                point["reasons"].append("calibration_kl_above_selection_limit")
            if point["screen_passed"]:
                eligible.append(point)
        record["selected"] = max(eligible, key=lambda p: p["beta"], default=None)
        record["screen_passed"] = bool(eligible)
        if not eligible:
            target["screen_passed"] = False
            target["reasons"].append(
                f"No qualifying calibration candidate for {record['prompt_id']}"
            )
    return target


def run_margin(destination, device, check_only=False):
    if file_hash(BASELINE / "manifest.json") != BASELINE_MANIFEST:
        raise ValueError("Unexpected parent run manifest")
    hashes = read_json(BASELINE / "manifest.json")
    for name in ("config.json", "target.json"):
        if file_hash(BASELINE / name) != hashes[name]:
            raise ValueError(f"Unexpected frozen parent input {name}")
    config = read_json(BASELINE / "config.json")
    if VALIDATION_SEED in config["seeds"].values():
        raise ValueError("Fresh validation requires a new random stream")
    config["study"] = "idiom-kl-margin-v1"
    config["seeds"]["validation"] = VALIDATION_SEED
    config.update(
        selection_max_kl=SELECTION_KL, parent_manifest_sha256=BASELINE_MANIFEST
    )
    provenance = preflight(config)
    provenance["source_sha256"][str(Path(__file__).relative_to(ROOT))] = file_hash(
        Path(__file__)
    )
    target = select_with_margin(read_json(BASELINE / "target.json"))
    records = target["per_prompt"].values()
    print(
        "Prompts meeting the calibration screen:",
        sum(r["screen_passed"] for r in records),
        "/",
        len(records),
    )
    if check_only:
        if not target["screen_passed"]:
            raise ValueError(target["reasons"])
        return
    destination = project_path(destination).resolve()
    if destination.is_relative_to(BASELINE.resolve()) or destination.is_relative_to(
        PROGEN.resolve()
    ):
        raise ValueError("Use a new directory outside the parent runs")
    output = new_run(destination, config)
    try:
        write_json(output / "provenance.json", provenance)
        write_json(output / "target.json", target)
        digest = file_hash(output / "target.json")
        write_json(
            output / "target_freeze.json",
            {"sha256": digest, "parent_target_sha256": hashes["target.json"]},
        )
        status = "calibration_failed"
        if target["screen_passed"]:
            write_json(
                output / "status.json", {"status": "collecting_fresh_validation"}
            )
            model = load_frozen_idiom(config, device)
            prompts = read_json(PROGEN / "original/prompts.json")
            with PaddleClient() as paddle:
                settings = ConstrainedRewardConfig(
                    **target["design"]["reward_settings"]
                )
                scorers = TrainingScorers(paddle, predict_disorder, settings)
                rows = collect(
                    output,
                    config,
                    "validation",
                    model,
                    prompts,
                    scorers,
                    config["validation_per_prompt"],
                    device,
                )
                write_json(output / "costs.json", dict(scorers.costs))
            if file_hash(output / "target.json") != digest:
                raise ValueError("Frozen target changed during sampling")
            frozen = read_json(output / "target.json")
            report = validate_target(
                rows, frozen, frozen["design"]["calibration_settings"]
            )
            write_json(output / "validation.json", report)
            status = "validation_" + report["status"]
        write_json(
            output / "manifest.json",
            {p.name: file_hash(p) for p in output.iterdir() if p.name != "status.json"},
        )
        write_json(
            output / "status.json",
            {"status": status, "target_sha256": digest, "policy_updates": 0},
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
