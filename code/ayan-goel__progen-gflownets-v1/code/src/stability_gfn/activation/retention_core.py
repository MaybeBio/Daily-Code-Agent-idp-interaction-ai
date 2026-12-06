"""Frozen activation target and bounded replay memory for the retention study.

This module reads saved arrays and metadata only. It neither recalibrates the
target nor imports a model/scorer runtime. The old calibration format remains
unchanged; this explicit adapter is the only new interpretation of that format.
"""

import copy
import json
import math
from collections import Counter
from numbers import Real
from pathlib import Path

import numpy as np

from ..artifacts import file_hash
from .assets import project_path
from .calibration_diagnostic import _expected_ids, validate_prior_rows
from .constrained_reward import ConstrainedRewardConfig
from .reward import ALPHABET
from .uncertainty_calibration import METHOD, validate_settings

FORMULATION = "validated_activation_retention_v1"
INPUT_NAMES = (
    "config.json",
    "status.json",
    "provenance.json",
    "design.json",
    "design_freeze.json",
    "target.json",
    "target_freeze.json",
    "validation_report.json",
    "original/config.json",
    "original/development_bank.jsonl",
    "original/prompts.json",
    "original/provenance.json",
)


def _finite(value, label):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{label} must be numeric")
    if not math.isfinite(value):
        raise ValueError(f"{label} must be finite")
    return float(value)


def _reject_outcomes(value):
    """Outcome fields are forbidden even when nested under auxiliary metadata."""
    if isinstance(value, dict):
        for key, item in value.items():
            name = str(key).lower()
            if any(word in name for word in ("adhunter", "withheld", "evaluator")):
                raise ValueError(
                    "Withheld evaluator outcomes cannot enter reward/replay rows"
                )
            _reject_outcomes(item)
    elif isinstance(value, (list, tuple)):
        for item in value:
            _reject_outcomes(item)


def _validate_target(target):
    """Check the saved selected coefficients without fitting or tuning anything."""
    if (
        target.get("method") != METHOD
        or target.get("screen_passed") is not True
        or target.get("reasons") != []
    ):
        raise ValueError("A successful uncertainty-bounded frozen target is required")
    design = target["design"]
    if design.get("method") != METHOD:
        raise ValueError("Target and frozen design methods disagree")
    settings = ConstrainedRewardConfig(**design["reward_settings"])
    if (
        settings.tail_length,
        settings.disorder_cutoff,
        settings.minimum_disordered_fraction,
    ) != (53, 0.5, 0.8):
        raise ValueError("The native 53-mer disorder requirement must remain fixed")
    validate_settings(design["calibration_settings"])
    _finite(design["center"], "center")
    if _finite(design["scale"], "scale") <= 0:
        raise ValueError("The frozen utility scale must be positive")
    panel = design["per_prompt"]
    if not panel or set(panel) != {str(index) for index in range(len(panel))}:
        raise ValueError("Frozen prompt indices must be consecutive from zero")
    if set(target["per_prompt"]) != set(panel):
        raise ValueError("Target and design prompt panels disagree")
    identities = set()
    for index, bounds in panel.items():
        identity = bounds.get("prompt_id")
        if not isinstance(identity, str) or not identity or identity in identities:
            raise ValueError("Frozen prompts require distinct identities")
        identities.add(identity)
        lower = _finite(bounds["clip_lower"], "clip_lower")
        upper = _finite(bounds["clip_upper"], "clip_upper")
        if lower > upper:
            raise ValueError("Frozen clip bounds must be ordered")
        record = target["per_prompt"][index]
        selected = record.get("selected")
        if (
            record.get("prompt_id") != identity
            or record.get("screen_passed") is not True
            or not isinstance(selected, dict)
            or selected.get("screen_passed") is not True
            or selected.get("reasons") != []
        ):
            raise ValueError("Each prompt needs its successful frozen selection")
        beta = _finite(selected["beta"], "beta")
        penalty = _finite(selected["penalty"], "penalty")
        if (
            not 0 <= beta <= settings.beta_ceiling
            or beta not in design["calibration_settings"]["beta_grid"]
            or penalty < 0
        ):
            raise ValueError("Invalid frozen activation/failure coefficient")
    return settings


def _validate_sequence_row(row, prompt_count, prompts=None, training=False):
    _reject_outcomes(row)
    identity = row.get("id")
    index = row.get("prompt_index")
    if not isinstance(identity, str) or not identity:
        raise ValueError("Each row needs a nonempty draw identity")
    if type(index) is not int or not 0 <= index < prompt_count:
        raise ValueError("Invalid prompt index")
    if not isinstance(row.get("prompt_id"), str) or not row["prompt_id"]:
        raise ValueError("Each row needs a prompt identity")
    prefix, tail = row.get("prefix"), row.get("tail")
    if (
        not isinstance(prefix, str)
        or len(prefix) != 16
        or set(prefix) - set(ALPHABET)
        or not isinstance(tail, str)
        or len(tail) != 53
        or set(tail) - set(ALPHABET)
        or row.get("sequence") != prefix + tail
    ):
        raise ValueError("Require a canonical 16-residue prefix and native 53-mer tail")
    if prompts is not None and (
        row["prompt_id"] != prompts[index]["id"]
        or prefix != prompts[index]["sequence"][:16]
    ):
        raise ValueError("Row identity/prefix disagrees with the fixed prompt")
    for label in ("log_prior", "log_policy"):
        if _finite(row.get(label), label) > 1e-10:
            raise ValueError("Path log probabilities cannot be positive")
    if training and row.get("split") != "train":
        raise ValueError("Only training draws may enter retention")
    if row.get("split") in ("calibration", "validation", "holdout", "test"):
        raise ValueError("Calibration/validation/holdout draws cannot enter training")
    if training and any(
        row.get(key) in ("calibration", "validation", "holdout", "test", "final")
        for key in ("phase", "stage")
    ):
        raise ValueError("Reserved phase draws cannot enter retention")


def attach_target(rows, paddle_scores, disorder_scores, target, *, prompts=None):
    """Apply the frozen prompt target, returning independent scored row copies.

    The prompt-dependent constant used to stabilize calibration weights is not
    needed here: beta * standardized clipped PADDLE - penalty * failure has
    exactly the same normalized target. Nothing is estimated from these rows.
    """
    settings = _validate_target(target)
    rows = list(rows)
    scores = np.asarray(paddle_scores, dtype=float)
    disorder = np.asarray(disorder_scores, dtype=float)
    if (
        scores.shape != (len(rows),)
        or disorder.shape != (len(rows), settings.tail_length)
        or not np.isfinite(scores).all()
        or not np.isfinite(disorder).all()
        or np.any((disorder < 0) | (disorder > 1))
    ):
        raise ValueError(
            "Require aligned finite PADDLE and native residue disorder scores"
        )
    design = target["design"]
    prompt_count = len(design["per_prompt"])
    if prompts is not None and len(prompts) != prompt_count:
        raise ValueError("Prompt panel differs from frozen target")
    identities = set()
    prefixes = {}
    result = []
    for row, score, residues in zip(rows, scores, disorder):
        _validate_sequence_row(row, prompt_count, prompts)
        if row["id"] in identities:
            raise ValueError("Each scored draw must have a distinct identity")
        identities.add(row["id"])
        index = str(row["prompt_index"])
        bounds = design["per_prompt"][index]
        if row["prompt_id"] != bounds["prompt_id"]:
            raise ValueError("Row prompt ID/index disagrees with the frozen target")
        if index in prefixes and row["prefix"] != prefixes[index]:
            raise ValueError("Rows for one prompt must share their prefix")
        prefixes[index] = row["prefix"]
        selected = target["per_prompt"][index]["selected"]
        utility = (
            np.clip(score, bounds["clip_lower"], bounds["clip_upper"])
            - design["center"]
        ) / design["scale"]
        fraction = float((residues > settings.disorder_cutoff).mean())
        eligible = fraction >= settings.minimum_disordered_fraction
        log_factor = selected["beta"] * utility - selected["penalty"] * (not eligible)
        _finite(log_factor, "log_factor")
        scored = copy.deepcopy(row)
        scored.update(
            paddle_score=float(score),
            disorder_scores=residues.tolist(),
            disorder_mean=float(residues.mean()),
            disorder_fraction=fraction,
            disorder_pass=bool(eligible),
            activation_utility=float(utility),
            violations=float(not eligible),
            log_factor=float(log_factor),
        )
        result.append(scored)
    return result


def load_retention_inputs(config):
    """Verify the pinned completed study and load only the original training bank.

    Calibration and validation files are byte-hashed to verify the manifest;
    their sequence arrays are never parsed, returned, or used for training.
    """
    if config.get("reward_formulation") != FORMULATION:
        raise ValueError(
            "This loader supports only the validated retention formulation"
        )
    run = project_path(config["calibration_run"]).resolve()
    manifest_path = run / "study_manifest.json"
    digest = config.get("calibration_manifest_sha256")
    if not isinstance(digest, str) or file_hash(manifest_path) != digest:
        raise ValueError(
            "Calibration study manifest does not match the configured SHA256"
        )
    manifest = json.loads(manifest_path.read_text())
    hashes = manifest.get("sha256", {})
    if manifest.get("status") != "validation_passed" or not set(INPUT_NAMES) <= set(
        hashes
    ):
        raise ValueError("Need a complete, successful frozen calibration study")
    for name, expected in hashes.items():
        path = (run / name).resolve()
        if Path(name).is_absolute() or not path.is_relative_to(run):
            raise ValueError("Study manifest paths must remain within the pinned run")
        if file_hash(path) != expected:
            raise ValueError(f"Frozen calibration artifact changed: {name}")
    loaded = {
        name: json.loads((run / name).read_text())
        for name in INPUT_NAMES
        if not name.endswith(".jsonl")
    }
    status = loaded["status.json"]
    validation = loaded["validation_report.json"]
    if (
        status.get("status") != "validation_passed"
        or status.get("adhunter_executed") is not False
        or status.get("policy_updates") != 0
        or validation.get("status") != "passed"
        or validation.get("screen_passed") is not True
        or validation.get("reasons") != []
    ):
        raise ValueError(
            "Independent validation must have passed without evaluator feedback"
        )
    for freeze_name in ("design_freeze.json", "target_freeze.json"):
        frozen = loaded[freeze_name].get("sha256", {})
        if not frozen or any(
            hashes.get(name) != value for name, value in frozen.items()
        ):
            raise ValueError(f"Study manifest disagrees with {freeze_name}")
    if "target.json" not in loaded["target_freeze.json"]["sha256"]:
        raise ValueError("The target must have been frozen before validation")
    target = loaded["target.json"]
    settings = _validate_target(target)
    if loaded["design.json"] != target["design"]:
        raise ValueError("Target disagrees with its frozen design")
    prompts = loaded["original/prompts.json"]
    original = loaded["original/config.json"]
    if len(prompts) != 8 or len(target["per_prompt"]) != 8:
        raise ValueError("The validated study requires its original eight prompts")
    if original.get("reward_formulation") != "constrained_activation_v1":
        raise ValueError("Expected the original constrained-activation training bank")
    if (
        config["reward"] != original["reward"]
        or config["reward"] != target["design"]["reward_settings"]
    ):
        raise ValueError("The frozen reward settings cannot change")
    for name in (
        "prefix_length",
        "length",
        "precision",
        "temperature",
        "data",
        "manifest_sha256",
        "bank_samples_per_prompt",
    ):
        if config[name] != original[name]:
            raise ValueError(f"Original support/data configuration changed: {name}")
    if (
        project_path(config["checkpoint"]).resolve()
        != project_path(original["checkpoint"]).resolve()
    ):
        raise ValueError("Original ProGen checkpoint path changed")
    if (
        config["prefix_length"],
        config["length"],
        config["precision"],
        config["temperature"],
    ) != (16, 69, "float32", 1.0):
        raise ValueError(
            "The validated target requires its original generation support"
        )
    if set(validation.get("per_prompt", {})) != set(target["per_prompt"]):
        raise ValueError("Validation and target prompt panels disagree")
    for index, prompt in enumerate(prompts):
        record = target["per_prompt"][str(index)]
        check = validation["per_prompt"][str(index)]
        if (
            record["prompt_id"] != prompt["id"]
            or check.get("prompt_id") != prompt["id"]
            or check.get("status") != "passed"
            or check.get("beta") != record["selected"]["beta"]
            or check.get("penalty") != record["selected"]["penalty"]
        ):
            raise ValueError(
                "The selected prompt target differs from independent validation"
            )
    bank_path = run / "original/development_bank.jsonl"
    bank = [
        json.loads(line) for line in bank_path.read_text().splitlines() if line.strip()
    ]
    validate_prior_rows(
        bank, prompts, settings, _expected_ids(original, 8, "train"), "train"
    )
    for row in bank:
        _validate_sequence_row(row, len(prompts), prompts, training=True)
    bank = attach_target(
        bank,
        [row["paddle_score"] for row in bank],
        [row["disorder_scores"] for row in bank],
        target,
        prompts=prompts,
    )
    input_paths = {name: run / name for name in INPUT_NAMES}
    input_paths["study_manifest.json"] = manifest_path
    return {
        "target": target,
        "bank": bank,
        "prompts": prompts,
        "original_config": original,
        "original_provenance": loaded["original/provenance.json"],
        "calibration_provenance": loaded["provenance.json"],
        "calibration_config": loaded["config.json"],
        "input_paths": input_paths,
        "input_hashes": {
            **{name: hashes[name] for name in INPUT_NAMES},
            "study_manifest.json": digest,
        },
    }


def validate_current_provenance(inputs, current_provenance):
    """Require the same prior, tokenizer, reward scorers and numerical runtimes."""
    original = inputs["original_provenance"]
    calibration = inputs["calibration_provenance"]
    for name in ("checkpoint", "tokenizer_sha256", "metapredict_files", "paddle"):
        if current_provenance.get(name) != original.get(name) or calibration.get(
            name
        ) != original.get(name):
            raise ValueError(
                f"Current/calibration/original asset identities disagree: {name}"
            )
    for name in ("numpy", "torch", "transformers", "tokenizers", "metapredict"):
        expected = original["versions"][name]
        if (
            current_provenance["versions"].get(name) != expected
            or calibration["versions"].get(name) != expected
        ):
            raise ValueError(f"Original numerical runtime changed: {name}")


class RetentionArchive:
    """Per-prompt, quality-filtered, deterministically diverse training memory.

    Greedy representatives are ranked by the unchanged target factor. Hamming
    distance is an engineering replay rule, not a biological family definition.
    Only the current memory and this refresh's draws compete; evicted examples
    do not silently reappear from a historical pool. Call update AFTER replay
    draws so a newly scored trajectory cannot immediately fill a replay slot.
    """

    def __init__(self, bank, prompt_count, capacity=256, min_mismatches=6):
        for value, label in (
            (prompt_count, "prompt_count"),
            (capacity, "capacity"),
            (min_mismatches, "min_mismatches"),
        ):
            if type(value) is not int or value < 1:
                raise ValueError(f"{label} must be a positive integer")
        if min_mismatches > 53:
            raise ValueError("Hamming separation cannot exceed the native tail length")
        self.prompt_count = prompt_count
        self.capacity = capacity
        self.min_mismatches = min_mismatches
        self._rows = {index: [] for index in range(prompt_count)}
        bank = list(bank)
        self._prompts = [None] * prompt_count
        for row in bank:
            _validate_sequence_row(row, prompt_count, training=True)
            index = row["prompt_index"]
            prompt = {"id": row["prompt_id"], "sequence": row["prefix"]}
            if self._prompts[index] is not None and self._prompts[index] != prompt:
                raise ValueError(
                    "Training bank has inconsistent fixed prompt identities"
                )
            self._prompts[index] = prompt
        if any(prompt is None for prompt in self._prompts):
            raise ValueError("Every prompt requires an original training-bank row")
        self.initial_audit = self.update(bank)

    def _validate_row(self, row):
        _validate_sequence_row(row, self.prompt_count, self._prompts, training=True)
        _finite(row.get("log_factor"), "log_factor")
        _finite(row.get("paddle_score"), "paddle_score")
        residues = np.asarray(row.get("disorder_scores"), dtype=float)
        if (
            residues.shape != (53,)
            or not np.isfinite(residues).all()
            or np.any((residues < 0) | (residues > 1))
        ):
            raise ValueError("Retention requires native finite disorder predictions")
        fraction = float((residues > 0.5).mean())
        if (
            type(row.get("disorder_pass")) is not bool
            or row["disorder_pass"] != (fraction >= 0.8)
            or not math.isclose(
                _finite(row.get("disorder_fraction"), "disorder_fraction"),
                fraction,
                abs_tol=1e-12,
            )
        ):
            raise ValueError("Retention eligibility disagrees with residue predictions")

    def update(self, fresh):
        """Merge this refresh, returning admitted/removed IDs and rejection counts."""
        fresh = list(fresh)
        for row in fresh:
            self._validate_row(row)
        if len({row["id"] for row in fresh}) != len(fresh):
            raise ValueError("Fresh training draws require distinct identities")
        before = {row["id"] for row in self.rows()}
        per_prompt = {}
        for index in range(self.prompt_count):
            incoming = [row for row in fresh if row["prompt_index"] == index]
            candidates = self._rows[index] + incoming
            by_id = {}
            for row in candidates:
                if row["id"] in by_id and row != by_id[row["id"]]:
                    raise ValueError(
                        "One draw identity cannot describe different training rows"
                    )
                by_id[row["id"]] = row
            candidates = sorted(
                by_id.values(),
                key=lambda row: (-row["log_factor"], row["tail"], row["id"]),
            )
            encoded = np.asarray(
                [list(row["tail"].encode("ascii")) for row in candidates],
                dtype=np.uint8,
            )
            retained = []
            retained_positions = []
            tails = set()
            rejected = Counter()
            for position, row in enumerate(candidates):
                if not row["disorder_pass"]:
                    rejected["ineligible"] += 1
                elif row["tail"] in tails:
                    rejected["duplicate_tail"] += 1
                elif retained_positions and np.any(
                    (encoded[retained_positions] != encoded[position]).sum(axis=1)
                    < self.min_mismatches
                ):
                    rejected["near_representative"] += 1
                elif len(retained) >= self.capacity:
                    rejected["capacity"] += 1
                else:
                    retained.append(copy.deepcopy(row))
                    retained_positions.append(position)
                    tails.add(row["tail"])
            self._rows[index] = retained
            per_prompt[str(index)] = {
                "fresh_draws": len(incoming),
                "candidate_draws": len(candidates),
                "retained": len(retained),
                "rejected": dict(rejected),
            }
        after = {row["id"] for row in self.rows()}
        return {
            "admitted_ids": sorted(after - before),
            "removed_ids": sorted(before - after),
            "retained_count": len(after),
            "per_prompt": per_prompt,
        }

    def draw(self, prompt_index, rng):
        """Uniformly replay a representative, or return None for prior-bank fallback."""
        if type(prompt_index) is not int or not 0 <= prompt_index < self.prompt_count:
            raise ValueError("Invalid replay prompt index")
        rows = self._rows[prompt_index]
        return copy.deepcopy(rows[int(rng.integers(len(rows)))]) if rows else None

    def rows(self):
        """Return independent copies in prompt/rank order for the audit artifact."""
        return [
            copy.deepcopy(row)
            for index in range(self.prompt_count)
            for row in self._rows[index]
        ]
