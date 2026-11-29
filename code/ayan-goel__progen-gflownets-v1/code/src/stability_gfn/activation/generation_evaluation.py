"""Freeze activation-study inputs and summarize withheld scores without models.

PADDLE is the training/selection diagnostic; ADhunter scores are supplied only
after generation and selection are fixed. No activity-success threshold is
invented. Independent training repeats, not generated sequences, are the unit
of uncertainty for comparisons between training objectives.
"""

import hashlib
import json
import math
import os
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ..artifacts import file_hash

ARMS = ("gfn", "supervised", "prior", "selected")
RAW_ARMS = ARMS[:3]
ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
TAIL_LENGTH = 53
CLUSTER_IDENTITY = 0.8
NEAR_COPY_MAX_MISMATCHES = 5
SIMILARITY_QUERY_CHUNK = 32
SIMILARITY_REFERENCE_CHUNK = 1024


def _digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def _check_tail(tail):
    if not isinstance(tail, str) or len(tail) != TAIL_LENGTH or set(tail) - ALPHABET:
        raise ValueError("Expected a canonical 53-residue tail")


def _finite(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, float, np.number)):
        raise ValueError(f"{label} must be numeric")
    if not np.isfinite(value):
        raise ValueError(f"{label} must be finite")


def validate_generation_rows(rows):
    """Check raw identities/support before any withheld predictor is executed."""
    if not rows:
        raise ValueError("No generation rows supplied")
    seen = set()
    prompts = {}
    indices = {}
    for row in rows:
        if any("adhunter" in key.lower() for key in row):
            raise ValueError(
                "Generation inputs must not contain withheld ADhunter scores"
            )
        if not isinstance(row["id"], str) or not row["id"] or row["id"] in seen:
            raise ValueError("Generation row IDs must be nonempty and unique")
        seen.add(row["id"])
        if row["arm"] not in ARMS:
            raise ValueError("Unknown generation arm")
        if not isinstance(row["replicate"], str) or not row["replicate"]:
            raise ValueError("Replicate identities must be nonempty strings")
        if not isinstance(row["prompt_id"], str) or not row["prompt_id"]:
            raise ValueError("Prompt identities must be nonempty strings")
        index = row["prompt_index"]
        if not isinstance(index, int) or isinstance(index, bool) or index < 0:
            raise ValueError("Prompt index must be a nonnegative integer")
        _check_tail(row["tail"])
        sequence = row["sequence"]
        if (
            not isinstance(sequence, str)
            or len(sequence) != 69
            or set(sequence) - ALPHABET
            or not sequence.endswith(row["tail"])
        ):
            raise ValueError(
                "Expected a 16-residue prefix followed by the native 53-mer"
            )
        identity = (index, sequence[:16])
        if row["prompt_id"] in prompts and prompts[row["prompt_id"]] != identity:
            raise ValueError("Prompt identity, index or prefix changed across arms")
        if index in indices and indices[index] != row["prompt_id"]:
            raise ValueError("One prompt index maps to multiple identities")
        prompts[row["prompt_id"]] = identity
        indices[index] = row["prompt_id"]
        for label in (
            "paddle_score",
            "disorder_mean",
            "disorder_fraction",
            "log_factor",
        ):
            _finite(row[label], label)
        if any(
            not 0 <= row[key] <= 1 for key in ("disorder_mean", "disorder_fraction")
        ):
            raise ValueError("Predicted-disorder values must lie in [0, 1]")
        if not isinstance(row["disorder_pass"], bool):
            raise ValueError("disorder_pass must be boolean")
        if row["arm"] == "selected" and not row["disorder_pass"]:
            raise ValueError(
                "Selected outputs must satisfy the fixed disorder eligibility rule"
            )
    return sorted({row["replicate"] for row in rows}), sorted(prompts)


def freeze_generation_inputs(output, artifact_paths, *, metadata):
    """Exclusively write final_manifest.json after freezing every study input.

    Artifact labels include config, candidates, prompts, training_tails,
    evaluator_manifest, and checkpoint/... plus source/... entries. Source and
    model identities belong here before any final ADhunter result is available.
    Paths may reference shared immutable inputs outside the output directory.
    """
    required = {
        "config",
        "candidates",
        "prompts",
        "training_tails",
        "evaluator_manifest",
    }
    if not required.issubset(artifact_paths):
        raise ValueError(
            f"Missing required frozen artifacts: {sorted(required - set(artifact_paths))}"
        )
    for prefix in ("checkpoint/", "source/"):
        if not any(name.startswith(prefix) for name in artifact_paths):
            raise ValueError(f"Freeze requires at least one {prefix} artifact")
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    manifest_path = output / "final_manifest.json"
    if manifest_path.exists():
        raise FileExistsError(f"Final inputs already frozen: {manifest_path}")
    artifacts = {}
    for label, supplied in sorted(artifact_paths.items()):
        path = Path(supplied).resolve()
        if not path.is_file() or path == manifest_path:
            raise ValueError(f"Frozen artifact is not a regular input file: {path}")
        artifacts[label] = {
            "path": os.path.relpath(path, output),
            "sha256": file_hash(path),
            "bytes": path.stat().st_size,
        }
    candidates = Path(artifact_paths["candidates"])
    rows = [
        json.loads(line) for line in candidates.read_text().splitlines() if line.strip()
    ]
    validate_generation_rows(rows)
    manifest = {
        "schema_version": 1,
        "status": "frozen",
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


def verify_generation_freeze(manifest_path):
    """Verify every frozen input before loading the withheld evaluator."""
    manifest_path = Path(manifest_path).resolve()
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("schema_version") != 1 or manifest.get("status") != "frozen":
        raise ValueError("Expected a version-1 frozen final-evaluation manifest")
    payload = {
        key: value for key, value in manifest.items() if key != "manifest_sha256"
    }
    if _digest(payload) != manifest.get("manifest_sha256"):
        raise ValueError("Final manifest contents changed after freezing")
    for label, entry in manifest["artifacts"].items():
        path = (manifest_path.parent / entry["path"]).resolve()
        if not path.is_file() or path.stat().st_size != entry["bytes"]:
            raise ValueError(f"Frozen artifact missing or changed: {label}")
        if file_hash(path) != entry["sha256"]:
            raise ValueError(f"Frozen artifact hash changed: {label}")
    return manifest


def load_frozen_candidates(manifest_path):
    """Return checked raw candidates and their verified final manifest."""
    manifest_path = Path(manifest_path).resolve()
    manifest = verify_generation_freeze(manifest_path)
    path = manifest_path.parent / manifest["artifacts"]["candidates"]["path"]
    rows = [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
    validate_generation_rows(rows)
    return rows, manifest


def select_paddle_candidates(proposals, per_prompt):
    """Select eligible candidates by PADDLE alone and preserve all shortfalls.

    Eligible means the fixed disorder_pass flag is true. Ties use source IDs,
    never withheld scores or measured outcomes. Duplicates remain proposals and
    consume budget. Selected rows receive distinct IDs plus source_proposal_id.
    """
    if (
        not isinstance(per_prompt, int)
        or isinstance(per_prompt, bool)
        or per_prompt < 1
    ):
        raise ValueError("per_prompt must be a positive integer")
    groups = defaultdict(list)
    ids = set()
    for row in proposals:
        if any("adhunter" in key.lower() for key in row):
            raise ValueError("Selection must not access withheld ADhunter scores")
        if row["id"] in ids:
            raise ValueError("Proposal IDs must be unique")
        ids.add(row["id"])
        _check_tail(row["tail"])
        _finite(row["paddle_score"], "paddle_score")
        if not isinstance(row["disorder_pass"], bool):
            raise ValueError("disorder_pass must be boolean")
        groups[(row["replicate"], row["prompt_id"])].append(row)
    selected = []
    audit = []
    for (replicate, prompt), group in sorted(groups.items()):
        eligible = [row for row in group if row["disorder_pass"]]
        ranked = sorted(eligible, key=lambda row: (-row["paddle_score"], row["id"]))
        chosen = ranked[:per_prompt]
        for row in chosen:
            record = {
                **row,
                "id": f"selected:{row['id']}",
                "arm": "selected",
                "source_proposal_id": row["id"],
                "probability_semantics": "proposal_path_probability_not_selected_distribution",
            }
            if "log_policy" in record:
                record["source_proposal_log_policy"] = record.pop("log_policy")
            selected.append(record)
        audit.append(
            {
                "replicate": replicate,
                "prompt_id": prompt,
                "proposals": len(group),
                "eligible": len(eligible),
                "requested": per_prompt,
                "emitted": len(chosen),
                "shortfall": per_prompt - len(chosen),
                "selected_source_proposal_ids": [row["id"] for row in chosen],
            }
        )
    return selected, {
        "rule": "Top PADDLE score among fixed disorder passes; ties by source ID",
        "withheld_scores_used": False,
        "requested_per_prompt": per_prompt,
        "groups": audit,
        "proposals": len(proposals),
        "emitted": len(selected),
        "shortfall": sum(group["shortfall"] for group in audit),
    }


def _codes(tails):
    return np.frombuffer("".join(tails).encode("ascii"), dtype=np.uint8).reshape(
        -1, TAIL_LENGTH
    )


def nearest_reference_identity(tails, references):
    """Maximum aligned 53-mer identity, bounded in memory; not homology search.

    At most 32 x 1,024 x 53 booleans are compared at once (about 1.7 MB).
    Neither all query-reference pairs nor their per-position matches are stored.
    Exact copies are resolved first without scanning their reference neighbors.
    """
    references = sorted(set(references))
    for tail in references:
        _check_tail(tail)
    if not references:
        return {tail: None for tail in tails}
    unique = sorted(set(tails))
    for tail in unique:
        _check_tail(tail)
    reference_codes = _codes(references)
    reference_set = set(references)
    result = {tail: 1.0 for tail in unique if tail in reference_set}
    queries = [tail for tail in unique if tail not in reference_set]
    for start in range(0, len(queries), SIMILARITY_QUERY_CHUNK):
        batch = queries[start : start + SIMILARITY_QUERY_CHUNK]
        codes = _codes(batch)
        best = np.zeros(len(batch), dtype=int)
        for offset in range(0, len(references), SIMILARITY_REFERENCE_CHUNK):
            matches = (
                codes[:, None, :]
                == reference_codes[
                    None, offset : offset + SIMILARITY_REFERENCE_CHUNK, :
                ]
            ).sum(axis=2)
            best = np.maximum(best, matches.max(axis=1))
        result.update(zip(batch, (best / TAIL_LENGTH).tolist()))
    return result


def _cluster_sizes(tails):
    """Connected components at >=80% aligned identity, retaining multiplicity."""
    counts = Counter(tails)
    unique = sorted(counts)
    if not unique:
        return []
    codes = _codes(unique)
    parents = list(range(len(unique)))

    def root(index):
        while parents[index] != index:
            parents[index] = parents[parents[index]]
            index = parents[index]
        return index

    minimum_matches = math.ceil(CLUSTER_IDENTITY * TAIL_LENGTH)
    for index in range(len(unique) - 1):
        matches = (codes[index + 1 :] == codes[index]).sum(axis=1)
        for other in np.flatnonzero(matches >= minimum_matches) + index + 1:
            parents[root(int(other))] = root(index)
    sizes = Counter()
    for index, tail in enumerate(unique):
        sizes[root(index)] += counts[tail]
    return sorted(sizes.values(), reverse=True)


def _distribution(values):
    if not values:
        return {"mean": None, "std": None, "quantiles_0_10_25_50_75_90_100": None}
    values = np.asarray(values, dtype=float)
    return {
        "mean": float(values.mean()),
        "std": float(values.std()),
        "quantiles_0_10_25_50_75_90_100": np.quantile(
            values, [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1]
        ).tolist(),
    }


def _prompt_summary(
    rows,
    scores,
    training_tails,
    train_identity,
    reference_identity,
    requested,
    near_mismatches,
):
    tails = [row["tail"] for row in rows]
    count = len(rows)
    noncopy = [tail for tail in tails if tail not in training_tails]
    disordered_noncopy = {
        row["tail"]
        for row in rows
        if row["disorder_pass"] and row["tail"] not in training_tails
    }
    identities = [train_identity[tail] for tail in tails]
    natural = [
        reference_identity[tail]
        for tail in tails
        if reference_identity[tail] is not None
    ]
    clusters = _cluster_sizes(tails)
    pairwise = None
    if count > 1:
        codes = _codes(tails)
        squared_counts = sum(
            np.square(np.unique(codes[:, position], return_counts=True)[1]).sum()
            for position in range(TAIL_LENGTH)
        )
        pairwise = float(
            (TAIL_LENGTH * count**2 - squared_counts)
            / (TAIL_LENGTH * count * (count - 1))
        )
    return {
        "requested": requested,
        "emitted": count,
        "shortfall": requested - count,
        "emitted_fraction": count / requested,
        "adhunter": _distribution([scores[row["id"]] for row in rows]),
        "paddle_optimized_diagnostic": _distribution(
            [row["paddle_score"] for row in rows]
        ),
        "disorder_pass_fraction_of_requested": sum(row["disorder_pass"] for row in rows)
        / requested,
        "disorder_pass_fraction_of_emitted": sum(row["disorder_pass"] for row in rows)
        / count
        if count
        else None,
        "mean_predicted_disorder": float(
            np.mean([row["disorder_mean"] for row in rows])
        )
        if count
        else None,
        "unique_tail_count": len(set(tails)),
        "distinct_noncopy_tail_count": len(set(noncopy)),
        "distinct_disorder_noncopy_tail_count": len(disordered_noncopy),
        "distinct_noncopy_fraction_of_requested": len(set(noncopy)) / requested,
        "distinct_disorder_noncopy_fraction_of_requested": len(disordered_noncopy)
        / requested,
        "exact_training_copy_fraction_of_emitted": (count - len(noncopy)) / count
        if count
        else None,
        "near_training_copy_fraction_of_emitted": sum(
            value * TAIL_LENGTH >= TAIL_LENGTH - near_mismatches - 1e-9
            for value in identities
        )
        / count
        if count
        else None,
        "mean_nearest_training_identity": float(np.mean(identities)) if count else None,
        "mean_nearest_reference_identity": float(np.mean(natural)) if natural else None,
        "nearest_training_identity_distribution": _distribution(identities),
        "nearest_reference_identity_distribution": _distribution(natural),
        "exact_reference_copy_fraction_of_emitted": sum(value == 1 for value in natural)
        / count
        if natural
        else None,
        "mean_pairwise_hamming_fraction": pairwise,
        "cluster_count": len(clusters),
        "cluster_fraction_of_requested": len(clusters) / requested,
        "largest_cluster_raw_count": max(clusters, default=0),
    }


def _repeat_statistics(values):
    valid = [value for value in values if value is not None]
    return {
        "values": values,
        "available_replicates": len(valid),
        "mean": float(np.mean(valid)) if len(valid) == len(values) and valid else None,
        "sample_std": float(np.std(valid, ddof=1))
        if len(valid) == len(values) and len(valid) > 1
        else None,
        "range": [min(valid), max(valid)]
        if len(valid) == len(values) and valid
        else None,
    }


def evaluate_generation(
    rows,
    adhunter_scores,
    training_tails,
    *,
    expected_per_prompt,
    expected_replicates=3,
    reference_tails=(),
    near_copy_max_mismatches=NEAR_COPY_MAX_MISMATCHES,
):
    """Summarize all arms with equal prompt weight and paired training repeats.

    Scores are an ID-to-float mapping. Selected-arm shortfalls never acquire
    fabricated scores: their score means are conditional, while yield/diversity
    denominators retain requested output slots. Missing entire prompt selections
    make the equal-prompt primary mean undefined, rather than dropping prompts.
    """
    replicates, prompts = validate_generation_rows(rows)
    if len(replicates) != expected_replicates:
        raise ValueError("Retain every prespecified independent training replicate")
    if (
        not isinstance(expected_per_prompt, int)
        or isinstance(expected_per_prompt, bool)
        or expected_per_prompt < 1
    ):
        raise ValueError("expected_per_prompt must be a positive integer")
    if (
        not isinstance(near_copy_max_mismatches, int)
        or not 0 <= near_copy_max_mismatches < TAIL_LENGTH
    ):
        raise ValueError("Invalid aligned near-copy mismatch threshold")
    if set(adhunter_scores) != {row["id"] for row in rows}:
        raise ValueError("Withheld score identities must match every frozen candidate")
    for value in adhunter_scores.values():
        _finite(value, "ADhunter score")
    training_tails = set(training_tails)
    reference_tails = set(reference_tails)
    if not training_tails:
        raise ValueError("A declared common training-tail reference is required")
    tails = [row["tail"] for row in rows]
    train_identity = nearest_reference_identity(tails, training_tails)
    reference_identity = nearest_reference_identity(tails, reference_tails)
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row["replicate"], row["arm"], row["prompt_id"])].append(row)
    results = {}
    for replicate in replicates:
        results[replicate] = {}
        for arm in ARMS:
            per_prompt = {}
            for prompt in prompts:
                selected = grouped[(replicate, arm, prompt)]
                if arm in RAW_ARMS and len(selected) != expected_per_prompt:
                    raise ValueError(
                        "Raw arms must retain the same requested sample budget for every prompt"
                    )
                if len(selected) > expected_per_prompt:
                    raise ValueError("Selected arm exceeds the declared output budget")
                per_prompt[prompt] = _prompt_summary(
                    selected,
                    adhunter_scores,
                    training_tails,
                    train_identity,
                    reference_identity,
                    expected_per_prompt,
                    near_copy_max_mismatches,
                )
            points = list(per_prompt.values())
            means = [point["adhunter"]["mean"] for point in points]
            available = [value for value in means if value is not None]
            summary = {
                "mean_adhunter_score": float(np.mean(means))
                if len(available) == len(means)
                else None,
                "conditional_mean_adhunter_score_available_prompts": float(
                    np.mean(available)
                )
                if available
                else None,
                "prompts_with_outputs": len(available),
                "requested": expected_per_prompt * len(prompts),
                "emitted": sum(point["emitted"] for point in points),
                "shortfall": sum(point["shortfall"] for point in points),
            }
            for key in (
                "emitted_fraction",
                "disorder_pass_fraction_of_requested",
                "distinct_noncopy_fraction_of_requested",
                "distinct_disorder_noncopy_fraction_of_requested",
                "cluster_fraction_of_requested",
            ):
                summary[key] = float(np.mean([point[key] for point in points]))
            for key in (
                "unique_tail_count",
                "distinct_noncopy_tail_count",
                "distinct_disorder_noncopy_tail_count",
            ):
                summary[key + "_summed_within_prompt"] = sum(
                    point[key] for point in points
                )
            arm_rows = [
                row
                for row in rows
                if row["replicate"] == replicate and row["arm"] == arm
            ]
            results[replicate][arm] = {
                "equal_prompt": summary,
                "per_prompt": per_prompt,
                "emitted_row_distributions": {
                    "adhunter": _distribution(
                        [adhunter_scores[row["id"]] for row in arm_rows]
                    ),
                    "paddle_optimized_diagnostic": _distribution(
                        [row["paddle_score"] for row in arm_rows]
                    ),
                },
            }
    compared_metrics = (
        "mean_adhunter_score",
        "disorder_pass_fraction_of_requested",
        "distinct_noncopy_fraction_of_requested",
        "distinct_disorder_noncopy_fraction_of_requested",
        "emitted_fraction",
        "cluster_fraction_of_requested",
    )
    paired = {}
    for comparator in ARMS[1:]:
        differences = {}
        for metric in compared_metrics:
            values = []
            for replicate in replicates:
                left = results[replicate]["gfn"]["equal_prompt"][metric]
                right = results[replicate][comparator]["equal_prompt"][metric]
                values.append(
                    left - right if left is not None and right is not None else None
                )
            differences[metric] = _repeat_statistics(values)
        paired[f"gfn_minus_{comparator}"] = differences
    return {
        "replicate_order": replicates,
        "prompt_order": prompts,
        "replicates": results,
        "paired_differences": paired,
        "activity_success_cutoff": None,
        "primary_endpoint": "Equal-prompt mean quantitative ADhunter score across raw outputs; selected scores condition on emitted eligible candidates",
        "score_interpretation": "ADhunter retains its own quantitative model scale; no probability or activity-success interpretation and no averaging with PADDLE",
        "comparison_interpretation": "Positive GFN-minus-comparator differences favor GFN on each reported endpoint; selection score differences remain conditional on emitted eligible outputs and must be read with shortfalls, diversity and cost",
        "uncertainty_unit": "Paired independent training replicates; range and sample standard deviation, no generated-sequence confidence interval",
        "automatic_winner_selection": False,
        "requested_per_prompt": expected_per_prompt,
        "reference_contract": {
            "common_training_unique_tails": len(training_tails),
            "natural_reference_unique_tails": len(set(reference_tails)),
            "near_copy_max_aligned_mismatches": near_copy_max_mismatches,
            "cluster_identity": CLUSTER_IDENTITY,
            "cluster_definition": "Within-prompt connected components at aligned 53-mer identity >=0.8; transitive, not evolutionary families",
            "similarity_query_chunk": SIMILARITY_QUERY_CHUNK,
            "similarity_reference_chunk": SIMILARITY_REFERENCE_CHUNK,
        },
        "limits": [
            "Scores are predicted strength, not measured biological function or calibrated success probabilities.",
            "PADDLE and disorder are optimized diagnostics, not independent confirmation.",
            "Selected-arm score means condition on eligible emitted proposals; requested-slot shortfalls remain explicit.",
            "Three training replicates are reported by paired effects/range/std without treating sequences as independent training repeats.",
            "Noncopy and aligned identity refer only to declared references, not unknown ProGen pretraining or global novelty.",
        ],
    }
