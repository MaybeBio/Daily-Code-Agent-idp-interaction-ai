from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

from .analyze_oof import load_predictions
from .common import atomic_json_dump


TASK_METRICS = {
    "ss": "micro_auc",
    "rsa": "pearson_r",
    "disorder": "auc",
    "domain": "auc",
}
TASK_SEED_OFFSETS = {"ss": 0, "rsa": 0, "disorder": 0, "domain": 0}


class PairingError(ValueError):
    def __init__(self, task: str, audit: dict[str, Any]):
        super().__init__(f"pairing audit failed for {task}")
        self.audit = audit


def pooled_metric(payloads: list[dict[str, Any]], task: str) -> float:
    """Calculate the final pooled residue-level metric for a set of proteins."""
    import numpy as np
    import torch
    from sklearn.metrics import roc_auc_score
    from sklearn.preprocessing import label_binarize

    labels = torch.cat([payload["label"] for payload in payloads]).numpy()
    logits = torch.cat([payload["logits"] for payload in payloads]).float()
    if task == "rsa":
        return float(np.corrcoef(labels, logits[:, 0].numpy())[0, 1])

    probability = torch.softmax(logits, dim=1).numpy()
    if task == "ss":
        binary_labels = label_binarize(labels, classes=list(range(8)))
        return float(roc_auc_score(binary_labels, probability, average="micro"))
    return float(roc_auc_score(labels, probability[:, 1]))


def significance_label(p_value: float) -> str:
    if p_value < 0.0001:
        return "****"
    if p_value < 0.001:
        return "***"
    if p_value < 0.01:
        return "**"
    return "ns"


def anderson_darling_normality(values: list[float], alpha: float) -> dict[str, Any]:
    """Anderson-Darling normality test with the Stephens p-value approximation."""
    import math

    import numpy as np
    from scipy import stats

    array = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(array)):
        raise ValueError("paired differences contain non-finite values")
    if np.ptp(array) == 0:
        # A point mass is not normally distributed; downstream code handles the
        # all-zero case explicitly and otherwise uses the rank-based test.
        return {"statistic": None, "p": 0.0, "passed": False}

    statistic = float(stats.anderson(array, dist="norm").statistic)
    n = len(array)
    adjusted = statistic * (1.0 + 0.75 / n + 2.25 / n**2)
    if adjusted < 0.2:
        p_value = 1.0 - math.exp(-13.436 + 101.14 * adjusted - 223.73 * adjusted**2)
    elif adjusted < 0.34:
        p_value = 1.0 - math.exp(-8.318 + 42.796 * adjusted - 59.938 * adjusted**2)
    elif adjusted < 0.6:
        p_value = math.exp(0.9177 - 4.279 * adjusted - 1.38 * adjusted**2)
    elif adjusted <= 13:
        p_value = math.exp(1.2937 - 5.709 * adjusted + 0.0186 * adjusted**2)
    else:
        p_value = 0.0
    p_value = float(min(1.0, max(0.0, p_value)))
    return {"statistic": statistic, "p": p_value, "passed": p_value >= alpha}


def validate_pairing(
    single: dict[str, dict[str, Any]],
    multi: dict[str, dict[str, Any]],
    task: str,
) -> tuple[list[str], dict[str, Any]]:
    import torch

    single_ids, multi_ids = set(single), set(multi)
    common_ids = sorted(single_ids & multi_ids)
    label_mismatches: list[str] = []
    fold_mismatches: list[str] = []
    missing_labels: list[str] = []
    asymmetric_missing_labels: list[str] = []
    residue_index_mismatches: list[str] = []
    invalid_single_predictions: list[str] = []
    invalid_multi_predictions: list[str] = []

    def label_available(payload: dict[str, Any]) -> bool:
        label = payload.get("label")
        return isinstance(label, torch.Tensor) and label.numel() > 0 and bool(torch.isfinite(label).all())

    def valid_prediction(payload: dict[str, Any]) -> bool:
        logits = payload.get("logits")
        label = payload.get("label")
        return (
            isinstance(label, torch.Tensor)
            and label.ndim == 1
            and bool(torch.isfinite(label).all())
            and isinstance(logits, torch.Tensor)
            and logits.ndim == 2
            and bool(torch.isfinite(logits).all())
            and logits.shape[0] == label.numel()
        )

    eligible: list[str] = []
    for protein_id in common_ids:
        single_payload = single[protein_id]
        multi_payload = multi[protein_id]
        single_has_labels = label_available(single_payload)
        multi_has_labels = label_available(multi_payload)
        labels_available = single_has_labels and multi_has_labels
        if not single_has_labels and not multi_has_labels:
            missing_labels.append(protein_id)
        elif single_has_labels != multi_has_labels:
            asymmetric_missing_labels.append(protein_id)
        elif not torch.equal(single_payload["label"], multi_payload["label"]):
            label_mismatches.append(protein_id)
        if int(single_payload.get("fold", -1)) != int(multi_payload.get("fold", -1)):
            fold_mismatches.append(protein_id)
        single_residues = single_payload.get("residue_index")
        multi_residues = multi_payload.get("residue_index")
        if (
            not isinstance(single_residues, torch.Tensor)
            or not isinstance(multi_residues, torch.Tensor)
            or single_residues.ndim != 1
            or multi_residues.ndim != 1
            or single_residues.numel() != single_payload.get("label", torch.empty(0)).numel()
            or multi_residues.numel() != multi_payload.get("label", torch.empty(0)).numel()
            or not torch.equal(single_residues.long(), multi_residues.long())
        ):
            residue_index_mismatches.append(protein_id)
        single_valid = valid_prediction(single_payload)
        multi_valid = valid_prediction(multi_payload)
        if not single_valid:
            invalid_single_predictions.append(protein_id)
        if not multi_valid:
            invalid_multi_predictions.append(protein_id)
        if (
            labels_available
            and single_valid
            and multi_valid
            and protein_id not in label_mismatches
            and protein_id not in residue_index_mismatches
        ):
            eligible.append(protein_id)

    audit = {
        "single_prediction_proteins": len(single_ids),
        "esm_mppnet_prediction_proteins": len(multi_ids),
        "proteins_with_ground_truth": len(common_ids) - len(missing_labels),
        "proteins_retained_after_intersection": len(common_ids),
        "eligible_n": len(eligible),
        "missing_in_single": sorted(multi_ids - single_ids),
        "missing_in_esm_mppnet": sorted(single_ids - multi_ids),
        "missing_labels": missing_labels,
        "asymmetric_missing_labels": asymmetric_missing_labels,
        "invalid_single_predictions": invalid_single_predictions,
        "invalid_esm_mppnet_predictions": invalid_multi_predictions,
        "label_mismatches": label_mismatches,
        "fold_mismatches": fold_mismatches,
        "residue_index_mismatches": residue_index_mismatches,
        "proteins_used": eligible,
    }
    errors = (
        single_ids != multi_ids
        or invalid_single_predictions
        or invalid_multi_predictions
        or label_mismatches
        or fold_mismatches
        or asymmetric_missing_labels
        or residue_index_mismatches
    )
    if errors:
        raise PairingError(task, audit)
    return eligible, audit


def inferential_test(
    single_scores: list[float],
    multi_scores: list[float],
    normality_alpha: float,
) -> dict[str, Any]:
    import numpy as np
    from scipy import stats

    single_array = np.asarray(single_scores, dtype=float)
    multi_array = np.asarray(multi_scores, dtype=float)
    differences = multi_array - single_array
    normality = anderson_darling_normality(differences.tolist(), normality_alpha)

    if np.all(differences == 0):
        test_name = "wilcoxon_signed_rank"
        test_statistic, p_value = 0.0, 1.0
    elif normality["passed"]:
        result = stats.ttest_rel(multi_array, single_array, alternative="two-sided")
        test_name = "paired_t_test"
        test_statistic, p_value = float(result.statistic), float(result.pvalue)
    else:
        result = stats.wilcoxon(
            multi_array, single_array, alternative="two-sided", zero_method="wilcox"
        )
        test_name = "wilcoxon_signed_rank"
        test_statistic, p_value = float(result.statistic), float(result.pvalue)

    return {
        "anderson_darling_statistic": normality["statistic"],
        "anderson_darling_p": normality["p"],
        "normality_passed": normality["passed"],
        "statistical_test": test_name,
        "test_statistic": test_statistic,
        "two_sided_p": p_value,
        "significance": significance_label(p_value),
    }


def analyze_task(
    single: dict[str, dict[str, Any]],
    multi: dict[str, dict[str, Any]],
    task: str,
    n_repeats: int,
    sample_fraction: float,
    random_seed: int,
    normality_alpha: float,
) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, list[str]], dict[str, Any]]:
    import numpy as np

    protein_ids, audit = validate_pairing(single, multi, task)
    n_total = len(protein_ids)
    n_sampled = int(n_total * sample_fraction)  # Deliberately use floor for every task.
    if n_sampled < 2:
        raise ValueError(
            f"{task} has {n_total} eligible proteins; sample_fraction={sample_fraction} "
            "selects fewer than two"
        )

    full_single = pooled_metric([single[protein_id] for protein_id in protein_ids], task)
    full_multi = pooled_metric([multi[protein_id] for protein_id in protein_ids], task)
    task_seed = random_seed + TASK_SEED_OFFSETS[task]
    rng = np.random.default_rng(task_seed)
    repeat_rows: list[dict[str, Any]] = []
    membership: dict[str, list[str]] = {}
    for repeat_index in range(1, n_repeats + 1):
        sampled = sorted(rng.choice(protein_ids, size=n_sampled, replace=False).tolist())
        membership[f"repeat_{repeat_index}"] = sampled
        single_value = pooled_metric([single[protein_id] for protein_id in sampled], task)
        multi_value = pooled_metric([multi[protein_id] for protein_id in sampled], task)
        repeat_rows.append(
            {
                "task": task,
                "metric": TASK_METRICS[task],
                "repeat": repeat_index,
                "n_total_eligible_proteins": n_total,
                "n_sampled_proteins": n_sampled,
                "sample_fraction": sample_fraction,
                "random_seed": random_seed,
                "task_random_seed": task_seed,
                "single_task": single_value,
                "esm_mppnet": multi_value,
                "delta_multi_minus_single": multi_value - single_value,
            }
        )

    single_scores = [row["single_task"] for row in repeat_rows]
    multi_scores = [row["esm_mppnet"] for row in repeat_rows]
    deltas = [row["delta_multi_minus_single"] for row in repeat_rows]
    inference = inferential_test(single_scores, multi_scores, normality_alpha)
    summary = {
        "task": task,
        "metric": TASK_METRICS[task],
        "n_total_eligible_proteins": n_total,
        "n_sampled_proteins": n_sampled,
        "sample_fraction": sample_fraction,
        "n_repeats": n_repeats,
        "random_seed": random_seed,
        "task_random_seed": task_seed,
        "full_dataset_single": full_single,
        "full_dataset_esm_mppnet": full_multi,
        "full_dataset_delta": full_multi - full_single,
        "subsample_single_mean": float(np.mean(single_scores)),
        "subsample_single_std": float(np.std(single_scores, ddof=1)),
        "subsample_esm_mppnet_mean": float(np.mean(multi_scores)),
        "subsample_esm_mppnet_std": float(np.std(multi_scores, ddof=1)),
        "subsample_delta_mean": float(np.mean(deltas)),
        "subsample_delta_std": float(np.std(deltas, ddof=1)),
        **inference,
    }
    return summary, repeat_rows, membership, audit


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare paired pooled OOF metrics using repeated protein-level subsampling."
    )
    parser.add_argument("--runs-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--tasks", nargs="+", choices=sorted(TASK_METRICS),
        default=["ss", "rsa", "disorder", "domain"],
    )
    parser.add_argument("--n-repeats", type=int, default=20)
    parser.add_argument("--sample-fraction", type=float, default=0.50)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--normality-alpha", type=float, default=0.05)
    args = parser.parse_args()

    if args.n_repeats < 8:
        parser.error("--n-repeats must be at least 8 for the normality test")
    if not 0 < args.sample_fraction < 1:
        parser.error("--sample-fraction must be between 0 and 1")
    if not 0 < args.normality_alpha < 1:
        parser.error("--normality-alpha must be between 0 and 1")

    runs_dir = Path(args.runs_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    results: list[dict[str, Any]] = []
    repeat_rows: list[dict[str, Any]] = []
    memberships: dict[str, dict[str, list[str]]] = {}
    audits: dict[str, Any] = {}

    for task in args.tasks:
        single = load_predictions(runs_dir, "single", task)
        multi = load_predictions(runs_dir, "multi", task)
        try:
            result, task_rows, membership, audit = analyze_task(
                single, multi, task, args.n_repeats, args.sample_fraction,
                args.seed, args.normality_alpha,
            )
        except PairingError as error:
            audits[task] = error.audit
            atomic_json_dump(audits, output_dir / "global_metric_pairing_audit.json")
            raise
        results.append(result)
        repeat_rows.extend(task_rows)
        memberships[task] = membership
        audits[task] = audit

    method = {
        "sampling_unit": "protein",
        "sampling_replacement_within_repeat": False,
        "sample_size_convention": "floor(N * sample_fraction)",
        "paired_models_use_identical_subsets": True,
        "n_repeats": args.n_repeats,
        "sample_fraction": args.sample_fraction,
        "random_seed": args.seed,
        "normality_test": "Anderson-Darling with Stephens p-value approximation",
        "normality_alpha": args.normality_alpha,
        "test_alternative": "two-sided",
        "significance_alpha": 0.01,
        "multiple_testing_correction": None,
    }
    payload = {"method": method, "results": results}
    membership_payload = {"method": method, "eligible_proteins": {
        task: audits[task]["proteins_used"] for task in args.tasks
    }, "samples": memberships}
    atomic_json_dump(payload, output_dir / "global_metric_statistics.json")
    atomic_json_dump(audits, output_dir / "global_metric_pairing_audit.json")
    atomic_json_dump(membership_payload, output_dir / "repeated_subsampling_membership.json")
    with open(output_dir / "global_metric_statistics.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    with open(output_dir / "repeated_subsampling_scores.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(repeat_rows[0]))
        writer.writeheader()
        writer.writerows(repeat_rows)
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
