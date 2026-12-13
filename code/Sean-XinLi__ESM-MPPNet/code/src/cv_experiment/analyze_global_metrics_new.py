from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import torch
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import label_binarize

from .analyze_oof import load_predictions
from .common import atomic_json_dump


TASK_METRICS = {
    "ss": ("micro_auc", "accuracy"),
    "rsa": ("pearson_r", "mae"),
    "disorder": ("auc",),
    "domain": ("auc",),
}


class PairingError(ValueError):
    def __init__(self, task: str, audit: dict[str, Any]):
        super().__init__(f"pairing audit failed for {task}")
        self.audit = audit


def pooled_metric(
    payloads: list[dict[str, Any]], task: str, metric: str | None = None
) -> float:
    """Calculate the final pooled residue-level metric for a set of proteins."""
    chosen_metric = TASK_METRICS[task][0] if metric is None else metric
    if chosen_metric not in TASK_METRICS[task]:
        raise ValueError(f"unsupported metric {chosen_metric!r} for task {task!r}")

    labels = torch.cat([payload["label"] for payload in payloads]).numpy()
    logits = torch.cat([payload["logits"] for payload in payloads]).float()
    if task == "rsa":
        predictions = logits[:, 0].numpy()
        if chosen_metric == "mae":
            return float(np.mean(np.abs(predictions - labels), dtype=np.float64))
        return float(np.corrcoef(labels, predictions)[0, 1])

    probability = torch.softmax(logits, dim=1).numpy()
    if task == "ss":
        if chosen_metric == "accuracy":
            return float(np.mean(probability.argmax(axis=1) == labels))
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
    array = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(array)):
        raise ValueError("paired differences contain non-finite values")
    if np.ptp(array) == 0:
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
        return (
            isinstance(label, torch.Tensor)
            and label.numel() > 0
            and bool(torch.isfinite(label).all())
        )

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
            or single_residues.numel()
            != single_payload.get("label", torch.empty(0)).numel()
            or multi_residues.numel()
            != multi_payload.get("label", torch.empty(0)).numel()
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


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Compare paired pooled OOF metrics between single-task and multi-task "
            "models on protein-level test subsets shared across all tasks. "
            "Default scheme 'disjoint': proteins are shuffled once and split into "
            "--n-subsets non-overlapping subsets (e.g. 10 x 10%%), each used as an "
            "independent test set. Legacy scheme 'subsample': --n-repeats "
            "overlapping random draws of --sample-fraction (not independent)."
        )
    )
    parser.add_argument("--runs-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--tasks",
        nargs="+",
        choices=sorted(TASK_METRICS),
        default=["ss", "rsa", "disorder", "domain"],
    )
    parser.add_argument(
        "--scheme",
        choices=("disjoint", "subsample"),
        default="disjoint",
        help="disjoint: non-overlapping protein subsets (independent test sets); "
        "subsample: legacy overlapping random subsamples.",
    )
    parser.add_argument(
        "--n-subsets", type=int, default=10,
        help="number of disjoint protein subsets for --scheme disjoint (default 10 = 10%% each)",
    )
    parser.add_argument("--n-repeats", type=int, default=20,
                        help="number of subsamples for --scheme subsample")
    parser.add_argument("--sample-fraction", type=float, default=0.50,
                        help="subsample fraction for --scheme subsample")
    parser.add_argument("--seed", type=int, default=42,
                        help="random seed for shuffling/subsampling (reproducible)")
    parser.add_argument("--normality-alpha", type=float, default=0.05)
    args = parser.parse_args()

    if args.scheme == "disjoint":
        if args.n_subsets < 8:
            parser.error("--n-subsets must be at least 8 for the normality test")
    else:
        if args.n_repeats < 8:
            parser.error("--n-repeats must be at least 8 for the normality test")
        if not 0 < args.sample_fraction < 1:
            parser.error("--sample-fraction must be between 0 and 1")
    if not 0 < args.normality_alpha < 1:
        parser.error("--normality-alpha must be between 0 and 1")

    runs_dir = Path(args.runs_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    predictions: dict[str, dict[str, dict[str, dict[str, Any]]]] = {}
    eligible_by_task: dict[str, set[str]] = {}
    audits: dict[str, Any] = {}

    # Validate single/multi pairing independently for each task first. A protein
    # is eligible for a task only when both models have matching, valid data.
    for task in args.tasks:
        single = load_predictions(runs_dir, "single", task)
        multi = load_predictions(runs_dir, "multi", task)
        try:
            eligible, audit = validate_pairing(single, multi, task)
        except PairingError as error:
            audits[task] = error.audit
            atomic_json_dump(audits, output_dir / "global_metric_pairing_audit.json")
            raise
        if not eligible:
            raise ValueError(f"{task} has no proteins with valid paired predictions")
        predictions[task] = {"single": single, "multi": multi}
        eligible_by_task[task] = set(eligible)
        audits[task] = audit

    # The shared sampling frame is the union, rather than the intersection, of
    # task-eligible proteins. Thus every round starts from exactly the same IDs
    # for all tasks; task-specific invalid IDs are subsequently omitted and
    # counted in the reported missing rate.
    sampling_frame = sorted(set().union(*eligible_by_task.values()))
    rng = np.random.default_rng(args.seed)

    # Build the list of shared protein subsets (identical for all tasks).
    if args.scheme == "disjoint":
        # Shuffle once and split into non-overlapping, (near-)equal-size subsets.
        # Every protein appears in exactly one subset, so the subsets are
        # independent test sets and a paired test across them is valid.
        if len(sampling_frame) < 2 * args.n_subsets:
            raise ValueError(
                f"the shared sampling frame has {len(sampling_frame)} proteins; "
                f"too few for {args.n_subsets} subsets of at least two proteins"
            )
        shuffled = rng.permutation(np.asarray(sampling_frame, dtype=object)).tolist()
        subsets = [sorted(part.tolist()) for part in np.array_split(np.asarray(shuffled, dtype=object), args.n_subsets)]
    else:
        n_sampled = int(len(sampling_frame) * args.sample_fraction)
        if n_sampled < 2:
            raise ValueError(
                f"the shared sampling frame has {len(sampling_frame)} proteins; "
                f"sample_fraction={args.sample_fraction} selects fewer than two"
            )
        subsets = [
            sorted(rng.choice(sampling_frame, size=n_sampled, replace=False).tolist())
            for _ in range(args.n_repeats)
        ]
    n_units = len(subsets)
    n_sampled = float(np.mean([len(s) for s in subsets]))

    shared_membership: dict[str, list[str]] = {}
    rows_by_metric: dict[tuple[str, str], list[dict[str, Any]]] = {
        (task, metric): []
        for task in args.tasks
        for metric in TASK_METRICS[task]
    }

    for repeat_index, shared_subset in enumerate(subsets, 1):
        shared_membership[f"subset_{repeat_index}" if args.scheme == "disjoint" else f"repeat_{repeat_index}"] = shared_subset

        for task in args.tasks:
            used = [
                protein_id
                for protein_id in shared_subset
                if protein_id in eligible_by_task[task]
            ]
            missing = [
                protein_id
                for protein_id in shared_subset
                if protein_id not in eligible_by_task[task]
            ]
            if len(used) < 2:
                raise ValueError(
                    f"{task} repeat {repeat_index} retains only {len(used)} valid proteins"
                )

            for metric in TASK_METRICS[task]:
                single_value = pooled_metric(
                    [predictions[task]["single"][protein_id] for protein_id in used],
                    task,
                    metric,
                )
                multi_value = pooled_metric(
                    [predictions[task]["multi"][protein_id] for protein_id in used],
                    task,
                    metric,
                )
                rows_by_metric[(task, metric)].append(
                    {
                        "task": task,
                        "metric": metric,
                        "repeat": repeat_index,
                        "shared_sampling_frame_n": len(sampling_frame),
                        "shared_subset_n": len(shared_subset),
                        "task_valid_n": len(used),
                        "task_missing_n": len(missing),
                        "task_missing_rate": len(missing) / len(shared_subset),
                        "scheme": args.scheme,
                        "subset_fraction": len(shared_subset) / len(sampling_frame),
                        "single_task": single_value,
                        "esm_mppnet": multi_value,
                        "delta_multi_minus_single": multi_value - single_value,
                    }
                )

    results: list[dict[str, Any]] = []
    repeat_rows: list[dict[str, Any]] = []
    for task in args.tasks:
        eligible = sorted(eligible_by_task[task])
        for metric in TASK_METRICS[task]:
            rows = rows_by_metric[(task, metric)]
            repeat_rows.extend(rows)
            single_scores = [row["single_task"] for row in rows]
            multi_scores = [row["esm_mppnet"] for row in rows]
            deltas = [row["delta_multi_minus_single"] for row in rows]
            missing_rates = [row["task_missing_rate"] for row in rows]
            valid_counts = [row["task_valid_n"] for row in rows]

            full_single = pooled_metric(
                [predictions[task]["single"][protein_id] for protein_id in eligible],
                task,
                metric,
            )
            full_multi = pooled_metric(
                [predictions[task]["multi"][protein_id] for protein_id in eligible],
                task,
                metric,
            )
            results.append(
                {
                    "task": task,
                    "metric": metric,
                    "shared_sampling_frame_n": len(sampling_frame),
                    "task_total_eligible_n": len(eligible),
                    "shared_subset_n": n_sampled,
                    "task_valid_n_mean": float(np.mean(valid_counts)),
                    "task_missing_rate_mean": float(np.mean(missing_rates)),
                    "task_missing_rate_std": float(np.std(missing_rates, ddof=1)),
                    "scheme": args.scheme,
                    "n_subsets_or_repeats": n_units,
                    "subset_fraction": n_sampled / len(sampling_frame),
                    "full_dataset_single": full_single,
                    "full_dataset_esm_mppnet": full_multi,
                    "full_dataset_delta": full_multi - full_single,
                    "subsample_single_mean": float(np.mean(single_scores)),
                    "subsample_single_std": float(np.std(single_scores, ddof=1)),
                    "subsample_esm_mppnet_mean": float(np.mean(multi_scores)),
                    "subsample_esm_mppnet_std": float(
                        np.std(multi_scores, ddof=1)
                    ),
                    "subsample_delta_mean": float(np.mean(deltas)),
                    "subsample_delta_std": float(np.std(deltas, ddof=1)),
                    **inferential_test(
                        single_scores, multi_scores, args.normality_alpha
                    ),
                }
            )

    method = {
        "sampling_unit": "protein",
        "shared_sampling_frame": "union of task-eligible protein IDs",
        "scheme": args.scheme,
        "scheme_description": (
            f"shuffle once (seed={args.seed}) and split into {n_units} disjoint protein subsets; "
            "each subset is an independent test set"
            if args.scheme == "disjoint"
            else f"{n_units} overlapping random subsamples of {args.sample_fraction:.0%} of proteins "
            "(not independent; p-values are anti-conservative)"
        ),
        "subsets_overlap": args.scheme != "disjoint",
        "all_tasks_receive_identical_subset_each_repeat": True,
        "task_invalid_proteins_are_excluded_after_shared_sampling": True,
        "paired_models_use_identical_task-valid_subset": True,
        "metrics_by_task": {task: list(TASK_METRICS[task]) for task in args.tasks},
        "random_seed": args.seed,
        "n_subsets_or_repeats": n_units,
        "mean_subset_size": n_sampled,
        "normality_test": "Anderson-Darling with Stephens p-value approximation",
        "normality_alpha": args.normality_alpha,
        "test_alternative": "two-sided",
        "significance_alpha": 0.01,
        "multiple_testing_correction": None,
    }
    payload = {"method": method, "results": results}
    membership_payload = {
        "method": method,
        "shared_sampling_frame": sampling_frame,
        "eligible_proteins_by_task": {
            task: sorted(eligible_by_task[task]) for task in args.tasks
        },
        "shared_samples": shared_membership,
    }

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
