#!/usr/bin/env python3
"""Paired pooled-residue AUC analysis for ESM-MPPNet versus CAID baselines.

For every baseline, valid paired proteins are sampled at the protein level.
All valid residues from a sampled protein set are pooled before ROC-AUC is
calculated. Statistical inference uses 20 paired subsamples, an
Anderson-Darling normality test on paired differences, and either a paired
t-test or Wilcoxon signed-rank test. No multiple-testing correction is used.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

N_REPEATS = 20
SAMPLE_FRACTION = 0.50
RANDOM_SEED = 42
NORMALITY_ALPHA = 0.05
SIGNIFICANCE_ALPHA = 0.01
MAX_RESAMPLE_ATTEMPTS = 1000


@dataclass
class ProteinData:
    protein_id: str
    sequence: str
    scores: np.ndarray
    labels: np.ndarray


@dataclass
class PairedProteinData:
    protein_id: str
    labels: np.ndarray
    esm_scores: np.ndarray
    baseline_scores: np.ndarray


def as_numpy(value: Any) -> np.ndarray:
    if hasattr(value, "detach"):
        value = value.detach().cpu().numpy()
    return np.asarray(value)


def select_esm_scores(prediction: Any, mode: str) -> np.ndarray:
    pred = as_numpy(prediction).astype(float)
    if pred.ndim == 1:
        return pred
    if pred.ndim != 2:
        raise ValueError(f"pred must have 1 or 2 dimensions, got {pred.shape}")
    if pred.shape[1] == 1:
        return pred[:, 0]
    if pred.shape[1] != 2:
        raise ValueError(f"binary prediction expected shape (L, 2), got {pred.shape}")
    if mode == "column1":
        return pred[:, 1]
    if mode == "softmax":
        shifted = pred - pred.max(axis=1, keepdims=True)
        exp = np.exp(shifted)
        return exp[:, 1] / exp.sum(axis=1)
    row_sums = pred.sum(axis=1)
    if np.all((pred >= 0) & (pred <= 1)) and np.allclose(row_sums, 1, atol=1e-4):
        return pred[:, 1]
    shifted = pred - pred.max(axis=1, keepdims=True)
    exp = np.exp(shifted)
    return exp[:, 1] / exp.sum(axis=1)


def load_esm_directory(directory: Path, score_mode: str) -> tuple[dict[str, ProteinData], list[dict[str, str]]]:
    try:
        import torch
    except ImportError as exc:
        raise SystemExit("PyTorch is required to read .pt files. Install requirements.txt.") from exc
    proteins: dict[str, ProteinData] = {}
    audit: list[dict[str, str]] = []
    for path in sorted(directory.glob("*.pt")):
        try:
            try:
                obj = torch.load(path, map_location="cpu", weights_only=False)
            except TypeError:
                obj = torch.load(path, map_location="cpu")
            if not isinstance(obj, dict):
                raise ValueError("top-level object is not a dictionary")
            missing = {"probability", "label"} - set(obj)
            if missing:
                raise KeyError(f"missing keys: {sorted(missing)}")
            protein_id = str(obj.get("protein_id", path.stem)).strip()
            sequence = ""
            scores = select_esm_scores(obj["probability"], score_mode).reshape(-1)
            labels = as_numpy(obj["label"]).reshape(-1)
            if len(scores) != len(labels):
                raise ValueError(
                    f"prediction_length_mismatch: probability={len(scores)}, label={len(labels)}"
                )
            if protein_id in proteins:
                raise ValueError(f"duplicate identifier {protein_id!r}")
            proteins[protein_id] = ProteinData(protein_id, sequence, scores, labels)
        except Exception as exc:
            audit.append({"model": "ESM-MPPNet", "protein_id": path.stem,
                          "status": "pt_load_error", "detail": str(exc)})
    return proteins, audit


def parse_caid(path: Path) -> tuple[dict[str, tuple[str, np.ndarray]], list[dict[str, str]]]:
    records: dict[str, tuple[str, np.ndarray]] = {}
    audit: list[dict[str, str]] = []
    current: str | None = None
    amino_acids: list[str] = []
    scores: list[float] = []

    def finish() -> None:
        nonlocal current, amino_acids, scores
        if current is None:
            return
        if current in records:
            audit.append({"model": path.stem, "protein_id": current,
                          "status": "duplicate_caid_id", "detail": "later block ignored"})
        elif not scores:
            audit.append({"model": path.stem, "protein_id": current,
                          "status": "missing_prediction", "detail": "no valid residue rows"})
        else:
            records[current] = ("".join(amino_acids).upper(), np.asarray(scores, dtype=float))
        current, amino_acids, scores = None, [], []

    with path.open(encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish()
                current = line[1:].strip().split()[0]
                continue
            if current is None:
                audit.append({"model": path.stem, "protein_id": "", "status": "caid_parse_error",
                              "detail": f"line {line_number}: residue before header"})
                continue
            parts = line.split()
            if len(parts) not in (3, 4):
                audit.append({"model": path.stem, "protein_id": current, "status": "caid_parse_error",
                              "detail": f"line {line_number}: expected 3/4 columns, got {len(parts)}"})
                continue
            try:
                score = float(parts[2])
            except ValueError:
                audit.append({"model": path.stem, "protein_id": current, "status": "caid_parse_error",
                              "detail": f"line {line_number}: invalid score {parts[2]!r}"})
                continue
            amino_acids.append(parts[1])
            scores.append(score)
    finish()
    return records, audit


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def protein_coverage(n_reference: int, n_evaluated: int) -> dict[str, Any]:
    """Report model coverage relative to the loaded ESM test set."""
    if n_reference < 1:
        raise ValueError("n_reference must be at least 1")
    if not 0 <= n_evaluated <= n_reference:
        raise ValueError(
            f"n_evaluated must be between 0 and n_reference; got {n_evaluated}/{n_reference}"
        )
    n_missing = n_reference - n_evaluated
    return {
        "n_reference_proteins": n_reference,
        "n_missing_proteins": n_missing,
        "missing_rate": n_missing / n_reference,
        "coverage_rate": n_evaluated / n_reference,
    }


def pooled_binary_metrics(labels: list[np.ndarray], scores: list[np.ndarray], threshold: float) -> dict[str, Any]:
    """Calculate the canonical pooled-residue AUC and threshold metrics."""
    from sklearn.metrics import matthews_corrcoef, roc_auc_score
    if not labels:
        return {"n_residues": 0, "auc": math.nan, "sensitivity": math.nan,
                "specificity": math.nan, "mcc": math.nan, "tp": 0, "tn": 0, "fp": 0, "fn": 0}
    truth = np.concatenate(labels).astype(int)
    prediction_scores = np.concatenate(scores).astype(float)
    prediction = (prediction_scores >= threshold).astype(int)
    tp = int(np.sum((truth == 1) & (prediction == 1)))
    tn = int(np.sum((truth == 0) & (prediction == 0)))
    fp = int(np.sum((truth == 0) & (prediction == 1)))
    fn = int(np.sum((truth == 1) & (prediction == 0)))
    return {
        "n_residues": len(truth),
        "auc": float(roc_auc_score(truth, prediction_scores)) if len(np.unique(truth)) == 2 else math.nan,
        "sensitivity": tp / (tp + fn) if tp + fn else math.nan,
        "specificity": tn / (tn + fp) if tn + fp else math.nan,
        "mcc": float(matthews_corrcoef(truth, prediction)),
        "tp": tp, "tn": tn, "fp": fp, "fn": fn,
    }


def read_model_names(model_list: Path | None, baseline_dir: Path) -> list[str]:
    if model_list is None:
        return sorted(path.stem for path in baseline_dir.glob("*.caid"))
    names = [Path(raw.strip()).stem for raw in model_list.read_text(encoding="utf-8").splitlines()
             if raw.strip() and not raw.strip().startswith("#")]
    return list(dict.fromkeys(names))


def stable_baseline_seed(global_seed: int, model: str) -> int:
    offset = int(hashlib.sha256(model.encode("utf-8")).hexdigest()[:8], 16)
    return (global_seed + offset) % (2**32)


def significance_label(p_value: float) -> str:
    if p_value < 0.0001:
        return "****"
    if p_value < 0.001:
        return "***"
    if p_value < SIGNIFICANCE_ALPHA:
        return "**"
    return "ns"


def select_statistical_test(esm_values: np.ndarray, baseline_values: np.ndarray,
                            normality_alpha: float = NORMALITY_ALPHA) -> dict[str, Any]:
    from scipy import stats
    from statsmodels.stats.diagnostic import normal_ad
    deltas = np.asarray(esm_values, dtype=float) - np.asarray(baseline_values, dtype=float)
    if np.allclose(deltas, 0):
        return {"anderson_darling_statistic": 0.0, "anderson_darling_p": 1.0,
                "normality_passed": True, "statistical_test": "all_zero_difference",
                "test_statistic": 0.0, "two_sided_p": 1.0}
    ad_statistic, ad_p = normal_ad(deltas)
    normal = bool(ad_p >= normality_alpha)
    if normal:
        result = stats.ttest_rel(esm_values, baseline_values, alternative="two-sided")
        name = "paired_t_test"
    else:
        result = stats.wilcoxon(esm_values, baseline_values, alternative="two-sided")
        name = "wilcoxon_signed_rank"
    return {"anderson_darling_statistic": float(ad_statistic), "anderson_darling_p": float(ad_p),
            "normality_passed": normal, "statistical_test": name,
            "test_statistic": float(result.statistic), "two_sided_p": float(result.pvalue)}


def pooled_arrays(proteins: dict[str, PairedProteinData], protein_ids: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return (np.concatenate([proteins[p].labels for p in protein_ids]).astype(int),
            np.concatenate([proteins[p].esm_scores for p in protein_ids]).astype(float),
            np.concatenate([proteins[p].baseline_scores for p in protein_ids]).astype(float))


def repeated_subsampling(model: str, eligible: dict[str, PairedProteinData], n_repeats: int,
                         sample_fraction: float, global_seed: int,
                         max_attempts: int) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    from sklearn.metrics import roc_auc_score
    ids = sorted(eligible)
    n_sample = math.floor(len(ids) * sample_fraction)
    if n_sample < 2:
        raise ValueError(f"{model}: sample size {n_sample} is < 2 (eligible={len(ids)}, fraction={sample_fraction})")
    seed = stable_baseline_seed(global_seed, model)
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []
    membership: dict[str, Any] = {"baseline_seed": seed}
    for repeat in range(1, n_repeats + 1):
        last_counts: dict[int, int] = {}
        for _attempt in range(1, max_attempts + 1):
            sampled = sorted(rng.choice(ids, size=n_sample, replace=False).tolist())
            truth, esm_scores, baseline_scores = pooled_arrays(eligible, sampled)
            values, counts = np.unique(truth, return_counts=True)
            last_counts = {int(v): int(c) for v, c in zip(values, counts)}
            if len(values) >= 2:
                break
        else:
            raise RuntimeError(f"{model}: no valid two-class pooled subset after {max_attempts} attempts; "
                               f"eligible={len(ids)}, sample_size={n_sample}, last_class_counts={last_counts}")
        esm_auc = float(roc_auc_score(truth, esm_scores))
        baseline_auc = float(roc_auc_score(truth, baseline_scores))
        rows.append({"baseline": model, "repeat": repeat,
                     "n_total_eligible_proteins": len(ids), "n_sampled_proteins": n_sample,
                     "sample_fraction": sample_fraction, "esm_auc": esm_auc,
                     "baseline_auc": baseline_auc,
                     "delta_esm_minus_baseline": esm_auc - baseline_auc})
        membership[f"repeat_{repeat}"] = sampled
    return rows, membership


def build_eligible(model: str, esm: dict[str, ProteinData],
                   baseline: dict[str, tuple[str, np.ndarray]], ignore_label: float,
                   audit: list[dict[str, str]]) -> dict[str, PairedProteinData]:
    eligible: dict[str, PairedProteinData] = {}
    for protein_id in sorted(set(baseline) - set(esm)):
        audit.append({"model": model, "protein_id": protein_id, "status": "missing_in_esm", "detail": "pair excluded"})
    for protein_id in sorted(set(esm) - set(baseline)):
        audit.append({"model": model, "protein_id": protein_id, "status": "missing_in_baseline", "detail": "pair excluded"})
    for protein_id in sorted(set(esm) & set(baseline)):
        e = esm[protein_id]
        baseline_sequence, baseline_scores = baseline[protein_id]
        if e.sequence and baseline_sequence != e.sequence:
            audit.append({"model": model, "protein_id": protein_id, "status": "sequence_mismatch", "detail": "pair excluded"})
            continue
        if len(baseline_scores) != len(e.labels):
            audit.append({"model": model, "protein_id": protein_id, "status": "prediction_length_mismatch",
                          "detail": f"baseline={len(baseline_scores)}, label={len(e.labels)}"})
            continue
        labels = e.labels.astype(float)
        valid_label = (labels != ignore_label) & np.isfinite(labels) & np.isin(labels, [0, 1])
        finite_esm = np.isfinite(e.scores)
        finite_baseline = np.isfinite(baseline_scores)
        mask = valid_label & finite_esm & finite_baseline
        if not np.any(mask):
            audit.append({"model": model, "protein_id": protein_id, "status": "no_valid_residues", "detail": "pair excluded"})
            continue
        if np.any(~np.isfinite(labels)):
            audit.append({"model": model, "protein_id": protein_id, "status": "invalid_label",
                          "detail": "non-finite label residues masked"})
        if np.any(~np.isin(labels[np.isfinite(labels) & (labels != ignore_label)], [0, 1])):
            audit.append({"model": model, "protein_id": protein_id, "status": "invalid_label",
                          "detail": "non-binary label residues masked"})
        combined_scores = np.concatenate((e.scores, baseline_scores))
        if np.any(np.isnan(combined_scores)):
            audit.append({"model": model, "protein_id": protein_id, "status": "nan_prediction",
                          "detail": "affected residues masked identically for both predictors"})
        if np.any(np.isinf(combined_scores)):
            audit.append({"model": model, "protein_id": protein_id, "status": "inf_prediction",
                          "detail": "affected residues masked identically for both predictors"})
        eligible[protein_id] = PairedProteinData(protein_id, labels[mask].astype(int),
                                                 e.scores[mask].astype(float), baseline_scores[mask].astype(float))
    return eligible


def analyse(args: argparse.Namespace) -> None:
    try:
        import scipy
        import sklearn
        import statsmodels
    except ImportError as exc:
        raise SystemExit("SciPy, scikit-learn, and statsmodels are required. Install requirements.txt.") from exc
    args.output_dir.mkdir(parents=True, exist_ok=True)
    esm, audit = load_esm_directory(args.esm_dir, args.esm_score_mode)
    if not esm:
        raise SystemExit(f"No usable ESM .pt files found in {args.esm_dir}")
    model_names = read_model_names(args.model_list, args.baseline_dir)
    summary: list[dict[str, Any]] = []
    repeated_rows: list[dict[str, Any]] = []
    memberships: dict[str, Any] = {}
    all_metrics: list[dict[str, Any]] = []

    # Retained for the single ESM-MPPNet bar: all valid ESM test residues.
    esm_labels, esm_scores = [], []
    for protein in esm.values():
        labels = protein.labels.astype(float)
        mask = ((labels != args.ignore_label) & np.isfinite(labels) & np.isfinite(protein.scores)
                & np.isin(labels, [0, 1]))
        if np.any(mask):
            esm_labels.append(labels[mask])
            esm_scores.append(protein.scores[mask])
    metrics = pooled_binary_metrics(esm_labels, esm_scores, args.threshold)
    all_metrics.append({"model": "OUR_MODEL", "display_name": "ESM-MPPNet",
                        "n_available_proteins": len(esm), "n_evaluated_proteins": len(esm_labels),
                        **protein_coverage(len(esm), len(esm_labels)), **metrics})

    for model in model_names:
        caid_path = args.baseline_dir / f"{model}.caid"
        if not caid_path.exists():
            audit.append({"model": model, "protein_id": "", "status": "missing_model_file", "detail": str(caid_path)})
            continue
        baseline, parse_audit = parse_caid(caid_path)
        audit.extend(parse_audit)
        eligible = build_eligible(model, esm, baseline, args.ignore_label, audit)
        if not eligible:
            raise RuntimeError(f"{model}: no eligible paired proteins")
        ids = sorted(eligible)
        full_truth, full_esm_scores, full_baseline_scores = pooled_arrays(eligible, ids)
        if len(np.unique(full_truth)) < 2:
            raise RuntimeError(f"{model}: full eligible paired dataset contains only one label class")
        full_esm = pooled_binary_metrics([full_truth], [full_esm_scores], args.threshold)
        full_baseline = pooled_binary_metrics([full_truth], [full_baseline_scores], args.threshold)
        all_metrics.append({"model": model, "display_name": model,
                            "n_available_proteins": len(baseline), "n_evaluated_proteins": len(eligible),
                            **protein_coverage(len(esm), len(eligible)), **full_baseline})
        rows, membership = repeated_subsampling(model, eligible, args.n_repeats,
                                                args.sample_fraction, args.random_seed,
                                                args.max_resample_attempts)
        repeated_rows.extend(rows)
        memberships[model] = membership
        esm_values = np.asarray([row["esm_auc"] for row in rows])
        baseline_values = np.asarray([row["baseline_auc"] for row in rows])
        deltas = esm_values - baseline_values
        test = select_statistical_test(esm_values, baseline_values, args.normality_alpha)
        p_value = test["two_sided_p"]
        full_delta = full_esm["auc"] - full_baseline["auc"]
        if p_value < args.significance_alpha and full_delta > 0:
            comparison = "ESM-MPPNet significantly better"
        elif p_value < args.significance_alpha and full_delta < 0:
            comparison = "Baseline significantly better"
        else:
            comparison = "No significant difference"
        summary.append({
            "baseline": model, "n_eligible_proteins": len(eligible),
            **protein_coverage(len(esm), len(eligible)),
            "n_sampled_proteins": rows[0]["n_sampled_proteins"],
            "sample_fraction": args.sample_fraction, "n_repeats": args.n_repeats,
            "random_seed": membership["baseline_seed"],
            "full_dataset_esm_auc": full_esm["auc"],
            "full_dataset_baseline_auc": full_baseline["auc"],
            "full_dataset_delta": full_delta,
            "subsample_esm_auc_mean": float(np.mean(esm_values)),
            "subsample_esm_auc_std": float(np.std(esm_values, ddof=1)),
            "subsample_baseline_auc_mean": float(np.mean(baseline_values)),
            "subsample_baseline_auc_std": float(np.std(baseline_values, ddof=1)),
            "subsample_delta_mean": float(np.mean(deltas)),
            "subsample_delta_std": float(np.std(deltas, ddof=1)),
            **test, "significance": significance_label(p_value), "comparison_result": comparison,
        })

    summary.sort(key=lambda row: row["full_dataset_baseline_auc"], reverse=True)
    summary_fields = ["baseline", "n_reference_proteins", "n_eligible_proteins",
                      "n_missing_proteins", "missing_rate", "coverage_rate",
                      "n_sampled_proteins", "sample_fraction",
                      "n_repeats", "random_seed", "full_dataset_esm_auc", "full_dataset_baseline_auc",
                      "full_dataset_delta", "subsample_esm_auc_mean", "subsample_esm_auc_std",
                      "subsample_baseline_auc_mean", "subsample_baseline_auc_std", "subsample_delta_mean",
                      "subsample_delta_std", "anderson_darling_statistic", "anderson_darling_p",
                      "normality_passed", "statistical_test", "test_statistic", "two_sided_p",
                      "significance", "comparison_result"]
    write_csv(args.output_dir / "paired_auc_summary.csv", summary, summary_fields)
    write_csv(args.output_dir / "repeated_subsampling_auc.csv", repeated_rows,
              ["baseline", "repeat", "n_total_eligible_proteins", "n_sampled_proteins",
               "sample_fraction", "esm_auc", "baseline_auc", "delta_esm_minus_baseline"])
    (args.output_dir / "repeated_subsampling_membership.json").write_text(
        json.dumps(memberships, indent=2, sort_keys=True), encoding="utf-8")
    write_csv(args.output_dir / "audit_exclusions.csv", audit, ["model", "protein_id", "status", "detail"])
    write_csv(args.output_dir / "all_model_metrics.csv", all_metrics,
              ["model", "display_name", "n_reference_proteins", "n_available_proteins",
               "n_evaluated_proteins", "n_missing_proteins", "missing_rate", "coverage_rate", "n_residues",
               "auc", "sensitivity", "specificity", "mcc", "tp", "tn", "fp", "fn"])
    metadata = {
        "esm_dir": str(args.esm_dir.resolve()), "baseline_dir": str(args.baseline_dir.resolve()),
        "model_list": str(args.model_list.resolve()) if args.model_list else None,
        "baselines": model_names, "n_requested_models": len(model_names), "n_tested_models": len(summary),
        "n_esm_loaded": len(esm), "esm_score_mode": args.esm_score_mode,
        "ignore_label": args.ignore_label, "classification_threshold": args.threshold,
        "n_repeats": args.n_repeats, "sample_fraction": args.sample_fraction,
        "random_seed": args.random_seed, "normality_alpha": args.normality_alpha,
        "significance_alpha": args.significance_alpha,
        "statistical_test_selection": "Anderson-Darling -> paired t-test or Wilcoxon",
        "multiple_testing_correction": "none", "sampling_unit": "protein",
        "metric_unit": "pooled valid residues from sampled proteins",
        "software_versions": {"python": platform.python_version(), "numpy": np.__version__,
                              "scipy": scipy.__version__, "scikit_learn": sklearn.__version__,
                              "statsmodels": statsmodels.__version__},
    }
    (args.output_dir / "run_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(f"Loaded {len(esm)} ESM proteins; tested {len(summary)} baseline models.")
    print(f"Results written to {args.output_dir.resolve()}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--esm-dir", type=Path, default=Path("mlt_test"))
    parser.add_argument("--baseline-dir", type=Path, default=Path("merged"))
    parser.add_argument("--model-list", type=Path, default=Path("disorder_models.txt"))
    parser.add_argument("--all-models", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=Path("statistical_analysis_results"))
    parser.add_argument("--ignore-label", type=float, default=-1)
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--esm-score-mode", choices=("auto", "column1", "softmax"), default="auto")
    parser.add_argument("--n-repeats", type=int, default=N_REPEATS)
    parser.add_argument("--sample-fraction", type=float, default=SAMPLE_FRACTION)
    parser.add_argument("--random-seed", type=int, default=RANDOM_SEED)
    parser.add_argument("--normality-alpha", type=float, default=NORMALITY_ALPHA)
    parser.add_argument("--significance-alpha", type=float, default=SIGNIFICANCE_ALPHA)
    parser.add_argument("--max-resample-attempts", type=int, default=MAX_RESAMPLE_ATTEMPTS)
    args = parser.parse_args()
    if args.all_models:
        args.model_list = None
    elif not args.model_list.exists():
        parser.error(f"model list not found: {args.model_list}; use --all-models if intended")
    if not 0 <= args.threshold <= 1:
        parser.error("--threshold must be between 0 and 1")
    if args.n_repeats < 2 or not 0 < args.sample_fraction <= 1 or args.max_resample_attempts < 1:
        parser.error("invalid subsampling configuration")
    return args


if __name__ == "__main__":
    analyse(parse_args())
