from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

from .common import BINARY_TASKS, atomic_json_dump


def load_predictions(root: Path, model_type: str, task: str) -> dict[str, dict[str, Any]]:
    import torch

    if model_type == "single":
        pattern = f"single/{task}/fold_*/oof_predictions/{task}/*.pt"
    else:
        pattern = f"multi/fold_*/oof_predictions/{task}/*.pt"
    result: dict[str, dict[str, Any]] = {}
    for path in sorted(root.glob(pattern)):
        payload = torch.load(path, map_location="cpu")
        if "valid_mask" in payload:
            valid = torch.as_tensor(payload["valid_mask"]).bool()
            payload = dict(payload)
            for key in ("label", "logits", "probability", "prediction", "residue_index"):
                value = payload.get(key)
                if isinstance(value, torch.Tensor) and value.shape[:1] == valid.shape:
                    payload[key] = value[valid]
        protein_id = str(payload["protein_id"])
        if protein_id in result:
            raise ValueError(f"duplicate {model_type}/{task} OOF protein: {protein_id}")
        result[protein_id] = payload
    if not result:
        raise FileNotFoundError(f"no files matched {root / pattern}")
    return result


def protein_endpoint(payload: dict[str, Any], task: str) -> float:
    import torch
    import torch.nn.functional as functional

    labels = payload["label"]
    logits = payload["logits"]
    if task == "rsa":
        return float(torch.mean(torch.abs(logits[:, 0].float() - labels.float())))
    return float(functional.cross_entropy(logits.float(), labels.long()))


def global_metric(payloads: dict[str, dict[str, Any]], task: str, threshold: float | None) -> dict[str, float]:
    import numpy as np
    import torch
    from sklearn.metrics import (
        average_precision_score,
        matthews_corrcoef,
        roc_auc_score,
    )
    from sklearn.preprocessing import label_binarize

    labels = torch.cat([payload["label"] for payload in payloads.values()]).numpy()
    logits = torch.cat([payload["logits"] for payload in payloads.values()])
    if task == "rsa":
        prediction = logits[:, 0].numpy()
        return {"pearson_r": float(np.corrcoef(labels, prediction)[0, 1])}
    probability = torch.softmax(logits, dim=1).numpy()
    if task == "ss":
        binary_labels = label_binarize(labels, classes=list(range(8)))
        prediction = probability.argmax(axis=1)
        return {
            "auc_micro": float(
                roc_auc_score(binary_labels, probability, average="micro")
            ),
            "accuracy": float(np.mean(prediction == labels)),
        }
    positive = probability[:, 1]
    chosen = 0.5 if threshold is None else threshold
    return {
        "auc": float(roc_auc_score(labels, positive)),
        "auprc": float(average_precision_score(labels, positive)),
        "mcc": float(matthews_corrcoef(labels, positive >= chosen)),
        "threshold": float(chosen),
    }


def optimal_threshold(payloads: dict[str, dict[str, Any]]) -> float:
    import numpy as np
    import torch
    from sklearn.metrics import matthews_corrcoef

    labels = torch.cat([payload["label"] for payload in payloads.values()]).numpy()
    logits = torch.cat([payload["logits"] for payload in payloads.values()])
    scores = torch.softmax(logits, dim=1)[:, 1].numpy()
    candidates = np.linspace(0, 1, 1001)
    values = [matthews_corrcoef(labels, scores >= threshold) for threshold in candidates]
    return float(candidates[int(np.argmax(values))])


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit and compare paired protein OOF predictions.")
    parser.add_argument("--runs-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--tasks", nargs="+", default=["ss", "rsa", "disorder", "domain"]
    )
    args = parser.parse_args()

    runs_dir = Path(args.runs_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    audit: dict[str, Any] = {}
    global_results: dict[str, Any] = {}
    threshold_results: dict[str, Any] = {}
    per_protein_rows: list[dict[str, Any]] = []

    for task in args.tasks:
        single = load_predictions(runs_dir, "single", task)
        multi = load_predictions(runs_dir, "multi", task)
        single_ids, multi_ids = set(single), set(multi)
        common = sorted(single_ids & multi_ids)
        label_mismatches = []
        fold_mismatches = []
        residue_index_mismatches = []
        missing_labels = []
        import torch

        for protein_id in common:
            if not torch.equal(single[protein_id]["label"], multi[protein_id]["label"]):
                label_mismatches.append(protein_id)
            if int(single[protein_id]["fold"]) != int(multi[protein_id]["fold"]):
                fold_mismatches.append(protein_id)
            if not torch.equal(
                single[protein_id]["residue_index"].long(),
                multi[protein_id]["residue_index"].long(),
            ):
                residue_index_mismatches.append(protein_id)
            if single[protein_id]["label"].numel() == 0:
                missing_labels.append(protein_id)
        eligible = sorted(set(common) - set(missing_labels))
        audit[task] = {
            "single_n": len(single),
            "multi_n": len(multi),
            "paired_n": len(common),
            "missing_in_single": sorted(multi_ids - single_ids),
            "missing_in_multi": sorted(single_ids - multi_ids),
            "label_mismatches": label_mismatches,
            "fold_mismatches": fold_mismatches,
            "residue_index_mismatches": residue_index_mismatches,
            "missing_labels": missing_labels,
            "eligible_n": len(eligible),
        }
        if (
            single_ids != multi_ids
            or label_mismatches
            or fold_mismatches
            or residue_index_mismatches
        ):
            atomic_json_dump(audit, output_dir / "pairing_audit.json")
            raise ValueError(
                f"pairing audit failed for {task}; see {output_dir / 'pairing_audit.json'}"
            )

        if not eligible:
            raise ValueError(f"{task} has no proteins with valid labels")
        eligible_single = {protein_id: single[protein_id] for protein_id in eligible}
        eligible_multi = {protein_id: multi[protein_id] for protein_id in eligible}
        single_endpoint = [protein_endpoint(eligible_single[protein_id], task) for protein_id in eligible]
        multi_endpoint = [protein_endpoint(eligible_multi[protein_id], task) for protein_id in eligible]
        for index, protein_id in enumerate(eligible):
            per_protein_rows.append(
                {
                    "protein_id": protein_id,
                    "fold": int(single[protein_id]["fold"]),
                    "task": task,
                    "single_endpoint": single_endpoint[index],
                    "multi_endpoint": multi_endpoint[index],
                    "single_minus_multi": single_endpoint[index] - multi_endpoint[index],
                }
            )

        single_threshold = optimal_threshold(eligible_single) if task in BINARY_TASKS else None
        multi_threshold = optimal_threshold(eligible_multi) if task in BINARY_TASKS else None
        threshold_results[task] = {
            "single_oof_threshold": single_threshold,
            "multi_oof_threshold": multi_threshold,
        }
        global_results[task] = {
            "single": global_metric(eligible_single, task, single_threshold),
            "multi": global_metric(eligible_multi, task, multi_threshold),
        }

    atomic_json_dump(audit, output_dir / "pairing_audit.json")
    atomic_json_dump(global_results, output_dir / "global_metrics.json")
    atomic_json_dump(threshold_results, output_dir / "oof_thresholds.json")
    with open(output_dir / "per_protein_metrics.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(per_protein_rows[0]))
        writer.writeheader()
        writer.writerows(per_protein_rows)
    print(json.dumps({"output_dir": str(output_dir), "tasks": args.tasks}, indent=2))


if __name__ == "__main__":
    main()
