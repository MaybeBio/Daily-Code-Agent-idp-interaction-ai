from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

from .common import (
    BINARY_TASKS,
    ResourceMonitor,
    atomic_json_dump,
    fold_ids,
    indices_for_ids,
    read_manifest,
    seed_everything,
    sha256_file,
    synchronize_cuda,
)


def load_module(path: Path, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def make_dataset(model_type: str, data_dir: str, fasta_dir: str, tasks: list[str]) -> Any:
    root = Path(__file__).resolve().parents[1]
    package = (
        root / "encoder_independent_mcc"
        if model_type == "single"
        else root / "encoder_v3_multi_task_mcc"
    )
    module = load_module(package / "CollectData.py", f"_cv_{model_type}_data")
    if model_type == "single":
        dataset = module.MyDataSet(data_dir, tasks[0], fasta_dir=fasta_dir)
    else:
        dataset = module.MyDataSet({"dataset": data_dir}, tasks, fasta_dir=fasta_dir)
    dataset.residue_dataset_class = module.ResidueDataset
    return dataset


def make_model(args: argparse.Namespace, tasks: list[str]) -> Any:
    root = Path(__file__).resolve().parents[1]
    package = (
        root / "encoder_independent_mcc"
        if args.model_type == "single"
        else root / "encoder_v3_multi_task_mcc"
    )
    module = load_module(package / "CustomModel.py", f"_cv_{args.model_type}_model")
    if args.model_type == "single":
        outputs = {"ss": 8, "rsa": 1, "disorder": 2, "domain": 2, "bind": 2}
        return module.make_model3(
            d_model=args.d_model,
            hidden_channels=[*args.hidden_layers, outputs[tasks[0]]],
            dropout=args.dropout,
        )
    return module.make_model3(
        select_tasks=tasks,
        d_model=args.d_model,
        hidden_layer=args.hidden_layers,
        dropout=args.dropout,
    )


def reshape_outputs(model_type: str, outputs: Any, labels: Any, tasks: list[str]) -> list[Any]:
    if model_type == "single":
        outputs = [outputs]
    flattened = []
    for output in outputs:
        flattened.append(output.reshape(-1, output.shape[-1]))
    if model_type == "single":
        labels = labels.reshape(-1, 1)
    else:
        labels = labels.reshape(-1, labels.shape[-1])
    return flattened, labels


def task_loss(logits: Any, labels: Any, task: str) -> Any:
    import torch.nn.functional as functional

    mask = labels != -1
    if not mask.any():
        return None
    if task == "rsa":
        return functional.mse_loss(logits[mask, 0].float(), labels[mask].float())
    return functional.cross_entropy(logits[mask], labels[mask].long())


def threshold_and_mcc(logits: Any, labels: Any) -> tuple[float, float]:
    import numpy as np
    import torch

    mask = labels != -1
    truth = labels[mask].detach().cpu().numpy().astype(int)
    scores = torch.softmax(logits[mask], dim=1)[:, 1].detach().cpu().numpy()
    best_mcc, best_threshold = -1.0, 0.5
    for threshold in np.linspace(0, 1, 101):
        pred = scores >= threshold
        tp = int(((pred == 1) & (truth == 1)).sum())
        tn = int(((pred == 0) & (truth == 0)).sum())
        fp = int(((pred == 1) & (truth == 0)).sum())
        fn = int(((pred == 0) & (truth == 1)).sum())
        denominator = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
        mcc = (tp * tn - fp * fn) / denominator if denominator else 0.0
        if mcc > best_mcc:
            best_mcc, best_threshold = mcc, float(threshold)
    return best_threshold, best_mcc


def validation_metrics(
    captured: list[tuple[list[str], Any, list[Any], Any]],
    tasks: list[str],
) -> dict[str, float]:
    import numpy as np
    import torch
    from sklearn.metrics import roc_auc_score
    from sklearn.preprocessing import label_binarize

    metrics: dict[str, float] = {}
    for task_index, task in enumerate(tasks):
        logits = torch.cat(
            [batch[2][task_index] for batch in captured], dim=0
        )
        labels = torch.cat(
            [batch[3][:, task_index] for batch in captured], dim=0
        )
        mask = labels != -1
        logits = logits[mask].float()
        labels = labels[mask]
        if labels.numel() == 0:
            continue

        if task == "rsa":
            truth = labels.numpy().astype(float)
            prediction = logits[:, 0].numpy()
            metrics["rsa_pearson"] = (
                float(np.corrcoef(truth, prediction)[0, 1])
                if np.std(truth) > 0 and np.std(prediction) > 0
                else float("nan")
            )
        elif task == "ss":
            truth = labels.long().numpy()
            probability = torch.softmax(logits, dim=1).numpy()
            binary_truth = label_binarize(truth, classes=list(range(8)))
            try:
                metrics["ss_auc"] = float(
                    roc_auc_score(binary_truth, probability, average="micro")
                )
            except ValueError:
                metrics["ss_auc"] = float("nan")
        elif task in BINARY_TASKS:
            truth = labels.long().numpy()
            probability = torch.softmax(logits, dim=1)[:, 1].numpy()
            try:
                metrics[f"{task}_auc"] = float(
                    roc_auc_score(truth, probability)
                )
            except ValueError:
                metrics[f"{task}_auc"] = float("nan")

    return metrics


def run_epoch(
    model: Any,
    loader: Any,
    tasks: list[str],
    model_type: str,
    device: Any,
    loss_weights: dict[str, float],
    optimizer: Any | None,
) -> tuple[dict[str, float], list[tuple[list[str], int, list[Any], Any]]]:
    import torch

    training = optimizer is not None
    use_bf16 = device.type == "cuda" and torch.cuda.is_bf16_supported()
    model.train(training)
    loss_sums = {task: torch.zeros((), device=device) for task in tasks}
    loss_counts = {task: torch.zeros((), device=device) for task in tasks}
    captured = []
    for protein_ids, features, labels, residue_indices in loader:
        features = features.to(device, non_blocking=True)
        labels = labels.to(device, non_blocking=True)
        if training:
            optimizer.zero_grad(set_to_none=True)
        with torch.set_grad_enabled(training):
            with torch.autocast(
                device_type="cuda", dtype=torch.bfloat16, enabled=use_bf16
            ):
                raw_outputs = model(features)
                outputs, flat_labels = reshape_outputs(
                    model_type, raw_outputs, labels, tasks
                )
                losses = []
                for index, task in enumerate(tasks):
                    task_labels = flat_labels[:, index]
                    loss = task_loss(outputs[index], task_labels, task)
                    if loss is not None:
                        losses.append(loss_weights[task] * loss)
                        valid_count = (task_labels != -1).sum()
                        loss_sums[task] += loss.detach().float() * valid_count
                        loss_counts[task] += valid_count
            if training:
                if not losses:
                    continue
                total = torch.stack(losses).sum()
                total.backward()
                optimizer.step()
        if not training:
            captured.append(
                (
                    list(protein_ids),
                    residue_indices.detach().cpu(),
                    [output.detach().float().cpu() for output in outputs],
                    flat_labels.detach().cpu(),
                )
            )
    averages = {
        task: (
            float((loss_sums[task] / loss_counts[task]).cpu())
            if loss_counts[task].item()
            else float("nan")
        )
        for task in tasks
    }
    return averages, captured


def dataloader_options(num_workers: int, use_cuda: bool) -> dict[str, Any]:
    return {
        "num_workers": num_workers,
        "pin_memory": use_cuda,
        "persistent_workers": num_workers > 0,
    }


def save_oof(
    captured: list[tuple[list[str], Any, list[Any], Any]],
    output_dir: Path,
    tasks: list[str],
    model_type: str,
    fold: int,
    best_epoch: int,
    thresholds: dict[str, float],
    manifest_hash: str,
) -> int:
    import torch

    grouped: dict[str, list[tuple[int, list[Any], Any]]] = {}
    seen_residues: set[tuple[str, int]] = set()
    for protein_ids, residue_indices, outputs, labels in captured:
        for row, (protein_id, residue_index) in enumerate(zip(protein_ids, residue_indices.tolist())):
            key = (protein_id, residue_index)
            if key in seen_residues:
                raise ValueError(f"duplicate OOF residue: {key}")
            seen_residues.add(key)
            grouped.setdefault(protein_id, []).append(
                (residue_index, [output[row] for output in outputs], labels[row])
            )

    count = 0
    for protein_id, residue_rows in grouped.items():
        residue_rows.sort(key=lambda row: row[0])
        residue_indices = torch.tensor([row[0] for row in residue_rows], dtype=torch.long)
        protein_labels = torch.stack([row[2] for row in residue_rows])
        for task_index, task in enumerate(tasks):
            task_labels = protein_labels[:, task_index]
            valid_mask = task_labels != -1
            logits = torch.stack([row[1][task_index] for row in residue_rows])
            payload = {
                    "protein_id": protein_id,
                    "fold": fold,
                    "task": task,
                    "model_type": model_type,
                    "residue_index": residue_indices,
                    "label": task_labels,
                    "valid_mask": valid_mask,
                    "logits": logits,
                    "prediction": logits[:, 0] if task == "rsa" else None,
                    "probability": (
                        torch.softmax(logits, dim=1) if task != "rsa" else None
                    ),
                    "checkpoint_epoch": best_epoch,
                    "threshold": thresholds.get(task),
                    "manifest_sha256": manifest_hash,
            }
            task_dir = output_dir / "oof_predictions" / task
            task_dir.mkdir(parents=True, exist_ok=True)
            torch.save(payload, task_dir / f"{protein_id}.pt")
            count += 1
    return count


def write_history(rows: list[dict[str, Any]], path: Path) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run one reproducible CV fold.")
    parser.add_argument(
        "--models-type",
        dest="model_type",
        choices=["single", "multi"],
        required=True,
    )
    parser.add_argument("--tasks", nargs="+", required=True)
    parser.add_argument("--data-dir", required=True)
    parser.add_argument("--fasta-dir", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--fold", type=int, required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--epochs", type=int, default=30)
    parser.add_argument("--patience", type=int, default=7)
    parser.add_argument("--min-delta", type=float, default=0.0)
    parser.add_argument(
        "--selection-task",
        default="total",
        help=(
            "Validation objective used for checkpoint selection and early stopping. "
            "Use 'total' for the loss-weighted sum across tasks, or a task name."
        ),
    )
    parser.add_argument("--batch-size", type=int, default=50)
    parser.add_argument("--num-workers", type=int, default=8)
    parser.add_argument("--seed", type=int, default=34)
    parser.add_argument("--init-lr", type=float, default=1e-3)
    parser.add_argument("--end-lr", type=float, default=5e-4)
    parser.add_argument("--d-models", dest="d_model", type=int, default=2560)
    parser.add_argument("--hidden-layers", type=int, nargs="+", default=[640, 160])
    parser.add_argument("--dropout", type=float, default=0.5)
    parser.add_argument(
        "--loss-weights",
        default="{}",
        help='JSON mapping, e.g. \'{"ss":1,"rsa":1,"disorder":0.5,"domain":10}\'',
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    import torch
    from torch.utils.data import DataLoader, Subset

    tasks = list(args.tasks)
    if args.model_type == "single" and len(tasks) != 1:
        raise ValueError("single models runner accepts exactly one task")
    if args.selection_task != "total" and args.selection_task not in tasks:
        if args.model_type == "single":
            args.selection_task = tasks[0]
        else:
            raise ValueError(
                "--selection-task must be 'total' or be included in --tasks"
            )
    supplied_weights = json.loads(args.loss_weights)
    loss_weights = {task: float(supplied_weights.get(task, 1.0)) for task in tasks}

    output_dir = Path(args.output_dir) / args.model_type
    if args.model_type == "single":
        output_dir /= tasks[0]
    output_dir /= f"fold_{args.fold}"
    output_dir.mkdir(parents=True, exist_ok=True)

    rows = read_manifest(args.manifest)
    train_ids, val_ids = fold_ids(rows, args.fold)
    manifest_hash = sha256_file(args.manifest)
    dataset = make_dataset(args.model_type, args.data_dir, args.fasta_dir, tasks)
    train_indices = indices_for_ids(dataset, train_ids)
    val_indices = indices_for_ids(dataset, val_ids)
    generator = seed_everything(args.seed)
    use_cuda = torch.cuda.is_available()
    loader_options = dataloader_options(args.num_workers, use_cuda)
    train_proteins = Subset(dataset, train_indices)
    val_proteins = Subset(dataset, val_indices)
    train_dataset = dataset.residue_dataset_class(train_proteins)
    val_dataset = dataset.residue_dataset_class(val_proteins)
    if not train_dataset.protein_ids.isdisjoint(val_dataset.protein_ids):
        raise ValueError("protein leakage between train and validation residue datasets")
    train_loader = DataLoader(
        train_dataset,
        batch_size=args.batch_size,
        shuffle=True,
        generator=generator,
        collate_fn=dataset.collect_fn,
        **loader_options,
    )
    val_loader = DataLoader(
        val_dataset,
        batch_size=args.batch_size,
        shuffle=False,
        collate_fn=dataset.collect_fn,
        **loader_options,
    )

    device = torch.device("cuda" if use_cuda else "cpu")
    model = make_model(args, tasks).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=args.init_lr)
    history: list[dict[str, Any]] = []
    best_loss = float("inf")
    best_epoch = 0
    stale_epochs = 0
    checkpoint = output_dir / "best_checkpoint.pt"

    config = vars(args).copy()
    config.update(
        {
            "tasks": tasks,
            "loss_weights_by_task": loss_weights,
            "precision": (
                "bf16" if use_cuda and torch.cuda.is_bf16_supported() else "fp32"
            ),
            "manifest_sha256": manifest_hash,
            "train_proteins": len(train_ids),
            "val_proteins": len(val_ids),
            "train_residues": len(train_dataset),
            "val_residues": len(val_dataset),
        }
    )
    atomic_json_dump(config, output_dir / "config.json")
    atomic_json_dump(
        {"fold": args.fold, "train_ids": train_ids, "val_ids": val_ids},
        output_dir / "split.json",
    )

    with ResourceMonitor() as resources:
        training_started = time.perf_counter()
        for epoch in range(1, args.epochs + 1):
            fraction = (epoch - 1) / max(args.epochs - 1, 1)
            learning_rate = args.init_lr + fraction * (args.end_lr - args.init_lr)
            for group in optimizer.param_groups:
                group["lr"] = learning_rate
            train_losses, _ = run_epoch(
                model, train_loader, tasks, args.model_type, device, loss_weights, optimizer
            )
            val_losses, val_captured = run_epoch(
                model, val_loader, tasks, args.model_type, device, loss_weights, None
            )
            val_metrics = validation_metrics(val_captured, tasks)
            row: dict[str, Any] = {"epoch": epoch, "learning_rate": learning_rate}
            row.update({f"train_{task}_loss": train_losses[task] for task in tasks})
            row.update({f"val_{task}_loss": val_losses[task] for task in tasks})
            row.update({f"val_{name}": value for name, value in val_metrics.items()})
            weighted_val_loss = sum(
                loss_weights[task] * val_losses[task] for task in tasks
            )
            row["val_total_loss"] = weighted_val_loss
            history.append(row)
            selection_loss = (
                weighted_val_loss
                if args.selection_task == "total"
                else val_losses[args.selection_task]
            )
            metric_text = " ".join(
                f"{name}={value:.6f}" for name, value in val_metrics.items()
            )
            print(
                f"epoch={epoch} selection={args.selection_task} "
                f"val_loss={selection_loss:.6f}"
                f"{' ' + metric_text if metric_text else ''}"
            )
            if math.isfinite(selection_loss) and selection_loss < best_loss - args.min_delta:
                best_loss = selection_loss
                best_epoch = epoch
                stale_epochs = 0
                torch.save(
                    {
                        "model_state_dict": model.state_dict(),
                        "epoch": epoch,
                        "selection_task": args.selection_task,
                        "selection_loss": best_loss,
                        "tasks": tasks,
                    },
                    checkpoint,
                )
            else:
                stale_epochs += 1
                if stale_epochs >= args.patience:
                    break
        synchronize_cuda()
        training_seconds = time.perf_counter() - training_started

        if best_epoch == 0:
            raise RuntimeError("no finite validation loss was produced")
        state = torch.load(checkpoint, map_location=device)
        model.load_state_dict(state["model_state_dict"])
        inference_started = time.perf_counter()
        best_val_losses, captured = run_epoch(
            model, val_loader, tasks, args.model_type, device, loss_weights, None
        )
        best_weighted_val_loss = sum(
            loss_weights[task] * best_val_losses[task] for task in tasks
        )
        synchronize_cuda()
        oof_inference_seconds = time.perf_counter() - inference_started

        thresholds: dict[str, float] = {}
        mccs: dict[str, float] = {}
        for task_index, task in enumerate(tasks):
            if task not in BINARY_TASKS:
                continue
            all_logits = torch.cat(
                [batch[2][task_index] for batch in captured], dim=0
            )
            all_labels = torch.cat([batch[3][:, task_index] for batch in captured], dim=0)
            thresholds[task], mccs[task] = threshold_and_mcc(all_logits, all_labels)
        saved_predictions = save_oof(
            captured,
            output_dir,
            tasks,
            args.model_type,
            args.fold,
            best_epoch,
            thresholds,
            manifest_hash,
        )

    write_history(history, output_dir / "history.csv")
    atomic_json_dump(
        {
            "best_epoch": best_epoch,
            "selection_task": args.selection_task,
            "selection_loss": best_loss,
            "validation_losses": best_val_losses,
            "validation_total_loss": best_weighted_val_loss,
            "thresholds": thresholds,
            "validation_mcc": mccs,
            "oof_files": saved_predictions,
        },
        output_dir / "best_epoch.json",
    )
    summary = resources.summary()
    summary.update(
        {
            "model_type": args.model_type,
            "tasks": tasks,
            "fold": args.fold,
            "seed": args.seed,
            "epochs_completed": len(history),
            "best_epoch": best_epoch,
            "training_seconds": training_seconds,
            "oof_inference_seconds": oof_inference_seconds,
            "parameters": sum(parameter.numel() for parameter in model.parameters()),
            "trainable_parameters": sum(
                parameter.numel() for parameter in model.parameters() if parameter.requires_grad
            ),
        }
    )
    atomic_json_dump(summary, output_dir / "resource_summary.json")
    print(json.dumps({"output_dir": str(output_dir), "best_epoch": best_epoch}, indent=2))


if __name__ == "__main__":
    main()
