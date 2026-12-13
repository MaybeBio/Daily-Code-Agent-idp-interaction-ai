from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from .common import (
    ResourceMonitor,
    atomic_json_dump,
    dataset_id_to_index,
    indices_for_ids,
    read_manifest,
    seed_everything,
    sha256_file,
    synchronize_cuda,
)
from .run_cv import (
    dataloader_options,
    make_dataset,
    make_model,
    run_epoch,
    save_oof,
    write_history,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Retrain on all development proteins and evaluate one untouched test set."
    )
    parser.add_argument("--data-dir", required=True)
    parser.add_argument("--test-data-dir", required=True)
    parser.add_argument("--fasta-dir", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--recipe", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--tasks", nargs="+", default=["ss", "rsa", "disorder", "domain"]
    )
    parser.add_argument("--batch-size", type=int, default=50)
    parser.add_argument("--test-batch-size", type=int, default=300)
    parser.add_argument("--num-workers", type=int, default=8)
    parser.add_argument("--seed", type=int, default=34)
    parser.add_argument("--init-lr", type=float, default=1e-3)
    parser.add_argument("--end-lr", type=float, default=5e-4)
    parser.add_argument("--d-models", dest="d_model", type=int, default=2560)
    parser.add_argument("--hidden-layers", type=int, nargs="+", default=[640, 160])
    parser.add_argument("--dropout", type=float, default=0.5)
    parser.add_argument("--esm-model", default="esm2_t36_3B_UR50D")
    parser.add_argument("--representation-layer", type=int, default=36)
    parser.add_argument("--esm-max-sequence-length", type=int, default=1022)
    parser.add_argument("--loss-weights", default="{}")
    args = parser.parse_args()
    args.model_type = "multi"
    return args


def main() -> None:
    args = parse_args()
    import torch
    from torch.utils.data import DataLoader, Subset

    recipe = json.loads(Path(args.recipe).read_text(encoding="utf-8"))
    epochs = int(recipe["final_epochs"])
    if epochs < 1:
        raise ValueError("final epoch count must be positive")
    tasks = list(args.tasks)
    weights = json.loads(args.loss_weights)
    loss_weights = {task: float(weights.get(task, 1.0)) for task in tasks}

    rows = read_manifest(args.manifest)
    development_ids = [row["protein_id"] for row in rows if row["split"] == "development"]
    development = make_dataset("multi", args.data_dir, args.fasta_dir, tasks)
    test = make_dataset("multi", args.test_data_dir, args.fasta_dir, tasks)
    development_mapping = dataset_id_to_index(development)
    test_mapping = dataset_id_to_index(test)
    overlap = sorted(set(development_mapping) & set(test_mapping))
    if overlap:
        raise ValueError(
            f"external test leakage: {len(overlap)} protein IDs overlap; examples {overlap[:5]}"
        )
    development_indices = indices_for_ids(development, development_ids)
    if set(development_mapping) != set(development_ids):
        extras = sorted(set(development_mapping) - set(development_ids))
        raise ValueError(f"development directory has proteins outside manifest: {extras[:5]}")

    generator = seed_everything(args.seed)
    use_cuda = torch.cuda.is_available()
    loader_options = dataloader_options(args.num_workers, use_cuda)
    development_residues = development.residue_dataset_class(
        Subset(development, development_indices)
    )
    test_residues = test.residue_dataset_class(test)
    if not development_residues.protein_ids.isdisjoint(test_residues.protein_ids):
        raise ValueError("protein leakage between development and external test residues")
    train_loader = DataLoader(
        development_residues,
        batch_size=args.batch_size,
        shuffle=True,
        generator=generator,
        collate_fn=development.collect_fn,
        **loader_options,
    )
    test_loader = DataLoader(
        test_residues,
        batch_size=args.test_batch_size,
        shuffle=False,
        collate_fn=test.collect_fn,
        **loader_options,
    )
    device = torch.device("cuda" if use_cuda else "cpu")
    model = make_model(args, tasks).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=args.init_lr)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    history = []

    with ResourceMonitor() as resources:
        training_started = time.perf_counter()
        for epoch in range(1, epochs + 1):
            fraction = (epoch - 1) / max(epochs - 1, 1)
            learning_rate = args.init_lr + fraction * (args.end_lr - args.init_lr)
            for group in optimizer.param_groups:
                group["lr"] = learning_rate
            losses, _ = run_epoch(
                model, train_loader, tasks, "multi", device, loss_weights, optimizer
            )
            row = {"epoch": epoch, "learning_rate": learning_rate}
            row.update({f"train_{task}_loss": losses[task] for task in tasks})
            history.append(row)
            print(f"epoch={epoch}/{epochs} losses={losses}")
        synchronize_cuda()
        training_seconds = time.perf_counter() - training_started
        torch.save(
            {
                "format_version": 1,
                "model_state_dict": model.state_dict(),
                "tasks": tasks,
                "epochs": epochs,
                "recipe": recipe,
                "architecture": {
                    "type": "multi_task_mlp",
                    "d_model": args.d_model,
                    "hidden_layers": args.hidden_layers,
                    "dropout": args.dropout,
                    "encoder_activation": "relu",
                },
                "feature_extractor": {
                    "model": args.esm_model,
                    "representation_layer": args.representation_layer,
                    "embedding_dim": args.d_model,
                    "max_sequence_length": args.esm_max_sequence_length,
                },
                "labels": {
                    "ss": ["C", "T", "B", "E", "G", "I", "H", "S"],
                    "disorder": ["ordered", "disordered"],
                    "domain": ["non_domain", "domain"],
                },
                "thresholds": {
                    task: float(recipe["final_threshold"])
                    for task in ("disorder", "domain")
                    if task in tasks and recipe.get("task") == task
                },
            },
            output_dir / "final_checkpoint.pt",
        )
        inference_started = time.perf_counter()
        test_losses, captured = run_epoch(
            model, test_loader, tasks, "multi", device, loss_weights, None
        )
        synchronize_cuda()
        test_inference_seconds = time.perf_counter() - inference_started
        thresholds = {str(recipe["task"]): float(recipe["final_threshold"])}
        prediction_count = save_oof(
            captured,
            output_dir,
            tasks,
            "multi_final",
            0,
            epochs,
            thresholds,
            sha256_file(args.manifest),
        )

    write_history(history, output_dir / "history.csv")
    atomic_json_dump(
        {
            "development_proteins": len(development_ids),
            "test_proteins": len(test_mapping),
            "development_residues": len(development_residues),
            "test_residues": len(test_residues),
            "exact_id_overlap": overlap,
            "recipe": recipe,
            "test_losses": test_losses,
            "prediction_files": prediction_count,
            "note": "fold=0 denotes final external-test predictions, not OOF predictions",
        },
        output_dir / "final_test_summary.json",
    )
    summary = resources.summary()
    summary.update(
        {
            "model_type": "multi_final",
            "epochs": epochs,
            "training_seconds": training_seconds,
            "test_inference_seconds": test_inference_seconds,
            "parameters": sum(parameter.numel() for parameter in model.parameters()),
            "trainable_parameters": sum(
                parameter.numel() for parameter in model.parameters() if parameter.requires_grad
            ),
        }
    )
    atomic_json_dump(summary, output_dir / "resource_summary.json")
    atomic_json_dump(
        {
            **vars(args),
            "epochs": epochs,
            "precision": (
                "bf16" if use_cuda and torch.cuda.is_bf16_supported() else "fp32"
            ),
            "loss_weights_by_task": loss_weights,
            "manifest_sha256": sha256_file(args.manifest),
        },
        output_dir / "config.json",
    )
    print(json.dumps({"output_dir": str(output_dir), "epochs": epochs}, indent=2))


if __name__ == "__main__":
    main()
