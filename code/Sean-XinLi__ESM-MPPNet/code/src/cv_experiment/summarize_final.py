from __future__ import annotations

import argparse
import json
import statistics
from pathlib import Path

from .common import atomic_json_dump


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Freeze final multi-task epoch and disorder threshold from CV only."
    )
    parser.add_argument("--runs-dir", required=True)
    parser.add_argument("--oof-thresholds", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--task", default="disorder")
    parser.add_argument("--epoch-rule", choices=["median", "mean"], default="median")
    args = parser.parse_args()

    runs_dir = Path(args.runs_dir)
    files = sorted(runs_dir.glob("multi/fold_*/best_epoch.json"))
    if len(files) != 5:
        raise ValueError(f"expected 5 multi-task folds, found {len(files)}")
    epochs = [int(json.loads(path.read_text(encoding="utf-8"))["best_epoch"]) for path in files]
    thresholds = json.loads(Path(args.oof_thresholds).read_text(encoding="utf-8"))
    threshold = thresholds[args.task]["multi_oof_threshold"]
    central = statistics.median(epochs) if args.epoch_rule == "median" else statistics.mean(epochs)
    recipe = {
        "source": "cross_validation_only",
        "best_epochs": epochs,
        "mean_epoch": statistics.mean(epochs),
        "epoch_sd": statistics.stdev(epochs),
        "median_epoch": statistics.median(epochs),
        "epoch_rule": args.epoch_rule,
        "final_epochs": int(round(central)),
        "task": args.task,
        "final_threshold": float(threshold),
        "test_set_was_used_for_selection": False,
    }
    atomic_json_dump(recipe, args.output)
    print(json.dumps(recipe, indent=2))


if __name__ == "__main__":
    main()

