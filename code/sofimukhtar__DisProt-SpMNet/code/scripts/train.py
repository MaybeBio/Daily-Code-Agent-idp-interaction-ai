#!/usr/bin/env python3
"""
Train one or more models over the configured seeds, then score them on the test set.

  python scripts/train.py --model DisProt-SpMNet
  python scripts/train.py --model ProteinLM --protocol cluster
  python scripts/train.py --group main                   # all baselines and controls
  python scripts/train.py --group spm --seeds 0 1 2      # SpM component ablations

Groups: main, spm, architecture, features, tasks (see disprot_spmnet/experiments.py).
Per run, results/<protocol>/<model>/ gets seed_<k>.pt, the training history,
test predictions (pred_seed_<k>.npz) and metrics.json.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from disprot_spmnet.config import load_config  # noqa: E402
from disprot_spmnet.data.dataset import make_loader  # noqa: E402
from disprot_spmnet.experiments import GROUPS, all_experiments  # noqa: E402
from disprot_spmnet.metrics import KEY_METRICS, compute_metrics  # noqa: E402
from disprot_spmnet.pipeline import features_for, load_data, load_protocol_split, run_dir  # noqa: E402
from disprot_spmnet.train import load_checkpoint, predict, train_model  # noqa: E402

import torch  # noqa: E402


def run_one(cfg, name, spec, data, protocol, seeds, force=False, max_samples=None):
    x = features_for(cfg, spec, data)
    split = load_protocol_split(cfg, data, protocol)
    if max_samples:                                  # quick smoke runs
        split = tuple(s[:max_samples] for s in split)
    out = run_dir(cfg, protocol, name)
    os.makedirs(out, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    per_seed = {}
    for seed in seeds:
        ckpt = os.path.join(out, f"seed_{seed}.pt")
        print(f"[{name} | {protocol} | seed {seed}]")
        if os.path.exists(ckpt) and not force:
            model, _ = load_checkpoint(cfg, ckpt, device)
            print("  checkpoint found, skipping training")
        else:
            model, _ = train_model(cfg, spec, data, x, split, seed, ckpt, device)
        loader = make_loader(data, x, split[2], cfg["train"]["batch_size"])
        P = predict(model, loader, data, device, cfg["train"]["amp"], collect_aux=spec.get("block") == "spm")
        np.savez_compressed(os.path.join(out, f"pred_seed_{seed}.npz"), **P)
        if "pred8" in P:
            per_seed[seed] = compute_metrics(P, n_bins=cfg["evaluation"]["ece_bins"])
            print("  test " + "  ".join(f"{k} {per_seed[seed][k]:.4f}" for k in KEY_METRICS if k in per_seed[seed]))

    if per_seed:
        keys = list(next(iter(per_seed.values())))
        summary = {k: {"mean": float(np.mean([m[k] for m in per_seed.values()])),
                       "std": float(np.std([m[k] for m in per_seed.values()]))} for k in keys}
        with open(os.path.join(out, "metrics.json"), "w") as f:
            json.dump({"model": name, "protocol": protocol, "spec": spec, "per_seed": per_seed, "summary": summary},
                      f, indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--model", action="append", default=[])
    ap.add_argument("--group", choices=list(GROUPS), action="append", default=[])
    ap.add_argument("--protocol", choices=["accession", "cluster"], default=None)
    ap.add_argument("--seeds", type=int, nargs="+", default=None)
    ap.add_argument("--max-epochs", type=int, default=None)
    ap.add_argument("--max-samples", type=int, default=None, help="cut every set (debugging only)")
    ap.add_argument("--output-dir", default=None)
    ap.add_argument("--force", action="store_true", help="retrain even if a checkpoint exists")
    a = ap.parse_args()

    overrides = {}
    if a.max_epochs:
        overrides["train.max_epochs"] = a.max_epochs
    if a.output_dir:
        overrides["output_dir"] = a.output_dir
    cfg = load_config(a.config, overrides)
    protocol = a.protocol or cfg["split"]["protocol"]
    seeds = a.seeds if a.seeds is not None else cfg["train"]["seeds"]

    registry = all_experiments()
    todo = {}
    for g in a.group:
        todo.update(GROUPS[g])
    for m in a.model:
        if m not in registry:
            sys.exit(f"unknown model '{m}'. Known: {', '.join(registry)}")
        todo[m] = registry[m]
    if not todo:
        todo = {"DisProt-SpMNet": registry["DisProt-SpMNet"]}

    data = load_data(cfg)
    print("dataset:", data.summary())
    for name, spec in todo.items():
        run_one(cfg, name, spec, data, protocol, seeds, a.force, a.max_samples)


if __name__ == "__main__":
    main()
