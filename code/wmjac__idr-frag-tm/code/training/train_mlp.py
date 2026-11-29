#!/usr/bin/env python3
r"""
Train one MLP model (fe_predictor_tf_linc_meanz) on osmotic-pressure data.

Example:
    python3 train_mlp.py \
        --train-seq ../sample_training_data/train_seq.npy \
        --train-conc ../sample_training_data/train_conc.npy \
        --train-pressure ../sample_training_data/train_pressure.npy \
        --val-seq ../sample_training_data/val_seq.npy \
        --val-conc ../sample_training_data/val_conc.npy \
        --val-pressure ../sample_training_data/val_pressure.npy \
        --out model/bestm/model.pth

The checkpoint with the lowest validation loss is written to --out. All checkpoints in <dir>/bestm/
(one or more, e.g., trained with different seeds or data splits) are evaluated as an ensemble with
    python3 ../models/eval_model.py --module-name fe_predictor_tf_linc_meanz --model-path <dir>
"""

import argparse
import os
import sys

import numpy as np
import torch
from torch.utils.data import DataLoader, TensorDataset

# eval_model.py and the model modules live in ../models
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "models"))
import fe_predictor_tf_linc_meanz as model_fn
from mixture_data import load_mixtures, mse_pc, pressure


# -----------------------------
# CLI
# -----------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Train one MLP model (fe_predictor_tf_linc_meanz) on osmotic-pressure data.")
    for split, name in (("train", "training"), ("val", "validation")):
        p.add_argument(f"--{split}-seq", type=str, required=True,
                       help=f"Path to .npy file containing (N, n) array of {name} sequences (strings)")
        p.add_argument(f"--{split}-conc", type=str, required=True,
                       help=(f"Path to .npy file containing (N, n) array of {name} concentrations "
                             "(chain/nm^3)"))
        p.add_argument(f"--{split}-pressure", type=str, required=True,
                       help=f"Path to .npy file containing (N,) array of {name} pressures (kT/nm^3)")
    p.add_argument("--out", type=str, default="params.pth",
                   help="Path to write the best-validation checkpoint (.pth)")
    p.add_argument("--zdim", type=int, default=10,
                   help="Latent dimension d")
    p.add_argument("--batch-size", type=int, default=2048,
                   help="Mixtures per training batch")
    p.add_argument("--lr", type=float, default=1e-3,
                   help="Learning rate after warmup")
    p.add_argument("--warmup-epochs", type=int, default=100,
                   help="Epochs of linear learning-rate warmup")
    p.add_argument("--max-epochs", type=int, default=20000,
                   help="Maximum number of training epochs")
    p.add_argument("--patience", type=int, default=500,
                   help="Stop after this many epochs without a validation improvement > 1e-4")
    p.add_argument("--seed", type=int, default=0,
                   help="RNG seed")
    p.add_argument("--log-every", type=int, default=50,
                   help="Print losses every this many epochs")
    return p.parse_args()


# -----------------------------
# Main
# -----------------------------

def main():
    args = parse_args()
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    # Load training and validation data
    X_train, y_train = load_mixtures(args.train_seq, args.train_conc, args.train_pressure)
    X_val, y_val = load_mixtures(args.val_seq, args.val_conc, args.val_pressure)
    print(f"train {X_train.shape}  val {X_val.shape}  device {device}", flush=True)

    train_loader = DataLoader(TensorDataset(torch.from_numpy(X_train), torch.from_numpy(y_train)),
                              batch_size=args.batch_size, shuffle=True)
    val_loader = DataLoader(TensorDataset(torch.from_numpy(X_val), torch.from_numpy(y_val)),
                            batch_size=args.batch_size)

    # Model and optimizer, with linear warmup of the learning rate (stepped per batch)
    model = model_fn.integrated_fe_predictor(args.zdim).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=args.lr)
    warmup_steps = args.warmup_epochs * len(train_loader)
    scheduler = torch.optim.lr_scheduler.LambdaLR(
        optimizer, lambda step: min(1.0, (step + 1) / warmup_steps))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    best_val, best_epoch = float("inf"), -1
    for epoch in range(args.max_epochs):
        # Training
        model.train()
        train_losses = []
        for xb, yb in train_loader:
            xb, yb = xb.to(device), yb.to(device)
            loss = mse_pc(pressure(model, xb), yb, xb)
            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=1.0)
            optimizer.step()
            scheduler.step()
            train_losses.append(loss.item())

        # Validation; keep the best checkpoint
        model.eval()
        with torch.no_grad():
            val_loss = np.mean([mse_pc(pressure(model, xb.to(device)), yb.to(device), xb.to(device)).item()
                                for xb, yb in val_loader])

        if val_loss < best_val - 1e-4:
            best_val, best_epoch = val_loss, epoch
            torch.save(model.state_dict(), args.out)
        if epoch % args.log_every == 0:
            print(f"epoch {epoch}  train {np.mean(train_losses):.5f}  val {val_loss:.5f}  "
                  f"best {best_val:.5f} @ {best_epoch}", flush=True)

        # Early stopping
        if epoch - best_epoch >= args.patience:
            break

    print(f"best val {best_val:.5f} at epoch {best_epoch}; saved {args.out}")


if __name__ == "__main__":
    main()
