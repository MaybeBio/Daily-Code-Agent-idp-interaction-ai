#!/usr/bin/env python3
r"""
Train one PW model (fe_predictor_tf_pw_size1) on osmotic-pressure data.

The reference polynomial (model3.pref) and the interacting part (encoder model1 + pairwise term
model3.pint) are trained jointly, each with its own learning rate. The encoder architecture is the one
fe_predictor_tf_pw_size1 builds when it reloads a model; only the latent dimension --zdim is adjustable.

Example:
    python3 train_pw.py \
        --train-seq ../sample_training_data/train_seq.npy \
        --train-conc ../sample_training_data/train_conc.npy \
        --train-pressure ../sample_training_data/train_pressure.npy \
        --val-seq ../sample_training_data/val_seq.npy \
        --val-conc ../sample_training_data/val_conc.npy \
        --val-pressure ../sample_training_data/val_pressure.npy \
        --out-dir model/zd5_seed0

The best-validation parameters are written to <out-dir>/best_val_param_int.pth and
<out-dir>/best_val_param_nonint.pth. Out-dir names must start with zd<zdim>_. All such directories in
<dir> (one or more, e.g., trained with different seeds or data splits) are evaluated as an ensemble with
    python3 ../models/eval_model.py --module-name fe_predictor_tf_pw_size1 --model-path <dir>
"""

import argparse
import os
import sys

import numpy as np
import torch

# eval_model.py and the model modules live in ../models
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "models"))
import fe_predictor_tf_pw_size1 as model_fn
from mixture_data import load_mixtures, mse_pc, pressure


# -----------------------------
# CLI
# -----------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Train one PW model (fe_predictor_tf_pw_size1) on osmotic-pressure data.")
    for split, name in (("train", "training"), ("val", "validation")):
        p.add_argument(f"--{split}-seq", type=str, required=True,
                       help=f"Path to .npy file containing (N, n) array of {name} sequences (strings)")
        p.add_argument(f"--{split}-conc", type=str, required=True,
                       help=(f"Path to .npy file containing (N, n) array of {name} concentrations "
                             "(chain/nm^3)"))
        p.add_argument(f"--{split}-pressure", type=str, required=True,
                       help=f"Path to .npy file containing (N,) array of {name} pressures (kT/nm^3)")
    p.add_argument("--out-dir", type=str, required=True,
                   help="Directory to write best_val_param_{int,nonint}.pth; name must start with zd<zdim>_")
    p.add_argument("--zdim", type=int, default=5,
                   help="Latent dimension d, including the constant last component")
    p.add_argument("--batch-size", type=int, default=4096,
                   help="Mixtures per training batch")
    p.add_argument("--lr-int", type=float, default=1e-2,
                   help="Learning rate of the encoder and pairwise term")
    p.add_argument("--lr-nonint", type=float, default=1e-3,
                   help="Learning rate of the reference polynomial")
    p.add_argument("--max-epochs", type=int, default=50000,
                   help="Maximum number of training epochs")
    p.add_argument("--patience", type=int, default=1000,
                   help="Stop after this many epochs without a validation improvement")
    p.add_argument("--seed", type=int, default=0,
                   help="RNG seed")
    p.add_argument("--log-every", type=int, default=100,
                   help="Print losses every this many epochs")
    return p.parse_args()


# -----------------------------
# Checkpoint
# -----------------------------

def save_checkpoint(model, out_dir):
    """
    Write the model in the layout read by fe_predictor_tf_pw_size1._discover_and_load_models.

    Writes
    ------
    out_dir/best_val_param_int.pth : encoder (model1.*) and pairwise term (model2.*)
    out_dir/best_val_param_nonint.pth : reference polynomial (raw_coeffs)
    """
    sd_int = {f"model1.{k}": v for k, v in model.model1.state_dict().items()}
    sd_int.update({f"model2.{k}": v for k, v in model.model3.pint.state_dict().items()})
    torch.save(sd_int, os.path.join(out_dir, "best_val_param_int.pth"))
    torch.save(model.model3.pref.state_dict(), os.path.join(out_dir, "best_val_param_nonint.pth"))


# -----------------------------
# Main
# -----------------------------

def main():
    args = parse_args()
    # fe_predictor_tf_pw_size1 reads zdim from the directory name when reloading the model
    if not os.path.basename(os.path.normpath(args.out_dir)).startswith(f"zd{args.zdim}_"):
        raise SystemExit(f"--out-dir name must start with zd{args.zdim}_ (got {args.out_dir})")
    torch.manual_seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    # Load training and validation data
    X_train, y_train = (torch.from_numpy(a).to(device)
                        for a in load_mixtures(args.train_seq, args.train_conc, args.train_pressure))
    X_val, y_val = (torch.from_numpy(a).to(device)
                    for a in load_mixtures(args.val_seq, args.val_conc, args.val_pressure))
    print(f"train {tuple(X_train.shape)}  val {tuple(X_val.shape)}  device {device}", flush=True)

    # Model and optimizer: one learning rate for the reference polynomial, one for the rest
    model = model_fn.integrated_fe_predictor(args.zdim).to(device)
    optimizer = torch.optim.Adam([
        {"params": model.model3.pref.parameters(), "lr": args.lr_nonint},
        {"params": list(model.model1.parameters()) + list(model.model3.pint.parameters()), "lr": args.lr_int},
    ])

    os.makedirs(args.out_dir, exist_ok=True)
    best_val, best_epoch = float("inf"), -1
    N = X_train.shape[0]
    for epoch in range(args.max_epochs):
        # Training
        model.train()
        train_loss = 0.0
        perm = torch.randperm(N, device=device)
        for b in range(0, N, args.batch_size):
            idx = perm[b:b + args.batch_size]
            loss = mse_pc(pressure(model, X_train[idx]), y_train[idx], X_train[idx])
            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            optimizer.step()
            train_loss += loss.item() * len(idx) / N

        # Validation (full batch); keep the best checkpoint
        model.eval()
        with torch.no_grad():
            val_loss = mse_pc(pressure(model, X_val), y_val, X_val).item()

        if val_loss < best_val:
            best_val, best_epoch = val_loss, epoch
            save_checkpoint(model, args.out_dir)
        if epoch % args.log_every == 0:
            print(f"epoch {epoch}  train {train_loss:.5f}  val {val_loss:.5f}  "
                  f"best {best_val:.5f} @ {best_epoch}", flush=True)

        # Early stopping
        if epoch - best_epoch >= args.patience:
            break

    print(f"best val {best_val:.5f} at epoch {best_epoch}; saved {args.out_dir}")


if __name__ == "__main__":
    main()
