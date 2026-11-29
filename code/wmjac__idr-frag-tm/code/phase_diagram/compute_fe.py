#!/usr/bin/env python3
"""
Free-energy density of a binary or ternary mixture on a concentration grid.

For 2 or 3 sequences, the total free-energy density

    F(c) = sum_i c_i (ln c_i - 1) + f_ex(c)        (kT/nm^3; c in chain/nm^3)

is evaluated by every model of the ensemble on the lattice c_i = k_i * cstep, sum_i c_i <= cmax.
The ideal term uses the convention 0 ln 0 = 0. Additive constants and terms linear in c do not
affect the convex hull, so the reference state of the ideal term is immaterial.

Output (fe.npz)
---------------
  seqs      : (n,) sequences
  cstep     : lattice spacing (chain/nm^3)
  concs     : (N, n) concentrations (chain/nm^3)
  fe_models : (NUM_MODELS, N) free-energy density of each model (kT/nm^3)
  fe_mean   : (N,) ensemble-mean free-energy density (kT/nm^3), used by convex_hull.py
"""

import argparse
import os
import sys

import numpy as np
from scipy.special import xlogy

# eval_model.py and the model modules live in ../models
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "models"))
from eval_model import IDPMixtureModel


# -----------------------------
# Concentration lattice
# -----------------------------

def concentration_grid(n_components, cstep, cmax=0.25):
    """
    Every c on the lattice c_i = k_i * cstep with sum_i c_i <= cmax.

    The constraint is applied to the integer indices, so it is exact.

    Returns
    -------
    concs : (N, n_components) array (chain/nm^3)
    """
    n = int(round(cmax / cstep))
    if not np.isclose(n * cstep, cmax):
        raise ValueError(f"cmax={cmax} is not a multiple of cstep={cstep}")
    idx = np.arange(n + 1)
    grids = np.meshgrid(*([idx] * n_components), indexing="ij")
    mask = sum(grids) <= n
    return np.stack([g[mask] for g in grids], axis=1) * cstep


# -----------------------------
# Free energy
# -----------------------------

def ensemble_free_energy(model, seqs, concs, batch_size=1_000_000):
    """
    Total free-energy density of every model on the grid.

    Parameters
    ----------
    model : IDPMixtureModel
    seqs : list of n sequences (strings), all of the same length
    concs : (N, n) array of concentrations (chain/nm^3)

    Returns
    -------
    fe_models : (NUM_MODELS, N) array (kT/nm^3)
    """
    # The latent vectors of the n sequences are computed once: (NUM_MODELS, n, d)
    ztilde = model.eval_aligned_latent_space_from_sequence(seqs)

    f_ex = np.empty((model.NUM_MODELS, concs.shape[0]))
    for start in range(0, concs.shape[0], batch_size):
        c = concs[start:start + batch_size]
        x = np.einsum("bn,knd->kbd", c, ztilde)  # mixture representation, (NUM_MODELS, B, d)
        out = model.eval_fe_from_aligned_latent_space(x, grad_out=False)
        f_ex[:, start:start + batch_size] = out.fe_ex[:, :, 0]

    f_id = (xlogy(concs, concs) - concs).sum(axis=1)  # ideal term, 0 ln 0 = 0
    return f_id[None, :] + f_ex


# -----------------------------
# CLI
# -----------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Evaluate the free-energy density of a binary or ternary mixture on a concentration grid.")
    p.add_argument("--module-name", type=str, default="fe_predictor_tf_linc_meanz",
                   help="Model module, e.g. fe_predictor_tf_linc_meanz or fe_predictor_tf_pw_size1")
    p.add_argument("--model-path", type=str, required=True,
                   help="Model directory with the ensemble of trained models (e.g., those in trained_models)")
    p.add_argument("--seqs", type=str, nargs="+", required=True,
                   help="2 or 3 amino-acid sequences of equal length")
    p.add_argument("--cstep", type=float, default=None,
                   help="Lattice spacing (chain/nm^3); default 0.005 for 2 sequences, 0.0005 for 3")
    p.add_argument("--cmax", type=float, default=0.25,
                   help="Maximum total concentration (chain/nm^3)")
    p.add_argument("--out", type=str, default="fe.npz",
                   help="Path to write the free-energy grid (.npz)")
    p.add_argument("--device", type=str, default=None,
                   help="Torch device (e.g., cpu, cuda); default: cuda if available")
    return p.parse_args()


def main():
    args = parse_args()
    if len(args.seqs) not in (2, 3):
        raise SystemExit(f"--seqs takes 2 or 3 sequences, got {len(args.seqs)}")
    cstep = args.cstep if args.cstep is not None else (0.005 if len(args.seqs) == 2 else 0.0005)

    # Alignment does not change free energies, so the native latent space is used
    model = IDPMixtureModel(args.module_name, args.model_path, require_alignment=False, device=args.device)
    concs = concentration_grid(len(args.seqs), cstep, args.cmax)
    print(f"{model.NUM_MODELS} models, {len(args.seqs)} components, {concs.shape[0]} grid points "
          f"(cstep = {cstep:g} chain/nm^3)", flush=True)

    fe_models = ensemble_free_energy(model, args.seqs, concs)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez_compressed(args.out, seqs=np.array(args.seqs), cstep=cstep, concs=concs,
                        fe_models=fe_models, fe_mean=fe_models.mean(axis=0))
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
