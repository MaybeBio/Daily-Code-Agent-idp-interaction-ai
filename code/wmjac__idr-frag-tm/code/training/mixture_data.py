"""
Training data and pressure prediction shared by train_mlp.py and train_pw.py.

Input format
------------
Each data split is given as three .npy files, one row per mixture of n species:
  seq      .npy : (N, n) array of amino-acid sequences (strings)
  conc     .npy : (N, n) array of concentrations
  pressure .npy : (N,) array of osmotic pressures
All sequences must have the same length (<= 50). A mixture with fewer than n species can be padded
with any sequence at c = 0. Every mixture must have a positive total concentration.

Units
-----
External units, as in eval_model.py: concentrations in (chain/nm^3), pressures in (kT/nm^3).
"""

import numpy as np
import torch

AA_INDEX_TABLE = {'M': 0, 'G': 1, 'K': 2, 'T': 3, 'R': 4, 'A': 5, 'D': 6, 'E': 7, 'Y': 8, 'V': 9,
                  'L': 10, 'Q': 11, 'W': 12, 'F': 13, 'S': 14, 'H': 15, 'N': 16, 'P': 17, 'C': 18, 'I': 19}
MAX_LEN = 50  # positional-encoding length of the encoders


# -----------------------------
# Data loading
# -----------------------------

def load_mixtures(seq_path, conc_path, pressure_path):
    """
    Load one data split and encode its sequences.

    Parameters
    ----------
    seq_path : path to .npy file, (N, n) array of sequences (strings)
    conc_path : path to .npy file, (N, n) array of concentrations (chain/nm^3)
    pressure_path : path to .npy file, (N,) array of osmotic pressures (kT/nm^3)

    Returns
    -------
    X : (N, n, L+1) float32
        AA token indices in X[..., :L], concentrations in X[..., L].
    y : (N, 1) float32
        Osmotic pressures.
    """
    seqs = np.load(seq_path, allow_pickle=False).astype(str)
    concs = np.load(conc_path, allow_pickle=False).astype(np.float64)
    P = np.load(pressure_path, allow_pickle=False).astype(np.float64).reshape(-1)
    if seqs.ndim != 2 or concs.shape != seqs.shape or P.shape != (seqs.shape[0],):
        raise ValueError(f"expected seq (N, n), conc (N, n), pressure (N,); "
                         f"got {seqs.shape}, {concs.shape}, {P.shape}")
    if (concs < 0).any():
        raise ValueError(f"{conc_path}: negative concentration")
    c_tot = concs.sum(axis=1)
    if (c_tot <= 0).any():
        bad = np.flatnonzero(c_tot <= 0)
        raise ValueError(f"{conc_path}: {len(bad)} mixture(s) with zero total concentration "
                         f"(first at row {bad[0]}); the loss is normalised by c_tot")

    # Encode each distinct sequence once
    unique, inverse = np.unique(seqs, return_inverse=True)
    L = len(unique[0])
    if L > MAX_LEN or any(len(s) != L for s in unique):
        raise ValueError(f"{seq_path}: sequences must share one length <= {MAX_LEN}")
    try:
        tokens_unique = np.vectorize(AA_INDEX_TABLE.__getitem__)(np.array([list(s) for s in unique]))
    except KeyError as exc:
        raise ValueError(f"{seq_path}: unknown amino acid {exc}") from None
    tokens = tokens_unique[inverse.reshape(seqs.shape)]  # (N, n, L)

    X = np.concatenate([tokens, concs[:, :, None]], axis=2).astype(np.float32)
    return X, P.astype(np.float32)[:, None]


# -----------------------------
# Model pressure and loss
# -----------------------------

def pressure(model, X):
    """
    Osmotic pressure P = c_tot + P_ex of a batch of mixtures, with P_ex from the decoder model.model3.

    Parameters
    ----------
    model : integrated_fe_predictor of fe_predictor_tf_linc_meanz or fe_predictor_tf_pw_size1
    X : (B, n, L+1) tensor, as returned by load_mixtures

    Returns
    -------
    P : (B, 1) tensor (kT/nm^3)
    """
    b, n, lp1 = X.shape
    tokens = X[:, :, :-1].long().reshape(b * n, lp1 - 1)
    latents = model.model1(tokens).view(b, n, -1)
    concs = X[:, :, -1:]
    _, P_ex, _, _ = model.model3((concs * latents).sum(dim=1), grad_out=True, hessian_out=False)
    return concs.sum(dim=1) + P_ex


def mse_pc(P_pred, P_true, X):
    """
    Mean squared error of P / c_tot over a batch.

    Parameters
    ----------
    P_pred, P_true : (B, 1) tensors (kT/nm^3)
    X : (B, n, L+1) tensor; concentrations are read from X[..., -1]
    """
    c_tot = X[:, :, -1].sum(dim=1, keepdim=True)
    return torch.square((P_pred - P_true) / c_tot).mean()
