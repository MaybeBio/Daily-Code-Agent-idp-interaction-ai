"""
Monte Carlo estimation of the induced L²(ρ) metric on latent mixture space
and its associated canonical latent transformation.

Mathematical setting
--------------------
Each sequence i is mapped by a trained model m ∈ {1,…,NUM_MODELS} to a latent vector
    z_{m,i} ∈ ℝ^d.

A mixture is defined by nonnegative concentrations {c_i} with total
    c_tot = ∑_i c_i,
and composition variables
    p_i = c_i / c_tot,
so that the mixture latent is
    x_m = ∑_i c_i z_{m,i} = c_tot ⟨z_m⟩,
    ⟨z_m⟩ = ∑_i p_i z_{m,i}.

The excess-free-energy-density function Ψ_m(x) is analytic, satisfies
    Ψ_m(0) = 0,   ∇Ψ_m(0) = 0,
and induces per-sequence excess chemical potentials
    μ_ex,m,i(x) = ∇Ψ_m(x) · z_{m,i}.

We define a model-specific metric on latent space by the L²(ρ) norm
    ||μ_ex,m,i||²_{L²(ρ)} = z_{m,i}ᵀ M_m z_{m,i},
where
    M_m = ∫ d x ρ(x) ∇Ψ_m(x) ∇Ψ_m(x)ᵀ,
and ρ(x) is a prior over mixtures.

Mixture prior
-------------
The prior factorizes as
    ρ(x) = p(c_tot) p(p),
with
    c_tot ~ Uniform(0, c_tot,max],
    p ~ Dirichlet(α,…,α),   α = A_total / n,
where n is the number of sequences and A_total = O(1) controls sparsity.
In the large-n limit this yields sparse mixtures with O(1) effective
cardinality.

Sampling of p is performed via a truncated stick-breaking (GEM) construction:
    v_k ~ Beta(1, A_total),
    w_k = v_k ∏_{j<k} (1 - v_j),
truncated when remaining mass < eps_mass and with an optional cap on the
number of components. Weights are assigned to randomly chosen sequence
indices.

Monte Carlo estimation
----------------------
M_m is estimated by Monte Carlo sampling from ρ(x):
1. Sample c_tot and a sparse composition {p_k}.
2. Form x_m = c_tot ∑_k p_k z_{m,k}.
3. Evaluate g_m = ∇Ψ_m(x_m).
4. Accumulate g_m g_mᵀ and average over samples.

Batching is used to provide convergence diagnostics and batch-means
standard errors.

Latent transformation
---------------------
For each model m, the principal symmetric PSD square root
    A_m = M_m^{1/2}
is computed (unique with nonnegative eigenvalues). This defines transformed
latent coordinates
    z̃_{m,i} = z_{m,i} A_mᵀ,
for which
    ||z̃_{m,i}||² = z_{m,i}ᵀ M_m z_{m,i} = ||μ_ex,m,i||²_{L²(ρ)}.

Scope
-----
This file implements only:
- Monte Carlo estimation of M_m under the specified Dirichlet–uniform prior,
- construction of the unique PSD square root A_m,
- transformation of latent coordinates z → z̃.

Cross-model alignment, choice of a global canonical basis, and downstream
analysis are handled in separate scripts.
"""

from __future__ import annotations

import argparse
import math
import os
import sys
from typing import Dict, List, Tuple

import numpy as np

# eval_model.py and the model modules live in ../models
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "models"))
from eval_model import IDPMixtureModel
from mixture_distribution import sample_sparse_dirichlet_composition
from sampling_utilities import OnlineMoments


# -----------------------------
# PSD square root (unique symmetric PSD)
# -----------------------------

def principal_psd_sqrt(M: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Principal PSD square root of symmetric PSD matrix M:
      A = Q diag(sqrt(lam_+)) Q^T, unique with eigenvalues >= 0.
    Returns (A, lam_clipped).
    """
    M = 0.5 * (M + M.T)
    lam, Q = np.linalg.eigh(M)
    lam = np.maximum(lam, 0.0)  # clip tiny negatives from MC / numerics
    A = (Q * np.sqrt(lam)) @ Q.T
    A = 0.5 * (A + A.T)
    return A, lam


# -----------------------------
# Monte Carlo estimation of induced metric M (with diagnostics + mixture stats)
# -----------------------------

def estimate_M_and_report(
    model: IDPMixtureModel,
    seq_arr: np.ndarray,          # (n,) strings
    A_total: float,
    c_tot_max: float,
    num_samples: int,
    batch_size: int,
    eps_mass: float,
    max_components: int,
    eps_effective: float,
    rng: np.random.Generator,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Dict[str, object]]:
    """
    Returns:
      M_hat: (NUM_MODELS, d, d)
      A_hat: (NUM_MODELS, d, d) principal PSD sqrt per model
      Z_tilde: (NUM_MODELS, n, d) transformed latent coordinates of seq_arr
      stats: dict of mixture & convergence statistics
    """
    # Equal-size batches, so that averaging the batch means weights every sample equally in M_hat
    assert num_samples % batch_size == 0, (
        f"num_samples={num_samples} must be divisible by batch_size={batch_size} "
        "so that every batch has equal weight in M_hat")

    # Precompute ztilde for all sequences: (NUM_MODELS, n, d)
    NUM_MODELS = model.NUM_MODELS
    Z = model.eval_aligned_latent_space_from_sequence(seq_arr)
    if Z.ndim != 3 or Z.shape[0] != NUM_MODELS:
        raise RuntimeError(f"Unexpected Z shape {Z.shape}; expected (NUM_MODELS, n, d).")
    _, N, d = Z.shape

    # Batch storage for SE diagnostics
    num_batches = int(math.ceil(num_samples / batch_size))
    M_batches = np.zeros((num_batches, NUM_MODELS, d, d), dtype=np.float64)

    # Mixture stats over samples
    ctot_stats = OnlineMoments()
    K_stats = OnlineMoments()
    m_stats = OnlineMoments()
    w1_stats = OnlineMoments()
    w2_stats = OnlineMoments()

    # Histograms (keep modest size)
    m_hist: Dict[int, int] = {}
    K_hist: Dict[int, int] = {}

    # Running diagnostics per batch
    fro_running: List[np.ndarray] = []
    eigmin_running: List[np.ndarray] = []
    eigmax_running: List[np.ndarray] = []

    print(f"MC setup: n={N}, d={d}, samples={num_samples}, batches={num_batches}, batch_size={batch_size}")
    print(f"Mixture prior: c_tot ~ Uniform(0,{c_tot_max}], composition ~ sparse Dirichlet approx GEM(A={A_total})")

    done = 0
    for b in range(num_batches):
        n_this = min(batch_size, num_samples - done)
        done += n_this

        M_b = np.zeros((NUM_MODELS, d, d), dtype=np.float64)

        for _ in range(n_this):
            c_tot = float(rng.random() * c_tot_max)
            idx, p = sample_sparse_dirichlet_composition(
                n=N, A=A_total, eps_mass=eps_mass, max_components=max_components, rng=rng
            )

            # mixture statistics
            ctot_stats.update(c_tot)
            K = int(len(p))
            K_stats.update(K)
            K_hist[K] = K_hist.get(K, 0) + 1

            # effective cardinality at eps_effective
            m_eff = int((p > eps_effective).sum())
            m_stats.update(m_eff)
            m_hist[m_eff] = m_hist.get(m_eff, 0) + 1

            # top weights stats
            p_sorted = np.sort(p)[::-1]
            w1_stats.update(float(p_sorted[0]))
            w2_stats.update(float(p_sorted[1]) if p_sorted.size > 1 else 0.0)

            # composition-weighted average ztilde: (NUM_MODELS, d)
            zbar = np.einsum("mkd,k->md", Z[:, idx, :], p)

            # x_m = c_tot * zbar[m]
            X = (c_tot * zbar)[:, None, :]   # (NUM_MODELS, 1, d)

            out = model.eval_fe_from_aligned_latent_space(X)
            grads = out.grad_fe_ex           # (NUM_MODELS, 1, d)
            if grads.shape != (NUM_MODELS, 1, d):
                raise RuntimeError(f"Unexpected grad shape {grads.shape}; expected ({NUM_MODELS}, 1, {d}).")

            grads = grads[:, 0, :]           # (NUM_MODELS, d)

            for m in range(NUM_MODELS):
                g = grads[m].astype(np.float64, copy=False)
                M_b[m] += np.outer(g, g)

        M_b /= float(n_this)
        M_b = 0.5 * (M_b + np.transpose(M_b, (0, 2, 1)))
        M_batches[b] = M_b

        # Running mean
        M_run = M_batches[: b + 1].mean(axis=0)

        fro = np.array([np.linalg.norm(M_run[m], ord="fro") for m in range(NUM_MODELS)], dtype=float)
        eigmin = np.array([np.linalg.eigvalsh(M_run[m]).min() for m in range(NUM_MODELS)], dtype=float)
        eigmax = np.array([np.linalg.eigvalsh(M_run[m]).max() for m in range(NUM_MODELS)], dtype=float)

        fro_running.append(fro)
        eigmin_running.append(eigmin)
        eigmax_running.append(eigmax)

        print(
            f"[batch {b+1:3d}/{num_batches}] "
            f"||M||_F={np.round(fro, 4)} "
            f"eig_min={np.round(eigmin, 6)} "
            f"eig_max={np.round(eigmax, 4)}"
        )

    M_hat = M_batches.mean(axis=0)

    # Batch-means SE diagnostics for ||M||_F
    fro_per_batch = np.array([[np.linalg.norm(M_batches[b, m], ord="fro") for m in range(NUM_MODELS)]
                              for b in range(num_batches)], dtype=float)
    fro_mean = fro_per_batch.mean(axis=0)
    fro_se = fro_per_batch.std(axis=0, ddof=1) / math.sqrt(num_batches) if num_batches > 1 else np.full(NUM_MODELS, np.nan)

    print("\n=== Convergence diagnostics (batch-means) ===")
    for m in range(NUM_MODELS):
        rel = fro_se[m] / (fro_mean[m] + 1e-30)
        print(f"model {m}: ||M||_F = {fro_mean[m]:.6g} ± {fro_se[m]:.3g}  (rel {rel:.3g})")

    # Compute unique PSD square roots A_m
    A_hat = np.zeros_like(M_hat)
    lam_summary = np.zeros((NUM_MODELS, d), dtype=float)
    for m in range(NUM_MODELS):
        A_m, lam = principal_psd_sqrt(M_hat[m])
        A_hat[m] = A_m
        lam_summary[m] = lam

    print("\n=== Eigenvalue summary of M_hat (clipped only when taking sqrt) ===")
    for m in range(NUM_MODELS):
        lam_raw = np.linalg.eigvalsh(0.5 * (M_hat[m] + M_hat[m].T))
        print(f"model {m}: eig(M) min={lam_raw.min():.6g}, max={lam_raw.max():.6g}")

    # Mixture statistics summary
    total_samples = ctot_stats.n
    def _topk_hist(hist: Dict[int, int], k: int = 12) -> List[Tuple[int, float]]:
        items = sorted(hist.items(), key=lambda kv: (-kv[1], kv[0]))[:k]
        return [(m, cnt / total_samples) for m, cnt in items]

    stats: Dict[str, object] = {
        "n": N,
        "d": d,
        "num_samples": total_samples,
        "A_total": A_total,
        "c_tot_max": c_tot_max,
        "eps_effective": eps_effective,
        "ctot": {"mean": ctot_stats.mean, "std": ctot_stats.std, "min": ctot_stats.minv, "max": ctot_stats.maxv},
        "K_active": {"mean": K_stats.mean, "std": K_stats.std, "min": K_stats.minv, "max": K_stats.maxv},
        "m_effective": {"mean": m_stats.mean, "std": m_stats.std, "min": m_stats.minv, "max": m_stats.maxv},
        "w1": {"mean": w1_stats.mean, "std": w1_stats.std, "min": w1_stats.minv, "max": w1_stats.maxv},
        "w2": {"mean": w2_stats.mean, "std": w2_stats.std, "min": w2_stats.minv, "max": w2_stats.maxv},
        "m_hist_top": _topk_hist(m_hist),
        "K_hist_top": _topk_hist(K_hist),
        "fro_running": np.asarray(fro_running),
        "eigmin_running": np.asarray(eigmin_running),
        "eigmax_running": np.asarray(eigmax_running),
        "lam_clipped_for_sqrt": lam_summary,
    }

    print("\n=== Empirical mixture statistics seen during sampling ===")
    print(f"Samples: {total_samples}")
    print(f"c_tot: mean={ctot_stats.mean:.6g}, std={ctot_stats.std:.6g}, min={ctot_stats.minv:.6g}, max={ctot_stats.maxv:.6g}")
    print(f"K (#stick weights): mean={K_stats.mean:.4g}, std={K_stats.std:.4g}, min={K_stats.minv:.0f}, max={K_stats.maxv:.0f}")
    print(f"m_eff (#weights > eps={eps_effective}): mean={m_stats.mean:.4g}, std={m_stats.std:.4g}, min={m_stats.minv:.0f}, max={m_stats.maxv:.0f}")
    print(f"top weight w1: mean={w1_stats.mean:.4g}, std={w1_stats.std:.4g} (min={w1_stats.minv:.4g}, max={w1_stats.maxv:.4g})")
    print(f"2nd weight w2: mean={w2_stats.mean:.4g}, std={w2_stats.std:.4g} (min={w2_stats.minv:.4g}, max={w2_stats.maxv:.4g})")

    print("\nTop m_eff probabilities (by frequency):")
    for m_val, p in stats["m_hist_top"]:
        print(f"  P(m_eff={m_val}) ≈ {p:.4f}")

    print("\nTop K probabilities (by frequency):")
    for K_val, p in stats["K_hist_top"]:
        print(f"  P(K={K_val}) ≈ {p:.4f}")

    Z_tilde = np.einsum("mnd,mde->mne", Z, A_hat)

    return M_hat, A_hat, Z_tilde, stats


def compute_ztilde_from_sequences(
    model: IDPMixtureModel,
    seq_arr: np.ndarray,     # (n,) strings
    A_hat: np.ndarray,       # (NUM_MODELS, d, d)
) -> np.ndarray:
    """
    Compute ztilde for the provided sequences using the given A_hat.

    Returns:
      Z_tilde: (NUM_MODELS, n, d)
    """
    if seq_arr.ndim != 1:
        raise ValueError(f"Expected 1D array of sequences (strings), got shape {seq_arr.shape}.")

    Z = model.eval_aligned_latent_space_from_sequence(seq_arr)  # (NUM_MODELS, n, d)
    if Z.ndim != 3:
        raise RuntimeError(f"Unexpected Z shape {Z.shape}; expected (NUM_MODELS, n, d).")

    NUM_MODELS, n, d = Z.shape

    if A_hat.shape != (NUM_MODELS, d, d):
        raise ValueError(
            f"A_hat shape mismatch: got {A_hat.shape}, expected ({NUM_MODELS}, {d}, {d})."
        )

    Z_tilde = np.einsum("mnd,mde->mne", Z, A_hat)
    return Z_tilde


# -----------------------------
# CLI
# -----------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Monte Carlo estimate of M and PSD A for IDP mixture model.")
    p.add_argument("--model-path", type=str, required=True,
                   help="Model directory containing bestm/ with NUM_MODELS checkpoints")
    p.add_argument("--sequence-input-path", type=str, required=True,
                   help="Path to .npy file containing 1D array of sequences (strings)")
    p.add_argument("--A-output-path", type=str, required=True,
                   help="Path to write A matrices as .npy, shape (NUM_MODELS, d, d)")
    p.add_argument("--ztilde-output-path", type=str, required=True,
                   help="Path to write ztilde array as .npy with shape (NUM_MODELS, n, d)")
    p.add_argument("--Dirichlet-A", type=float, required=True,
                   help="Total concentration parameter A for symmetric Dirichlet alpha=A/n (sparse if small)")
    p.add_argument("--module-name", type=str, default="fe_predictor_tf_linc_meanz",
                   help="Python module providing integrated_fe_predictor(zdim), e.g. fe_predictor_tf_linc_meanz")
    p.add_argument("--c-tot-max", type=float, default=0.25,
                   help="Upper bound for total concentration c_tot ~ Uniform(0, c_tot_max]")
    p.add_argument("--num-samples", type=int, default=50_000,
                   help="Total Monte Carlo samples")
    p.add_argument("--batch-size", type=int, default=2_000,
                   help="Samples per diagnostic batch (used for convergence prints & batch-means SE); "
                        "must divide --num-samples")
    p.add_argument("--eps-mass", type=float, default=1e-6,
                   help="Stick-breaking truncation when remaining mass < eps_mass")
    p.add_argument("--max-components", type=int, default=50,
                   help="Max stick-breaking components per mixture sample")
    p.add_argument("--eps-effective", type=float, default=0.01,
                   help="Threshold for effective cardinality m_eff = #{p_i > eps_effective}")
    p.add_argument("--seed", type=int, default=0,
                   help="RNG seed")
    p.add_argument("--sequence-ztilde-input-path", type=str, default=None,
                   help=("Optional path to .npy file containing 1D array of sequences (strings). "
                         "If provided, ztilde output will be computed for these sequences using the "
                         "computed A_hat, instead of the sequences from --sequence-input-path."))
    return p.parse_args()


def main() -> int:
    args = parse_args()
    rng = np.random.default_rng(args.seed)

    # Load 1D array of strings: (n,), dtype <U*>
    seq_arr = np.load(args.sequence_input_path, allow_pickle=True)
    if seq_arr.ndim != 1:
        raise ValueError("Expected 1D array of strings, got shape %s" % (seq_arr.shape,))
    n = seq_arr.shape[0]
    if n == 0:
        raise ValueError("No sequences found in input sequence file.")

    # Init model with require_alignment=False -> identity A
    model = IDPMixtureModel(
        module_name=args.module_name,
        model_path=args.model_path,
        require_alignment=False,
    )

    print(f"Loaded IDPMixtureModel: zdim={model.zdim}, aligned={model.aligned}")

    _, A_hat, Z_tilde, _ = estimate_M_and_report(
        model=model,
        seq_arr=seq_arr,
        A_total=args.Dirichlet_A,
        c_tot_max=args.c_tot_max,
        num_samples=args.num_samples,
        batch_size=args.batch_size,
        eps_mass=args.eps_mass,
        max_components=args.max_components,
        eps_effective=args.eps_effective,
        rng=rng,
    )

    # Write A matrices: shape (NUM_MODELS, d, d)
    np.save(args.A_output_path, A_hat.astype(np.float64))
    print(f"\nWrote A to: {args.A_output_path}  (shape {A_hat.shape})")

    # Optionally compute ztilde on a different sequence set (using the same A_hat).
    if args.sequence_ztilde_input_path is not None:
        seq_arr_z = np.load(args.sequence_ztilde_input_path, allow_pickle=True)
        if seq_arr_z.ndim != 1 or seq_arr_z.shape[0] == 0:
            raise ValueError(
                f"Expected non-empty 1D array of sequences in {args.sequence_ztilde_input_path}, "
                f"got shape {seq_arr_z.shape}."
            )
        Z_tilde = compute_ztilde_from_sequences(model=model, seq_arr=seq_arr_z, A_hat=A_hat)

    # Write ztilde: shape (NUM_MODELS, n, d)
    np.save(args.ztilde_output_path, Z_tilde.astype(np.float64))
    print(f"Wrote transformed ztilde to: {args.ztilde_output_path} "
          f"(shape {Z_tilde.shape}, dtype float64)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
