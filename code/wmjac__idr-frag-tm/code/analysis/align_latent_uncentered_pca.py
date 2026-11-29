#!/usr/bin/env python3
import argparse
import numpy as np


def parse_args():
    p = argparse.ArgumentParser(
        description="Align per-model ztilde to a canonical basis using: "
                    "per-model uncentered PCA + unique sign convention, "
                    "generalized Procrustes, then canonical PCA on the mean. "
                    "Outputs aligned ztilde and a new A_aligned mapping z -> aligned ztilde."
    )
    p.add_argument("--input-A-path", type=str, required=True,
                   help="Path to input A.npy, shape (5,d,d), mapping z -> ztilde via ztilde = z @ A^T")
    p.add_argument("--input-ztilde-path", type=str, required=True,
                   help="Path to input ztilde.npy, shape (5,n,d)")

    p.add_argument("--output-ztilde-aligned", type=str, required=True,
                   help="Path to write ztilde_aligned.npy, shape (5,n,d)")
    p.add_argument("--output-A-aligned", type=str, required=True,
                   help="Path to write A_aligned.npy, shape (5,d,d), mapping z -> aligned ztilde")

    p.add_argument("--output-txt-pre", type=str, default=None,
                   help="Diagnostic text file after per-model PCA+sign (5000 lines + header)")
    p.add_argument("--output-txt-post", type=str, default=None,
                   help="Diagnostic text file after Procrustes+canonical basis (5000 lines + header)")

    p.add_argument("--num-points", type=int, default=1000,
                   help="Number of random sequence indices to dump (default 1000)")
    p.add_argument("--seed", type=int, default=0)

    p.add_argument("--max-iter", type=int, default=200,
                   help="Max iterations for generalized Procrustes")
    p.add_argument("--tol", type=float, default=1e-8,
                   help="Convergence tolerance on max Frobenius change in R")
    p.add_argument("--quiet", action="store_true",
                   help="Reduce per-iteration logging")
    return p.parse_args()


# -------------------------
# Linear algebra helpers
# -------------------------

def uncentered_pca_eigvecs(Z):
    """Return eigenvectors/eigenvalues of uncentered covariance (Z^T Z)/n, sorted descending."""
    n, d = Z.shape
    C = (Z.T @ Z) / float(n)
    C = 0.5 * (C + C.T)
    evals, evecs = np.linalg.eigh(C)
    order = np.argsort(evals)[::-1]
    return evecs[:, order], evals[order]


def pca_with_unique_signs(Z):
    """
    Uncentered PCA rotate: Zrot = Z @ V
    Unique sign convention: mean(Zrot[:,j]) >= 0 for each axis j.
    Returns:
      Zfix: (n,d) PCA-rotated and sign-fixed data
      Vfix: (d,d) PCA eigenvectors with sign flips applied to columns
      evals: (d,) eigenvalues descending
      signs: (d,) +/-1 applied per axis
    """
    V, evals = uncentered_pca_eigvecs(Z)
    Zrot = Z @ V
    axis_means = Zrot.mean(axis=0)
    signs = np.where(axis_means >= 0.0, 1.0, -1.0).astype(float)

    Zfix = Zrot * signs
    Vfix = V * signs  # equivalent to V @ diag(signs)
    return Zfix, Vfix, evals, signs


def orthogonal_procrustes_rotation(X, Y):
    """R = argmin ||X R - Y||_F s.t. R orthogonal. Uses SVD of X^T Y."""
    C = X.T @ Y
    U, _, Vt = np.linalg.svd(C, full_matrices=False)
    return U @ Vt


def generalized_procrustes(models, max_iter=200, tol=1e-8, verbose=True):
    """
    Generalized Procrustes: align K models (n,d) with orthogonal transforms only.
    Returns:
      aligned: list of K arrays (n,d), aligned[k] = models[k] @ R[k]
      R:      (K,d,d) rotations
      mean:   (n,d) mean of aligned models
    """
    K = len(models)
    n, d = models[0].shape
    for X in models:
        if X.shape != (n, d):
            raise ValueError("All models must have identical shape (n,d).")

    R = np.stack([np.eye(d) for _ in range(K)], axis=0)
    aligned = [X.copy() for X in models]

    for it in range(max_iter):
        mean = sum(aligned) / float(K)

        max_delta = 0.0
        new_aligned = []
        new_R = np.zeros_like(R)

        for k in range(K):
            Xk = models[k]
            Rk_new = orthogonal_procrustes_rotation(Xk, mean)
            max_delta = max(max_delta, np.linalg.norm(Rk_new - R[k], ord="fro"))
            new_R[k] = Rk_new
            new_aligned.append(Xk @ Rk_new)

        R = new_R
        aligned = new_aligned

        if verbose:
            rms = np.sqrt(np.mean([np.mean(np.sum((aligned[k] - mean) ** 2, axis=1)) for k in range(K)]))
            print(f"[Procrustes iter {it+1:3d}] max ||ΔR||_F={max_delta:.3e}, mean-RMSD≈{rms:.6g}")

        if max_delta < tol:
            mean = sum(aligned) / float(K)
            return aligned, R, mean, (it + 1)

    mean = sum(aligned) / float(K)
    return aligned, R, mean, max_iter


def write_diagnostic_txt(path, Z_5nd, sample_indices):
    """Write space-separated: model_index ztilde_1 ... ztilde_d for given indices."""
    K, n, d = Z_5nd.shape
    assert K == 5
    with open(path, "w") as f:
        f.write(" ".join(["model_index"] + [f"ztilde_{j+1}" for j in range(d)]) + "\n")
        for i in sample_indices:
            for m in range(5):
                row = [str(m)] + [f"{Z_5nd[m, i, j]:.6e}" for j in range(d)]
                f.write(" ".join(row) + "\n")


# -------------------------
# Main
# -------------------------

def main():
    args = parse_args()
    rng = np.random.default_rng(args.seed)

    A = np.load(args.input_A_path)
    Zt = np.load(args.input_ztilde_path)

    if A.ndim != 3 or A.shape[0] != 5 or A.shape[1] != A.shape[2]:
        raise ValueError(f"A must have shape (5,d,d). Got {A.shape}")
    if Zt.ndim != 3 or Zt.shape[0] != 5:
        raise ValueError(f"ztilde must have shape (5,n,d). Got {Zt.shape}")

    _, n, d = Zt.shape
    if A.shape[1] != d:
        raise ValueError(f"Dimension mismatch: A has d={A.shape[1]} but ztilde has d={d}")
    if args.num_points > n:
        raise ValueError(f"Requested {args.num_points} points, but n={n}")

    # Choose indices ONCE; used for both diagnostics
    sample_indices = rng.choice(n, size=args.num_points, replace=False)
    sample_indices.sort()

    # ------------------------------------------------------------
    # Step 1: per-model PCA + unique signs
    # Also keep the per-model right-multiply transform T1[m] = Vfix[m]
    # so that Z_pca[m] = Zt[m] @ T1[m]
    # ------------------------------------------------------------
    print("=== Step 1: Per-model uncentered PCA + unique sign convention ===")
    Z_pca = np.zeros_like(Zt)
    T1 = np.zeros((5, d, d), dtype=float)  # per-model PCA+sign transform in ztilde space

    for m in range(5):
        Zfix, Vfix, evals, signs = pca_with_unique_signs(Zt[m])
        Z_pca[m] = Zfix
        T1[m] = Vfix
        if not args.quiet:
            print(f"model {m}: eigval range [{evals.min():.3e}, {evals.max():.3e}], "
                  f"flipped {(signs < 0).sum()}/{d}")

    if args.output_txt_pre is not None:
        write_diagnostic_txt(args.output_txt_pre, Z_pca, sample_indices)
        print(f"Wrote pre diagnostic: {args.output_txt_pre} ({5*args.num_points} rows + header)")

    # ------------------------------------------------------------
    # Step 2: generalized Procrustes across models
    # Z_align[m] = Z_pca[m] @ R[m]
    # so T2[m] = R[m] is another per-model right-multiply transform in ztilde space.
    # ------------------------------------------------------------
    print("\n=== Step 2: Generalized Procrustes ===")
    verbose = (not args.quiet)
    aligned_list, R, mean_model, n_iter = generalized_procrustes(
        [Z_pca[m] for m in range(5)],
        max_iter=args.max_iter,
        tol=args.tol,
        verbose=verbose
    )
    Z_align = np.stack(aligned_list, axis=0)
    print(f"Procrustes completed in {n_iter} iterations.")

    # ------------------------------------------------------------
    # Step 3: final canonical basis from mean model PCA + unique signs
    # Global right-multiply transform T3 = Vmean_fix (same for all models)
    # Z_final[m] = Z_align[m] @ T3
    # ------------------------------------------------------------
    print("\n=== Step 3: Canonical basis from mean (uncentered PCA + unique signs) ===")
    mean_fix, Vmean_fix, evals_mean, signs_mean = pca_with_unique_signs(mean_model)
    if not args.quiet:
        print(f"mean: eigval range [{evals_mean.min():.3e}, {evals_mean.max():.3e}], "
              f"flipped {(signs_mean < 0).sum()}/{d}")

    Z_final = np.einsum("mnd,de->mne", Z_align, Vmean_fix)

    # Save aligned ztilde
    np.save(args.output_ztilde_aligned, Z_final.astype(np.float64))
    print(f"\nWrote ztilde_aligned to: {args.output_ztilde_aligned} (shape {Z_final.shape})")

    # Post diagnostic
    if args.output_txt_post is not None:
        write_diagnostic_txt(args.output_txt_post, Z_final, sample_indices)
        print(f"Wrote post diagnostic: {args.output_txt_post} ({5*args.num_points} rows + header)")

    # ------------------------------------------------------------
    # Compute A_aligned consistent with eval_model.py convention:
    #   ztilde = z @ A^T
    # We have additional right-multiply transforms in ztilde space:
    #   Z_final[m] = Zt[m] @ ( T1[m] @ R[m] @ Vmean_fix )
    # Let T_total[m] = T1[m] @ R[m] @ Vmean_fix.
    # Then:
    #   Z_final[m] = (z @ A[m]^T) @ T_total[m] = z @ (A[m]^T T_total[m])
    # We want:
    #   Z_final[m] = z @ (A_aligned[m])^T
    # Hence:
    #   (A_aligned[m])^T = A[m]^T @ T_total[m]
    #   A_aligned[m]     = T_total[m]^T @ A[m]
    # ------------------------------------------------------------
    T_total = np.zeros((5, d, d), dtype=float)
    A_aligned = np.zeros_like(A, dtype=float)

    for m in range(5):
        T_total[m] = T1[m] @ R[m] @ Vmean_fix
        A_aligned[m] = T_total[m].T @ A[m]

    np.save(args.output_A_aligned, A_aligned.astype(np.float64))
    print(f"Wrote A_aligned to: {args.output_A_aligned} (shape {A_aligned.shape})")

    # Quick internal consistency check (optional print)
    # Verify for a few random points that:
    #   z @ A_aligned^T == ztilde @ T_total
    # But we don't have z here, so we check:
    #   Z_final == Zt @ T_total
    max_err = 0.0
    for m in range(5):
        err = np.max(np.abs(Z_final[m] - (Zt[m] @ T_total[m])))
        max_err = max(max_err, float(err))
    print(f"Sanity check: max |Z_final - Zt@T_total| = {max_err:.3e}")

    # ------------------------------------------------------------
    # Assertion: ztilde_aligned == z @ (A_aligned)^T
    # Reconstruct z from ztilde via original A:
    #   z = ztilde @ inv(A)^T
    # ------------------------------------------------------------
    print("\n=== Asserting ztilde_aligned = z @ (A_aligned)^T ===")

    AinvT = np.zeros_like(A)
    for m in range(5):
        AinvT[m] = np.linalg.inv(A[m]).T

    # Check a few random (model, index) pairs
    num_checks = min(10, n)
    max_abs_err = 0.0

    for _ in range(num_checks):
        m = rng.integers(0, 5)
        i = rng.integers(0, n)

        # Reconstruct native z (row vector)
        z_native = Zt[m, i] @ AinvT[m]

        # Apply aligned A
        z_aligned_from_A = z_native @ A_aligned[m].T

        # Compare to directly computed aligned ztilde
        z_aligned_direct = Z_final[m, i]

        err = np.max(np.abs(z_aligned_from_A - z_aligned_direct))
        max_abs_err = max(max_abs_err, float(err))

        print(
            f"check (model {m}, index {i}): "
            f"max|Δ| = {err:.3e}"
        )

    print(f"Overall max |Δ| across checks: {max_abs_err:.3e}")

    # Hard assertion (tolerance can be tightened/loosened as needed)
    assert max_abs_err < 1e-8, (
        f"Alignment check failed: max |Δ| = {max_abs_err:.3e}"
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
