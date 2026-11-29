"""
Compare latent mean embeddings across dimensionalities (PAD-only) to the max dimension.

We load one or more ztilde .npy files, each of shape (n_models, n_points, d), where d is the
latent dimension for that file. For each d we compute:
  - Mean embedding M_d over models
  - Within-model RMSD (global) around M_d

Then, for every d < Dmax, we produce the "M_d versus M_d_{max} comparison":
compare M_d (zero-padded up to Dmax) against M_Dmax, in R^{Dmax}.

For each row we report:
  - RMSD before Procrustes
  - RMSD after Procrustes
  - RMSD within model at dimension d
  - RMSD within model at dimension Dmax
  - Normalized RMSD before Procrustes
  - Normalized RMSD after Procrustes

Normalization is kept exactly as in the original script:
  norm = rmsd / sqrt(within_d^2 + within_D^2)
"""

import argparse
import numpy as np
from typing import Dict, Tuple, List


# ------------------------- utilities -------------------------

def within_model_rmsd(ztilde: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Compute mean embedding and within-model RMSD.

    Parameters
    ----------
    ztilde : (n_models, n_points, d)

    Returns
    -------
    M : (n_points, d)
        Mean embedding.
    within_global : float
        sqrt(mean_{models,points} ||z - M||^2)
    """
    if ztilde.ndim != 3:
        raise ValueError("ztilde must have shape (n_models, n_points, d)")

    M = np.mean(ztilde, axis=0)
    diffs = ztilde - M[None, :, :]
    sq = np.sum(diffs**2, axis=-1)
    within_global = float(np.sqrt(np.mean(sq)))
    return M, within_global


def procrustes_rmsd(X: np.ndarray, Y: np.ndarray) -> Tuple[float, float]:
    """
    Compute RMSD before and after orthogonal Procrustes alignment.

    X, Y : (n_points, k) arrays in the same dimension k
    """
    if X.shape != Y.shape:
        raise ValueError(f"X and Y must have same shape, got {X.shape} vs {Y.shape}")

    diffs = X - Y
    rmsd_raw = float(np.sqrt(np.mean(np.sum(diffs**2, axis=1))))

    # Orthogonal Procrustes: find R that minimizes ||X R - Y||_F with R orthogonal
    C = X.T @ Y
    U, _, Vt = np.linalg.svd(C, full_matrices=False)
    R = U @ Vt

    X_aligned = X @ R
    diffs_aligned = X_aligned - Y
    rmsd_aligned = float(np.sqrt(np.mean(np.sum(diffs_aligned**2, axis=1))))

    return rmsd_raw, rmsd_aligned


def normalize(rmsd: float, within_d: float, within_D: float) -> float:
    denom = np.sqrt(within_d**2 + within_D**2)
    if denom == 0:
        return np.inf if rmsd > 0 else 0.0
    return float(rmsd / denom)


# ------------------------- comparisons -------------------------

def pad_to_Dmax(M_d: np.ndarray, Dmax: int) -> np.ndarray:
    """Zero-pad M_d (n_points, d) into R^{Dmax}."""
    d = M_d.shape[1]
    if d > Dmax:
        raise ValueError(f"Cannot pad from d={d} to smaller Dmax={Dmax}")
    M_pad = np.zeros((M_d.shape[0], Dmax), dtype=M_d.dtype)
    M_pad[:, :d] = M_d
    return M_pad


def compare_Md_vs_MDmax(M_d: np.ndarray, M_Dmax: np.ndarray, within_d: float, within_Dmax: float) -> Dict[str, float]:
    """Main: compare padded M_d to M_Dmax (both in R^{Dmax})."""
    Dmax = M_Dmax.shape[1]
    M_d_pad = pad_to_Dmax(M_d, Dmax)

    rmsd_raw, rmsd_aligned = procrustes_rmsd(M_d_pad, M_Dmax)
    return {
        "rmsd_raw": rmsd_raw,
        "rmsd_aligned": rmsd_aligned,
        "within_d": within_d,
        "within_D": within_Dmax,
        "norm_raw": normalize(rmsd_raw, within_d, within_Dmax),
        "norm_aligned": normalize(rmsd_aligned, within_d, within_Dmax),
    }


# ------------------------- output -------------------------

HEADER = (
    "  d "
    "   rmsd_raw   rmsd_aligned   within_d   within_D   norm_raw   norm_aligned"
)


def format_row(d: int, r: Dict[str, float]) -> str:
    return (
        f"{d:3d}  "
        f"{r['rmsd_raw']:9.6f}  "
        f"{r['rmsd_aligned']:12.6f}  "
        f"{r['within_d']:9.6f}  "
        f"{r['within_D']:9.6f}  "
        f"{r['norm_raw']:9.6f}  "
        f"{r['norm_aligned']:12.6f}"
    )


def write_section(title: str, rows: List[str], out_path: str | None):
    print()
    print(title)
    print(HEADER)
    for row in rows:
        print(row)

    if out_path is not None:
        with open(out_path, "w") as f:
            f.write(HEADER + "\n")
            for row in rows:
                f.write(row + "\n")


# ------------------------- main -------------------------

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("ztilde_paths", nargs="+", help="Paths to ztilde .npy files")
    parser.add_argument("--out-main", type=str, default=None,
                        help="Write 'M_d versus M_d_{max}' results to this file")
    args = parser.parse_args()

    means_by_d: Dict[int, np.ndarray] = {}
    within_by_d: Dict[int, float] = {}

    for path in args.ztilde_paths:
        ztilde = np.load(path)
        M, within = within_model_rmsd(ztilde)
        d = M.shape[1]
        means_by_d[d] = M
        within_by_d[d] = within

    dims = sorted(means_by_d.keys())
    if len(dims) == 0:
        raise ValueError("No inputs loaded. Provide at least one ztilde .npy file.")

    Dmax = dims[-1]
    M_Dmax = means_by_d[Dmax]
    within_Dmax = within_by_d[Dmax]

    # -------- M_d vs M_Dmax (PAD-only) --------
    main_rows: List[str] = []
    for d in dims:
        if d == Dmax:
            continue
        r = compare_Md_vs_MDmax(
            means_by_d[d],
            M_Dmax,
            within_by_d[d],
            within_Dmax,
        )
        main_rows.append(format_row(d, r))

    write_section(
        "=== M_d versus M_d_{max} comparison. ===",
        main_rows,
        args.out_main,
    )


if __name__ == "__main__":
    main()
