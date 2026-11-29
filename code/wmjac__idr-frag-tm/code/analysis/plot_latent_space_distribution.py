#!/usr/bin/env python3
"""Compute voxel projections from a (K,n,d) latent array and plot them (in memory).

This script is self-contained: it embeds (1) voxel/projection logic and (2) the
exact plotting logic you provided, refactored only to accept in-memory triplets.

Inputs
------
- ztilde.npy with shape (K, n, d) (typically K=5)

Outputs
-------
- Two figures (same layout/panels):
  1) Voxel *counts* using the model-averaged mean point M (log color scale)
  2) Projected average sqrt(trace(covariance)) within each projected voxel bin
     (log color scale; bins with zero or undefined values are left blank)

Notes
-----
- Voxel assignment uses the model-averaged mean M and the same indexing scheme:
    k = floor(x / h + 0.5), centers at k*h.
- For the covariance statistic:
    For each point i, compute covariance across the K models in R^d (no centering
    across points; only across models). The scalar per point is:
        s_i = sqrt( trace( Cov_k[z_k(i)] ) )
    (population covariance, ddof=0).
    Then for each 2D projection bin, average s_i over points that land in that
    (dim_x, dim_y) voxel bin.

The y-axis is forced to \tilde z_2 exactly as in your plotting code.
"""

import argparse
from typing import List, Sequence, Tuple, Optional

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from matplotlib.ticker import MultipleLocator, FuncFormatter
from matplotlib.font_manager import FontProperties

# ------------------------------------------------------------
# LaTeX rendering + label font scaling (copied)
# ------------------------------------------------------------
mpl.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    "text.latex.preamble": r"\usepackage{amsmath}",
})
_default_label_fs = FontProperties(size=mpl.rcParams["axes.labelsize"]).get_size_in_points()
LABEL_FS = 2.5 * _default_label_fs

# ------------------------------------------------------------
# Voxel + projection code (copied/adapted from align_latent_v1.py)
# ------------------------------------------------------------
def voxel_counts_from_mean(M: np.ndarray, voxel_size: float):
    """Count how many points of the mean model M fall into each voxel."""
    M = np.asarray(M)
    if M.ndim != 2:
        raise ValueError("M must be a 2D array of shape (n, d).")
    if voxel_size <= 0:
        raise ValueError("voxel_size must be positive.")

    scaled = M / voxel_size
    indices = np.floor(scaled + 0.5).astype(int)

    voxel_indices, inverse, counts = np.unique(
        indices, axis=0, return_inverse=True, return_counts=True
    )

    order = np.lexsort(voxel_indices.T[::-1])
    voxel_indices = voxel_indices[order]
    counts = counts[order]

    voxel_centers = voxel_indices.astype(float) * voxel_size

    min_indices = voxel_indices.min(axis=0)
    max_indices = voxel_indices.max(axis=0)
    index_bounds = (min_indices, max_indices)

    return voxel_indices, voxel_centers, counts, index_bounds

def project_voxel_counts_2d(voxel_indices: np.ndarray, counts: np.ndarray, dim_x: int, dim_y: int):
    """Project dD voxel counts to a 2D grid on (dim_x, dim_y)."""
    voxel_indices = np.asarray(voxel_indices)
    counts = np.asarray(counts)

    if voxel_indices.ndim != 2:
        raise ValueError("voxel_indices must be of shape (V, d)")
    if counts.ndim != 1 or counts.shape[0] != voxel_indices.shape[0]:
        raise ValueError("counts must be shape (V,) matching voxel_indices")

    V, d = voxel_indices.shape
    if not (0 <= dim_x < d and 0 <= dim_y < d):
        raise ValueError("Selected projection dimensions must be in [0, d).")

    ix = voxel_indices[:, dim_x]
    iy = voxel_indices[:, dim_y]

    min_x, max_x = ix.min(), ix.max()
    min_y, max_y = iy.min(), iy.max()

    Nx = max_x - min_x + 1
    Ny = max_y - min_y + 1

    grid = np.zeros((Nx, Ny), dtype=float)

    for k in range(V):
        gx = ix[k] - min_x
        gy = iy[k] - min_y
        grid[gx, gy] += counts[k]

    x_indices = np.arange(min_x, max_x + 1)
    y_indices = np.arange(min_y, max_y + 1)
    return grid, x_indices, y_indices

def projection_to_centers_2d_sparse(grid: np.ndarray, x_indices: np.ndarray, y_indices: np.ndarray, voxel_size: float):
    """Convert a 2D grid into sparse centers and values (only entries where grid>0)."""
    grid = np.asarray(grid)
    x_indices = np.asarray(x_indices)
    y_indices = np.asarray(y_indices)

    Nx, Ny = grid.shape
    if Nx != len(x_indices) or Ny != len(y_indices):
        raise ValueError("grid dimensions must match x_indices and y_indices.")

    nonzero = grid > 0
    nz_x, nz_y = np.nonzero(nonzero)

    x_centers = x_indices[nz_x].astype(float) * voxel_size
    y_centers = y_indices[nz_y].astype(float) * voxel_size

    centers_2d = np.column_stack([x_centers, y_centers])
    values_2d = grid[nz_x, nz_y]

    return centers_2d, values_2d

def project_point_scalar_mean_2d(
    M: np.ndarray,
    s: np.ndarray,
    dim_x: int,
    dim_y: int,
    voxel_size: float,
):
    """Project points to 2D voxel bins and compute mean(s) per projected bin.

    Voxel binning matches the dD scheme: k = floor(x/h + 0.5), center at k*h.
    """
    M = np.asarray(M)
    s = np.asarray(s)
    if M.ndim != 2:
        raise ValueError("M must be (n, d).")
    if s.ndim != 1 or s.shape[0] != M.shape[0]:
        raise ValueError("s must be (n,) aligned with rows of M.")
    if voxel_size <= 0:
        raise ValueError("voxel_size must be positive.")
    n, d = M.shape
    if not (0 <= dim_x < d and 0 <= dim_y < d):
        raise ValueError("Selected projection dimensions must be in [0, d).")

    ix = np.floor(M[:, dim_x] / voxel_size + 0.5).astype(int)
    iy = np.floor(M[:, dim_y] / voxel_size + 0.5).astype(int)

    pairs = np.column_stack([ix, iy])  # (n,2)
    uniq, inv, counts = np.unique(pairs, axis=0, return_inverse=True, return_counts=True)

    sum_s = np.bincount(inv, weights=s, minlength=uniq.shape[0])
    mean_s = sum_s / counts

    centers_2d = uniq.astype(float) * voxel_size
    return centers_2d, mean_s

# ------------------------------------------------------------
# Plotting utilities (copied from plot_latent_space_distribution.py,
# refactored to accept in-memory triplets instead of reading files)
# ------------------------------------------------------------
def triplets_to_grid(tri: np.ndarray):
    x = tri[:, 0]
    y = tri[:, 1]
    v = tri[:, 2]

    X = np.unique(x)
    Y = np.unique(y)

    xi = {val: i for i, val in enumerate(X)}
    yi = {val: i for i, val in enumerate(Y)}

    Z = np.full((len(Y), len(X)), np.nan)
    for xx, yy, vv in zip(x, y, v):
        Z[yi[yy], xi[xx]] = vv

    return X, Y, Z

def edges_from_centers(c):
    c = np.asarray(c)
    if c.size == 1:
        return np.array([c[0] - 0.5, c[0] + 0.5])
    mid = 0.5 * (c[1:] + c[:-1])
    first = c[0] - (mid[0] - c[0])
    last  = c[-1] + (c[-1] - mid[-1])
    return np.concatenate([[first], mid, [last]])

def int_formatter(x, _):
    if abs(x - round(x)) < 1e-9:
        return f"{int(round(x))}"
    return ""

def plot_main(
    triplets_list: Sequence[np.ndarray],
    dim_pairs_1based: Sequence[Tuple[int, int]],
    voxel_size: float,
    *,
    colorbar_label: str,
    log_scale: bool,
    save_path: Optional[str] = None,
    show: bool = True,
):
    """Render the multi-panel plot from in-memory triplets.

    Each element of triplets_list is an (N,3) array with columns (x_center, y_center, value),
    corresponding to a dimension pair in dim_pairs_1based.

    Behavior matches the original plotting script:
      - y-axis is forced to \tilde z_2 by swapping axes for all panels except (1,2).
      - x-axis labels follow the varying dimension per panel.
      - layout logic is the same.
    Differences:
      - choose log or linear normalization via `log_scale`.
      - singular x-span uses `voxel_size` as the natural scale.
      - optional save/show control.
    """
    if len(triplets_list) != len(dim_pairs_1based):
        raise ValueError("triplets_list and dim_pairs_1based must have the same length.")

    # ---- Load data + enforce dim 2 on y-axis
    data = []
    x_dims = []
    for (a, b), tri in zip(dim_pairs_1based, triplets_list):
        tri = np.asarray(tri, dtype=float)
        if tri.ndim != 2 or tri.shape[1] != 3:
            raise ValueError("Each triplet array must have shape (N,3).")

        if not (a == 1 and b == 2):
            tri = tri[:, [1, 0, 2]]  # swap to put dim 2 on y-axis
            x_dims.append(b)
        else:
            x_dims.append(a)

        data.append(tri)

    # ---- Global y range (rounded outward to multiples of 5)
    all_y = np.concatenate([d[:, 1] for d in data])
    ymin = 5 * np.floor(np.nanmin(all_y) / 5.0)
    ymax = 5 * np.ceil (np.nanmax(all_y) / 5.0)
    yspan = ymax - ymin if ymax > ymin else voxel_size

    # ---- Color normalization
    all_vals = np.concatenate([d[:, 2] for d in data])
    finite_vals = all_vals[np.isfinite(all_vals)]

    if log_scale:
        pos = finite_vals[finite_vals > 0]
        if pos.size == 0:
            raise ValueError("All projected values are non-positive or non-finite; cannot log-normalize.")
        norm = LogNorm(vmin=pos.min(), vmax=pos.max())
    else:
        vmax = float(np.nanmax(finite_vals)) if finite_vals.size else 0.0
        if not np.isfinite(vmax) or vmax <= 0.0:
            vmax = 1.0  # avoid singular norm; plot will be all zeros anyway
        norm = Normalize(vmin=0.0, vmax=vmax)

    # ---- Build grids
    panels = []
    xspans = []
    for tri in data:
        X, Y, Z = triplets_to_grid(tri)
        xmn = np.nanmin(tri[:, 0])
        xmx = np.nanmax(tri[:, 0])
        xspan = xmx - xmn if xmx > xmn else voxel_size
        panels.append((X, Y, Z, xmn, xmx, xspan))
        xspans.append(xspan)

    # --------------------------------------------------------
    # Layout (manual, isotropic, padded) (copied)
    # --------------------------------------------------------
    left_margin   = 0.11
    right_margin  = 0.15
    bottom        = 0.1
    top           = 0.96
    H_frac        = top - bottom

    gap_frac      = 0.014
    cb_gap_frac   = 0.06
    cb_width_frac = 0.035

    row_right = 1.0 - right_margin - cb_width_frac - cb_gap_frac
    available = (row_right - left_margin) - gap_frac * (len(dim_pairs_1based) - 1)

    # figure size (2× larger)
    fig_h_in = 8.0
    sum_ratio = sum(xs / yspan for xs in xspans)
    fig_w_in = fig_h_in * (H_frac * sum_ratio) / available

    fig = plt.figure(figsize=(fig_w_in, fig_h_in))

    fig_w, fig_h = fig.get_size_inches()
    widths = [H_frac * (xs / yspan) * (fig_h / fig_w) for xs in xspans]

    # ---- colormap (no color where no data)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("white")

    # ---- ticks
    loc5 = MultipleLocator(5)
    fmt  = FuncFormatter(int_formatter)

    xlabel_y_axes = -0.06

    x0 = left_margin
    mappable = None

    for i, ((X, Y, Z, xmn, xmx, xspan), xdim, w) in enumerate(zip(panels, x_dims, widths)):
        ax = fig.add_axes([x0, bottom, w, H_frac])

        if log_scale:
            Zm = np.ma.array(Z, mask=~np.isfinite(Z) | (Z <= 0))
        else:
            Zm = np.ma.array(Z, mask=~np.isfinite(Z))

        xedges = edges_from_centers(X)
        yedges = edges_from_centers(Y)

        mappable = ax.pcolormesh(
            xedges, yedges, Zm,
            shading="flat",
            cmap=cmap,
            norm=norm,
            antialiased=False
        )

        # Avoid singular transforms: if collapsed, show one voxel-width span
        if xmn == xmx:
            h = 0.5 * voxel_size
            ax.set_xlim(xmn - h, xmx + h)
        else:
            ax.set_xlim(xmn, xmx)

        ax.set_ylim(ymin, ymax)
        if i == 0:
            ax.set_ylabel(r'$\tilde z_{2}$', fontsize=LABEL_FS)

            yt = np.arange(ymin, ymax + 0.1, 5.0)
            ax.set_yticks(yt)
            ax.set_yticklabels([f"{int(t)}" for t in yt])
        else:
            ax.set_yticks([])

        ax.set_xlabel(rf'$\tilde z_{{{xdim}}}$', fontsize=LABEL_FS)
        ax.xaxis.set_label_coords(0.5, xlabel_y_axes)

        if xspan < 5:
            ax.set_xticks([])
        else:
            ax.xaxis.set_major_locator(loc5)
            ax.xaxis.set_major_formatter(fmt)

        x0 += w + gap_frac

    # ---- colorbar
    cb_left = 1.0 - right_margin - cb_width_frac
    cax = fig.add_axes([cb_left, bottom, cb_width_frac, H_frac])
    cb = fig.colorbar(mappable, cax=cax)
    cb.set_label(colorbar_label, fontsize=LABEL_FS, labelpad=22)

    if save_path:
        plt.savefig(save_path, bbox_inches="tight")
    if show:
        plt.show()
    else:
        plt.close(fig)

# ------------------------------------------------------------
# CLI helpers
# ------------------------------------------------------------
def parse_dim_pairs(s: Optional[str]) -> List[Tuple[int, int]]:
    """Parse dim pairs from a string like '1,2;2,3;2,10' (1-based indices)."""
    if not s:
        return [(1,2), (2,3), (2,4), (2,5), (2,6), (2,7), (2,8), (2,9), (2,10)]
    pairs = []
    for part in s.split(";"):
        part = part.strip()
        if not part:
            continue
        a_str, b_str = [x.strip() for x in part.split(",")]
        a = int(a_str); b = int(b_str)
        if a < 1 or b < 1 or a == b:
            raise ValueError(f"Invalid dim pair: {part}")
        pairs.append((a, b))
    return pairs

def derive_second_path(path: str, suffix: str) -> str:
    """Insert suffix before extension (or append if no extension)."""
    if not path:
        return path
    dot = path.rfind(".")
    if dot <= 0:
        return path + suffix
    return path[:dot] + suffix + path[dot:]

def main():
    ap = argparse.ArgumentParser(
        description="Voxelize model-averaged mean latents and plot 2D projections in memory."
    )
    ap.add_argument("--ztilde", required=True, help="Path to .npy file with shape (K, n, d), typically K=5.")
    ap.add_argument("--voxel-size", type=float, default=0.25, help="Isotropic voxel edge length.")
    ap.add_argument("--dim-pairs", type=str, default=None,
                    help="Semicolon-separated 1-based dim pairs, e.g. '1,2;2,3;2,10'. Default matches original panels.")
    ap.add_argument("--save", type=str, default=None,
                    help="Save the *count* figure to this path (e.g. fig.pdf or fig.png).")
    ap.add_argument("--save-cov", type=str, default=None,
                    help="Save the *sqrt(trace(cov))* figure to this path. If omitted and --save is set, "
                         "it is derived by inserting '_cov' before the extension.")
    ap.add_argument("--no-show", action="store_true", help="Do not open interactive windows.")
    args = ap.parse_args()

    ztilde = np.load(args.ztilde)
    if ztilde.ndim != 3:
        raise ValueError("Expected ztilde to have shape (K, n, d).")
    K, n, d = ztilde.shape

    # Mean across models, per point
    M = ztilde.mean(axis=0)  # (n, d)

    dim_pairs_1based = parse_dim_pairs(args.dim_pairs)

    # Validate requested dims against d
    for a, b in dim_pairs_1based:
        if a > d or b > d:
            raise ValueError(f"Requested dim pair ({a},{b}) exceeds latent dimension d={d}.")

    # -------------------------
    # Figure 1: voxel counts (log scale)
    # -------------------------
    voxel_indices, _, voxel_counts, _ = voxel_counts_from_mean(M, args.voxel_size)

    triplets_counts: List[np.ndarray] = []
    for a, b in dim_pairs_1based:
        dim_x = a - 1
        dim_y = b - 1
        grid, x_idx, y_idx = project_voxel_counts_2d(voxel_indices, voxel_counts, dim_x, dim_y)
        centers_2d, counts_2d = projection_to_centers_2d_sparse(grid, x_idx, y_idx, args.voxel_size)
        tri = np.column_stack([centers_2d[:, 0], centers_2d[:, 1], counts_2d])
        triplets_counts.append(tri)

    # -------------------------
    # Figure 2: mean sqrt(trace(cov)) per projected voxel (log color scale)
    # -------------------------
    # Per-point covariance across models: Cov over K samples in R^d (ddof=0)
    diffs = ztilde - M[None, :, :]             # (K, n, d)
    var_per_point_axis = np.mean(diffs**2, axis=0)  # (n, d) population variance
    s_point = np.sqrt(np.sum(var_per_point_axis, axis=1))  # (n,) sqrt(trace)

    triplets_cov: List[np.ndarray] = []
    for a, b in dim_pairs_1based:
        dim_x = a - 1
        dim_y = b - 1
        centers_2d, mean_s = project_point_scalar_mean_2d(
            M, s_point, dim_x, dim_y, args.voxel_size
        )
        tri = np.column_stack([centers_2d[:, 0], centers_2d[:, 1], mean_s])
        triplets_cov.append(tri)

    show = not args.no_show

    # Save paths
    save_counts = args.save
    save_cov = args.save_cov
    if save_counts and not save_cov:
        save_cov = derive_second_path(save_counts, "_cov")

    plot_main(
        triplets_counts,
        dim_pairs_1based,
        voxel_size=args.voxel_size,
        colorbar_label="Number of fragments",
        log_scale=True,
        save_path=save_counts,
        show=show,
    )

    plot_main(
        triplets_cov,
        dim_pairs_1based,
        voxel_size=args.voxel_size,
        colorbar_label=r"Mean RMSD / $kT$",
        log_scale=True,
        save_path=save_cov,
        show=show,
    )

if __name__ == "__main__":
    main()
