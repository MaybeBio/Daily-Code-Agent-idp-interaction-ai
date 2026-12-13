"""Residue-level Order vs Disorder KDE density analysis.

Examples
--------
python order_disorder_density.py predictions.csv --output-dir figures
python order_disorder_density.py --predictions-dir experiment/runs/multi --output-dir figures
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import gaussian_kde


def load_and_validate(path: Path, label_column: str, score_column: str) -> tuple[np.ndarray, np.ndarray]:
    """Load a delimited table and validate its residue labels and scores."""
    frame = pd.read_csv(path, sep=None, engine="python")
    missing = [column for column in (label_column, score_column) if column not in frame]
    if missing:
        raise ValueError(f"Missing required column(s): {', '.join(missing)}")

    labels_numeric = pd.to_numeric(frame[label_column], errors="coerce")
    if labels_numeric.isna().any():
        bad_rows = frame.index[labels_numeric.isna()].tolist()[:10]
        raise ValueError(f"{label_column!r} contains non-numeric/missing values at rows {bad_rows}")
    labels = labels_numeric.to_numpy()
    if not np.all(np.isin(labels, [0, 1])):
        invalid = np.unique(labels[~np.isin(labels, [0, 1])])
        raise ValueError(f"{label_column!r} must contain only 0 and 1; found {invalid.tolist()}")
    if set(np.unique(labels)) != {0, 1}:
        raise ValueError(f"{label_column!r} must contain both 0 and 1")

    scores_numeric = pd.to_numeric(frame[score_column], errors="coerce")
    if scores_numeric.isna().any():
        bad_rows = frame.index[scores_numeric.isna()].tolist()[:10]
        raise ValueError(f"{score_column!r} contains non-numeric/missing values at rows {bad_rows}")
    scores = scores_numeric.to_numpy(dtype=float)
    if not np.isfinite(scores).all():
        raise ValueError(f"{score_column!r} contains infinite values")
    return labels.astype(int), scores


def load_pt_predictions(predictions_dir: Path) -> tuple[np.ndarray, np.ndarray]:
    """Load and pool residue-level disorder predictions saved by this project."""
    import torch

    paths = sorted(predictions_dir.glob("**/oof_predictions/disorder/*.pt"))
    if not paths:
        raise FileNotFoundError(
            "No files matching **/oof_predictions/disorder/*.pt were found under "
            f"{predictions_dir}"
        )

    labels_parts: list[np.ndarray] = []
    score_parts: list[np.ndarray] = []
    seen: set[tuple[str, str]] = set()
    model_types: set[str] = set()
    for path in paths:
        payload = torch.load(path, map_location="cpu")
        task = str(payload.get("task", "disorder"))
        if task != "disorder":
            raise ValueError(f"Expected disorder predictions in {path}, found task={task!r}")
        protein_id = str(payload.get("protein_id", path.stem))
        model_type = str(payload.get("model_type", "unknown"))
        model_types.add(model_type)
        key = (model_type, protein_id)
        if key in seen:
            raise ValueError(f"Duplicate prediction payload for {key}: {path}")
        seen.add(key)

        if "label" not in payload:
            raise ValueError(f"Missing 'label' tensor in {path}")
        labels = torch.as_tensor(payload["label"]).detach().cpu().reshape(-1).numpy()
        valid_mask = payload.get("valid_mask")
        probability = payload.get("probability")
        if probability is not None:
            probability = torch.as_tensor(probability).detach().cpu()
            if probability.ndim != 2 or probability.shape[1] < 2:
                raise ValueError(f"Expected probability shape [N, >=2] in {path}")
            scores = probability[:, 1].numpy()
        elif payload.get("logits") is not None:
            logits = torch.as_tensor(payload["logits"]).detach().cpu()
            if logits.ndim != 2 or logits.shape[1] < 2:
                raise ValueError(f"Expected logits shape [N, >=2] in {path}")
            scores = torch.softmax(logits.float(), dim=1)[:, 1].numpy()
        else:
            raise ValueError(f"Neither 'probability' nor 'logits' is available in {path}")
        if valid_mask is not None:
            valid_mask = torch.as_tensor(valid_mask).detach().cpu().bool().numpy()
            labels = labels[valid_mask]
            scores = scores[valid_mask]
        if labels.size != scores.size:
            raise ValueError(
                f"Label/score length mismatch in {path}: {labels.size} vs {scores.size}"
            )
        labels_parts.append(labels)
        score_parts.append(np.asarray(scores, dtype=float))

    if len(model_types) > 1:
        raise ValueError(
            "Prediction directory mixes multiple model types "
            f"({sorted(model_types)}); point --predictions-dir at only single or multi results"
        )
    labels = np.concatenate(labels_parts)
    scores = np.concatenate(score_parts)
    if not np.all(np.isin(labels, [0, 1])):
        invalid = np.unique(labels[~np.isin(labels, [0, 1])])
        raise ValueError(f"Labels must contain only 0 and 1; found {invalid.tolist()}")
    if set(np.unique(labels)) != {0, 1}:
        raise ValueError("Pooled labels must contain both 0 and 1")
    if not np.isfinite(scores).all():
        raise ValueError("Pooled disorder scores contain non-finite values")
    print(f"Loaded {labels.size} residues from {len(paths)} prediction files")
    return labels.astype(int), scores


def fit_kde(values: np.ndarray, name: str) -> gaussian_kde:
    if values.size < 2:
        raise ValueError(f"At least two {name} scores are required for KDE")
    if np.ptp(values) == 0:
        raise ValueError(f"Cannot fit KDE: all {name} scores are identical")
    try:
        return gaussian_kde(values)
    except np.linalg.LinAlgError as error:
        raise ValueError(f"Could not fit {name} KDE (singular score distribution)") from error


def find_intersections(
    order_kde: gaussian_kde,
    disorder_kde: gaussian_kde,
    grid: np.ndarray,
) -> np.ndarray:
    """Locate all KDE intersections bracketed by a dense common grid."""
    difference = order_kde(grid) - disorder_kde(grid)
    roots: list[float] = []
    # Retain only isolated exact zeros. Contiguous zeros can occur when both
    # Gaussian tails underflow numerically and are not meaningful crossings.
    exact = np.flatnonzero(difference == 0.0)
    for index in exact:
        left_zero = index > 0 and difference[index - 1] == 0.0
        right_zero = index + 1 < difference.size and difference[index + 1] == 0.0
        if not left_zero and not right_zero:
            roots.append(float(grid[index]))

    crossings = np.flatnonzero(difference[:-1] * difference[1:] < 0)
    scalar_difference = lambda x: float(order_kde(x)[0] - disorder_kde(x)[0])
    for index in crossings:
        roots.append(brentq(scalar_difference, float(grid[index]), float(grid[index + 1])))

    if not roots:
        return np.array([], dtype=float)
    roots.sort()
    tolerance = max(np.ptp(grid) * 1e-9, np.finfo(float).eps * 10)
    unique = [roots[0]]
    for root in roots[1:]:
        if abs(root - unique[-1]) > tolerance:
            unique.append(root)
    return np.asarray(unique)


def select_intersection(intersections: np.ndarray, order_mode: float, disorder_mode: float) -> float:
    if intersections.size == 0:
        raise ValueError("No KDE intersections were detected within the observed score range")
    low_mode, high_mode = sorted((order_mode, disorder_mode))
    between = intersections[(intersections >= low_mode) & (intersections <= high_mode)]
    mode_midpoint = (low_mode + high_mode) / 2.0
    if between.size:
        return float(between[np.argmin(np.abs(between - mode_midpoint))])
    distance_to_interval = np.maximum(low_mode - intersections, intersections - high_mode)
    return float(intersections[np.argmin(distance_to_interval)])


def analyze(
    labels: np.ndarray,
    scores: np.ndarray,
    output_dir: Path,
    output_stem: str,
    grid_size: int,
    dpi: int,
) -> tuple[float, np.ndarray]:
    order_scores = scores[labels == 0]
    disorder_scores = scores[labels == 1]
    order_kde = fit_kde(order_scores, "Order")
    disorder_kde = fit_kde(disorder_scores, "Disorder")

    score_min, score_max = float(scores.min()), float(scores.max())
    if score_min == score_max:
        raise ValueError("The observed score range has zero width")
    grid = np.linspace(score_min, score_max, grid_size)
    order_density = order_kde(grid)
    disorder_density = disorder_kde(grid)
    order_mode = float(grid[np.argmax(order_density)])
    disorder_mode = float(grid[np.argmax(disorder_density)])
    intersections = find_intersections(order_kde, disorder_kde, grid)
    threshold = select_intersection(intersections, order_mode, disorder_mode)

    plt.rcParams.update({"font.size": 11, "axes.linewidth": 1.0})
    fig, axis = plt.subplots(figsize=(7.2, 5.2), constrained_layout=True)
    axis.plot(grid, order_density, color="#2166AC", linewidth=2.2, label="Order residues")
    axis.plot(grid, disorder_density, color="#B2182B", linewidth=2.2, label="Disorder residues")
    axis.axvline(
        threshold,
        color="#333333",
        linestyle="--",
        linewidth=1.6,
        label=f"Density intersection = {threshold:.3f}",
    )
    axis.set(xlabel="Disorder prediction score", ylabel="Density", xlim=(score_min, score_max))
    axis.spines[["top", "right"]].set_visible(False)
    axis.tick_params(direction="out")
    axis.legend(frameon=False)

    output_dir.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        fig.savefig(output_dir / f"{output_stem}.{suffix}", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return threshold, intersections


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Order vs Disorder residue score KDEs.")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "input", nargs="?", type=Path, help="CSV/TSV file containing labels and scores"
    )
    source.add_argument(
        "--predictions-dir",
        type=Path,
        help="Directory containing **/oof_predictions/disorder/*.pt",
    )
    parser.add_argument("--label-column", default="true_label")
    parser.add_argument("--score-column", default="score")
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    parser.add_argument("--output-stem", default="order_disorder_score_density")
    parser.add_argument("--grid-size", type=int, default=10000)
    parser.add_argument("--dpi", type=int, default=300)
    args = parser.parse_args()
    if args.grid_size < 100:
        parser.error("--grid-size must be at least 100")

    if args.predictions_dir is not None:
        labels, scores = load_pt_predictions(args.predictions_dir)
    else:
        labels, scores = load_and_validate(args.input, args.label_column, args.score_column)
    threshold, intersections = analyze(
        labels, scores, args.output_dir, args.output_stem, args.grid_size, args.dpi
    )
    print(f"Density intersection threshold = {threshold:.3f}")
    print("All detected intersections = " + ", ".join(f"{value:.6g}" for value in intersections))
    print(f"Saved figure: {args.output_dir / (args.output_stem + '.png')}")
    print(f"Saved figure: {args.output_dir / (args.output_stem + '.pdf')}")


if __name__ == "__main__":
    main()
