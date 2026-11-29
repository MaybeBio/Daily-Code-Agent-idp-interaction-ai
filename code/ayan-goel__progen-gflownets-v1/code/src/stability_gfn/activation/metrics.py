"""Grouped external validation of a frozen activation-domain scorer.

The audit measures ranking and screening utility within the supplied library.
It does not turn a predicted score into a biological activity probability.
"""

import numpy as np

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
METRICS = (
    "spearman",
    "selection_mean",
    "selection_uplift",
    "equal_parent_spearman",
    "equal_parent_selection_mean",
    "equal_parent_selection_uplift",
)


def _row_arrays(rows):
    if not rows:
        raise ValueError("The activation audit requires at least one row")
    activities = np.asarray([row["activity"] for row in rows], dtype=float)
    if not np.all(np.isfinite(activities)):
        raise ValueError("Measured activities must be finite")
    parents = np.asarray([str(row["parent_id"]) for row in rows])
    if np.any(parents == ""):
        raise ValueError("Every row requires a nonempty parent_id")
    return activities, parents


def composition_ridge_oof(rows, folds=5, alpha=1.0, seed=20261119):
    """Predict activity from composition with entire parent groups held out.

    Each parent has equal training weight; weights are normalized to mean one
    so the fixed ridge penalty is on the usual weighted sum-of-squares scale.
    Feature means/scales and the unpenalized intercept use training rows only.
    Preparation must merge parent groups connected by identical peptides.
    """
    activities, parents = _row_arrays(rows)
    if not isinstance(folds, int) or folds < 2:
        raise ValueError("folds must be an integer of at least two")
    if not np.isfinite(alpha) or alpha <= 0:
        raise ValueError("alpha must be finite and positive")
    unique_parents = np.unique(parents)
    if len(unique_parents) < 2:
        raise ValueError("Grouped out-of-fold prediction needs at least two parents")

    features = []
    for row in rows:
        sequence = row["sequence"]
        if len(sequence) != 53 or set(sequence) - set(AMINO_ACIDS):
            raise ValueError(
                "Composition inputs must contain exactly 53 canonical residues"
            )
        features.append([sequence.count(residue) / 53 for residue in AMINO_ACIDS])
    features = np.asarray(features, dtype=float)
    shuffled_parents = np.random.default_rng(seed).permutation(unique_parents)
    predictions = np.empty(len(rows), dtype=float)

    for held_out_parents in np.array_split(
        shuffled_parents, min(folds, len(unique_parents))
    ):
        held_out = np.isin(parents, held_out_parents)
        training = ~held_out
        _, inverse, counts = np.unique(
            parents[training], return_inverse=True, return_counts=True
        )
        weights = 1.0 / counts[inverse]
        weights *= len(weights) / weights.sum()
        training_features = features[training]
        feature_mean = np.average(training_features, axis=0, weights=weights)
        feature_scale = np.sqrt(
            np.average((training_features - feature_mean) ** 2, axis=0, weights=weights)
        )
        feature_scale[feature_scale < 1e-12] = 1.0
        standardized = (training_features - feature_mean) / feature_scale
        intercept = np.average(activities[training], weights=weights)
        gram = standardized.T @ (weights[:, None] * standardized)
        coefficients = np.linalg.solve(
            gram + alpha * np.eye(len(AMINO_ACIDS)),
            standardized.T @ (weights * (activities[training] - intercept)),
        )
        predictions[held_out] = (
            features[held_out] - feature_mean
        ) / feature_scale @ coefficients + intercept
    return predictions


def _weighted_ranks(values, weights):
    """Midranks of the weighted empirical distribution, including tied scores."""
    _, inverse = np.unique(values, return_inverse=True)
    mass = np.bincount(inverse, weights=weights)
    midranks = np.cumsum(mass) - 0.5 * mass
    return midranks[inverse]


def _spearman(scores, activities, weights):
    included = weights > 0
    if (
        np.count_nonzero(included) < 2
        or np.ptp(scores[included]) == 0
        or np.ptp(activities[included]) == 0
    ):
        return None
    score_ranks = _weighted_ranks(scores, weights)
    activity_ranks = _weighted_ranks(activities, weights)
    centered_scores = score_ranks - np.average(score_ranks, weights=weights)
    centered_activities = activity_ranks - np.average(activity_ranks, weights=weights)
    variance_product = np.dot(weights, centered_scores**2) * np.dot(
        weights, centered_activities**2
    )
    if variance_product <= 0:
        return None
    correlation = np.dot(weights, centered_scores * centered_activities) / np.sqrt(
        variance_product
    )
    return float(np.clip(correlation, -1.0, 1.0))


def _selection_mean(scores, activities, weights, top_fraction):
    """Allocate a fractional selection equally across a cutoff score tie.

    Fractional weights give the expected measured mean under uniform random
    tie-breaking; input order and experimental outcomes never break score ties.
    """
    if top_fraction == 1 or np.ptp(scores[weights > 0]) == 0:
        return float(np.average(activities, weights=weights))
    score_values, inverse = np.unique(scores, return_inverse=True)
    mass = np.bincount(inverse, weights=weights, minlength=len(score_values))
    activity_sum = np.bincount(
        inverse, weights=weights * activities, minlength=len(score_values)
    )
    mass = mass[::-1]
    activity_sum = activity_sum[::-1]
    selected_mass = top_fraction * weights.sum()
    mass_before = np.cumsum(mass) - mass
    selected_per_tie = np.minimum(mass, np.maximum(selected_mass - mass_before, 0.0))
    allocation = np.divide(
        selected_per_tie, mass, out=np.zeros_like(mass), where=mass > 0
    )
    return float(np.dot(allocation, activity_sum) / selected_mass)


def _metrics(scores, activities, tile_weights, parent_weights, top_fraction):
    selected = _selection_mean(scores, activities, tile_weights, top_fraction)
    balanced_selected = _selection_mean(
        scores, activities, parent_weights, top_fraction
    )
    return {
        "spearman": _spearman(scores, activities, tile_weights),
        "selection_mean": selected,
        "selection_uplift": float(
            selected - np.average(activities, weights=tile_weights)
        ),
        "equal_parent_spearman": _spearman(scores, activities, parent_weights),
        "equal_parent_selection_mean": balanced_selected,
        "equal_parent_selection_uplift": float(
            balanced_selected - np.average(activities, weights=parent_weights)
        ),
    }


def _interval(estimate, values):
    valid = [value for value in values if value is not None and np.isfinite(value)]
    return {
        "estimate": estimate,
        "ci95": [float(value) for value in np.quantile(valid, [0.025, 0.975])]
        if valid
        else None,
        "valid_bootstrap_repeats": len(valid),
    }


def _evidence(interval):
    bounds = interval["ci95"]
    if bounds is None:
        return "insufficient_group_support"
    if bounds[0] > 0:
        return "positive_difference_supported"
    if bounds[1] < 0:
        return "negative_difference_supported"
    return "difference_unresolved"


def _evaluate_stratum(
    activities,
    parents,
    candidate,
    composition,
    repeats,
    seed,
    top_fraction,
    scorer_name,
):
    unique_parents, inverse, counts = np.unique(
        parents, return_inverse=True, return_counts=True
    )
    tile_weights = np.ones(len(activities))
    parent_weights = 1.0 / counts[inverse]
    point = {
        scorer_name: _metrics(
            candidate, activities, tile_weights, parent_weights, top_fraction
        ),
        "composition": _metrics(
            composition, activities, tile_weights, parent_weights, top_fraction
        ),
    }
    point[f"{scorer_name}_minus_composition"] = {
        metric: point[scorer_name][metric] - point["composition"][metric]
        if point[scorer_name][metric] is not None
        and point["composition"][metric] is not None
        else None
        for metric in METRICS
    }
    samples = {method: {metric: [] for metric in METRICS} for method in point}
    rng = np.random.default_rng(seed)
    if len(unique_parents) >= 2:
        for _ in range(repeats):
            draws = rng.integers(len(unique_parents), size=len(unique_parents))
            multiplicity = np.bincount(draws, minlength=len(unique_parents))[inverse]
            # Paired parent resampling preserves all overlapping tiles together.
            # Integer tile weights equal explicitly duplicating sampled parents.
            sampled = {
                scorer_name: _metrics(
                    candidate,
                    activities,
                    multiplicity,
                    multiplicity / counts[inverse],
                    top_fraction,
                ),
                "composition": _metrics(
                    composition,
                    activities,
                    multiplicity,
                    multiplicity / counts[inverse],
                    top_fraction,
                ),
            }
            for metric in METRICS:
                left = sampled[scorer_name][metric]
                right = sampled["composition"][metric]
                samples[scorer_name][metric].append(left)
                samples["composition"][metric].append(right)
                samples[f"{scorer_name}_minus_composition"][metric].append(
                    left - right if left is not None and right is not None else None
                )
    uncertainty = {
        method: {
            metric: _interval(point[method][metric], samples[method][metric])
            for metric in METRICS
        }
        for method in point
    }
    return {
        "rows": len(activities),
        "parent_groups": len(unique_parents),
        "measured_mean": float(np.mean(activities)),
        "equal_parent_measured_mean": float(
            np.average(activities, weights=parent_weights)
        ),
        **point,
        "parent_bootstrap": uncertainty,
        "evidence": {
            f"{scorer_name}_selection_vs_library": _evidence(
                uncertainty[scorer_name]["selection_uplift"]
            ),
            f"{scorer_name}_selection_vs_composition": _evidence(
                uncertainty[f"{scorer_name}_minus_composition"]["selection_mean"]
            ),
            f"equal_parent_{scorer_name}_selection_vs_composition": _evidence(
                uncertainty[f"{scorer_name}_minus_composition"][
                    "equal_parent_selection_mean"
                ]
            ),
        },
    }


def evaluate_scores(
    rows,
    paddle_scores,
    composition_scores,
    bootstrap_repeats=500,
    seed=20261119,
    top_fraction=0.1,
    *,
    scorer_name="paddle",
):
    """Return JSON-safe pooled/species metrics and paired parent-bootstrap CIs.

    scorer_name changes output labels only; this module never runs a predictor.
    The legacy paddle_scores parameter accepts the supplied candidate scores.
    Equal-parent metrics weight each parent's tiles to total one. Their rank
    correlations use weighted empirical midranks; their top fraction is a
    fraction of this balanced mass, not a fixed number of tiles. Bootstrap
    intervals condition on the already fitted out-of-fold composition scores;
    they do not include uncertainty from refitting the composition baseline.
    """
    if scorer_name not in {"paddle", "tada"}:
        raise ValueError("Expected scorer_name paddle or tada")
    activities, parents = _row_arrays(rows)
    if not isinstance(bootstrap_repeats, int) or bootstrap_repeats < 0:
        raise ValueError("bootstrap_repeats must be a nonnegative integer")
    if not np.isfinite(top_fraction) or not 0 < top_fraction <= 1:
        raise ValueError("top_fraction must lie in (0, 1]")
    paddle = np.asarray(paddle_scores, dtype=float)
    composition = np.asarray(composition_scores, dtype=float)
    for scores in (paddle, composition):
        if scores.shape != activities.shape or not np.all(np.isfinite(scores)):
            raise ValueError(
                "Score vectors must match the row count and contain finite numbers"
            )
    species = np.asarray([row["species"] for row in rows])
    if set(species) - {"plant", "yeast"}:
        raise ValueError("Expected species strata 'plant' or 'yeast'")
    strata = {}
    for index, label in enumerate(("pooled", "plant", "yeast")):
        selected = (
            np.ones(len(rows), dtype=bool) if label == "pooled" else species == label
        )
        if np.any(selected):
            strata[label] = _evaluate_stratum(
                activities[selected],
                parents[selected],
                paddle[selected],
                composition[selected],
                bootstrap_repeats,
                seed + index,
                top_fraction,
                scorer_name,
            )
    return {
        "top_fraction": float(top_fraction),
        "bootstrap_repeats_requested": bootstrap_repeats,
        "bootstrap_seed": seed,
        "strata": strata,
        "interpretation": (
            "Selection and rank evidence concern this measured, preselected library only. "
            "There is no universal activity cutoff or automatic biological-validity gate. "
            "Intervals resample parent groups with fixed predictions; single-parent strata "
            "have no bootstrap interval. The composition scores are grouped out-of-fold "
            "predictions, not fitted values."
        ),
    }
