"""Show how projecting out one coordinate changes the silhouette score."""

import numpy as np

from .distances import build_distance_matrix
from .evaluation import evaluate_clustering
from .features import FeatureResult


def projection_example():
    # Two horizontal rows cross the same two columns. Group by column.
    xy = np.array([[-1, -3], [-1, 3], [1, -3], [1, 3]], dtype=float)
    labels = np.array([0, 0, 1, 1])
    distances = build_distance_matrix(FeatureResult(xy, False, "rectangle"))
    # Discard the vertical separation. Each group now looks perfectly compact.
    return evaluate_clustering(distances, labels, embedding=xy[:, :1])


if __name__ == "__main__":
    scores = projection_example()
    print(f"Projected silhouette  {scores['silhouette_ld']:.3f}")
    print(f"Original silhouette   {scores['silhouette_hd']:.3f}")
