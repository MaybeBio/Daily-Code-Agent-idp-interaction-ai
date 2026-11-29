#!/usr/bin/env python3
"""
Lower convex hull of the free-energy density.

The lower convex hull (convex envelope) of the free-energy surface {(c, F(c))} is the common-tangent
construction for a multicomponent mixture: grid points connected by a facet of the envelope are in
thermodynamic coexistence. The points (c, F) are z-scored before the hull is built; this affine
rescaling does not change which points lie on the lower hull.

Output (hull.npz)
-----------------
  seqs         : (n,) sequences
  cstep        : lattice spacing of the grid (chain/nm^3)
  points       : (N, n+1) grid points (c, F), c in chain/nm^3, F in kT/nm^3
  scaler_mean  : (n+1,) mean used to z-score the points
  scaler_scale : (n+1,) scale used to z-score the points
  simplices    : (M, n+1) vertex indices of the lower-hull facets (triangles for n = 2,
                 tetrahedra for n = 3)
  equations    : (M, n+2) facet planes [*normal, offset] in z-scored coordinates
"""

import argparse
import os

import numpy as np
from scipy.spatial import ConvexHull


def lower_convex_hull(points):
    """
    Lower convex hull of the z-scored points.

    Parameters
    ----------
    points : (N, n+1) array of (c, F)

    Returns
    -------
    mean, scale : (n+1,) z-scoring statistics, scaled = (points - mean) / scale
    simplices : (M, n+1) vertex indices of the lower-hull facets
    equations : (M, n+2) facet planes in z-scored coordinates
    """
    mean = points.mean(axis=0)
    std = points.std(axis=0)
    scale = np.where(std == 0, 1.0, std)
    hull = ConvexHull((points - mean) / scale)

    # Rows of hull.equations are [*normal, offset] with normal . p + offset <= 0 inside the hull;
    # the lower hull is the facets whose normal points down in F (the last coordinate)
    lower = hull.equations[:, -2] < -1e-200
    return mean, scale, hull.simplices[lower], hull.equations[lower]


# -----------------------------
# CLI
# -----------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Lower convex hull of the free-energy density.")
    p.add_argument("fe_path", type=str,
                   help="Path to the free-energy grid (.npz) written by compute_fe.py")
    p.add_argument("--out", type=str, default="hull.npz",
                   help="Path to write the lower convex hull (.npz)")
    return p.parse_args()


def main():
    args = parse_args()
    fe = np.load(args.fe_path)
    points = np.hstack([fe["concs"], fe["fe_mean"].reshape(-1, 1)])

    mean, scale, simplices, equations = lower_convex_hull(points)
    print(f"{points.shape[0]} grid points, {simplices.shape[0]} lower-hull facets", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez_compressed(args.out, seqs=fe["seqs"], cstep=fe["cstep"], points=points,
                        scaler_mean=mean, scaler_scale=scale, simplices=simplices, equations=equations)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
