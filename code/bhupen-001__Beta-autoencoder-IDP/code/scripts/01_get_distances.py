"""
Step 1 - pairwise distances between backbone beads for every frame.

Reads  : data/raw/prot.gro + data/raw/prodrun.xtc   (GROMACS structure + trajectory)
Writes : data/features/idp_distances<STRIDE>nd.npy  shape (n_frames, n_beads*(n_beads-1)/2)

Only every STRIDE-th backbone ("BB") bead is used. Distances are in Angstrom
(MDAnalysis converts the GROMACS nm to A).

NOTE: the molecule must be whole in the trajectory (periodic boundary conditions
removed, e.g. prodrun_nopbc.xtc). Change TRAJECTORY below if prodrun.xtc is not.
"""

from pathlib import Path

import MDAnalysis as mda
import numpy as np
from scipy.spatial.distance import pdist

ROOT = Path(__file__).resolve().parents[1]
TOPOLOGY = ROOT / "data" / "raw" / "prot.gro"
TRAJECTORY = ROOT / "data" / "raw" / "prodrun.xtc"
OUT_DIR = ROOT / "data" / "features"
OUT_DIR.mkdir(parents=True, exist_ok=True)

STRIDE = 3  # take every 3rd bead (2 -> idp_distances2nd.npy, 3 -> idp_distances3nd.npy)

u = mda.Universe(str(TOPOLOGY), str(TRAJECTORY))

bb = u.select_atoms("name BB")

bb_sub = bb[::STRIDE]
print(f"Using {len(bb_sub)} of {len(bb)} backbone beads")

features = []

for ts in u.trajectory:

    coords = bb_sub.positions

    # pairwise distances
    dist = pdist(coords)

    features.append(dist)

features = np.array(features)
out_file = OUT_DIR / f"idp_distances{STRIDE}nd.npy"
np.save(out_file, features)

print(features.shape)
print(f"Saved: {out_file}")
