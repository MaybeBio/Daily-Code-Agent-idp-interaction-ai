"""Recover a pocket from 1AS3 GrASP scores, then compare with deposited GDP."""

from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from .mapping import pockets_for_frame


DATA = Path(__file__).with_name("data")


def coordinates(records):
    """Use the fixed PDB columns for the supplied single-model files."""
    return np.array([[float(line[i:i + 8]) for i in (30, 38, 46)]
                     for line in records])


def protein():
    records = [line for line in (DATA / "1as3_protein.pdb").read_text().splitlines()
               if line.startswith("ATOM  ")]
    residues = [f"{int(line[22:26])}{line[21]}" for line in records]
    return coordinates(records), residues


def detect():
    """Run the research postprocessing from saved detector output, without GDP."""
    xyz, residues = protein()
    with np.load(DATA / "1as3_grasp.npz", allow_pickle=False) as scores:
        return pockets_for_frame(
            "1AS3", **scores, pdb_coords=xyz, residue_ids=residues,
            threshold=0.3, eps=5.0, min_samples=5, tolerance=0.01,
        )


def gdp_contacts(cutoff=5.0):
    """Reference residues with any heavy atom within cutoff angstroms of GDP."""
    xyz, residues = protein()
    ligand = [line for line in (DATA / "1as3_gdp.pdb").read_text().splitlines()
              if line.startswith("HETATM") and line[17:20] == "GDP"]
    closest = cdist(xyz, coordinates(ligand)).min(axis=1)
    return {rid for rid, distance in zip(residues, closest) if distance <= cutoff}


def main():
    pockets = detect()
    print(f"1AS3 | Pockets detected from protein scores: {len(pockets)}")
    reference = gdp_contacts()
    for pocket in pockets:
        predicted = set(pocket.residue_ids)
        print(f"Pocket {pocket.pocket_id}: {len(pocket.score_rows)} atoms, "
              f"{len(predicted)} residues, mean score {pocket.mean_probability:.4f}")
        print(f"GDP contacts within 5 Å: {len(reference)} residues")
        print(f"Shared residues: {len(reference & predicted)}")
        for label, difference in (("Pocket only", predicted - reference),
                                  ("GDP contacts only", reference - predicted)):
            ordered = sorted(difference, key=lambda rid: int(rid[:-1]))
            print(f"{label}: {', '.join(ordered)}")


if __name__ == "__main__":
    main()
