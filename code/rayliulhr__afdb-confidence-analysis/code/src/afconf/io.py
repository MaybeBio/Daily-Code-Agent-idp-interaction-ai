"""Readers for AlphaFold-format models and PAE matrices (AlphaFold DB, ColabFold, or other predictors that write
the same conventions: pLDDT in the PDB B-factor column, PAE as an N x N matrix)."""
from __future__ import annotations

import gzip
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

AA3TO1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
          "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
          "TYR": "Y", "VAL": "V"}


@dataclass
class Model:
    accession: str
    sequence: str
    plddt: np.ndarray            # per residue, 0-100
    ca_xyz: np.ndarray           # (N, 3) C-alpha coordinates
    chain_ids: np.ndarray        # per residue chain id
    resnums: np.ndarray

    def __len__(self):
        return len(self.sequence)


def parse_pdb(text: str, accession: str = "") -> Model:
    """Parse C-alpha records of a PDB-format model. pLDDT is read from the B-factor column."""
    seq, pl, xyz, chains, nums = [], [], [], [], []
    for line in text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            seq.append(AA3TO1.get(line[17:20], "X"))
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            pl.append(float(line[60:66]))
            chains.append(line[21])
            nums.append(int(line[22:26]))
    if not seq:
        raise ValueError("no C-alpha atoms found")
    return Model(accession, "".join(seq), np.array(pl), np.array(xyz), np.array(chains), np.array(nums))


def read_model(path) -> Model:
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        return parse_pdb(fh.read(), accession=path.name.split(".")[0])


def read_pae(path) -> np.ndarray:
    """PAE matrix in Angstrom from .npz (key pae8, stored x8 as uint8) or AlphaFold-style .json."""
    path = Path(path)
    if path.suffix == ".npz":
        return np.load(path)["pae8"].astype(float) / 8.0
    obj = json.loads(path.read_text())
    obj = obj[0] if isinstance(obj, list) else obj
    return np.array(obj.get("predicted_aligned_error", obj.get("pae")), dtype=float)


def read_uniprot_features(path) -> dict:
    return json.loads(Path(path).read_text())
