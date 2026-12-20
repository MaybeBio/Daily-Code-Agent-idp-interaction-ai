"""
Load Mpipi-GG MD frames and STARLING samples into one format: distance maps (n_samples, N, N) in nm.

Mpipi-GG: LAMMPS traj.xtc (mdtraj reads nm), periodic box, unwrapped here with minimum-image bond
vectors as in bender_common.unwrap_chain. STARLING: Ensemble.distance_maps() in Angstrom.
Units are asserted at load time from the bonded-neighbour distance (Mpipi bond r0 = 0.381 nm).
"""
from __future__ import annotations

import os
import pickle
from dataclasses import dataclass, field

import numpy as np

from . import ANGSTROM_TO_NM

BOND_NM = 0.381
BOND_TOL_NM = 0.05


@dataclass
class Samples:
    source: str                 # 'mpipi_gg' or 'starling'
    sequence: str
    maps: np.ndarray            # (n_samples, N, N), nm
    meta: dict = field(default_factory=dict)

    @property
    def n_residues(self) -> int:
        return self.maps.shape[1]

    @property
    def n_samples(self) -> int:
        return self.maps.shape[0]


# ── geometry ────────────────────────────────────────────────────────────
def distance_maps(xyz: np.ndarray) -> np.ndarray:
    """(F, N, 3) coordinates -> (F, N, N) distance maps, same units."""
    d = xyz[:, :, None, :] - xyz[:, None, :, :]
    return np.sqrt(np.einsum('fijk,fijk->fij', d, d))


def rg_from_maps(maps: np.ndarray) -> np.ndarray:
    """Unweighted Rg per sample: Rg^2 = sum_i sum_j r_ij^2 / (2 N^2), all ordered pairs."""
    n = maps.shape[1]
    return np.sqrt(np.einsum('fij,fij->f', maps, maps) / (2.0 * n * n))


def rg_from_xyz(xyz: np.ndarray) -> np.ndarray:
    r = xyz - xyz.mean(axis=1, keepdims=True)
    return np.sqrt(np.einsum('fij,fij->f', r, r) / xyz.shape[1])


def bond_lengths(maps: np.ndarray) -> np.ndarray:
    """(F, N-1) distances between bonded neighbours."""
    n = maps.shape[1]
    return maps[:, np.arange(n - 1), np.arange(1, n)]


def assert_nm(maps: np.ndarray, label: str) -> float:
    """Median bonded distance must sit at the Mpipi bond length in nm; returns it."""
    b = float(np.median(bond_lengths(maps)))
    if abs(b - BOND_NM) > BOND_TOL_NM:
        raise ValueError(f'{label}: median bonded distance {b:.4f} is not ~{BOND_NM} nm; wrong units?')
    return b


def unwrap_chain(xyz: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Rebuild each frame from minimum-image bond vectors. xyz (F, N, 3); box (F, 3, 3) orthorhombic."""
    L = np.stack([box[:, 0, 0], box[:, 1, 1], box[:, 2, 2]], axis=1)[:, None, :]
    b = np.diff(xyz, axis=1)
    b = b - L * np.round(b / L)
    first = xyz[:, :1, :]
    return first + np.concatenate([np.zeros_like(first), np.cumsum(b, axis=1)], axis=1)


# ── Mpipi-GG ────────────────────────────────────────────────────────────
def read_mpipi_sequence(seq_dat: str) -> str:
    """Sequence from the header line of seq.dat ('Mpipi-GG: ID | SEQUENCE')."""
    with open(seq_dat) as fh:
        head = fh.readline()
    if '|' not in head:
        raise ValueError(f'{seq_dat}: no sequence in header line')
    return head.split('|')[-1].strip().upper()


def load_mpipi_gg(run_dir: str, steps: np.ndarray | None = None) -> Samples:
    """
    All traj.xtc frames of one Mpipi-GG run (all are production), or only those at the given
    LAMMPS steps (e.g. the 1,001 FDT frames stored in the npz).
    """
    import mdtraj as md
    seq = read_mpipi_sequence(os.path.join(run_dir, 'seq.dat'))
    with md.formats.XTCTrajectoryFile(os.path.join(run_dir, 'traj.xtc')) as fh:
        xyz, time, step, box = fh.read()
    if xyz.shape[1] != len(seq):
        raise ValueError(f'{run_dir}: {xyz.shape[1]} beads vs sequence length {len(seq)}')
    n_total = len(xyz)
    if steps is not None:
        pos = {int(s): i for i, s in enumerate(step)}
        missing = [int(s) for s in steps if int(s) not in pos]
        if missing:
            raise ValueError(f'{run_dir}: {len(missing)} requested steps not in traj.xtc')
        idx = np.array([pos[int(s)] for s in steps])
        xyz, step, box = xyz[idx], step[idx], box[idx]
    xyz = unwrap_chain(xyz.astype(np.float64), box.astype(np.float64))
    maps = distance_maps(xyz)
    meta = {'run_dir': run_dir, 'n_frames_xtc': int(n_total), 'steps': step.astype(np.int64),
            'box_nm': float(np.median(box[:, 0, 0])), 'median_bond_nm': assert_nm(maps, run_dir)}
    return Samples('mpipi_gg', seq, maps, meta)


def read_bond_coeff(run_in: str) -> tuple[float, float]:
    """LAMMPS harmonic bond (E = K (r - r0)^2): K in kcal/mol/A^2 and r0 in A, from run.in."""
    for line in open(run_in):
        tok = line.split('#')[0].split()
        if tok[:1] == ['bond_coeff']:
            return float(tok[2]), float(tok[3])
    raise ValueError(f'{run_in}: no bond_coeff')


def load_fdt_npz(path: str) -> dict:
    """Per-frame arrays of the Mpipi-GG FDT run (energies in kcal/mol, geometry in nm)."""
    with np.load(path, allow_pickle=False) as d:
        return {k: d[k] for k in d.files}


# ── STARLING ────────────────────────────────────────────────────────────
class _NumpyOnlyUnpickler(pickle.Unpickler):
    """Unpickles the .starling dict (str, numpy arrays, None) and refuses any other class."""
    ALLOWED = {('numpy', 'ndarray'), ('numpy', 'dtype'), ('numpy.core.multiarray', '_reconstruct'),
               ('numpy._core.multiarray', '_reconstruct'), ('numpy.core.multiarray', 'scalar'),
               ('numpy._core.multiarray', 'scalar'), ('numpy.core.numeric', '_frombuffer'),
               ('numpy._core.numeric', '_frombuffer')}

    def find_class(self, module, name):
        if (module, name) in self.ALLOWED or (module == 'numpy' and name.endswith('dtype')) \
                or (module == 'numpy.dtypes' and name.endswith('DType')):
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f'refusing {module}.{name} in a .starling file')


def load_starling(path: str) -> Samples:
    """
    A saved, uncompressed .starling ensemble (a pickled dict, see starling.utilities.write_starling_ensemble)
    read without the starling package; distance maps converted from Angstrom to nm. Files with 3D structures
    are refused (traj must be None).
    """
    with open(path, 'rb') as fh:
        d = _NumpyOnlyUnpickler(fh).load()
    if d.get('traj') is not None:
        raise ValueError(f'{path}: carries 3D structures; save ensembles without them')
    maps = np.asarray(d['distance_maps'], dtype=np.float64) * ANGSTROM_TO_NM
    meta = {'path': path, 'median_bond_nm': assert_nm(maps, path), 'starling_version': d.get('VERSION')}
    return Samples('starling', d['sequence'], maps, meta)
