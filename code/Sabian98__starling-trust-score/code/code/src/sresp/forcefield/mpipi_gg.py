"""
Mpipi-GG energies from distance maps, terms kept separate (B bonds, S Wang-Frenkel, Q Debye-Hueckel).

Parameters come from each LAMMPS run's own run.in and seq.dat (Mpipi-GGv23-r1 as run for BENDER):
  bonds  B = K (r - r0)^2                              (LAMMPS harmonic, K = k/2)
  WF     S = eps alpha [(sigma/r)^2mu - 1] [(rc/r)^2mu - 1]^2nu,  r < rc       (pair wf/cut)
  DH     Q = C q_i q_j exp(-kappa r) / (eps_r r),  r < rc_DH                    (pair coul/debye)
with alpha = 2 nu (rc/sigma)^2mu [(1 + 2 nu) / (2 nu ((rc/sigma)^2mu - 1))]^(2 nu + 1) and, from
special_bonds fene, only 1-2 pairs excluded from S and Q. Nothing in it depends on temperature.
Maps are in nm; energies are returned in kJ/mol (kcal/mol with units='kcal').

Distance maps carry no periodic images, so MD maps must come from unwrapped chains; from_run() records
the box so callers can check that no pair could interact with an image (max distance < L - max cutoff).
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass

import numpy as np

from .. import KCAL_TO_KJ

QQR2E = 332.06371            # kcal A / (mol e^2), LAMMPS real units
MAX_ELEMS = 4_000_000        # samples x pairs per chunk


@dataclass
class MpipiGG:
    sequence: str
    bonds: np.ndarray        # (n_bonds, 2) zero-based
    K: float                 # kcal/mol/A^2
    r0: float                # A
    i: np.ndarray            # non-excluded pairs, i < j
    j: np.ndarray
    eps_alpha: np.ndarray    # kcal/mol
    sigma: np.ndarray        # A
    nu: np.ndarray
    mu: np.ndarray
    rc: np.ndarray           # A
    qq: np.ndarray           # e^2
    rc_dh: np.ndarray        # A, 0 where the pair has no Debye term
    kappa: float             # 1/A
    dielectric: float
    box_A: float | None = None
    charges: np.ndarray | None = None   # per residue, e
    rc_dh_table: float = 0.0            # largest coul/debye cutoff in run.in, A (used even if no pair of this chain has it)

    @property
    def max_cutoff_nm(self) -> float:
        return 0.1 * float(max(self.rc.max(initial=0.0), self.rc_dh.max(initial=0.0)))

    @classmethod
    def from_run(cls, run_dir: str, run_in: str = 'run.in') -> 'MpipiGG':
        txt = open(os.path.join(run_dir, run_in)).read()
        if not re.search(r'^special_bonds\s+fene\s*$', txt, re.M):
            raise ValueError(f'{run_dir}: expected special_bonds fene (only 1-2 pairs excluded)')
        style = re.search(r'^pair_style\s+(.*)$', txt, re.M).group(1)
        m = re.search(r'coul/debye\s+(\S+)', style)
        kappa = float(m.group(1)) if m else 0.0
        diel = float(re.search(r'^dielectric\s+(\S+)', txt, re.M).group(1))
        K, r0 = map(float, re.search(r'^bond_coeff\s+1\s+(\S+)\s+(\S+)', txt, re.M).groups())
        qtype = {int(t): float(q) for t, q in re.findall(r'^set type\s+(\d+)\s+charge\s+(\S+)', txt, re.M)}
        wf = {}
        for a, b, e, s, nu, mu, rc in re.findall(
                r'^pair_coeff\s+(\d+)\s+(\d+)\s+(?:wf/cut\s+)?([-+.\deE]+)\s+([-+.\deE]+)\s+(\d+)\s+(\d+)'
                r'\s+([-+.\deE]+)\s*(?:#.*)?$', txt, re.M):
            wf[(int(a), int(b))] = (float(e), float(s), int(nu), int(mu), float(rc))
        coul = {(int(a), int(b)): float(rc) for a, b, rc in
                re.findall(r'^pair_coeff\s+(\d+)\s+(\d+)\s+coul/debye\s+(\S+)', txt, re.M)}
        if coul and not kappa:
            raise ValueError(f'{run_dir}: coul/debye pair_coeffs without coul/debye in pair_style')

        seq, types, bonds, box = _read_seq_dat(os.path.join(run_dir, 'seq.dat'))
        n = len(types)
        bset = {(min(a, b), max(a, b)) for a, b in bonds}
        I, J = np.triu_indices(n, k=1)
        keep = np.array([(a, b) not in bset for a, b in zip(I, J)], dtype=bool)
        I, J = I[keep], J[keep]
        key = lambda a, b: (min(a, b), max(a, b))  # noqa: E731
        P = np.array([wf[key(types[a], types[b])] for a, b in zip(I, J)], dtype=float)
        eps, sig, nu, mu, rc = P.T
        x = (rc / sig) ** (2 * mu)
        alpha = 2 * nu * x * ((1 + 2 * nu) / (2 * nu * (x - 1))) ** (2 * nu + 1)
        q = np.array([qtype.get(t, 0.0) for t in types])
        rc_dh = np.array([coul.get(key(types[a], types[b]), 0.0) for a, b in zip(I, J)])
        return cls(seq, np.asarray(bonds, dtype=int), K, r0, I, J, eps * alpha, sig, nu, mu, rc,
                   q[I] * q[J], rc_dh, kappa, diel, box, q, max(coul.values(), default=0.0))

    def terms(self, maps_nm: np.ndarray, units: str = 'kJ') -> dict[str, np.ndarray]:
        """Per-sample B, S, Q from (n_samples, N, N) distance maps in nm."""
        if maps_nm.ndim != 3 or maps_nm.shape[1] != len(self.sequence):
            raise ValueError(f'maps {maps_nm.shape} do not match N = {len(self.sequence)}')
        f = KCAL_TO_KJ if units == 'kJ' else 1.0
        n = len(maps_nm)
        out = {'B': np.empty(n), 'S': np.empty(n), 'Q': np.empty(n)}
        rb = maps_nm[:, self.bonds[:, 0], self.bonds[:, 1]] * 10.0
        out['B'][:] = (self.K * (rb - self.r0) ** 2).sum(1)
        step = max(1, int(MAX_ELEMS // max(1, len(self.i))))
        for a in range(0, n, step):
            r = maps_nm[a:a + step, self.i, self.j] * 10.0
            with np.errstate(over='ignore', invalid='ignore'):
                s = self.eps_alpha * ((self.sigma / r) ** (2 * self.mu) - 1) \
                    * ((self.rc / r) ** (2 * self.mu) - 1) ** (2 * self.nu)
            out['S'][a:a + step] = np.where(r < self.rc, s, 0.0).sum(1)
            if self.kappa:
                d = QQR2E * self.qq * np.exp(-self.kappa * r) / (self.dielectric * r)
                out['Q'][a:a + step] = np.where(r < self.rc_dh, d, 0.0).sum(1)
            else:
                out['Q'][a:a + step] = 0.0
        return {k: v * f for k, v in out.items()}

    def energy(self, maps_nm: np.ndarray, units: str = 'kJ') -> np.ndarray:
        t = self.terms(maps_nm, units)
        return t['B'] + t['S'] + t['Q']

    def sticker_split(self, maps_nm: np.ndarray, hot: float, units: str = 'kJ') -> dict[str, np.ndarray]:
        """
        Per sample, S split by sign of each pair's Wang-Frenkel energy: S_attr (pairs at negative energy, outside sigma)
        and S_rep (pairs up the repulsive wall, r < sigma), S = S_attr + S_rep; plus n_hot, the number of pairs with
        energy above `hot` (same units as the output).
        """
        f = KCAL_TO_KJ if units == 'kJ' else 1.0
        n = len(maps_nm)
        out = {'S_attr': np.empty(n), 'S_rep': np.empty(n), 'n_hot': np.empty(n, dtype=int)}
        step = max(1, int(MAX_ELEMS // max(1, len(self.i))))
        for a in range(0, n, step):
            r = maps_nm[a:a + step, self.i, self.j] * 10.0
            with np.errstate(over='ignore', invalid='ignore'):
                e = self.eps_alpha * ((self.sigma / r) ** (2 * self.mu) - 1) \
                    * ((self.rc / r) ** (2 * self.mu) - 1) ** (2 * self.nu)
            e = np.where(r < self.rc, e, 0.0) * f
            out['S_attr'][a:a + step] = np.minimum(e, 0.0).sum(1)
            out['S_rep'][a:a + step] = np.maximum(e, 0.0).sum(1)
            out['n_hot'][a:a + step] = (e > hot).sum(1)
        return out

    def dH_dlnI(self, maps_nm: np.ndarray, units: str = 'kJ') -> np.ndarray:
        """
        Per-sample dH/d ln I. Only Q depends on salt, through kappa ~ sqrt(I) at fixed cutoffs, so
        dH/d ln I = (kappa / 2) dQ/dkappa with dQ/dkappa = -sum C q_i q_j exp(-kappa r) / eps_r.
        """
        f = KCAL_TO_KJ if units == 'kJ' else 1.0
        out = np.zeros(len(maps_nm))
        if not self.kappa:
            return out
        step = max(1, int(MAX_ELEMS // max(1, len(self.i))))
        for a in range(0, len(maps_nm), step):
            r = maps_nm[a:a + step, self.i, self.j] * 10.0
            d = -QQR2E * self.qq * np.exp(-self.kappa * r) / self.dielectric
            out[a:a + step] = np.where(r < self.rc_dh, d, 0.0).sum(1)
        return out * (self.kappa / 2) * f

    def site_potential(self, maps_nm: np.ndarray, units: str = 'kJ') -> np.ndarray:
        """
        (n_samples, N) Debye potential at each residue from all other charges, phi_i = sum_j C q_j exp(-kappa r) /
        (eps_r r) over non-excluded pairs within the largest Debye cutoff (also for uncharged residues, which have no
        cutoff of their own), as BENDER-MT salt_ph_phospho.py. Adding charge dq at residue i changes Q by dq phi_i.
        """
        from scipy import sparse
        f = KCAL_TO_KJ if units == 'kJ' else 1.0
        n, N, q = len(maps_nm), len(self.sequence), self.charges
        rc = self.rc_dh_table
        phi = np.zeros((n, N))
        if not self.kappa or rc == 0.0:
            return phi
        p = np.arange(len(self.i))
        M = sparse.csr_matrix((np.concatenate([q[self.j], q[self.i]]),
                               (np.concatenate([self.i, self.j]), np.concatenate([p, p]))), shape=(N, len(p)))
        step = max(1, int(MAX_ELEMS // max(1, len(self.i))))
        for a in range(0, n, step):
            r = maps_nm[a:a + step, self.i, self.j] * 10.0
            g = np.where(r < rc, QQR2E * np.exp(-self.kappa * r) / (self.dielectric * r), 0.0)
            phi[a:a + step] = (M @ g.T).T
        return phi * f


def _read_seq_dat(path: str):
    """Sequence, per-atom LAMMPS types (ordered by atom id), zero-based bonds and cubic box length (A)."""
    lines = open(path).read().splitlines()
    seq = lines[0].split('|')[-1].strip().upper()
    sec = {l.strip(): k for k, l in enumerate(lines) if l.strip() in ('Masses', 'Atoms', 'Bonds')}
    lo, hi = next((l.split()[:2] for l in lines if l.strip().endswith('xlo xhi')), (None, None))
    box = float(hi) - float(lo) if lo is not None else None
    atoms = []
    for l in lines[sec['Atoms'] + 1:sec['Bonds']]:
        s = l.split('#')[0].split()
        if len(s) >= 7:
            atoms.append((int(s[0]), int(s[2])))
    atoms.sort()
    bonds = []
    for l in lines[sec['Bonds'] + 1:]:
        s = l.split('#')[0].split()
        if len(s) >= 4:
            bonds.append((int(s[2]) - 1, int(s[3]) - 1))
    types = [t for _, t in atoms]
    if len(types) != len(seq):
        raise ValueError(f'{path}: {len(types)} atoms vs sequence length {len(seq)}')
    return seq, types, bonds, box
