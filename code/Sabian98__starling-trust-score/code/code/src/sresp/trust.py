"""
Per-sample quantities for the KDD 2027 trust score, shared by the Mac scorer (scripts/trust_cap.py) and the GAIVI_TRUST
jobs (sampling and relaxation), so both compute exactly the same thing. Numpy only.

per_sample  Rg, H, H with every repulsive Wang-Frenkel pair energy capped at c kT, and clash summaries, from distance maps
dumps      LAMMPS native dumps for the relaxation (frames numbered 1..n so read_dump finds them by timestep)
"""
from __future__ import annotations

import numpy as np

from . import KCAL_TO_KJ, R_KJ, io
from .forcefield.mpipi_gg import MpipiGG

MAX_ELEMS = 4_000_000
T_K = 300.0
RELAX_TAIL = """
# ---- relaxation of STARLING frames (sresp.trust, same recipe as GAIVI_FIX/relax) ----
timestep {timestep}
thermo 1000
min_style cg
min_modify dmax {dmax}
variable seed equal {seed}+7*v_k
variable k loop {k0} {n}
label frame
read_dump frames.dump ${{k}} x y z box yes
minimize 0.0 {ftol} {maxiter} {maxeval}
write_dump all custom {min_dump} id x y z modify sort id append yes
velocity all create {T} ${{seed}} rot yes dist gaussian
fix fxnve all nve
fix fxlange all langevin {T} {T} {damp} ${{seed}}
run {md_steps}
unfix fxlange
unfix fxnve
write_dump all custom {md_dump} id x y z modify sort id append yes
next k
jump SELF frame
"""


def wf_pairs(ff: MpipiGG, r_nm, idx):
    """Wang-Frenkel energies (kJ/mol) of the pairs idx (indices into ff.i/ff.j) at distances r_nm (n, len(idx))."""
    r = r_nm * 10.0
    with np.errstate(over='ignore', invalid='ignore'):
        e = ff.eps_alpha[idx] * ((ff.sigma[idx] / r) ** (2 * ff.mu[idx]) - 1) \
            * ((ff.rc[idx] / r) ** (2 * ff.mu[idx]) - 1) ** (2 * ff.nu[idx])
    return np.where(r < ff.rc[idx], e, 0.0) * KCAL_TO_KJ


def per_sample(ff: MpipiGG, maps: np.ndarray, caps=(0.5, 1.0, 2.0), hot_kT: float = 2.0, T: float = T_K) -> dict:
    """Per-sample Rg (nm), H and H capped at each c kT (kJ/mol), clash sum, deepest clash and pairs above hot_kT (kT)."""
    kT = R_KJ * T
    t = ff.terms(maps)
    H = t['B'] + t['S'] + t['Q']
    n = len(maps)
    excess = {c: np.zeros(n) for c in caps}
    sum_pos, max_pos, n_hot = np.zeros(n), np.zeros(n), np.zeros(n)
    idx = np.arange(len(ff.i))
    step = max(1, MAX_ELEMS // max(1, len(idx)))
    for a in range(0, n, step):
        pos = np.maximum(wf_pairs(ff, maps[a:a + step][:, ff.i, ff.j], idx), 0.0) / kT
        sum_pos[a:a + step] = pos.sum(1)
        max_pos[a:a + step] = pos.max(1) if pos.shape[1] else 0.0
        n_hot[a:a + step] = (pos > hot_kT).sum(1)
        for c in caps:
            excess[c][a:a + step] = np.maximum(pos - c, 0.0).sum(1) * kT
    out = {'rg': io.rg_from_maps(maps), 'H': H, 'clash_sum_kT': sum_pos, 'clash_max_kT': max_pos, 'n_hot': n_hot}
    for c in caps:
        out[f'Hcap{c:g}'] = H - excess[c]
    return out


def write_dump(path: str, xyz_A: np.ndarray, box_A: float):
    """LAMMPS native dump of (F, N, 3) coordinates in A, wrapped into [0, L), frames numbered 1..F."""
    xyz = np.mod(xyz_A, box_A)
    n = xyz.shape[1]
    with open(path, 'w') as fh:
        for k, frame in enumerate(xyz, start=1):
            fh.write(f'ITEM: TIMESTEP\n{k}\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n')
            fh.write(f'0.0 {box_A:.1f}\n' * 3)
            fh.write('ITEM: ATOMS id x y z\n')
            fh.write(''.join(f'{a} {x:.8f} {y:.8f} {z:.8f}\n' for a, (x, y, z) in enumerate(frame, start=1)))


def read_dump(path: str) -> tuple[np.ndarray, float]:
    """Frames (F, N, 3) in A and the box length from a dump of `id x y z` (atoms sorted by id)."""
    frames, L = [], None
    with open(path) as fh:
        lines = fh.read().splitlines()
    k = 0
    while k < len(lines):
        n = int(lines[k + 3])
        L = float(lines[k + 5].split()[1])
        rows = np.array([l.split() for l in lines[k + 9:k + 9 + n]], dtype=float)
        frames.append(rows[np.argsort(rows[:, 0]), 1:4])
        k += 9 + n
    return np.array(frames), L


def unwrap(xyz_A: np.ndarray, box_A: float) -> np.ndarray:
    """Whole chains from wrapped frames (minimum-image bond vectors)."""
    box = np.zeros((len(xyz_A), 3, 3))
    box[:, [0, 1, 2], [0, 1, 2]] = box_A
    return io.unwrap_chain(xyz_A, box)
