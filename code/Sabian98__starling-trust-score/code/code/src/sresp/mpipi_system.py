"""
Mpipi-GG system files (seq.dat, run.in) for any sequence, for regions without an MD folder (the human-proteome IDRs of
the KDD trust score). Same conventions as the BENDER-BIO / GAIVI_XFF builder (run_mpipi_from_fasta.py): local atom
types numbered by the global Mpipi-GG index of the residues present, K and R +0.75, His +0.375, D and E -0.75,
harmonic bonds (9.6 kcal/mol/A^2, 3.81 A), wf/cut 25 A plus coul/debye kappa 0.126 at 150 mM, dielectric 80,
special_bonds fene. The pair parameters come from the public Mpipi-GGv23-r1 file (forcefield/data/mpipi_gg_v23.in).

Only the system definition is written (no minimize, run, dump or thermostat), which is what the energy evaluator
(MpipiGG.from_run) and the relaxation input (relax.in = system + tail) need. Atoms sit on a straight line in the box.

    write_system('MDDSPK...', 'sysdir', name='Q9XXXX_12_88')
    ff = MpipiGG.from_run('sysdir')
"""
from __future__ import annotations

import os

TEMPLATE = os.path.join(os.path.dirname(__file__), 'forcefield', 'data', 'mpipi_gg_v23.in')
AA_TO_GLOBAL = {'M': 1, 'G': 2, 'K': 3, 'T': 4, 'R': 5, 'A': 6, 'D': 7, 'E': 8, 'Y': 9, 'V': 10,
                'L': 11, 'Q': 12, 'W': 13, 'F': 14, 'S': 15, 'H': 16, 'N': 17, 'P': 18, 'C': 19, 'I': 20}
AA_MASS = {'M': 131.197, 'G': 57.052, 'K': 128.174, 'T': 101.105, 'R': 156.188, 'A': 71.078, 'D': 115.089,
           'E': 129.116, 'Y': 163.176, 'V': 99.132, 'L': 113.159, 'Q': 128.131, 'W': 186.213, 'F': 147.177,
           'S': 87.078, 'H': 137.141, 'N': 114.104, 'P': 97.116, 'C': 103.144, 'I': 113.159}
CHARGE = {3: 0.75, 5: 0.75, 16: 0.375, 7: -0.75, 8: -0.75}
_WF: dict[tuple[int, int], str] | None = None


def box_length_A(n: int) -> int:
    """Cubic box edge of the builder: 500 A, or (N/5 + 20) nm above 300 residues."""
    return int(n / 5 + 20) * 10 if n > 300 else 500


def _wf_table() -> dict[tuple[int, int], str]:
    global _WF
    if _WF is None:
        _WF = {}
        for line in open(TEMPLATE):
            p = line.split()
            if len(p) > 4 and p[0] == 'pair_coeff' and p[3] == 'wf/cut':
                gi, gj = int(p[1]), int(p[2])
                if gi <= 20 and gj <= 20:
                    _WF[(min(gi, gj), max(gi, gj))] = ' '.join(p[4:]).split('#')[0].strip()
    return _WF


def write_system(sequence: str, outdir: str, name: str = 'chain') -> None:
    seq = sequence.upper()
    bad = sorted(set(seq) - set(AA_TO_GLOBAL))
    if bad:
        raise ValueError(f'{name}: non-standard residues {bad}')
    n = len(seq)
    used = sorted({AA_TO_GLOBAL[a] for a in seq})
    loc = {g: k + 1 for k, g in enumerate(used)}
    aa_of = {v: k for k, v in AA_TO_GLOBAL.items()}
    L = box_length_A(n)
    os.makedirs(outdir, exist_ok=True)
    c = L / 2.0
    z0 = c - 3.81 * (n - 1) / 2.0
    lines = [f'Mpipi-GG: {name} | {seq}', '', f'{n} atoms', f'{n - 1} bonds', '', f'{len(used)} atom types',
             '1 bond types', '', f'0.0 {L} xlo xhi', f'0.0 {L} ylo yhi', f'0.0 {L} zlo zhi', '', 'Masses', '']
    lines += [f'{loc[g]} {AA_MASS[aa_of[g]]}  # {aa_of[g]}' for g in used]
    lines += ['', 'Atoms', '']
    lines += [f'{i + 1} 1 {loc[AA_TO_GLOBAL[a]]} 0.0 {c:.4f} {c:.4f} {z0 + 3.81 * i:.4f}' for i, a in enumerate(seq)]
    lines += ['', 'Bonds', ''] + [f'{i + 1} 1 {i + 1} {i + 2}' for i in range(n - 1)]
    open(os.path.join(outdir, 'seq.dat'), 'w').write('\n'.join(lines) + '\n')

    wf = _wf_table()
    charged = [g for g in used if g in CHARGE]
    run = [f'# Mpipi-GG system: {name} | {n} res (sresp.mpipi_system, system definition only)',
           '# Force field: Mpipi-GGv23-r1 (Lotthammer et al. Nat Methods 2024)', 'units real', 'dimension 3',
           'boundary p p p', 'atom_style full', 'bond_style harmonic', 'dielectric 80.0', '', 'read_data seq.dat', '']
    # positive types first, then negative, as the builder writes them
    run += [f'set type {loc[g]} charge {CHARGE[g]}  # {aa_of[g]}'
            for g in sorted(charged, key=lambda g: (CHARGE[g] < 0, loc[g]))]
    run += ['', 'bond_coeff 1 9.600 3.81', '']
    pairs = [(gi, gj) for k, gi in enumerate(used) for gj in used[k:]]
    if charged:
        run += ['pair_style hybrid/overlay wf/cut 25.0 coul/debye 0.126 0.0', '']
        run += [f'pair_coeff {loc[gi]} {loc[gj]} wf/cut {wf[(gi, gj)]}' for gi, gj in pairs]
        run += [f'pair_coeff {loc[gi]} {loc[gj]} coul/debye 35.' for k, gi in enumerate(charged) for gj in charged[k:]]
    else:
        run += ['pair_style wf/cut 25.0', '']
        run += [f'pair_coeff {loc[gi]} {loc[gj]} {wf[(gi, gj)]}' for gi, gj in pairs]
    run += ['', 'special_bonds fene', '', 'comm_modify cutoff 40.0', 'comm_style brick', '', 'neighbor 3.5 bin',
            'neigh_modify every 1 delay 0 check yes', '']
    open(os.path.join(outdir, 'run.in'), 'w').write('\n'.join(run) + '\n')
