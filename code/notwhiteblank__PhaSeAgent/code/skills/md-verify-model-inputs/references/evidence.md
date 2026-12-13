# Engine Field and Diagnostic Reference

Supporting detail for `md-verify-model-inputs`. Use with the [main skill](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-verify-model-inputs/SKILL.md) and the [case script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-verify-model-inputs/scripts/check_case.py). Fields and commands below come from the cited sources; do not invent values.

## GROMACS

- `gmx grompp` reads a topology and expands it from molecular to atomic description, copying molecule types as needed, then reads coordinates and run parameters to write the run-input file. [gmx grompp, Description ¶11](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html)
- `-pp` writes the preprocessed topology for inspection. [gmx grompp, Description ¶16](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html)
- `mdout.mdp` holds the interpreted input `grompp` read; `gmx dump` shows the run-input file; `gmx check` compares two run-input files. [gmx grompp, Description ¶21](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html)
- Keep every warning shown on screen; correct where needed. [gmx grompp, Description ¶21](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html)
- Atom names come from the topology; names in the `-c` coordinate file are only used for warnings; atom types generate parameters. [gmx grompp, Description ¶12](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html)

**Synopsis flags** (current manual): `-f`, `-c`, `-r`, `-rb`, `-n`, `-p`, `-t`, `-e`, `-po`, `-pp`, `-o`, among others. [gmx grompp, Synopsis ¶10](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html) Use the version you run; the flag set is version-dependent.

## LAMMPS

**Units.** Every style except `lj` uses NIST physical constants; `real` uses the thermochemical calorie = 4.184 J. [LAMMPS units, Description ¶3](https://docs.lammps.org/stable/units.html) In style `lj`, all quantities are unitless; mass, σ, ε, and k_B = 1; the time unit must satisfy ε = mσ²/τ²; reduced temperature is T* = T k_B/ε. [LAMMPS units, Description ¶7](https://docs.lammps.org/stable/units.html) · [LAMMPS units, Description ¶11](https://docs.lammps.org/stable/units.html)

**Data file.** Bond-angle atoms are ordered linearly with the second atom central; the Angles section follows the Atoms section. [LAMMPS read_data, Format of the body ¶95](https://docs.lammps.org/stable/read_data.html) Trailing `#` comments need at least one blank before the `#`. [LAMMPS read_data, Format of the body ¶88](https://docs.lammps.org/stable/read_data.html) For `atom_style template`, topology lives in molecule templates and cannot be given in Bonds/Angles sections. [LAMMPS read_data, Meaning of other header keywords ¶78](https://docs.lammps.org/stable/read_data.html) For ellipsoid/line/tri/body styles, header flags count the finite-size atoms. [LAMMPS read_data, Meaning of other header keywords ¶77](https://docs.lammps.org/stable/read_data.html)

**pair_coeff.** Type pairs are symmetric: setting J,I equals I,J; missing I≠J default to mixing rules. [LAMMPS pair_coeff, Description ¶4](https://docs.lammps.org/stable/pair_coeff.html) · [LAMMPS pair_coeff, Description ¶8](https://docs.lammps.org/stable/pair_coeff.html) Types are numeric or labels from `labelmap` or a data file. [LAMMPS pair_coeff, Syntax ¶1](https://docs.lammps.org/stable/pair_coeff.html)

## OpenMM

The `System` built by `forcefield.createSystem(pdb.topology, nonbondedMethod=PME, nonbondedCutoff=1*nanometer, constraints=HBonds)` is the effective input; it records the method, cutoff, and constraints. [OpenMM user guide, 3.1 ¶11](https://docs.openmm.org/latest/userguide/application/02_running_sims.html) The example shows the read-build-set-run chain. [OpenMM user guide, 3.1 ¶2](https://docs.openmm.org/latest/userguide/application/02_running_sims.html)

## AMBER

`sander` takes `-p prmtop` (molecular topology, force field, periodic box type, atom/residue names) and `-c inpcrd` (initial coordinates, optional velocities and box size); it writes `mdout`, `mdcrd`, `restrt`. [AMBER manual, PDF page 385 ¶9](https://ambermd.org/doc12/Amber24.pdf) · [AMBER manual, PDF page 384 ¶7](https://ambermd.org/doc12/Amber24.pdf) Where the archive holds exact prmtop fields, the prmtop is usable as an effective input.

## Concepts

Periodic boundary conditions let small systems approximate a bulk subsystem. [foundations, PDF page 10 ¶64](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) Long-range charge interactions need lattice sums; truncation gives severe errors. [foundations, PDF page 7 ¶42](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) Configurations are weighted by exp[−U/(k_B T)]. [foundations, PDF page 5 ¶28](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) Classical MM generally fixes topology and chemistry. [foundations, PDF page 2 ¶12](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

## Case Diagnostic Procedure

Run from the skill directory:

```bash
python3 scripts/check_case.py
```

Expected output (synthetic):

```
IDs 10, 20 map to (0.0, 1.2) in topology order
Shifted-minus-base energy: +0.016317; radial force agrees: -2.211693
Doubling epsilon changes the radial force to -4.423387
```

| Output | Check | Interpretation |
| --- | --- | --- |
| Mapping line | Coordinate store order 20, 10 is re-read in topology order 10, 20 → 0.0, 1.2 | Mapping confirmed for this record; r = 1.2 |
| Shifted-minus-base energy | Constant offset at cutoff 2.5: 4ε[(σ/r_c)¹² − (σ/r_c)⁶] | Convention, not model difference |
| Radial force agrees | Force identical with and without shift | Forces robust to shift; correct comparison quantity |
| Doubling epsilon | Force scales by two | Parameter mismatch shows as linear force change |

Limits: synthetic, two-particle, one separation, one potential term; no long-range electrostatics, constraints, or many-body forces. It exercises input mapping and the shift-versus-parameter distinction on a single configuration only.
