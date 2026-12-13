---
name: md-verify-model-inputs
description: "Determines whether effective inputs describe the intended physical model, including a cross-engine comparison. Use when topology, coordinates, units, or box need to be reconciled, when particle order or missing parameters may be wrong, or when two engines should be compared on one configuration."
---

# Do These Inputs Describe the Model I Intend?

Decide first which question you are answering. A file that names the right parameters does not show what the engine used. Three targets need different evidence, in this order:

1. **Source configuration** — topology, coordinate, and data files as written.
2. **Effective inputs** — what the program parsed and expanded: the preprocessed topology, the interpreted run options, or the built `System`.
3. **Effective outputs** — the numeric energies and forces produced from those inputs.

Recover the effective inputs before trusting any energy or force. Compare two engines only after both sides pass that recovery, and only on a single configuration with matched terms.

## Recover Box, Periodicity, Units, and Mapping

| Check | What to recover | Failure signal | Consequence |
| --- | --- | --- | --- |
| Box and periodicity | Box basis vectors, true origin, which axes are periodic | Missing or zero box while a periodic model is intended; periodic axes differ between engines | Withhold lattice-dependent quantities (minimum-image distances, cutoff neighbor lists, pressure); continue with box-free checks |
| Units | Declared unit style and the fundamental quantities it implies | Reduced and physical values mixed; a mass/σ/ε/time relation that does not close | Treat as two different physical models; convert to one system before any comparison |
| Topology-to-coordinate mapping | How coordinates are read (positional or by ID) and how identities map to that order | Counts agree but a known ID resolves to the wrong position | Stop; every derived separation is wrong |
| Parameters | Every term present for the intended model, including inferred cross terms | Absent pair coefficients; implicit mixing where explicit values were expected | Record the gap; do not treat the effective model as intended until reconciled |

Periodic boundary conditions are what let a small nanoscale system approximate a bulk subsystem, and the full periodic sum is why the lattice matters for charges. [foundations, PDF page 10 ¶64](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) · [foundations, PDF page 7 ¶42](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

Units are a separate axis. In LAMMPS, every style except `lj` uses NIST physical constants, and `real` uses the thermochemical calorie = 4.184 J. [LAMMPS units, Description ¶3](https://docs.lammps.org/stable/units.html) In style `lj`, all quantities are unitless; LAMMPS sets mass, σ, ε, and k_B = 1, so the time unit must satisfy ε = mσ²/τ² and reduced temperature is T* = T k_B/ε. [LAMMPS units, Description ¶7](https://docs.lammps.org/stable/units.html) · [LAMMPS units, Description ¶11](https://docs.lammps.org/stable/units.html) A `lj` run and a `real` run are different physical models until exchange rates are chosen explicitly. Do not compare their raw numbers.

For the mapping, check order, not labels. In GROMACS the atom names come from the topology; names in the `-c` coordinate file are only read to warn when they differ, and only atom types generate interaction parameters. [gmx grompp, Description ¶12](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html) A matching name list therefore proves little about which position an identity receives. The LAMMPS data file fixes its own conventions: bond-angle atoms are ordered linearly with the central atom as the second entry, and the Angles section must follow the Atoms section. [LAMMPS read_data, Format of the body ¶95](https://docs.lammps.org/stable/read_data.html) Trailing `#` comments in data sections are annotations and need at least one blank before the `#`. [LAMMPS read_data, Format of the body ¶88](https://docs.lammps.org/stable/read_data.html)

For parameters, LAMMPS type pairs are symmetric — setting J,I stores the same as I,J — and unset I≠J pairs are inferred by mixing rules. [LAMMPS pair_coeff, Description ¶4](https://docs.lammps.org/stable/pair_coeff.html) · [LAMMPS pair_coeff, Description ¶8](https://docs.lammps.org/stable/pair_coeff.html) Types may be numeric or labels from `labelmap` or a data file. [LAMMPS pair_coeff, Syntax ¶1](https://docs.lammps.org/stable/pair_coeff.html) If you intended an explicit cross term and relied on mixing, the effective model is not the intended one. For `atom_style template`, molecular topology lives in molecule templates and cannot be given in Bonds/Angles sections. [LAMMPS read_data, Meaning of other header keywords ¶78](https://docs.lammps.org/stable/read_data.html) For ellipsoid, line, tri, and body styles, header flags count the finite-size atoms. [LAMMPS read_data, Meaning of other header keywords ¶77](https://docs.lammps.org/stable/read_data.html)

Exact target fields per engine are in the [engine field reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-verify-model-inputs/references/evidence.md).

## Separate Source from Effective Outputs

Mixing these categories hides a mismatch. A topology that says one thing, a preprocessor that dropped it, and an energy that reflects the drop are three different facts.

**GROMACS.** `gmx grompp` reads the topology, validates it, expands it from molecular to atomic description copying molecule types as needed, then reads coordinates and run parameters to write the run-input file. [gmx grompp, Description ¶11](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html) Three artifacts are distinct: `-pp` writes the preprocessed (expanded) topology [gmx grompp, Description ¶16](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html); `mdout.mdp` holds the interpreted run options; `gmx dump` shows the run-input file contents and `gmx check` compares two run-input files. [gmx grompp, Description ¶21](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html) Take note of every warning on screen and correct where needed; preserve warnings verbatim as data about what the engine did not accept. [gmx grompp, Description ¶21](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html)

**LAMMPS.** Data file, `pair_coeff` commands, and effective atom types are three layers. Read the expanded type list and explicit coefficients, not just source commands.

**OpenMM.** The `System` built by `forcefield.createSystem(pdb.topology, nonbondedMethod=PME, nonbondedCutoff=1*nanometer, constraints=HBonds)` is the effective input; it records the method, cutoff, and constraints. [OpenMM user guide, 3.1 ¶11](https://docs.openmm.org/latest/userguide/application/02_running_sims.html) The full chain — read PDB, build `System`, set positions, run — is shown in [OpenMM user guide, 3.1 ¶2](https://docs.openmm.org/latest/userguide/application/02_running_sims.html). The `System` object, not the XML, is what you compare.

**AMBER.** `sander -p prmtop -c inpcrd` takes the molecular topology, force field, periodic box type, and atom/residue names from the prmtop, and initial coordinates (optionally velocities and box size) from inpcrd; it writes `mdout`, `mdcrd`, `restrt`. [AMBER manual, PDF page 385 ¶9](https://ambermd.org/doc12/Amber24.pdf) · [AMBER manual, PDF page 384 ¶7](https://ambermd.org/doc12/Amber24.pdf) Where the archive holds exact prmtop fields, treat the prmtop as an effective input; otherwise treat it as source.

## Cross-Engine Comparison on One Configuration

Compare only when both sides describe the same model: same particles and order, same box and periodicity, same units, same parameters, same nonbonded treatment. Then compare a single configuration, term by term.

| Term or convention | Why it changes the number | When component comparison is appropriate |
| --- | --- | --- |
| Cutoff handling | For a simple potential shift, pair forces below the cutoff are unchanged away from the cutoff | Check the cutoff and distinguish a potential shift from force shifting or switching |
| Shifted energy reference | Subtracting the cutoff value changes each included pair's energy | Reconcile that convention at the matched configuration. The total offset can change with the number of included pairs |
| Long-range electrostatics | Lattice sums are needed to include all periodic charge interactions; simple truncation gives severe errors | Compare only when both use the same lattice-sum method and parameters |
| Units | Reduced and physical quantities differ by declared fundamentals | Convert to one system first |
| Constraints and masses | Constraints alter the effective Hamiltonian | Match constraint sets, or isolate a constraint-free term |

Forces are local derivatives and are the more robust cross-engine quantity. Component energies are appropriate only when both engines attribute energy to the same terms and use the same reference. A shifted energy differs from an unshifted one by a constant even when the force field is identical; an energy mismatch at one separation that is a pure constant shift is a convention difference, not a model difference. Configurations are weighted by exp[−U/(k_B T)], so the zero of U must be fixed before energies are compared physically. [foundations, PDF page 5 ¶28](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) Classical MM generally fixes topology and chemistry, so a mid-run change of identity is a different model. [foundations, PDF page 2 ¶12](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

Take one configuration from a trustworthy source, compute the same term in each engine, and record the exact separation, parameters, cutoff, and shift.

## Inspect the Data

Work in this order. Stop when a check fails at the level the next step needs.

1. **Counts.** Confirm the coordinate, topology, and parameter files agree on atoms and types. For template styles, check template counts against bond/angle headers.
2. **Mapping.** Replay how coordinates are read. Build the ID-to-position order and compare a few known IDs against a reference structure. Do not rely on name matching.
3. **Box and periodic axes.** Record vectors and periodic flags; confirm they are non-zero and match the intended model.
4. **Units.** Identify the style and implied fundamentals; convert a known value both ways and verify it closes.
5. **Parameters.** Confirm every explicit term, including cross terms. Flag anything inferred by mixing.
6. **Effective inputs.** Produce the expanded topology / `System` / prmtop fields and compare against the source.
7. **Effective outputs.** Compute energies and forces on one configuration; compare across engines only where matched.

## Executable Case

From this Skill's directory, run:

```bash
python3 scripts/check_case.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-verify-model-inputs/scripts/check_case.py) builds a two-particle LJ pair with a fixed topology-to-coordinate mapping and a shifted-versus-unshifted potential, then compares forces at one separation. The output is synthetic and exercises mapping and the shift-versus-parameter distinction on a single record.

```
IDs 10, 20 map to (0.0, 1.2) in topology order
Shifted-minus-base energy: +0.016317; radial force agrees: -2.211693
Doubling epsilon changes the radial force to -4.423387
```

Read each output against a check:

- `IDs 10, 20 map to (0.0, 1.2) in topology order` — coordinates are stored for IDs 20 and 10 but read in topology order 10, 20, giving positions 0.0 then 1.2 and separation r = 1.2. This line is the check that reconciles a store whose slots are in coordinate order; here it passes. A failure would make r wrong and every derived number wrong with it.
- The shifted-minus-base energy is +0.016317. The shift subtracts `U(r_c)`; for this case `U(2.5) = −0.016317` in the same reduced energy units.
- `radial force agrees: -2.211693` — the force is identical with and without the shift, as expected because the shift is a constant. This is why force comparison is the appropriate cross-engine diagnostic.
- `Doubling epsilon changes the radial force to -4.423387` — a factor-of-two parameter difference doubles the force exactly. A force that scales with an input coefficient identifies a parameter mismatch, not a convention mismatch.

**Reportable conclusion.** The two potential conventions give the same radial force at this separation. The energy difference is explained by the shift. Doubling epsilon changes the force, which shows a parameter mismatch. Agreement on one term and one configuration does not establish global engine equivalence.

## Report or Stop

Report, at minimum:

- Box vectors, periodic axes, unit style, and mapping as recovered.
- The effective inputs inspected (expanded topology, `System`, prmtop fields) and the warnings, verbatim.
- Which terms matched across engines, at which configuration, and which difference is a convention (shift) versus a parameter mismatch (scaling).
- The constant energy offset wherever a shift applies.

Stop and withhold anything the lattice or cutoff defines if the box or periodicity is missing, if parameters are absent and not deliberately inferred, if the unit style is unknown, or if the mapping cannot be established. Report the within-term force comparison where possible and label the energy result as pending reconciliation. Downstream decisions belong to sibling skills: sampling to `md-assess-sampling`, alchemical estimates to `md-assess-alchemical-estimate`, transport to `md-estimate-transport`, and run continuity to `md-verify-run-continuity`.
