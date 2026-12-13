# Instability Diagnostics: Fields, Commands, and Source Excerpts

This reference holds engine-specific fields, run-0 forms, AMBER control examples, and the exact synthetic case behind `SKILL.md`. Decision logic and interpretation live in `SKILL.md`. From the Skill directory, run the case with `python3 scripts/check_case.py`.

## LAMMPS

### Bracketing fields

Thermo output supplies step, temperature, energies, and atom counts used by the bracketing rule. Maximum force and nearest-contact distance require a per-atom quantity (a `compute` reduced to a scalar for thermo output, or a `dump` inspected directly). Keep the same output cadence in a control run so the first crossing step is resolvable.

### Run forms and setup semantics

From the `run` command examples and description: `run N`, `run N upto`, `run N start S0 stop S1`, and a form carrying an `every` interval with a per-interval command such as a `print`. `upto` means starting at the current timestep and advancing to the specified timestep; if the current timestep is 10,000, `run 100000 upto` advances 90,000 steps. Sources: [lammps-run-f0002](https://docs.lammps.org/stable/run.html) (Examples ¶2), [lammps-run-f0006](https://docs.lammps.org/stable/run.html) (Description ¶6).

If a script changes the system between two runs — adding or removing a fix, dump, or compute, changing a neighbor-list parameter, using `set`, or writing a restart that can migrate atoms — the initial setup typically must be redone, and `pre no` is then an error because LAMMPS cannot detect the change. Source: [lammps-run-f0012](https://docs.lammps.org/stable/run.html) (Description ¶12).

A zero-length run at a candidate configuration therefore checks the starting state's energies and forces under the *current* settings; it does not establish the stability of later steps. It is useful only when the intervening edits and the setup flag satisfy the rule above.

### Nonfinite values and initialization overlap

Some potentials overflow or divide by zero on close contacts or bad geometries for the force styles in use, producing forces that are no longer representable; the program usually continues, but there is no recovery and the values propagate. Source: [lammps-errors-f0013](https://docs.lammps.org/stable/Errors_details.html) (Pressure, forces, positions becoming NaN or Inf ¶13).

If NaN or Inf appears in the first simulation step, the most common cause is overlapping atoms, which may be invisible because the atoms sit on top of each other. The cited test is `delete_atoms 0.1 all all` combined with monitoring how many atoms are removed; a nonzero count indicates overlap. Overlap can also arise across periodic boundaries when the box is too small, for example sized from min/max positions without padding. Source: [lammps-errors-f0014](https://docs.lammps.org/stable/Errors_details.html) (Pressure, forces, positions becoming NaN or Inf ¶14).

### Fast-moving atoms and boundaries

Atoms can be lost when their velocity lets them cross a sub-domain within one timestep; this often follows close contacts, or a rapidly changing box (for example a large initial shrink-wrap box that collapses on the first step). For the collapsing-box case the cited remedy can be `m` rather than `s` as the boundary condition. Source: [lammps-errors-f0009](https://docs.lammps.org/stable/Errors_details.html) (Fast moving atoms ¶9).

The timestep must be small enough for stable numerical integration given potential steepness and atomic mass; if the timestep is too large during initialization or extreme dynamics, temporary `fix nve/limit` or `fix dt/reset` can help. Source: [lammps-errors-f0011](https://docs.lammps.org/stable/Errors_details.html) (Fast moving atoms ¶11).

Visualizing close to the failure point helps; frequent trajectory output may be needed, and `dump_modify delay` can postpone output until the critical section to keep files manageable, with a smaller test system also helpful. Source: [lammps-errors-f0004](https://docs.lammps.org/stable/Errors_details.html) (Visualize your trajectory ¶4).

### Lost atoms and `thermo_modify lost`

By default LAMMPS checks at every thermodynamic output that the total atom count matches the sum of atoms owned by MPI ranks. Lost atoms are in most cases unexpected and due to extremely high velocities from instabilities; in sputtering and surface evaporation they can be expected material behavior. The default `lost` value `error` can be changed to `warn` or `ignore` to avoid the abort. Source: [lammps-errors-f0042](https://docs.lammps.org/stable/Errors_details.html) (Lost atoms ¶42).

`thermo_modify lost ignore` should be used only when atoms should leave the system; ignoring a problem does not solve it. Source: [lammps-errors-f0012-ignore](https://docs.lammps.org/stable/Errors_details.html#ignoring-lost-atoms) (Ignoring lost atoms ¶12).

## OpenMM

`StateDataReporter(file, reportInterval, ...)` writes selected quantities — including `potentialEnergy`, `kineticEnergy`, `totalEnergy`, `temperature`, `volume`, and `density` — to a file at the given interval. The `reportInterval` argument sets sampling density; increase it around a suspected crossing. It reports the requested values and does not prevent a nonfinite state. Sources: [openmm-state-reporter-f0001](https://docs.openmm.org/latest/api-python/generated/openmm.app.statedatareporter.StateDataReporter.html) (class signature ¶1), [openmm-state-reporter-f0002](https://docs.openmm.org/latest/api-python/generated/openmm.app.statedatareporter.StateDataReporter.html) (Description ¶2), [openmm-state-reporter-f0004](https://docs.openmm.org/latest/api-python/generated/openmm.app.statedatareporter.StateDataReporter.html) (`__init__` ¶4).

## AMBER

### Controls (configuration context, not defaults)

A minimization example with Cartesian restraints uses `imin=1, maxcyc=200, ntpr=5, ntr=1, restraint_wt=1.0, restraintmask=':1-58'`. A plain MD example uses `imin=0, irest=1, ntx=5, ntt=3, temp0=300.0, gamma_ln=5.0, ntp=1, taup=2.0, ntb=2, ntc=2, ntf=2, nstlim=500000, ntwx=1000, ntpr=200`. Both are examples from the manual; the value chosen for `ntpr` governs how densely `mdout` can bracket a crossing. Sources: [amber-manual-f0011](https://ambermd.org/doc12/Amber24.pdf) (PDF p.386 ¶11), [amber-manual-f0012](https://ambermd.org/doc12/Amber24.pdf) (PDF p.386 ¶12).

### Restart writes

Every `ntwr` steps the `restrt` file is written; regardless of `ntwr`, a restart is written at the end of the run (after `nstlim` steps for dynamics or `maxcyc` for minimization). If `ntwr < 0`, a unique copy `restrt_<nstep>` is written every `abs(ntwr)` steps. A crash can therefore still lose the last interval. Source: [amber-manual-f0039](https://ambermd.org/doc12/Amber24.pdf) (PDF p.389 ¶39).

### Velocity convention

Velocity output controls whether half-step-ahead velocities (0, default) or on-step velocities (1) are printed. On-step velocities correspond to the reported kinetic energy and temperature, so match the convention when interpreting velocity-based spikes. Source: [amber-manual-f0044](https://ambermd.org/doc12/Amber24.pdf) (PDF p.390 ¶44).

## Foundations

Total energy is a constant of motion in classical mechanics, and testing energy conservation is a straightforward correctness check for an MD code. Source: [foundations-f0018](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) (PDF p.3 ¶18). Use conservation of *total* energy only where the integrator and any thermostat, barostat, or external work allow it.

Minimization ideally reaches a state from which numerical integration proceeds without overly large displacements, but it supplies positions only; starting velocities must still be assigned. Source: [foundations-f0079](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) (PDF p.12 ¶79).

The timestep is set by the fastest motion present; for example rigid water permits a larger timestep than flexible O–H vibrations, which classically need about 1 fs. Use this to reason about whether a given timestep resolves the steepest motion, not as a universal threshold. Source: [foundations-f0017](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) (PDF p.3 ¶17).

Periodic boundaries tile space so long-range interactions can be included; severe errors often come from neglecting electrostatics beyond a cutoff, which is why periodic treatment is used. This is context for distinguishing a boundary mismatch from physical loss, not an instability default. Source: [foundations-f0042](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) (PDF p.7 ¶42).

## Synthetic case (`check_case.py`)

The case is synthetic: it runs no engine and reads no trajectory file. It applies a bracketing rule to hard-coded records and prints the first nonfinite step class, then a count change, then `no recorded anomaly`. The assertion block fixes these expected outcomes.

```python
def locate(records, expected_count):
    for step, energy, force, count in records:
        if not (isfinite(energy) and isfinite(force)):
            return step, "nonfinite at initialization" if step == 0 else "nonfinite after stepping"
        if count != expected_count:
            return step, "particle count changed"
    return None, "no recorded anomaly"
```

Records and outputs:

| Case | Records (step, energy, force, count) | Output |
| --- | --- | --- |
| Initial failure | (0, inf, 1.0, 8) | `Initial failure: (0, 'nonfinite at initialization')` |
| Coarse pilot | (0, −2.0, 1.5, 8), (1, −1.5, 4.0, 8), (2, nan, 9.0, 8) | `Coarse pilot: (2, 'nonfinite after stepping')` |
| Smaller step | (0, −2.0, 1.5, 8), (1, −1.9, 1.6, 8), (2, −1.8, 1.7, 8) | `Smaller step: (None, 'no recorded anomaly')` |
| Count check | (0, −2.0, 1.5, 8), (1, −1.9, 1.6, 7) | `Count check: (1, 'particle count changed')` |

Closing line of the script: "The table localizes symptoms. Confirm boundaries and compare controls over matched physical time before assigning a cause."

Limits: one expected count; no boundary type; no separation of timestep from neighbor settings; `no recorded anomaly` spans only three records; finiteness is the only test (no conservation check). The record ordering also makes the script report a nonfinite step before a same-step count change; that priority is a reporting convention, not a physical ordering. Replace the records with real engine output before a real diagnosis.
