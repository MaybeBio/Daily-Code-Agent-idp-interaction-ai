---
name: md-diagnose-instability
description: "Localizes a molecular dynamics instability to its first failing step and a candidate mechanism. Use when a run aborts, energies or forces become nonfinite, velocities explode, or atoms go missing, and the cause must be separated into initialization, integration, boundary, or bookkeeping before the protocol changes."
---

# Which Step First Stopped Being Trustworthy?

The reader has a failed or degraded run and has not yet changed the protocol. The decision is narrower than "how do I make it run": it is which step index first departed from a trustworthy state, and which class of cause the evidence still supports. An abort message reports where the code gave up, not where the science broke. Changing the timestep, boundary, or thermostat before bracketing the symptom can suppress the signal that would have identified the cause.

## Separate the Failure Classes

Read the earliest recorded anomaly in your own output, not the abort text.

| Earliest signal | Working class | First probe |
| --- | --- | --- |
| Nonfinite energy or force at step 0 | A failure already exists before integration | Inspect geometry, parameters, units, and initial force and energy records |
| Finite at step 0, nonfinite after stepping | Force evaluation or integration under motion | Bracket the crossing step, then vary one setting at a time from the same start |
| Nonfinite local force with a finite reported global energy | Local failure or a mismatch in the reported fields | Match the exact step and inspect the local force, geometry, and force calculation |
| Energies finite, particle count falls | Possible boundary outflow, excessive motion, changed topology, or engine bookkeeping | Check boundaries, whether removal was intended, and motion before the count change |
| Count fixed, energy or temperature drifts upward | Slow instability (timestep, thermostat, integrator) | Compare energy and temperature over matched physical time |
| Abort only, no per-step record | Not yet localized | Increase output density around the suspected segment before concluding |

A zero-step check such as `run 0` in LAMMPS probes the current configuration without advancing the integrator. Inspect the actual observable being diagnosed. A finite energy column alone does not verify every particle force or predict subsequent stability. [LAMMPS run](https://docs.lammps.org/stable/run.html)

## Branch on the Bracket

### Nonfinite at Initialization (step 0)

The most common stated cause is overlapping atoms, including overlaps across periodic boundaries when the box is too small — for example, a box sized from min/max positions without padding. Overlaps may be invisible on screen because the atoms sit effectively on top of each other. The cited test inserts `delete_atoms 0.1 all all` and checks how many atoms are removed; a nonzero count is an indication of overlapping atoms. Treat the count as an indication and then inspect the actual geometry; do not take a clean rerun as proof. [LAMMPS: NaN/Inf ¶14](https://docs.lammps.org/stable/Errors_details.html)

Route: minimize the identical starting state and inspect initial contacts and very short separations, then re-evaluate. Minimization is intended to reach a state from which numerical integration can proceed without overly large displacements, but it yields positions only; starting velocities must still be assigned from a defined distribution. [LiveCoMS Foundations ¶79](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

### Finite at Start, Nonfinite After Stepping

Bracket the crossing step with denser output. The candidates that can act at or before that step are the timestep relative to the steepest potential present, neighbor-list freshness or coverage, and any rapid box change. The documented temporary helpers for oversized updates are `fix nve/limit` and `fix dt/reset`; use them to confirm that displacement per step is the trigger, not as a permanent production setting. [LAMMPS: Fast moving atoms ¶11](https://docs.lammps.org/stable/Errors_details.html)

The timestep must be small enough to resolve the fastest motion present, which is set by potential steepness and atomic mass; for example, rigid water tolerates a larger step than flexible O–H vibrations because those vibrations are the fastest motion the integrator must resolve. Reason about whether the chosen step resolves the steepest motion in this system rather than importing a step size from another system. [LiveCoMS Foundations ¶17](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

When the trigger is a rapidly changing box — for example a large initial shrink-wrap box that collapses on the first step — the cited remedy is the `m` rather than `s` boundary condition, so periodicity or mobility matches the behavior actually simulated. [LAMMPS: Fast moving atoms ¶9](https://docs.lammps.org/stable/Errors_details.html)

### Particle Count Changes

By default, at every thermodynamic output LAMMPS checks that the total atom count equals the sum of atoms owned by MPI ranks. In the majority of cases lost atoms are unexpected and follow extremely high velocities from instabilities; in sputter and surface-evaporation simulations, loss is expected material behavior. `thermo_modify lost warn` or `ignore` suppresses the abort, and should be used only when atoms should leave the system, because ignoring a problem does not solve it. [LAMMPS: Lost atoms ¶42](https://docs.lammps.org/stable/Errors_details.html) · [LAMMPS: Ignoring lost atoms ¶12](https://docs.lammps.org/stable/Errors_details.html)

Check whether the model permits particles to leave through a nonperiodic boundary or explicitly removes them. A count decrease in a closed system is unexpected. Keep it visible and use the preceding motion, boundaries, and engine diagnostics to isolate the cause. [LAMMPS lost atoms](https://docs.lammps.org/stable/Errors_details.html#ignoring-lost-atoms)

## Mechanisms That Imitate One Another

These share overlapping signatures. What separates them is a controlled comparison that holds the starting configuration fixed and changes one variable.

| Cause | Typical signature | Discriminating comparison |
| --- | --- | --- |
| Excessive timestep | Energy or force grows across the crossing interval; disappears when step is reduced | Same start, only timestep changed, matched physical time |
| Stale or short neighbor list | Failure shortly after a rebuild is due, or sensitive to neighbor parameters | Same start, only neighbor settings changed |
| Boundary mismatch | Count changes; loss near faces or edge | Same start, only periodic flags or box changed |
| Inconsistent units | Numbers off by a fixed factor from step 0; energies or forces implausibly scaled | Verify unit style and re-read the input data; do not step |
| Bad starting geometry | Nonfinite at step 0 | Geometry inspection and contact test before any dynamics |
| Fast box change | Loss or nonfinite on the first step with a collapsing box | Same start, only boundary or box-change handling changed |

A single favorable result — "it ran when I halved the timestep" — narrows the class but is not proof, because several causes above would produce the same favorable outcome. Keep everything else fixed, including output cadence, so the crossing step of the control is directly comparable with the crossing step of the original.

Once the cause is localized, the protocol-changing decisions belong to the sibling workflows: `md-design-dynamics` for timestep, thermostat, and integration choice; `md-verify-model-inputs` for unit, topology, and input-data checks; `md-verify-run-continuity` for restart and image continuity across segments; and `md-interpret-periodic-trajectory` when "leaving the box" turns out to be a coordinate-interpretation question.

## Inspect the Data Before Assigning a Cause

| Field | What it establishes | Failure signal |
| --- | --- | --- |
| Step index | Where the anomaly sits relative to the start | Anomaly at 0 versus a later crossing |
| Potential or total energy | Finiteness; conservation where it applies | `nan` or `inf`, or monotone drift |
| Maximum force | Brackets an extreme local force and its onset | Locate the affected particle and compare with its interactions and nearby geometry |
| Nearest-contact distance | Whether a contact is collapsing | Rapid decrease to near-zero |
| Temperature | Kinetic side and thermostat response | Spike or runaway |
| Atom count | Boundary or bookkeeping loss | Count differs from expected |
| Timestep and integration settings | Whether the integrator can resolve the steepest motion | Step fixed while forces grow without bound |
| Constraint and boundary flags | Degrees of freedom and expected loss | Mismatch with the physical system |

Total energy is a constant of motion in classical mechanics, and testing energy conservation is a standard correctness check for an MD code; use conservation of *total* energy only where the integrator, thermostats, barostats, and external work permit it. [LiveCoMS Foundations ¶18](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

Denser output near the suspected segment localizes failure without giant files; a smaller test system also helps. Use the same cadence in the control so the crossing step remains resolvable. [LAMMPS: Visualize your trajectory ¶4](https://docs.lammps.org/stable/Errors_details.html)

### Run 0 in LAMMPS

`run 0` re-evaluates the current state. If a script changes the system between two runs — adds or removes a fix, dump, or compute; changes a neighbor parameter; uses `set`; writes a restart that can migrate atoms — the initial setup typically must be redone, and `pre no` is then an error because LAMMPS cannot detect the change. Use `run 0` at a candidate configuration only when the intervening edits and the setup flag are consistent with that rule. A finite `run 0` on a fixed starting state does not certify any later step. [LAMMPS: run ¶12](https://docs.lammps.org/stable/run.html) · [LAMMPS: run ¶6](https://docs.lammps.org/stable/run.html) · [LAMMPS: run ¶2](https://docs.lammps.org/stable/run.html)

### Engine Observations

Keep engine claims to what the source supports.

- **LAMMPS** — energy, temperature, and counts come from thermo output; a maximum force needs a per-atom compute reduced to a scalar or a dump inspected directly. A lost-atom abort is the default `error` behavior of `thermo_modify lost`; `warn` and `ignore` change only the abort, not the physics. A restart written at the end of a run can still leave a crash with no restart at the crossing interval — rely on frequent trajectory output near the candidate step.
- **OpenMM** — `StateDataReporter` writes selected quantities (potential, kinetic, and total energy; temperature; volume; density) to a file at `reportInterval`. It reports the numbers you request and does not prevent a nonfinite state; increase the frequency around a crossing before concluding. [OpenMM StateDataReporter ¶1](https://docs.openmm.org/latest/api-python/generated/openmm.app.statedatareporter.StateDataReporter.html) · [OpenMM StateDataReporter ¶2](https://docs.openmm.org/latest/api-python/generated/openmm.app.statedatareporter.StateDataReporter.html) · [OpenMM StateDataReporter ¶4](https://docs.openmm.org/latest/api-python/generated/openmm.app.statedatareporter.StateDataReporter.html)
- **AMBER** — `mdout` reflects the `ntpr` print frequency. A restart is written every `ntwr` steps and again at the end of the run regardless of `ntwr`; a crash can still lose the last interval. Printed velocities are half-step-ahead by default (setting 0), while on-step velocities (setting 1) correspond to the kinetic energy and temperature actually reported, so match the convention when interpreting a velocity spike. [AMBER manual p.389 ¶39](https://ambermd.org/doc12/Amber24.pdf) · [AMBER manual p.390 ¶44](https://ambermd.org/doc12/Amber24.pdf)

Field names, run-0 command forms, AMBER control examples, and the exact diagnostic script routine are in the [evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-diagnose-instability/references/evidence.md). The AMBER control blocks there are configuration contexts, not instability defaults; do not carry a threshold or timestep from an example into a different system.

## Run the Diagnostic Case

From this Skill's directory:

```bash
python3 scripts/check_case.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-diagnose-instability/scripts/check_case.py) applies a *synthetic* bracketing rule to synthetic pilot records. For each record it reports the first nonfinite energy or force with class `nonfinite at initialization` (step 0) or `nonfinite after stepping`, then a count change as `particle count changed`, then `no recorded anomaly`. Supplied records and exact outputs:

| Case | Synthetic records (step, energy, max force, count) | Output |
| --- | --- | --- |
| Initial failure | (0, inf, 1.0, 8) | `Initial failure: (0, 'nonfinite at initialization')` |
| Coarse pilot | (0, −2.0, 1.5, 8), (1, −1.5, 4.0, 8), (2, nan, 9.0, 8) | `Coarse pilot: (2, 'nonfinite after stepping')` |
| Smaller step | (0, −2.0, 1.5, 8), (1, −1.9, 1.6, 8), (2, −1.8, 1.7, 8) | `Smaller step: (None, 'no recorded anomaly')` |
| Count check | (0, −2.0, 1.5, 8), (1, −1.9, 1.6, 7) | `Count check: (1, 'particle count changed')` |

The script's closing line is: "The table localizes symptoms. Confirm boundaries and compare controls over matched physical time before assigning a cause."

**Reportable conclusion.** The four pilots establish *where* each symptom first appears and confirm that the bracketing rule separates a step-0 nonfinite state from a later crossing and from a count change. They do not establish *why* any of these occurred. In the coarse pilot the crossing is bracketed to step 2; that narrows the search but does not implicate the timestep, because the smaller-step pilot terminates at the same step 2 and cannot rule out a later failure under the reduced step. The count check records seven of eight particles at step 1; whether that is boundary loss or bookkeeping is not decided by the script.

**Limits of the case.** The records are synthetic; no engine ran. The rule does not distinguish an excessive timestep from a stale neighbor list, does not read a boundary type, uses one expected count, and its "no recorded anomaly" result over three records says nothing about longer runs or about conservation beyond finiteness. Use it to fix the bracketing vocabulary, then replace its records with real engine output before diagnosing a real system.

## Stop Condition and Report

Stop, and do not change the protocol, when the earliest anomaly is still unbracketed, when the confirming comparison moves more than one variable, or when the only evidence available is the abort text. Report:

- the first failing step and its working class (initialization, integration, boundary, or bookkeeping);
- the fields inspected at that step and the next, with their values;
- which mechanism the controlled comparison ruled out and which it left open;
- the boundary type, and whether the observed count change is legitimate for the system;
- whether a zero-step check was used and which limits it leaves.

Only after bracketing does the protocol change, and its design belongs to `md-design-dynamics`, with input and continuity verification in `md-verify-model-inputs` and `md-verify-run-continuity`.
