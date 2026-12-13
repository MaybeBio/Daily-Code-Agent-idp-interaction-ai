---
name: md-design-dynamics
description: "Selects the ensemble, integration protocol, timestep, and saved output for the dynamical observable a molecular dynamics run must support. Use when a run mixes thermostat or barostat settings with a kinetic observable, or when saved fields must be shown to match the intended estimator."
---

# Which Ensemble and Output Will Support This Observable?

The decision opens with the target observable. A structural average tolerates nearly any thermostat; a kinetic or transport observable does not. Fix the observable, then choose what the integrator may hold constant, how the equations are advanced, and what is written out. Ensemble and output are separate decisions and each can fail independently.

The [tool reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-dynamics/references/evidence.md) holds engine fields, version caveats, and the raw diagnostic procedure. Use it after the decision below is made; the choice itself is scientific.

## Decide on the Constrained Quantity

| Goal | Ensemble | Reason |
| --- | --- | --- |
| Equilibrium observable at specified temperature and volume | NVT with a method that samples the target ensemble | Sample at fixed composition and volume |
| Equilibrium density or volume at specified temperature and pressure | NPT with appropriate pressure coupling | Allow the volume to fluctuate under the specified pressure |
| Equilibrium transport governed by approximately Newtonian dynamics | Consider equilibration at the target state followed by fixed-volume NVE production | Use the appropriate state from equilibration and check the actual production averages |
| Transport from thermostatted production | Check the intended thermostat and coupling against a matched reference protocol | Results are conditional on the model dynamics and thermostat settings |
| Dynamics that include the bath by design (Langevin, dissipative particle dynamics) | State the ensemble as the physical model, not a numerical convenience | Then the non-Newtonian dynamics are the system of interest |

A temperature target describes a control, not a requirement that instantaneous kinetic temperature be constant. Thermostats may alter dynamical correlations. State whether bath dynamics are part of the target model or a numerical choice. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

The comparison test is a matched control. Run the same equilibrated state under NVE and under the intended thermostatted protocol, with identical start files, timestep, and output stride. Compare the target observable with its uncertainty; also report the average P and T of the NVE production run alongside the original prescribed values, since deviations are typical and must be disclosed. [Maginn et al., §4.1.1](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

## Match the Timestep to the Fastest Motion

Choose a starting timestep using the fastest unconstrained motion and the integration scheme. Reduce the timestep in a matched pilot and compare the observable, conserved energy when applicable, and stability over the same physical duration. [OpenMM integrator step size](https://openmm.github.io/openmm-cookbook/dev/notebooks/tutorials/simulation_parameters.html)

Constraining fast modes can permit a larger timestep but changes the model's motion and degrees of freedom. Match the constraints to the intended model, then verify the timestep with a pilot. [OpenMM constraints](https://openmm.github.io/openmm-cookbook/dev/notebooks/tutorials/simulation_parameters.html)

Use separate diagnostics for energy conservation and thermostat behavior.

| Check | What it measures | How to run it |
| --- | --- | --- |
| Energy conservation in a conservative NVE test | Total energy versus physical time under conservative conditions | Compare drift at matched physical times and more than one timestep. Check cutoffs and neighbors as well |
| Thermostat behavior | Kinetic temperature distribution and averages | Compare with the intended ensemble. Temperature alone provides no test of NVE energy drift |

Under NVE, drift also comes from the neighbor-list scheme, not only from the integrator. The energy tolerance that sets the pair-list buffer normally must be tightened to obtain conservation on the nanosecond scale. [GROMACS mdp, Neighbor searching ¶67](https://manual.gromacs.org/current/user-guide/mdp-options.html)

## Derive Saved Output Independently of the Step

Select output frequency for the estimator. At fixed timestep, the physical interval is `Δt_save = dt × stride`. Check the actual timestamps when output timing varies.

| Saved field | Decision | Driven by |
| --- | --- | --- |
| Coordinates | Save continuous coordinates or trustworthy image information for MSD. Wrapped frames can support suitable frame-local geometry | Validate displacement separately |
| Velocities | Save when a velocity-based observable or a restart requires them | VACF needs a cadence that resolves the actual decay |
| Pressure tensor | Save the relevant off-diagonal components for Green–Kubo shear viscosity | An averaged pressure or diagonal components alone cannot reconstruct them |
| Thermodynamic logs | Record controls and observables appropriate to the study | Check retained state and production conditions |

For Einstein self-diffusion, identify the objects and verify their continuous displacements in the intended reference frame. In molecular systems, center-of-mass coordinates are often preferred because they exclude intramolecular vibrations. State whether the observable uses atoms or molecular centers of mass, and average over the corresponding count. A VACF needs a velocity interval that resolves its decay. Choose the interval for each observable using the [output reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-dynamics/references/evidence.md#sample-intervals). [Maginn et al., §5, ¶49, ¶58, ¶62](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

## Inspect the Run Before Trusting It

| Check | Evidence to obtain | If it fails |
| --- | --- | --- |
| Ensemble consistency | Equilibration vs production ensemble recorded; if production is thermostatted, a matched NVE control exists | Withhold the transport number or label it as protocol-dependent |
| Timestep and constraints | Constraint set and resolution of the relevant motion recorded | Try a smaller timestep. Any change of constraints is a model change to account for separately |
| Shear components | Identity of the off-diagonal pressure tensor components used by the estimator | An averaged pressure scalar cannot replace the shear series |
| Physical output interval | Recorded stride and timestep or actual timestamps | Recover them from provenance. A denser record may require new sampling when the fields were never written |
| Field coverage | Inventory of recorded fields for each estimator | Withhold estimators that lack required inputs. For those that have the fields, check what the values represent and whether they can support estimation |

The [reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-dynamics/references/evidence.md#field-checks) lists the field requirements the diagnostic script enforces, and links the [workflow siblings](#workflow-siblings) that own the estimators.

## Run the Executable Case

From this Skill's directory:

```bash
python3 scripts/check_case.py
```

The script encodes a synthetic model-liquid record. It checks only the input mapping and field coverage, not any dynamics.

Expected output:

```text
Fixed T and P -> NPT; fixed T and V -> NVT
0.002 ps timestep, 500-step stride -> 1.0 ps sample interval
MSD field inventory passes; displacement and fit remain unverified
VACF lacks velocities; shear viscosity lacks shear pressure
```

Interpret each line:

- The prescribed-quantity branch maps "fixed temperature and pressure" to NPT and "fixed temperature and volume" to NVT. This is the ensemble input decision, not a production choice for transport.
- A 0.002 ps timestep with a 500-step stride gives a 1.0 ps physical sample interval. The stride is a saving decision derived from the estimator.
- The toy inventory lists continuous positions, particle IDs, and timestamps. That only passes the field-presence check. A real MSD calculation still needs verified identities and continuous displacements, the intended counting entity, physical time, and a fit window supported by the data.
- The toy record has no velocities for VACF and no shear pressure series for Green–Kubo viscosity.

Limits: the case asserts a solution and does not simulate motion. It does not exercise a thermostat, a barostat, energy drift, or the estimator math. A pass means the input mapping and field coverage are as stated, not that the run is physically valid.

## Report or Stop

Report the chosen ensemble for equilibration and production, the reason tied to the observable, the timestep and constraint set with the motion they resolve, the result of any conservative energy check with the thermostat off, and the physical save interval for each field. State whether a matched thermostat control was run and whether NVE averages of P and T match the prescribed inputs within their reported uncertainty.

Withhold an estimator whose required fields or temporal resolution are missing. Report protocol dependence when the available comparison does not establish that the dynamics match the intended observable.

## Workflow Siblings

- `md-plan-study` — equilibration length and replicate count
- `md-estimate-transport` — diffusion and viscosity estimators and their fit windows
- `md-diagnose-instability` — blow-ups from an oversized step
- `md-verify-run-continuity` — restart state and step numbering
- `md-verify-model-inputs` — force-field, cutoff, and constraint matching

[Evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-dynamics/references/evidence.md) · [Runnable case](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-dynamics/scripts/check_case.py)
