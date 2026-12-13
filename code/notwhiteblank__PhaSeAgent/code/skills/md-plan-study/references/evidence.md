# Evidence, Schemas, and Diagnostic Procedure

This file records the source passages behind the plan, the record shapes the plan expects from each owner, and the exact procedure behind the runnable case. Scientific decisions stay in [the main skill](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-plan-study/SKILL.md). Engine commands and field-level requirements belong to the sibling skills that own each decision; this file only records what the plan must check and where the source supports it.

## Source Map

| ID | Source | Used for |
| --- | --- | --- |
| foundations | Best Practices for Foundations [LINK](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) | Goals, ensemble dependence of free energy, equilibration and preparation, finite-size caveats |
| transport | Best Practices for Computing Transport Properties [LINK](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725) | Self-diffusion estimators, ensemble choice, unwrapped coordinates, output frequency |
| enhanced-sampling | Enhanced-sampling review [LINK](https://arxiv.org/pdf/2202.04164) | Scope of CV-based methods, what biased methods recover, ABF structure |
| alchemical | Alchemical free-energy review [LINK](https://arxiv.org/pdf/2008.03067) | Thermodynamic cycle for relative free energy, state-function argument |
| lammps-tutorials | LAMMPS Lennard-Jones tutorial [LINK](https://lammpstutorials.github.io/sphinx/build/html/tutorial1/lennard-jones-fluid.html) | Example model system, version note, thermo output meaning |

## Foundations: Planning Claims

- PDF page 1 ¶4: The foundation document is a starting point and a checklist of key issues before and during setup, not a self-contained introduction. (Supports: the plan points to owners rather than restating methods.)
- PDF page 2 ¶9: MC produces no temporal dynamics; MD with molecular mechanics is the setting assumed. (Supports: transport questions route to a dynamics-capable route, not to an MC ensemble sampler.)
- PDF page 2 ¶11: Free energies and transport at finite temperature include entropic contributions, so simulations must sample the correct distribution of states over a nontrivial length; slow motions may dominate. (Supports: sampling budget is part of the physical definition; slow processes get a dedicated owner.)
- PDF page 6 ¶34: Free energy relates to ensemble probability (`pA ∼ exp(–FA/kBT)`); a PMF is the free energy along a continuous coordinate; A applies at constant T and G at constant T and P. (Supports: the plan must name the ensemble each free-energy target belongs to.)
- PDF page 11 ¶69: Solutes in periodic cells occur at exactly one per box volume and may interact through solvent perturbation; long-range correlations on the box length scale should be checked. (Supports: the finite-size check in data inspection.)
- PDF page 11 ¶71: The general sequence is system preparation, minimization/relaxation, equilibration, production; the steps may be hard to separate. (Supports: the phase sequence and the requirement for explicit gate evidence.)
- PDF page 11 ¶74: A chemically valid but unintended system can pass every later step without error. (Supports: model-input verification as the first, blocking gate.)
- PDF page 12 ¶81: Typically we want a specific ensemble and state point, not data biased by the starting configuration; bringing the system to the state point and relaxing metastable states may take long; a thermostatted run before production is advised even if production will be NVE. (Supports: the state-point gate and the pre-production equilibration phase.)

## Transport: Estimator and Export Requirements

- PDF page 3 ¶22: Each step should include equilibration and production; average T and P of the NVE production run should be reported with D and/or viscosity; NPT-only is strongly discouraged because barostats alter dynamics; NVE is best practice and NVT is common. (Supports: the ensemble branch in the worked example. The numeric comparisons live in the cited primary studies, not here.)
- PDF page 7 ¶49: The equations for D require unwrapped coordinates; periodic wrapping underestimates D; molecular center of mass is recommended over atomic coordinates; the correct N (atoms or molecules) must be used and stated. (Supports: the `continuous_positions` and `ids` requirements and the molecule-versus-atom convention.)
- PDF page 8 ¶58: Green-Kubo needs velocities as a function of time, stored much more frequently than Einstein positions. (Supports: the estimator branch that changes the output contract.)
- PDF page 9 ¶62: The VACF decays rapidly, so fine time resolution is needed; the source recommends saving velocities at least every 4 to 5 fs. (Supports: deferring the interval to `md-estimate-transport`; the plan records, it does not fix the number.)

The plan does not choose between Einstein and Green-Kubo. That is the route owner's decision and it changes the export contract; the plan records whichever the owner returns and checks the export against it.

## Enhanced Sampling: Scope and Estimator Notes

- PDF page 4 ¶19: The configurational ensemble is peaked, with high-probability metastable states and near-zero inter-state regions; CV-based methods accelerate sampling along a chosen coordinate; the ideal CV is the committor, rarely available, so CVs are usually chosen on chemical and physical grounds. (Supports: the slow-equilibrium route requires a CV definition from the owner.)
- PDF page 4 ¶21: Many enhanced sampling schemes do not preserve kinetics and are primarily useful for equilibrium probability distributions; some preserve or allow recovery of kinetics. (Supports: the slow-process plan should state whether rates are required; if so, the owner must flag which methods preserve kinetics.)
- PDF page 4 ¶24: The review covers methods that recover equilibrium statistics and excludes purely exploratory methods and kinetic-rate characterization. (Supports: the route boundary — exploratory runs are not a plan deliverable.)
- PDF page 28 ¶220: In ABF the biasing force converges toward the free-energy gradient along the coordinate, and the gradient is integrated to obtain the free energy; optional components are a posteriori gradient estimators and gradient integration. (Supports: the owner records the gradient estimator and integration step as its deliverable.)

## Alchemical: Cycle and State Labels

- PDF page 5 ¶30: Because free energy is a state function, a relative difference can be computed as two alchemical transformations in bound and unbound environments rather than by simulating binding; cancellation of standard-concentration terms assumes identical volume for both states. (Supports: the owner must record end-state labels and the environment for each leg.)
- PDF page 6 ¶34: The thermodynamic cycle transforms one molecule into another in complex and in solvent and takes the difference. (Supports: separate records per leg and a statement that A and B share the intended environments.)

The alchemical route uses the same model-input gate as every other route but has its own sampling and estimator assessment. The two free-energy goals' records are never merged.

## LAMMPS Tutorial: Example Model and Output Meaning

- "Lennard-Jones fluid" ¶1: A Lennard-Jones fluid of neutral particles with two effective diameters in a periodic cubic box simulated in NVE and NVT, computing potential and kinetic energies. (Supports: the neutral model-liquid example in the worked plan.)
- "Lennard-Jones fluid" ¶2: The tutorial is compatible with the 22Jul2025 LAMMPS version. This is the only version claim available; apply it only to that tutorial, never to a user's run.
- "Single-point energy" ¶28: `thermo 10` prints every 10 steps; `thermo_style custom` selects outputs such as `step`, `etotal`, `press`; `run 0 post no` initializes forces and energy without running and suppresses the post-run summary. (Supports: instantaneous thermo values only; see the next row. Do not carry these keywords into a plan unless the run is LAMMPS and the version matches.)
- "Single-point energy" ¶29: Printed thermo values are instantaneous, not cumulative averages; cumulative and sliding-window averages can be produced through compute, fix, and variable references. (Supports: the plan asks whether reported averages come from post-processing or on-the-fly; a single printed value is not a time average.)

## Record Shapes the Plan Expects Back

These are contract shapes the plan records; the sibling skills define authoritative fields and any version dependence.

| Route | Owner | Contract returned |
| --- | --- | --- |
| Equilibrium at T, P | `md-design-dynamics` | Ensemble, integration protocol, output fields, mass and volume series in time |
| Transport | `md-estimate-transport` | Estimator, continuous positions with image history, stable IDs, molecule-versus-atom convention with N, fit window, uncertainty |
| Slow equilibrium | `md-design-enhanced-sampling` | CV definition, bias method or none, sampling schedule, whether kinetics are needed |
| Alchemical | `md-design-alchemical-estimate` | End-state labels per leg, environment per leg, λ schedule, estimator inputs |
| Verification | `md-verify-model-inputs` | Audit verdict against the intended physical model, cross-engine comparison where warranted |
| Continuity | `md-verify-run-continuity` | Segment continuity verdict with restart and time evidence |
| Sampling | `md-assess-sampling` | Supported production interval and uncertainty |
| Instability | `md-diagnose-instability` | Localized cause and supported next action |
| Biased estimate | `md-assess-biased-estimate` | Supported region and bias-history verdict |
| Alchemical estimate | `md-assess-alchemical-estimate` | Estimator selection and failure-mode diagnosis |
| Periodic coordinates | `md-interpret-periodic-trajectory` | Coordinate representation and displacement identifiability for continuous positions |
| Audit | `md-audit-study` | Final verdict against the plan's contracts |

## Diagnostic Procedure for the Case

Run from the skill directory:

```bash
python3 scripts/check_case.py
```

The case is synthetic: a fixed plan table and a baseline field set `{mass, volume, time}`, each check an assertion.

1. The density route's required fields are a subset of the baseline, so density can start on the current export.
2. The diffusion route requires the baseline plus `{continuous_positions, ids}`, so the current export is insufficient for transport.
3. The slow-equilibrium goal routes to `md-design-enhanced-sampling`.
4. The alchemical goal routes to `md-design-alchemical-estimate`.

Expected output:

```text
Density -> md-design-dynamics; mass and volume series present
Einstein self-diffusion -> md-estimate-transport; missing continuous_positions and ids in the proposed export
Slow equilibrium profile and alchemical comparison have distinct design owners
```

Interpretation is in [the main skill](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-plan-study/SKILL.md). Limits: the case checks route assignment and export-field sufficiency only. It does not verify the state point, run a simulation, validate model inputs, test estimator assumptions (fit window, integration range, overlap), or estimate uncertainty. It cannot confirm that the density route reaches its target T and P or that the transport route's time base is sound; those remain owner gates.

## When to Stop or Redesign

Return to the earliest invalidated phase when:

- The input audit finds a molecule, protonation state, or charge model different from the intended one. Redesign from preparation, not at production.
- The chosen ensemble cannot hold the state point at the planned budget, so the density contract is not met.
- The pilot cannot reach the coordinate, or adjacent alchemical states show no overlap; the biased or alchemical route needs a new design from its owner.
- The production export lacks a field the owner's estimator requires, as in the diffusion case; change the export, then re-enter at the pilot-to-production gate.
- Continuity or instability diagnosis fails, so segments cannot be concatenated or restarted as planned.

These conditions follow from the same cited passages. Where a numeric threshold would be needed, it belongs to the owner skill or to the user's stated decision tolerance and must not be invented here.
