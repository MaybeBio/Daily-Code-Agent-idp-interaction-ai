---
name: md-plan-study
description: "Turns a scientific question into an executable molecular dynamics study plan with route owners, evidence gates, and output contracts. Use when routing an observable to the right design skill, sequencing verification and production, or deciding whether a failed hand-off forces a redesign."
---

# From Scientific Question to Executable MD Study Plan

The reader has a question like "what is X for this system, and what number can I defend?" The first decision is not engine, force field, or run length. It is which scientific owner defines the observable, the matched comparison, and the data contract, and what each downstream step must receive before it may start. A plan that names the observable but not the evidence gate produces a trajectory that cannot answer the question, often without any error message.

## Route the Question to an Owner

Plan by observable and comparison, not by package. Two targets reached from one prepared system usually need different ensembles, different sampling budgets, and different exported fields. The planning skill assigns the route and records the contract; it does not second-guess the owner's method choice.

| Target observable or comparison | Scientific owner | Deliverable the owner returns | Gate before production opens |
| --- | --- | --- | --- |
| Equilibrium density, energy, or structure at specified T and P | `md-design-dynamics` | Ensemble, integration protocol, output fields, required series | Model inputs verified; equilibrated state point reached |
| Self-diffusion or shear viscosity from an equilibrium trajectory | `md-estimate-transport` | Estimator (Einstein MSD or Green-Kubo), fit window, uncertainty | Continuous coordinates, stable identities, time base, and a production interval that supports the fit |
| Slow equilibrium free-energy profile along a coordinate | `md-design-enhanced-sampling` | CV definition, bias method or none, sampling schedule, whether kinetics are needed | Pilot shows the coordinate is crossed and the estimator has support |
| Alchemical free-energy difference between two states | `md-design-alchemical-estimate` | End-state labels per leg, environment per leg, λ schedule, estimator inputs | Adjacent-state overlap is demonstrable |
| Whether prepared inputs match the intended molecules | `md-verify-model-inputs` | Input audit, cross-engine comparison where warranted | Failure blocks every row above |
| Whether a run crashed, exploded, or drifted | `md-diagnose-instability` | Localized cause before any protocol change | Positive diagnosis blocks production restart |
| Whether two output segments are one history | `md-verify-run-continuity` | Continuity verdict with restart and time evidence | Required before concatenating segments |
| How much production data and what uncertainty are supportable | `md-assess-sampling` | Supported production interval, autocorrelation-aware uncertainty | Required before any quantitative claim |
| Whether a biased free-energy result is converged | `md-assess-biased-estimate` | Supported region and bias-history verdict | Required before reporting a profile |
| Which alchemical estimator the records support | `md-assess-alchemical-estimate` | TI, BAR, or MBAR selection with failure-mode check | Required before reporting ΔG |
| Whole-study sign-off | `md-audit-study` | Consolidated audit against the plan's contracts | Final gate |

A mixed question such as "is this liquid dense and how fast does it diffuse?" becomes two routes that share one prepared system and then diverge. Do not let one route's ensemble or output frequency silently serve the other; that is the failure the worked example below makes concrete. The choice of coordinates and image handling for periodic systems is owned by `md-interpret-periodic-trajectory` and is a precondition for the transport row.

## Sequence the Plan in Gated Phases

The general progression is system preparation, minimization/relaxation, equilibration, production, and the steps may be hard to separate unambiguously [foundations, PDF page 11 ¶71](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729). A plan is executable only when each phase ends in stated evidence rather than elapsed time.

1. **Physical definition.** State the observable, its ensemble, the state point, and the matched comparison (same model, same state point, protocol the only changed variable). Free energies and transport at finite temperature include entropic contributions, so the sampling budget must cover the distribution of states, not a single configuration [foundations, PDF page 2 ¶11](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729). Free energy relates to ensemble probability (`pA ∼ exp(–FA/kBT)`), and A applies at constant T while G applies at constant T and P, so the ensemble must be named with the target [foundations, PDF page 6 ¶34](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729).
2. **Model input verification.** Send the prepared topology, parameters, and state labels to `md-verify-model-inputs`. A starting structure that is chemically valid but not the intended one can pass every later step without error [foundations, PDF page 11 ¶74](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729). This gate is upstream of every route and the only phase that must close before others open.
3. **Pilot.** A short, cheap run that tests the specific risk of the chosen route: whether the ensemble holds the state point, whether the CV is crossed, whether adjacent alchemical states overlap. The owner skill defines the pass criterion.
4. **Production.** Length, output fields, output frequency, and time base. The owner sets these because the estimator dictates them; the plan records them as a contract.
5. **Analysis and report.** Run the estimator or assessment skill, then the audit.

Dependencies. Phase 1 and 2 must close before the pilot. The pilot must pass before production. Analysis skills (`md-assess-sampling`, `md-assess-biased-estimate`, `md-assess-alchemical-estimate`) consume production records and run before `md-audit-study`. Before production, a thermostatted run is advised even when production will be NVE, because the system must be brought to the target state point rather than left biased by its starting configuration [foundations, PDF page 12 ¶81](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729). Reviews that can run in parallel with production: drafting the report skeleton, checking units and time bases against the owner's contract, and confirming the model-input audit is filed. None substitutes for a failed gate.

## What a Hand-off Must Carry

Each arrow in the plan is a data contract. The owner returns a record the next phase can consume without re-deriving the science. Engine fields, exact schemas, and version-dependent commands live in the owner references and in the [evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-plan-study/references/evidence.md).

| Hand-off | Minimum carried evidence | Plan is re-opened if |
| --- | --- | --- |
| Definition → model verification | Molecules, protonation or state labels, charge model, topology version | Audit finds a different molecule or state than intended |
| Model verification → owner design | Audit verdict tied to the intended physical model | Cross-engine comparison contradicts the input description |
| Owner design → pilot | Ensemble, protocol, fields, pilot pass criterion | Pilot shows the coordinate, state point, or overlap is unreachable at the planned budget |
| Pilot → production | Pilot outputs showing the route works, plus output contract | Output frequency or length cannot meet the estimator's requirement |
| Production → analysis | Continuous identities, time base, restart boundaries, bias or λ history | Continuity or instability diagnosis fails |
| Analysis → audit | Final estimate with uncertainty and its supported interval | Uncertainty band exceeds the decision tolerance |

A failed gate returns to the earliest phase it invalidates. An input audit failure returns to preparation, not to the pilot. A continuity failure returns to the export or restart step, not to the estimator choice. Instability is localized by `md-diagnose-instability` before any protocol is changed.

## Inspect Data Before Committing the Plan

Before assigning owners, look at what the user already has. A plan built on data that cannot support the observable is wasted compute.

| Check | What to look for | If it is missing |
| --- | --- | --- |
| State point | Target T and P stated, and whether the current ensemble can hold them | Ask; no route can be matched |
| Identities | Stable atom or molecule IDs across frames | Withhold transport and per-molecule time analysis |
| Coordinate form | Wrapped, scaled, or continuous positions, and whether image history is recorded | Transport needs continuous coordinates `md-estimate-transport` |
| Time base | Physical frame spacing and restart boundaries | Withhold any rate or diffusion figure |
| Bias or λ records | Full bias history or all λ windows and end-state labels | Free-energy assessment cannot proceed |
| Model description | Actual molecules, charges, and topology as prepared | Route to `md-verify-model-inputs` first |

For a periodic cell, check that unexpected long-range correlations on the box length scale do not appear in structure, position, or orientation before treating results as bulk-like [foundations, PDF page 11 ¶69](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729). A single printed thermostat or thermo value is an instantaneous sample, not a time average, so the plan must record whether reported averages come from post-processing or on-the-fly accumulation [lammps-tutorials, "Single-point energy" ¶29](https://lammpstutorials.github.io/sphinx/build/html/tutorial1/lennard-jones-fluid.html).

## Worked Example: Density and Self-Diffusion in One Model Liquid

Take a neutral, nonbiological model liquid in a periodic cubic cell — the setting of the Lennard-Jones tutorial fluid of neutral particles with two effective diameters [lammps-tutorials, "Lennard-Jones fluid" ¶1](https://lammpstutorials.github.io/sphinx/build/html/tutorial1/lennard-jones-fluid.html). The user asks two things from one prepared system: equilibrium density at a specified T and P, and the self-diffusion coefficient. Same molecules, two studies.

| Item | Density route | Self-diffusion route |
| --- | --- | --- |
| Owner | `md-design-dynamics` | `md-estimate-transport` |
| Governing ensemble | The ensemble that holds target T and P | A dynamics ensemble whose average T and P match the input state point |
| Barostat effect | Expected and necessary to set density | Barostats alter dynamics through volume changes, so an NPT-only estimate is strongly discouraged |
| Required export | Mass and volume series in time | Continuous positions, stable IDs, time; molecule-versus-atom convention with N |
| Failure signal | Mass or volume series absent, or state point not reached | Positions wrapped or IDs unstable, giving underestimated D |

The density route needs mass and volume as functions of time so the owner can confirm the state point is held. The diffusion route needs unwrapped coordinates, because periodic wrapping underestimates self-diffusivity; molecular center of mass is recommended over atomic coordinates, and the corresponding count N must be stated [transport, PDF page 7 ¶49](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725). The transport protocol includes both equilibration and a production period, reports average T and P alongside D, and discourages an NPT-only estimate; NVE is best practice and NVT is a common alternative [transport, PDF page 3 ¶22](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725). If the owner instead selects Green-Kubo, velocities are needed at much higher frequency than the Einstein positional export — the source recommends every 4 to 5 fs — which enlarges the files and changes the contract [transport, PDF page 8 ¶58](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725) [transport, PDF page 9 ¶62](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725). That branch belongs to `md-estimate-transport`; the plan records the chosen interval, it does not choose it.

## Run the Routing Case

From this skill's directory, run the synthetic routing check.

```bash
python3 scripts/check_case.py
```

The [runnable case](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-plan-study/scripts/check_case.py) holds a synthetic plan table and a baseline export set `{mass, volume, time}`. It asserts that the density route's fields are satisfied by the baseline, that diffusion needs `continuous_positions` and `ids` beyond it, and that the slow-equilibrium and alchemical goals route to distinct owners. It prints:

```text
Density -> md-design-dynamics; mass and volume series present
Einstein self-diffusion -> md-estimate-transport; missing continuous_positions and ids in the proposed export
Slow equilibrium profile and alchemical comparison have distinct design owners
```

Reading the outputs:

- The density route is ready to hand to its owner on the current export. Record mass and volume series as the density contract.
- The diffusion route is blocked on the export, not on the estimator. The plan cannot start transport analysis until continuous positions and identities are exported; the transport guidance independently reaches the same conclusion for wrapped coordinates [transport, PDF page 7 ¶49](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725). The fix is an export change, then re-entry at the pilot-to-production gate — not a new force field or a longer run.
- The last line confirms the two free-energy goals are separate studies. A slow equilibrium profile is an equilibrium-distribution problem where many enhanced schemes do not preserve kinetics [enhanced-sampling, PDF page 4 ¶21](https://arxiv.org/pdf/2202.04164); an alchemical difference exploits the state-function property and a thermodynamic cycle instead of simulating the physical change [alchemical, PDF page 5 ¶30](https://arxiv.org/pdf/2008.03067). Neither is a special case of the other, and the plan keeps their records separate.

Limits. The case checks route assignment and export-field sufficiency on synthetic records only. It does not run a simulation, does not confirm the state point is held, does not validate model inputs, does not test estimator assumptions (fit window, integration range, overlap), and does not estimate uncertainty. A real plan still needs the owner gates and the audit.

## Report the Plan or Stop

The reportable conclusion of the planning step is a plan with:

1. Each target observable and its matched comparison.
2. The owner assigned to each route and the deliverable it will return.
3. The gated sequence from preparation through audit, marking which gates block and which reviews run in parallel.
4. The data contract for each hand-off, including fields and time base the estimator requires.
5. Open items flagged by the case or the data inspection — for the example, the export fields missing for diffusion.

Stop and do not hand off to production when any of these holds: the state point is unstated; the model-input audit has not run; the export lacks a field the owner's estimator requires; the pilot has not met its pass criterion; or a continuity or instability check is unresolved. Record the blocker and the phase it returns to rather than assuming it will resolve downstream. Where a numeric threshold would be needed, it belongs to the owner skill or to the user's decision tolerance and must not be invented here.

Use [Evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-plan-study/references/evidence.md) for the source map, the exact record schemas each owner returns, version-dependent notes, and the diagnostic procedure behind the case.

---
