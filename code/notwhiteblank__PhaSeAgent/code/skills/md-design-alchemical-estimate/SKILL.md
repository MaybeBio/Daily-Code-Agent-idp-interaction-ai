---
name: md-design-alchemical-estimate
description: "Designs an alchemical free-energy calculation for a model solute or inert test system. Use when defining physical endpoints, signed thermodynamic legs, lambda intermediates, or the data required for TI, BAR, or MBAR."
---

# Designing an Alchemical Free-Energy Estimate

You are deciding three things before any simulation runs: what physical free-energy difference you want, which non-physical legs and intermediate states will produce it, and what numbers each estimator needs recorded so the result is interpretable. Fix the answer to all three before scheduling lambda values. A schedule chosen before the data contract is settled usually has to be redone.

Use this Skill for solvation, transfer, or interactions of model solutes in inert or synthetic systems.

## Decide the Physical Endpoints and the Legs First

Write the target difference as `G_final − G_initial`. Draw the states at both ends of each sampled leg and reverse the sign when traversing a leg backward.

| Target quantity | Legs to compute | Sign convention to record |
| --- | --- | --- |
| Solvation from vacuum to a liquid | If the two decoupling legs have matching reference states, use cost to decouple in vacuum minus cost to decouple in liquid | A decoupling leg points from coupled to reference. Reverse it to describe insertion |
| Transfer ΔG_transfer(A) from environment 1 to 2 | ΔG_solv,2(A) − ΔG_solv,1(A) | Each leg computed and stored separately; the reported difference is the arithmetic combination |
| Difference between physical states A and B | With a genuinely common reference, use decoupling cost of A minus decoupling cost of B | If the reference states differ, include their free-energy difference explicitly |

In the synthetic example, the common-reference decoupling costs are 6 and 2. The path A → reference → B gives `6 − 2 = +4` in the same energy units. The reverse gives −4. Inspect the signed paths before scheduling any sampling.

State the reference concentration, composition, and any restraint or normalization convention for each leg. Treat a term as canceling only when the corresponding references and conventions match. If they differ, include the reference-state term explicitly or leave the full comparison unresolved.

Record the following at this stage (data source required):

- Temperature and ensemble; whether reduced potentials include pressure-volume or chemical-potential terms [alchemical-f0037-73731f81680250db](https://arxiv.org/pdf/2008.03067).
- Composition of each environment and the ensemble measure. If volume or particle number can vary, evaluate the reduced potential with the matching thermodynamic terms and sign convention. [Alchemical best practices, reduced potential](https://arxiv.org/pdf/2008.03067).
- The reference state for each leg: coupled species, decoupled dummy species, or thermodynamic-cycle third leg [alchemical-f0034-36c6828a2a545fc5](https://arxiv.org/pdf/2008.03067).
- The signed target ΔG and the intended sign convention.

## Choose a Path and Schedule the Intermediates

Intermediate alchemical states bridge the high-probability regions of configuration space between physical endpoints; without them the estimator becomes unreliable as phase-space overlap falls [alchemical-f0004-c51074ab91c39182](https://arxiv.org/pdf/2008.03067), [alchemical-f0035-e9f1f6b9530f84e2](https://arxiv.org/pdf/2008.03067).

Pick a topology before writing lambda values.

| Topology | When it applies | Design consequence |
| --- | --- | --- |
| Single topology | A and B share a maximum common substructure and corresponding atoms can be mapped | Atom identities morph; soft-core is required where an atom changes character |
| Dual topology | A and B are overlaid but no atom mapping is desired; atoms are converted from dummy to interacting or the reverse | Soft-core used to bring atoms in and out; "mixed" intermediate atoms appear in both schemes [alchemical-f0092-db3cc6684b4b9cc3](https://arxiv.org/pdf/2008.03067) |

For appearance or disappearance of an interaction site, compare a path with regularized short-range interactions to naive scaling. Check endpoint derivatives and adjacent-state overlap in a pilot. Specify which interactions are changed on each leg and check that the endpoints recover the intended Hamiltonians. [Alchemical best practices, intermediate states and soft-core paths](https://arxiv.org/pdf/2008.03067)

Use a pilot run before committing the full schedule. If the pilot derivatives or cross energies between neighboring states are noisy or overlap is thin, reinterpret: add states where dH/dλ is steep or where forward-reverse disagreement appears. Do not simply lengthen every state's simulation time.

Record:

- Lambda list, ordered, with a direction (forward = A-sided to B-sided).
- Topology file and mapping from atoms to A/B/reference roles.
- Soft-core functional form and its parameters, as passed to the engine (these go in the reference file; see [evidence.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-alchemical-estimate/references/evidence.md)).

## Match the Estimator to the Data Contract

Each estimator needs a different record. Pick the estimator, then write the outputs it requires. Without that record you cannot later switch estimators.

| Estimator | Required outputs per state | What the estimator computes | Failure signal |
| --- | --- | --- | --- |
| TI (thermodynamic integration) | State label, λ value, dH/dλ samples, times, T | Integral of ⟨dH/dλ⟩ over the schedule | Curvature: ⟨dH/dλ⟩ strongly nonlinear and sampling sparse → large quadrature error; dH/dλ heavy-tailed near endpoints |
| BAR (Bennett acceptance ratio) | State labels, neighbor-cross energies (ΔU between adjacent states evaluated on each state's samples), times, T | Bidirectional FEP-style estimate from neighboring pairs; requires both forward and reverse evaluation | Forward vs reverse neighbor estimates disagree or overlap matrix thin |
| MBAR (multistate Bennett acceptance ratio) | State labels, cross reduced potentials u_k(x) for every sample and every state, times, sample counts n_k, T | Simultaneous estimate with variance from all sampled states | Some states underrepresented; reduced potentials missing for non-sampled or cross-evaluated combinations |

Estimator abbreviations may be found in common references [alchemical-f0014-ea4d06220528c8c6](https://arxiv.org/pdf/2008.03067). Overlap matrices, computed from samples at all states, help diagnose BAR and MBAR; they "cannot help assess reliability of estimates when using TI" [alchemical-f0198-3e72043d861e9c3a](https://arxiv.org/pdf/2008.03067). For TI, rely instead on the shape of ⟨dH/dλ⟩ and on forward/backward derivative consistency.

For any MBAR or BAR analysis, the reduced potential u(q;λ) must be recorded including every thermodynamic term that fluctuates — including pV and μ_i N_i if those terms are present [alchemical-f0037-73731f81680250db](https://arxiv.org/pdf/2008.03067). A derivative-only record is sufficient for TI but falls short of the cross-state information BAR and MBAR need.

Record additionally:

- For TI: the integrator (trapezoid, Simpson, Gauss–Legendre, spline) and any endpoint handling.
- For BAR: the direction used per adjacent pair; whether forward and reverse were both computed.
- For MBAR: the sample counts per state, the set of evaluated cross-state energies, and whether any state is overrepresented.
- Equilibration time dropped before analysis, and the subsampling interval actually used.

See [evidence.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-alchemical-estimate/references/evidence.md) for engine field names and file schemas for a specific engine; those commands are version- and engine-dependent.

## Inspect the Inputs Before Running

| Check | Evidence | If it fails |
| --- | --- | --- |
| Atom mapping between A and B | Load both structures into the topology builder and inspect overlap | Alter topology (single vs dual) or route the transformation through additional legs |
| Endpoint damping of endpoint potentials | Plot U(λ=0) and U(λ=1) against a short plain-MD run of the coupled state | If an endpoint has a bare charge or exposed core, an intermediate-state or soft-core change is needed before sampling |
| λ spacing relative to dH/dλ | Pilot run's ⟨dH/dλ⟩ curve | Add λ states where the curve is steep; remove redundant states where it is flat |
| Pilot diagnostics | Inspect derivative curvature, cross-state coverage, and overlap for the estimator that is feasible | Use disagreements to locate a data, path, or sampling problem before choosing a remedy |
| Sample counts per state | Parse output headers; count rows per state | Rerun underrepresented states at longer length; do not aggregate unequal counts without recording |

The steps that come from the archival literature — cycle closure and network analysis of many AFE edges — are described in the FE-ToolKit workflow [york-f0004-4cf1662ccaa195a6](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf), [york-f0006-b465938c26f80062](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf). If your design involves many transformations, cycle closure and network constraints are an adjacent design choice that belongs to a network-level workflow; do not attempt networkwide analysis when you have one edge.

## Run the Toy Case

From this directory:

```bash
python3 scripts/check_case.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-alchemical-estimate/scripts/check_case.py) verifies (a) the sign of a synthetic transfer computed from decoupling costs, and (b) that derivative-only output does or does not meet each estimator's toy contract. It is entirely synthetic: the costs (6, 2), the required field sets, and the "common reference" are invented for the exercise. It does not certify any real engine's output format.

Supplied output:

```text
Decoupling costs A=6, B=2 with common reference -> A to B = +4; reverse = -4
Derivative-only output meets the toy TI contract; BAR and MBAR need cross-state energies
```

Interpretation of the two lines:

| Line | Meaning | Design decision it enforces |
| --- | --- | --- |
| `A to B = +4; reverse = -4` | Using `transfer_from_decoupling(A, B) = decouple_a − decouple_b` with the shared reference | The relative difference is a signed arithmetic combination of leg costs. Record each leg and the direction. A sign flip here would produce a systematically wrong sign with identical magnitude |
| `Derivative-only output meets the toy TI contract; BAR and MBAR need cross-state energies` | The set `{state_labels, dH_dlambda, times}` covers TI's minimum; adding `neighbor_cross_energies` is needed for BAR, and `cross_reduced_potentials` plus `sample_counts` for MBAR | Choose the estimator first; otherwise the pipeline must be re-run to obtain the missing cross-state energies, because they are evaluated on configurations not retained in a derivative-only analysis |

The script checks whether the chosen estimator's synthetic data contract is satisfied. Derivative-only data cannot be passed to a conventional cross-state BAR or MBAR workflow. Choose the estimator and recording plan that match the question and available sampling.

Limits of the case: it exercises only sign arithmetic and set membership. It says nothing about whether λ spacing, soft-core form, or equilibration is adequate, and nothing about whether a real engine writes energy samples in the field names implied by `state_labels`, `dH_dlambda`, and similar tokens. Cross-check the exact engine schema in [evidence.md](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-alchemical-estimate/references/evidence.md).

## Report or Stop

Record in the report:

- The physical target and legs, with signed ΔG for the target and each leg.
- The reference state used, T, composition, and standard-state/reference-concentration treatment.
- The topology, lambda list, soft-core form, and end-to-end direction.
- The estimator(s) chosen and the outputs saved for each, with a one-line note on the failure signal you checked.
- The pilot evidence for overlap or derivative curvature, and any added or removed states.
- Expected uncertainty and its stated basis (block averaging, MBAR variance, bootstrap).

Stop and do not publish a free-energy number if any of these hold:

- TI derivative samples span a range with ⟨dH/dλ⟩ visibly nonlinear and states were selected before pilot results were available.
- BAR forward versus reverse estimates disagree by more than the pilot statistical uncertainty, without a resolved diagnostic.
- MBAR sample counts per state were never recorded, or cross state reduced potentials are incomplete.
- Sign or direction of any leg is unrecorded, or reference-state corrections are asserted without an explicit form.
- Endpoint charges or cores appear bare in a pilot of U(λ=0) or U(λ=1).

If you intend to assess a completed calculation rather than design a new one, use `md-assess-alchemical-estimate`. For sampling adequacy of ordinary MD, use `md-assess-sampling`; for input verification, use `md-verify-model-inputs`.
