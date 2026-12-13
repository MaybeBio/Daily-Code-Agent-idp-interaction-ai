---
name: md-design-enhanced-sampling
description: "Selects a sampling route for a defined equilibrium observable in an inert or synthetic model, distinguishing unbiased sampling, umbrella windows, and history-dependent exploration. Use when unbiased trials show or hide a target transition and a collective-variable-based enhanced sampling method must be chosen, piloted, or deferred."
---

# Which Enhanced Sampling Route Fits the Observable?

Decide first whether the target is an equilibrium population or free-energy difference, or a physical rate or mechanism of crossing. Bias-driven enhanced sampling generally does not preserve physical time, so a kinetics request cannot be met by the routes below. Only after that is settled does the choice among unbiased sampling, umbrella windows, and history-dependent exploration matter.

This skill assumes candidate collective variables (CVs) are already defined and specified. Extracting CVs from simulations is out of scope. [Enhanced sampling review, PDF page 5 ¶25](https://arxiv.org/pdf/2202.04164)

## Route Selection

| Condition | Route | Reason |
| --- | --- | --- |
| Target is physical kinetics, rates, or mechanism of crossing | Stop this design; require a kinetics-preserving protocol | Most efficient sampling methods alter dynamics while preserving thermodynamics; kinetics needs a different design [PDF page 4 ¶21](https://arxiv.org/pdf/2202.04164) |
| Equilibrium target; reversible transitions of the target already observed in unbiased trials | Assess unbiased sampling first | If the transition already occurs reversibly, adding bias may cost more and alter dynamics without buying statistics [LiveCoMS sampling, PDF page 8 ¶57–¶58](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) |
| Equilibrium target; no reversible transition; CV fails to agree with an independent structural variable | Revisit the candidate CV before biasing | A bias along a CV that hides a barrier in orthogonal degrees of freedom produces hysteresis, not a valid landscape [PDF page 5 ¶28](https://arxiv.org/pdf/2202.04164) |
| Equilibrium target; no reversible transition; CV validated; a reference coordinate and span can be designed with overlapping windows | Pilot umbrella windows | Harmonic restraints with WHAM/BAR/MBAR give a defined estimator route [PDF page 20 ¶159](https://arxiv.org/pdf/2202.04164) |
| Equilibrium target; no reversible transition; CV validated; no usable window path | Pilot history-dependent exploration | Adaptive bias adjusts until dynamics becomes diffusive without a precomputed free-energy profile [PLUMED masterclass ¶65](https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html) |

Screen for a kinetics requirement before choosing bias. If unbiased trials support the equilibrium estimate, evaluate their sampling before adding bias. Compare enhanced routes only for candidate coordinates that can be meaningfully tested.

### Before Biasing: What Unbiased Trials Show

Use reversible transitions in the CV trace as evidence that some regions were traversed. Compare residence, transitions, and the target observable across starts and time segments. Repeated CV transitions alone cannot show that all relevant states were visited.

### Validate the CV Before Either Bias Route

A CV that separates two basins in the mean does not prove it captures the barrier. Hidden barriers in orthogonal degrees of freedom leave hysteresis: the same CV value carries different states depending on the direction of approach. Design at least one independent structural variable that is not a function of the CV, and check that the system crosses the target barrier reversibly when projected onto that variable or sampled at several CV values. In-basin separation on the CV alone is incomplete because the CV is by construction the coordinate being biased. The review notes that ensembles must be interconnected by shared configurations to be useful [PDF page 5 ¶28](https://arxiv.org/pdf/2202.04164), and it warns that free-energy surfaces do not generally have a simple dynamic interpretation because of nonlinear variable geometry [PDF page 10 ¶70](https://arxiv.org/pdf/2202.04164). These are reasons to check the CV, not thresholds.

### Umbrella Windows: Design and Readouts

Use umbrella sampling when you can define a coordinate, range, and testable sequence of restraint centers. In a window with static bias `U_i(s)` at inverse temperature `β`, the biased equilibrium CV density obeys `p_i(s) ∝ p_0(s) exp(−β U_i(s))`. Harmonic umbrellas tilt the weights of configurations, and the combined analysis removes those weights where there is usable support. [Enhanced sampling review, PDF page 20 ¶159](https://arxiv.org/pdf/2202.04164)

Readouts: per-window occupancy; overlap between neighboring windows; agreement of the reconstructed profile from independent portions of each window; and stability of the profile under estimator or binning choices. Failure signals: a window whose occupancy collapses or drifts, a gap in overlap, or a profile that changes with the estimator. These belong to the estimator and sampling assessments in `md-assess-biased-estimate` and `md-assess-sampling`. Do not import numeric window counts, force constants, or widths from examples: they are system-dependent.

### History-Dependent Exploration: Design and Readouts

Consider a metadynamics pilot when a suitable CV is available and adaptive exploration is useful. Define how you will check for hidden slow coordinates, reconstruct the intended equilibrium observable, and distinguish exploration from convergence. [PLUMED METAD](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)

The adaptation rate is essential: too slow and the process will not learn efficiently; too fast and convergence suffers. The review states adaptation should be slow enough that orthogonal degrees of freedom relax to changes in the biased degrees of freedom, and that the optimal value is system-dependent. [Enhanced sampling review, PDF page 20 ¶164](https://arxiv.org/pdf/2202.04164) Record the chosen Gaussian width, height, pace, and bias factor with their justification tied to the system's relaxation times; do not copy them from documentation examples.

Check CV coverage, whether runs from different initial states disagree, and how estimates change with more sampling. Walkers that share a bias are coupled and do not provide independent replicas. Interpret HILLS and COLVAR with the actual bias method and settings. [PLUMED METAD](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)

For adaptive settings, document the chosen control and check its effect in a pilot. Missing relaxation in an orthogonal coordinate can change the method choice.

## Inspect the Available Data

| Check | Evidence to record | If missing or contradictory |
| --- | --- | --- |
| Target observable and goal | Whether the question is an equilibrium population or free-energy difference, or a rate or mechanism | If kinetic, stop and require a kinetics-preserving protocol |
| Unbiased trials | Length, CV trace, identified metastable regions, and whether the target transition was observed reversibly | If absent, do not claim unbiased adequacy; move to CV validation or bias choice |
| Candidate CV definition | Variables, inputs to the engine, and range | If undefined or mutable across runs, withhold the route decision |
| Independent structural variable | Definition, why it is not a function of the CV, and how agreement was checked | If no agreement evidence, treat the CV as unvalidated and route to CV revision |
| Window path | Whether a reference coordinate and usable span with overlap can be constructed | If not designable, route to history-dependent exploration |
| Engine fields and commands | Engine version, CV keyword values, output files, and stride | A run that relies on version-specific keywords depends on the version recorded |

A time trace is a projection of configuration space; the review cautions that interpretation of such projections requires care because the full 3N-dimensional space cannot generally be explored directly. [LiveCoMS sampling, PDF page 8 ¶57](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) An observed transition is evidence for the sampled region, not a proof that all relevant states were visited.

## Run the Executable Case

From this skill's directory:

```bash
python3 scripts/check_case.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-enhanced-sampling/scripts/check_case.py) is a synthetic route selector. Its inputs are a stated goal, whether reversible transitions were observed in unbiased trials, whether the candidate CV agrees with an independent orthogonal variable, and whether a window path can be designed. Its outputs are route strings.

| Goal | Reversible trials | Orthogonal agreement | Window path | Output |
| --- | --- | --- | --- | --- |
| physical kinetics | False | True | True | `require a kinetics-preserving protocol` |
| equilibrium | True | False | False | `assess unbiased sampling` |
| equilibrium | False | False | True | `revisit the candidate CV` |
| equilibrium | False | True | True | `pilot umbrella windows` |
| equilibrium | False | True | False | `pilot metadynamics exploration` |

The rows are exact assertions in the script under these synthetic records, not thresholds or defaults. The first row shows that a kinetics goal overrides all other evidence. The second shows that observed reversible transitions route to unbiased assessment before CV validation. The third shows that a CV disagreement routes back to the CV regardless of window path. The fourth and fifth show the umbrella-over-metadynamics preference when both bias routes are otherwise available.

**Limits of this case.** It tests the ordering of decision conditions, not estimator quality, adaptation rate, window count, CV validity, or wall-clock feasibility. It cannot certify that an asserted orthogonal agreement in real data is meaningful; it only records the branch taken when it is asserted. The window-path flag is a designability question, not a guarantee that overlapping windows and a usable estimator will be found. The field-level detail behind each route is in the [evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-design-enhanced-sampling/references/evidence.md).

## Expected Report or Stop Condition

Record the target observable, the goal classification (equilibrium versus kinetic), the unbiased-trial evidence and its limits, the CV definition, the independent orthogonal variable and the result of the agreement check, and the selected route with its reason. If the route is umbrella windows, report the design principles (overlap and span) without substituting estimated optimal numeric values. If the route is history-dependent, report the adaptation controls and the system-timescale reason for them. If the route is `require a kinetics-preserving protocol`, stop this design and hand off.

Stop conditions: kinetic goal; undefined CV; unvalidated CV that cannot be revised; no unbiased evidence and no basis to skip it; a window path claimed but not designable under the actual geometry.

Downstream assessment of the biased trajectory belongs to `md-assess-biased-estimate` and `md-assess-sampling`. Run continuity and input checks belong to `md-verify-run-continuity` and `md-verify-model-inputs`. Flow of a dynamic model itself is `md-design-dynamics`.
