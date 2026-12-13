---
name: md-assess-alchemical-estimate
description: "Selects TI, BAR, or MBAR from available alchemical records and diagnoses their failure modes. Use when estimator choice, overlap, decorrelation, time-window, or cycle-closure evidence must be assessed for an alchemical free energy workflow."
---

# Which Estimator Do These Alchemical Records Support?

Start from the sampled states and the quantities that were actually written, not from the estimator the workflow normally defaults to. TI needs a derivative along each leg; BAR needs forward and reverse work or reduced-potential records between two states; MBAR needs sampled conformations at many states plus their cross-state reduced potentials. If the records do not supply the required input, the estimator is not a choice yet. [Evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-alchemical-estimate/references/evidence.md) [Runnable case](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-alchemical-estimate/scripts/check_case.py)

## Choose the Estimator

| Available records | Estimator that the input supports | What still has to be checked |
| --- | --- | --- |
| `dU/dλ` (or `dH/dλ`) at each λ, with λ ordered and the leg continuous | TI | Integration bias: curvature of the integrand, spacing near endpoints, whether the trapezoid or quadrature rule is justified |
| Forward and reverse reduced potentials or work values for one pair of states | BAR | Two-way data present for both directions; common energy unit; same states and thermodynamic conditions |
| Cross-evaluated reduced potentials `u_nk` | Conventional all-state MBAR | Verify sampled-state labels and counts, complete cross-evaluation for the intended implementation, and usable overlap |
| Only sampled conformations per state, no energies | None of the three as a free energy estimate | Report the estimator-input gap; do not report a numeric Δf |

The scientific reason for the split: TI estimates the free energy from the ensemble average of a derivative along a continuous path, so it does not use cross-state information and an overlap matrix cannot rescue a poor TI integration. BAR and MBAR are reweighting estimators that consume the cross-state reduced potentials, so their precision and bias depend on phase-space overlap between the states that supply those potentials. [alchemical-f0008-1e1a2d143d40edb0](https://arxiv.org/pdf/2008.03067) [alchemical-f0198-3e72043d861e9c3a](https://arxiv.org/pdf/2008.03067) [alchemical-f0040-274f5dd5f932e746](https://arxiv.org/pdf/2008.03067)

### TI integration bias versus BAR/MBAR overlap problems

These are different failure modes and they need different fixes.

- A TI curve that is visibly non-smooth, has a sharp spike near a λ endpoint, or has large gaps in λ spacing produces integration bias. The fix is a denser or better-placed λ schedule, not more frames from the same windows. Check the per-window variance of `dU/dλ` as well as the curve shape.
- A BAR or MBAR estimate with poor overlap produces large uncertainty, estimator disagreement between BAR and MBAR, and small off-diagonal overlap entries between neighbors. The fix is more overlap (bridge states, softer endpoints, replica exchange) or fewer effective states, not merely more frames.
- Poor overlap and integration bias can coexist. Diagnose each separately; reporting one does not discharge the other.

For TI, an overlap matrix does not help assess the reliability of the estimate. For BAR and MBAR, it is the primary diagnostic. [alchemical-f0198-3e72043d861e9c3a](https://arxiv.org/pdf/2008.03067)

## Distinguish Insufficient Data from Poor Overlap

Do not use a universal numerical overlap cutoff. Whether an off-diagonal element is "sufficiently larger than zero" depends on the estimator's variance, the number of independent samples, and the free energy scale. Compare the off-diagonal structure against the variance of the free energy differences for which it supplies information, and compare estimator outputs to each other.

| Signal | Interpretation | Next action |
| --- | --- | --- |
| One direction of an adjacent pair is missing | That pair is ineligible for bidirectional BAR | Recover the missing evaluation or use another supported estimator or path |
| Sampled states are linked by usable overlap | The graph supports comparison along those paths | Check connectivity, uncertainty and sampling. A connected graph alone does not establish convergence |
| Detached block: a state that has near-zero overlap with the rest | MBAR cannot resolve that state's free energy from the others; BAR along a leg through it is unreliable | Do not report a free energy where that state contributes; add intermediates or reduce the number of states |
| BAR and MBAR disagree on the same usable samples | Check mapping, reduced potential conventions, correlated uncertainty, and overlap | Resolve the discrepancy before interpreting the estimate |
| Dense `u_nk` covering every state but overlap still thin | Input passes; estimation does not | This is the common trap; input eligibility is not a convergence claim |

Check which matrix the estimator actually reports. In PyMBAR 4.0.3, `compute_overlap()` returns `O_ij = N_j Σ_n W_ni W_nj`, with `N_j` the retained sample count from state `j`. Rows sum to one for normalized MBAR weights. Columns can differ from one when the counts differ. Use the links between relevant states and their strength to diagnose overlap. The [overlap reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-alchemical-estimate/references/evidence.md#overlap-matrix) explains the implementation and the unequal-count example. [PyMBAR 4.0.3, compute_overlap](https://github.com/choderalab/pymbar/blob/4.0.3/pymbar/mbar.py#L507-L557)

### Decorrelation and why more frames do not always help

Alchemical time series are autocorrelated. Estimator uncertainties computed from correlated samples are too small, and adding more frames from the same basin of one state does not reduce the variance that comes from a poorly sampled separate basin or a poorly bridged leg. Use the statistical inefficiency `g` of the time series to subsample, then report uncertainties on the decorrelated set. The procedure that estimates equilibration also produces the information needed to decorrelate. [alchemical-f0157-e6fa056c0e5d6a8c](https://arxiv.org/pdf/2008.03067)

Equilibration is per state, not global. A leg can be equilibrated at intermediate λ states and unequilibrated at the endpoint where the end-state changes most. Compute equilibration detection per state, per direction, and per time window, and apply the discard `t0` consistently before decorrelation. [alchemlyb-f0016-8c202a1f782888eb](https://alchemlyb.readthedocs.io/en/latest/tutorial.html) [alchemical-f0157-e6fa056c0e5d6a8c](https://arxiv.org/pdf/2008.03067)

## State Mapping, Conditions, and Units

Before selecting an estimator, verify that the actual sampled states match the nominal λ values and that each state's thermodynamic conditions are recorded.

| Check | Evidence | If it fails |
| --- | --- | --- |
| λ state ID maps to the physical state intended | Compare the legend / state index in each file to the leg definition | Remap before estimation; mis-ordered legs produce a plausible number with no physical meaning |
| Same temperature, pressure, and composition across the leg | Recorded `T`, `p`, `N` for each sampled state | Do not combine across conditions; the reduced potential includes `βU`, `pV`, and `μN` terms |
| Common energy unit across all records | Read the unit field per file | Convert once, record the conversion, and re-derive means and variances |
| Reduced potential is decomposed consistently | For BAR/MBAR, confirm all terms in `u(q; λ)` are included | If only the alchemical energy is stored, MBAR may be estimating a reduced free energy that omits a `pV` or number term that matters |

The reduced potential `u(q; λ) = β[U(q; λ) + pV(q) + Σ μᵢ Nᵢ(q) + …]` includes terms beyond the potential energy. If the records store only `U`, verify that the omitted terms do not vary across the states under study. [alchemical-f0037-73731f81680250db](https://arxiv.org/pdf/2008.03067)

Results flow into binding or solvation differences only when the state map, reference state, and restraint treatment are also consistent. The restraint that keeps a decoupled ligand in its site contributes a volume / rotational factor that must be applied once, not per window. [alchemical-f0108-71893944ea3da0b5](https://arxiv.org/pdf/2008.03067)

## Time Window, Direction, and Replicate Consistency

Use several consistency checks before trusting a number.

| Check | What it reveals | What it cannot prove |
| --- | --- | --- |
| Free energy estimate vs time (forward and reverse) | Local convergence: the estimate must stabilize, not just have small uncertainty | Small uncertainty does not cover unsampled phase space |
| Forward vs reverse work estimates in BAR | Hysteresis from lag or poor overlap | Agreement of forward / reverse is not independent of the estimator |
| Independent replicates share no initial condition | Spread beyond what the estimated variance predicts | Replicates from the same basin can agree while the ensemble is still incomplete |
| Cycle closure residual around a closed loop of legs | Inconsistency somewhere in the cycle | Which edge is bad; and exact closure does not prove absence of bias |

Checking only that the uncertainty is below a threshold is insufficient: the rate of change of the estimate when the threshold is met also matters. If the estimate is still drifting at low uncertainty, more sampling is needed. Convergence also requires sampling the kinetically stable states that are accessible; uncertainty only describes the sampled space. [alchemical-f0133-4cac0799929e4bce](https://arxiv.org/pdf/2008.03067)

Cycle closure: fully converged estimates sum to zero around any closed cycle; in practice they do not, and the residual flags a problem. That residual identifies a set of edges, not one bad edge. Use replicate scatter or covariance across repeats to quantify the expected closure residual before treating a residual as a fault. If you have no independent repeat or covariance context, report the residual and defer attribution. [alchemical-f0102-5f4ca756008151db](https://arxiv.org/pdf/2008.03067) [york-f0011-6a3011291fe39fee](https://theory.rutgers.edu/resources/pdfs/giese-et-al-2025-fe-toolkit.pdf)

Offsetting errors matter: two edges with opposite bias can close the cycle to zero while both are wrong. Therefore a near-zero residual is not evidence of correctness. Report it as a consistency pass, not a validation.

## Run the Executable Case

From this Skill's directory, run:

```bash
python3 scripts/check_case.py
```

The [case](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-alchemical-estimate/scripts/check_case.py) checks partial and complete input tables for states `{0,1,2}`, signed cycle closure for three directed legs, and the matrix normalization for two identical states with unequal sample counts.

| Line | Interpretation |
| --- | --- |
| `Neighbor data: BAR input for 0<->1; reverse input missing for 1<->2` | Two-way neighbor data is complete for `0↔1` and one direction is missing for `1↔2`; BAR cannot consume `1↔2` as a two-way estimate. Route that leg to a bridging state or state the limitation |
| `Dense table: conventional all-state MBAR input check passes; overlap still needs checking` | The eligibility function (`supports_table(complete, states)`) passes; this is only an input check. No numeric Δf is implied |
| `PyMBAR overlap with identical states and counts (1, 3): row sums (1, 1); column sums (1/2, 3/2)` | Unequal sampling can give unequal column sums even for identical states. That alone does not indicate poor overlap |
| `Cycle residual +1 flags inconsistency. Offsetting edge errors can also give exact closure.` | Leg values `(2.0, 3.0, −4.0)` sum to `+1.0`; a second synthetic set `(2.5, 2.5, −5.0)` sums to `0.0` while carrying per-edge bias; the residual flags a problem but not a unique bad edge, and a zero residual does not validate |

The script verifies the missing neighbor direction, table coverage, exact overlap row and column sums, and both closure sums. These are checks on synthetic records. The script does not fit a BAR, MBAR, or TI free-energy estimate.

The input and closure records contain no time series, units, or uncertainty estimates. The normalization example uses known weights for two identical states. TI still requires a separate derivative series along the path.

## Report or Stop

Report at least:

- Estimator supported by the records, with the specific input evidence (which files, which directions, which states evaluated at which states).
- State map, ordering, thermodynamic conditions, units, equilibration discard policy, and decorrelation method and resulting degrees of freedom.
- Overlap assessment with an explicit statement of what was or was not a numerical cut, and how the off-diagonal structure was compared against uncertainty.
- TI integration evidence: λ spacing, derivative curve shape, endpoint behavior, and integration rule.
- Time-window and direction consistency; replicate spread with its independent-trial / covariance basis; cycle closure residual plus whether an independent repeat or covariance was available to interpret it.
- The conclusion sentence: for example "TI is supported by `dU/dλ` records for all windows and the curve stabilizes with λ spacing refinement; the residual drift in the last 20% of the forward window indicates the estimate is not yet locally converged." Or: "The dense table passes the MBAR input check, but the detached block at state `2` and the `1↔2` reverse-missing neighbor mean no numeric Δf should be reported for the full leg; report the input gaps."

Withhold an estimate when its required inputs are unavailable, relevant states are disconnected or too weakly linked to resolve the claimed difference, or inconsistent conventions cannot be reconciled. A missing BAR direction alone does not invalidate a separately supported TI estimate.
