---
name: md-assess-biased-estimate
description: "Determines which parts of a biased free-energy result are supported by sampled data and a coherent bias history. Use when an umbrella or metadynamics profile looks smooth but window overlap, HILLS/COLVAR consistency, walker schedules, or restart history must be reconciled before any free-energy number is reported."
---

# Which Parts of a Biased Free-Energy Profile Are Actually Supported?

You have a free-energy curve from umbrella windows or metadynamics and must decide what you can quote from it. The decision is not "is the curve smooth" — a smooth profile is the cheapest thing an estimator produces. The decision is: over which interval do your files actually constrain a free-energy difference, and which offsets or orthogonal states remain unidentified?

Split the claim before you pick an estimator.

- **Support along the sampled coordinate.** For umbrellas this needs consecutive windows that overlap *and* span the relevant region before a profile is reconstructed ([PLUMED 21.3, Exercise 4 ¶67](https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html)). For metadynamics the bias-derived profile is defined only where deposited Gaussians cover the CV.
- **Evidence about states the CV never resolves.** A connected window graph and a dense HILLS file say nothing about whether an orthogonal barrier or a slow hidden mode equilibrated. Keep that as a separate, open question — it is not settled by a bias-history check.

A smooth curve is weak evidence for three concrete reasons. Estimators interpolate and stay continuous across a gap in occupancy. The bias drives the system into regions it never sampled at equilibrium. And metadynamics reads its CV profile directly from deposited Gaussians, not from state populations ([PLUMED METAD ¶4](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)). Treat smoothness as a formatting property until repeat runs or disjoint time-block comparisons pass their own correlation and support checks.

## Choose the Route

| Observed situation | Permitted claim | Check before widening it |
| --- | --- | --- |
| Umbrella windows overlap locally and form one connected chain over a region | Free-energy differences across the connected, overlapping stretch | Per-window CV time series, restraint and temperature metadata, relaxation, occupied bins |
| Window chain has a gap (no shared occupied support) | Nothing across the gap; report the connected segment endpoints | Whether a bridging window exists or can be added; do not extrapolate |
| Metadynamics bias-derived CV free energy | Profile on the CV over the visited region only | HILLS vs COLVAR agreement in time, CV range, units, settings; standard vs well-tempered; restarts and walkers |
| Metadynamics reweighting for a different observable | Reweighted statistics only where the reweighting factors are shown to exist | Which estimator and weights; grid- and version-dependent factors |
| Smooth curve, no repeat or disjoint-time-block comparison | Unverified; label offsets as unidentified | Repeat runs or time blocks with correlation and support checks |
| Bias history broken (duplicate, out-of-order, or missing GRID/HILLS across restart) | Stop; report the last continuous history only | Recover the missing segment or re-run |

Hand off what this Skill does not own: sampling adequacy is `md-assess-sampling`; restarts and time continuity are `md-verify-run-continuity`; inputs are `md-verify-model-inputs`; study-level reporting is `md-audit-study`; the alchemical analogue is `md-assess-alchemical-estimate`. This Skill owns only the bias-and-support decision.

## Umbrella Support

For a static umbrella with bias `U_i(s)`, the sampled equilibrium density obeys `p_i(s) ∝ p_0(s) exp(−β U_i(s))`. Combine equilibrated windows with an estimator whose inputs contain the actual biases and adequate connected support. [PLUMED umbrella sampling](https://www.plumed.org/doc-v2.9/user-doc/html/masterclass-21-3.html)

For each window, establish:

- **Per-window CV time series.** Did the CV stay near its center, drift, or explore a shoulder? A window glued to its minimum may carry stale statistics; a wandering window covers more than its nominal center.
- **Restraint and temperature metadata.** Center, force constant, temperature, units, and any flat-bottom form define what that window's histogram estimates. Flat-bottom and indicator-function restraints are not Gaussian kernels ([¶159](https://arxiv.org/pdf/2202.04164)).
- **Relaxation.** The initial transient is not production. If you cannot separate the two, mark the window as weak support.
- **Connected overlap.** Check the paths of observed overlap that connect the region of interest. A path can permit fitting while still being too weak for a precise estimate. Connected observed support alone cannot establish relaxation of hidden states.

Estimator-level input details — binless vs binned WHAM, `wham.py`, the `REWEIGHT_BIAS`/`LOGWEIGHTS` pattern — are version-dependent and live in the [evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-biased-estimate/references/evidence.md#wham-estimator-inputs). Verify action and keyword names against the installed PLUMED rather than the archived exercise text.

## Metadynamics Support

Standard and well-tempered metadynamics do not produce interchangeable HILLS files, and the bias-derived CV free energy is a different claim from a reweighted histogram of another observable. Settle these before reading a profile ([PLUMED METAD ¶10, ¶12, ¶19](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)):

| Question | Standard metadynamics | Well-tempered metadynamics | Do not conflate |
| --- | --- | --- | --- |
| How are hills weighted? | Use the stated deposition settings | Well-tempered dynamics attenuate deposition as bias accumulates. The file convention also rescales printed heights | Verify the actual input and output convention |
| What does HILLS store? | The bias | The rescaled height and the negative free-energy estimate, not the bias ([¶12](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)) | Bias history vs free-energy estimate |
| How is the CV profile obtained? | Reconstruct a bias-derived profile under the method's assumptions | Apply the well-tempered convention in the matching tool and version | A bias-derived CV profile answers a different question from a reweighted observable |
| What backs a reweighting claim? | A justified time-dependent weighting procedure and required records | The documented `CALC_RCT` route supplies `rct` and `rbias` for grid-based metadynamics | Check that the weights match the recorded method and timestamps |
| Multiple walkers | HILLS merged per walker settings | Same, with restarts and factors checked separately | Missing or duplicated scheduler records break the history ([¶18, ¶30](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)) |

Reconcile HILLS against COLVAR: CV bounds, units, stride, restart continuity, and the settings in the input vs what the run actually used. Restart can come from HILLS or from a GRID written by `GRID_WFILE`/`GRID_WSTRIDE` and read by `GRID_RFILE`; restarting with a different ΔT changes the scaling ([¶8, ¶12](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)). Adaptive Gaussian widths (`ADAPTIVE=GEOM`/`ADAPTIVE=DIFF`) require a matching integration in `sum_hills` ([¶13](https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html)). Engine field names and the reweighting command chain are in the [evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-biased-estimate/references/evidence.md#metadynamics-fields-and-reweighting).

## Audit the Available Data

| Check | Evidence | If evidence is missing |
| --- | --- | --- |
| Bias history | Input bias action, full file chain (HILLS and any GRID), restart markers | Withhold the profile beyond the last continuous history |
| Time and units | COLVAR time column, HILLS time column, CV units, heights, widths, temperature | Suspend cross-source comparisons |
| Record consistency | Hills vs COLVAR changes; per-walker time-ordered, non-duplicated | A duplicate or out-of-order record breaks the cumulative bias |
| Window and walker coverage | Occupied support per window; per-walker schedule | Report only connected, covered regions |
| Smoothness claim | Repeat runs or disjoint time blocks, with correlation and support checks | Label unverified; do not call converged |

Linear uncorrelation is not independence: two variables can be correlated even when their linear correlation is zero, as when a scatter plot forms a circle ([Sampling ¶23](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)). Testing for full independence is impractical and should not be reported as established ([Sampling ¶28](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)). A time-window comparison inherits the same caveat and carries its own support check.

## Run the Executable Case

From this Skill's directory:

```bash
python3 scripts/check_case.py
```

The [case](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-biased-estimate/scripts/check_case.py) is a **toy synthetic** record checker, not an estimator. It prints:

```
Disconnected observed support: windows [0, 1] reachable from 0; window 2 unsupported relative to 0
Bridged support: all three windows reachable; strength of overlap still needs assessment
Toy one-record-per-walker schedule: duplicate (w0, 2); distinct walkers at time 1 are expected
```

### Worked diagnostic

**Output 1, disconnected support.** Occupied-bin sets are `[{0,1},{1,2},{3,4}]`. Starting from window 0, window 1 shares bin 1 and is reached; window 2 shares nothing with the reached set, so only `{0,1}` is connected. The reportable reading is that window 2 shares no recorded bin with the 0/1 chain. It does **not** say window 2 is invalid — only that a histogram-connectivity test cannot bridge 0/1 to it, so an estimator should not produce a free energy across that boundary.

**Output 2, bridged support.** With `[{0,1},{1,2,3},{3,4}]`, the middle window carries bins 1, 2, and 3, so all three windows become reachable from 0. The script's own qualifier applies verbatim: "strength of overlap still needs assessment." Reachability is a yes/no property of recorded bins. No universal overlap cutoff follows from this graph; only the sharing of an occupied bin is demonstrated.

**Output 3, duplicate schedule.** Records `[("w0",1),("w1",1),("w0",2),("w0",2)]`. The repeated key is `("w0", 2)` — the same walker reports time 2 twice. `("w0",1)` and `("w1",1)` are distinct keys and are not flagged: two different walkers at the same time is a normal multi-walker pattern, and the function correctly preserves it.

### Reportable conclusion of the case

**On this synthetic record set**, the connectivity check yields one connected segment `{0,1}` with window 2 unsupported relative to window 0; the bridging configuration restores reachability across all three windows without demonstrating overlap strength; and exactly one per-walker scheduler record `(w0, 2)` is duplicated while distinct walkers at equal time are not. The case establishes three things and no more: a reachability test over recorded occupied support, the fact that this is not an overlap-strength or convergence test, and a per-walker duplicate-time check.

### Limits of the case

- Window sets are hand-written; no dynamics, restraint, or temperature is present.
- No hill heights, force constants, bias factors, or units appear, so nothing about standard vs well-tempered or `CALC_RCT` is exercised.
- Duplicate detection covers per-walker time only — not merged HILLS across walkers, and not GRID restarts.
- Reweighting factors, adaptive Gaussians, and `sum_hills` integration are not tested.

## Report or Stop

Record the estimator or bias action, software versions, temperature, units, the window/walker set used, and the connected-support result. Then, for each coordinate or region, state:

- which interval is supported by connected evidence;
- which interval is a bridge only because an occupied bin is shared, with no strength claim;
- which interval appears only by extrapolation (no COLVAR occupancy, no covering hills);
- which offset or orthogonal-state assumption remains unidentifiable from the supplied files.

**Stop and report only the supported region** when the bias history is broken (duplicated, out-of-order, or missing HILLS/GRID after restart); when windows connect only through an unreported bridge; or when reweighting another observable needs factors you cannot exhibit. Unidentifiable offsets go in the report as gaps, not as numbers.

[Evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-biased-estimate/references/evidence.md) · [Runnable case](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-assess-biased-estimate/scripts/check_case.py)
