---
name: md-audit-study
description: "Decides which claims from an existing molecular dynamics study are supportable from the available records. Use when auditing a finished or partial MD study, reconciling results with expectations, or deciding what to publish from a trajectory of uncertain provenance."
---

# Which Claims From This MD Study Can You Report?

You already have a study, a set of source files, and a list of claimed observables. The job is not to redo the science. It is to decide, claim by claim, whether the records in hand support the claim as stated. Answer per claim, not per study. An intact trajectory may establish frame-local structure while its displacement stays open. A recoverable gap may block one number while leaving the rest intact. Your output is a status per claim plus the exact boundary that limits it.

## Audit in Dependency Order

A claim inherits every failed prerequisite of the checks it actually needs. Do not run a downstream estimator before its upstream gates pass, and do not fail the whole study because one branch fails.

| Step | Question | If the answer is no or unknown |
| --- | --- | --- |
| 1. Inventory | What source files exist, and which one feeds each output? | Stop the affected claim; a claim-restoring re-export may be possible |
| 2. Effective model | Does the effective topology and parameter set describe the intended system? | Structure claims unsupported; see `md-verify-model-inputs` |
| 3. History and continuity | Are outputs segments of one history with consistent clocks and identities? | Withhold cross-segment claims; see `md-verify-run-continuity` |
| 4. Fields and units | Are coordinates, box, velocities, time, and units the ones the estimator assumes? | Withhold the dependent estimator; confirm representation first |
| 5. Observable-specific checks | Which extra checks does this observable need? | Withhold only that observable |
| 6. Estimator support | Is production window, sampling, and uncertainty adequate? | Report as provisional; see `md-assess-sampling` |

Check instability on its own branch. If records show blow-up, overlaps, or NaNs, localize it first with `md-diagnose-instability` before judging any observable. A structurally sound, equilibrated study with thin sampling fails differently from a numerically broken one, and the two call for different next actions. Equilibration itself is a precondition: a thermostatted run before production is standard, since velocities may redistribute heat even when assigned from the correct distribution. [foundations, PDF page 12 ¶81](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

## Trace Each Claim Through Only Its Checks

Claims differ in the checks they actually need. Over-checking wastes effort and can wrongly invalidate a valid local conclusion; under-checking publishes an unsupported number. Match the observable to its dependency set and nothing more.

| Claimed observable | Required input evidence | Not required for this claim | Scientific reason |
| --- | --- | --- | --- |
| Frame-local structure (bond lengths, coordination, local order, one-frame geometry) | Matched topology and effective model; per-frame box for periodic distances | Continuous coordinate history; verified seam; physical clock | Structure is a property of single frames; continuity over time is irrelevant if the frame itself is correct |
| Within-segment displacement or local MSD | Stable identities and continuous coordinates within the segment | Verified cross-segment seam; global clock across segments | A segment can be self-consistent even when its joints to neighbors are not |
| Cross-segment MSD, diffusion coefficient | Stable identities, continuous coordinates, a verified seam, physical time | — | Transport integrates over the whole history, so any uncontrolled jump or clock mismatch biases the slope |
| Thermodynamic averages (energy, density, RDF) | Matched model, equilibrated production window, sampling assessment | Displacement continuity | Ensemble averages need representative sampling, not unwrapped coordinates |

Use the [evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-audit-study/references/evidence.md) for engine field names, version-dependent commands, exact schemas, and the detailed procedure behind each check. Route genuine scientific decisions to their owners instead of re-deriving them here:

- Model and parameter correctness: `md-verify-model-inputs`
- Ensemble and output design: `md-design-dynamics`
- History and seams: `md-verify-run-continuity`
- Instability: `md-diagnose-instability`
- Sampling and uncertainty: `md-assess-sampling`
- Displacement and periodic semantics: `md-interpret-periodic-trajectory`
- Diffusion and viscosity estimators: `md-estimate-transport`
- Plan a fresh study: `md-plan-study`
- Biased and alchemical results: `md-assess-biased-estimate`, `md-assess-alchemical-estimate`
- Designing biased or alchemical work: `md-design-enhanced-sampling`, `md-design-alchemical-estimate`

## Inspect the Records

Build an inventory before judging anything. A study is auditable only through its actual files. Record file names, effective paths, and the exact fields read, because a claim is only as good as the input that fed the estimator. [gmx check, Description ¶11](https://manual.gromacs.org/current/onlinehelp/gmx-check.html)

| Check | What to look for | Failure signal | Next action |
| --- | --- | --- | --- |
| Matched topology | Topology atom count, ordering, and molecule definitions match the trajectory; bond checks agree | Bond-length check fails; atom or molecule counts differ | Stop structure claims; resolve the mismatched pair first |
| Same-frame box | Every frame records a valid periodic box for the axes the distance uses | Missing box, or box change unaccounted for between frames used together | Withhold periodic distances; review the export |
| Stable identities | Atom/molecule identity preserved across the frames being linked | Deshuffled ordering, reordered topology, reset molecule IDs | Withhold per-identity time analysis for the affected span |
| Continuous coordinates | Wrapped positions not mistaken for continuous ones; image history or unwrap record exists | Coordinates wrap but are labeled continuous; no image flags and no unwrap record | Displacement withheld; re-export with continuous coordinates if the source allows |
| Verified seam | Restart boundaries share a consistent clock, image counter, and frame overlap | Image counter reset, overlapping frame, or clock jump at the boundary | Cross-segment MSD withheld; validate the seam independently |
| Physical time | Frame times and units recorded and consistent with lag-time construction | Unknown time unit, or missing frame times | Diffusion withheld; a structure claim is unaffected |

Treat wrapped-versus-continuous as a semantics problem, not a numeric one. Wrapped endpoints are compatible with many displacements; only independent image information or a verified bound selects one. The full argument belongs to `md-interpret-periodic-trajectory`. For transport, unwrapped coordinates are required or the self-diffusivity is underestimated, and the object averaged must match the count reported. [Maginn et al., §4.2.2](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

Equilibration is a prerequisite for any ensemble average but is not the same as continuity. If time series of potential energy, system size, temperature (NVE), or density (NpT) are still drifting, sampling has not begun in the statistical sense, and the production window is unsupported even when the file reads cleanly. [Grossfield et al., §5 ¶53](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

A well-prepared starting point matters here. A system that is chemically valid but not what you intended, or has severe overlaps, can pass through every later step without error, which is a frequent outcome of preparation problems. [foundations, PDF page 11 ¶74](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

## Decide the Claim Status

For each claim, return one status. The status is what the report states, and it names the reason and the next action.

| Status | Meaning | Typical trigger |
| --- | --- | --- |
| Supported | All required evidence present and estimator assumptions checked | Inventory complete and dependent checks pass |
| Supported within segment | Local conclusion valid; global claim withheld | Seam or global clock unresolved but the segment is clean |
| Recoverable | Source simulation holds the data; a new export or rerun fixes it without changing the estimator | Continuous coordinates missing but the simulation stored images |
| Withheld | Required evidence absent and not recoverable from current sources | No image history and no rerun permitted |
| Out of scope | Claim needs a different estimator or design decision owned elsewhere | User asks for diffusion from an unseamed trajectory |

Request a new export when the underlying simulation already recorded the missing information. When it did not, decide whether more sampling is needed or an alternative estimator can answer the same question using independently usable data. For example, a verified velocity series can support evaluation of VACF even when wrapped coordinate history remains ambiguous.

Preserve local conclusions. A trajectory can establish frame-local geometry through every frame while leaving cross-segment displacement ambiguous. Report the supported part and name the exact boundary that blocks the rest rather than discarding the whole study. Transport tools should not be used as black boxes; no post-processing compensates for a poorly designed simulation. [Maginn et al., introduction](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

## Run the Executable Case

From this Skill's directory run:

```bash
python3 scripts/check_case.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-audit-study/scripts/check_case.py) reads a synthetic inventory of evidence items against a fixed set of claims. It is synthetic: it reads no trajectory and does not test estimator convergence. Its purpose is to show item-by-item status on the same underlying data as evidence arrives. The supplied output is:

```text
Original export: local structure evidence available; displacement needs continuous coordinates
After re-export: within-segment displacement evidence available; cross-segment MSD needs a verified seam
Passing these input gates does not establish estimator convergence or uncertainty
```

Read the first two lines as a status table on one dataset.

| Claim | Original export | After re-export | After also verifying the seam |
| --- | --- | --- | --- |
| Local structure | Supported | Supported | Supported |
| Within-segment displacement | Withheld (needs continuous coordinates) | Supported | Supported |
| Cross-segment MSD | Withheld (needs continuity and seam) | Withheld (needs a verified seam) | Supported as an input gate |

The scientific decision is the boundary between "withheld, needs a new export" and "withheld, needs a seam verification." The original export lacks continuous coordinates yet still supports local structure, so the report credits structure and withholds displacement. After the re-export, the within-segment displacement claim recovers; cross-segment MSD stays blocked by a separate requirement, the seam, which the re-export alone does not supply. The third line is a standing caution, not a result: passing these gates is necessary but not sufficient. Convergence, lag-window choice, and uncertainty are separate estimator checks that belong to `md-assess-sampling` and `md-estimate-transport`. The case does not show how to compute the seam check or how to choose an estimator; it shows only which gate opens next.

Limits of the case: it encodes a fixed claim-to-evidence map and cannot detect a wrong model, an instability, or a drifting time series. Do not use it as a substitute for inspecting the records; it demonstrates status transitions only.

## Report and Stop Conditions

Deliver a per-claim report with the claim, its status from the table, the exact evidence present, the evidence missing, the next action, and the boundary where the claim stops being supported. Keep units, frame ranges, object selection, and the effective input file with each claim so it can be reproduced.

Stop and ask rather than conclude when the effective model is unclear and structure claims depend on it, when the seam cannot be located or checked, when the time unit is unknown, or when the claim needs an estimator or design decision that belongs to another skill. In those cases, report the inventory and the blocked claim, not a number.

A study is reportable when every published number carries a supported status, sampling is confirmed, and uncertainty is stated. Report the uncertainty procedure in enough detail to reproduce it. [Grossfield et al., §4 ¶45](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)
