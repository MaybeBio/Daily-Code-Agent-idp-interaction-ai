---
name: md-verify-run-continuity
description: "Establishes whether molecular dynamics outputs can be treated as segments of one simulation history or must be treated as separate runs. Use when a run was restarted, extended, checkpointed, appended, or split across files and the provenance of the seam must be decided."
---

# Do These Outputs Form One Simulation History?

The decision is what the seam between two outputs proves. A restart can continue the integrator state, restart from a saved state or structure, change the protocol, or start an independent replicate from the same model. Only the first two can claim a shared trajectory history, and they claim it for different reasons. Shared history is a provenance fact: it depends on where the integrator state came from, not on whether random seeds or output file names look alike. Matching coordinates at a boundary can be a duplicate record, a replayed frame, or an independent run that happens to start at the same point. Treat that match as a hypothesis to test, not as continuity.

This skill decides the seam. What you may then compute from the combined record is decided by the sampling and uncertainty skills.

## Classify the Seam First

Ask two questions in this order: where did the next segment's integrator state come from, and what do the boundary frames and step/time record show?

| Situation | What the next segment's state came from | Shared history? | What may be claimed |
| --- | --- | --- | --- |
| Integrator continuation | A checkpoint written by the running integrator, reloaded into a compatible engine and system | Yes, if the checkpoint is verified and the seam matches | The two segments are one history; step and time continue |
| State-based restart | A saved state (positions, velocities, and whatever else the engine stores) that reinitializes the integrator | Yes to the extent the state carries the dynamics; random-number state or accumulated counters may not survive | A shared history with a stated list of what did not carry over |
| Protocol change | Saved state followed by changed dynamics, controls, or model inputs | Ancestry may be shared | Keep the branch and protocol boundary visible. Separate analysis may be required |
| Fresh or separate run | A separately initialized state, with or without shared ancestors | Separate time series | Check preparation and ancestry before treating it as independent evidence |

The distinction between the first and second rows is the reason not to accept a shared filename or a matching first frame. GROMACS only permits restarts from checkpoints now; continuing without one "could be unreliable or lead to unphysical results" and is no longer allowed. [gmx-continuation-f0028-370f9ce52d10aa85](https://manual.gromacs.org/current/user-guide/managing-simulations.html) OpenMM's `saveCheckpoint()` is tied to an identical System, Platform, and OpenMM version on identical hardware, while `saveState()` is portable precisely because it does not store "internal data such as the states of random number generators," so the following trajectory "should not expect the following trajectory to be identical." [openmm-simulation-api-f0029-17f8057dc9c647be](https://docs.openmm.org/latest/api-python/generated/openmm.app.simulation.Simulation.html) · [openmm-simulation-api-f0034-048430d5a4518acb](https://docs.openmm.org/latest/api-python/generated/openmm.app.simulation.Simulation.html) AMBER's restart distinction is carried by `irest` and `ntx` together with what the restart file actually contains: `irest=1, ntx=5` is a restart MD run, and `irest=0, ntx=1` starts a fresh one. [amber-manual-f0012-fd9cb226d3495236](https://ambermd.org/doc12/Amber24.pdf) · [amber-manual-f0013-95a1291f3cf48e80](https://ambermd.org/doc12/Amber24.pdf)

Record shared ancestors even when runs use different seeds. Branches can share the pre-restart trajectory while producing different future states. Changing an integrator or protocol can also break exact continuation. Equal boundary coordinates do not establish the underlying engine state.

## Audit the Boundary Record

| Check | What to compare | If it fails |
| --- | --- | --- |
| Step counter | Last step of previous segment against first step of next | Stop treating the pair as one history until the counter origin is explained |
| Physical time | Last time and first time, in the same units and convention | An inconsistent time axis is a seam failure, not a rounding issue |
| Cadence | Difference in step or time against the output stride | A gap is a record of missing scheduled frames; it is not proof of a discontinuity in the dynamics |
| Overlap | Whether the boundary step is repeated | A repeated step with identical fields is a duplicate boundary frame; with different fields it is an inconsistent overlap |
| State provenance | The checkpoint, state, or restart file used by the next segment | If it cannot be tied to the previous segment's state, the lineage is unverified |
| Duplicated records | The same frame present twice in the combined output | Deduplicate only the verified duplicate; do not resolve an inconsistency this way |

Then apply one action per outcome:

- **Verified duplicate boundary frame.** The repeated step has identical provenance and identical field values. Remove one copy for analysis, record the removal, and keep the seam. Do not deduplicate overlapping frames that differ.
- **Inconsistent overlap.** The same step appears twice with different values or different lineage witnesses. Do not average, splice, or pick one. Establish which writer produced each record before combining.
- **Gap.** One or more scheduled frames are absent. The dynamics may be continuous, but the sampled record is not. State the missing interval and do not interpolate across it for time-series estimates.
- **Lineage unverified.** The next segment has no checkpoint or state tied to the previous one. Treat the outputs as separate histories unless independent provenance evidence closes the gap.
- **Inconsistent time axis.** Step decreased or time went backward. Stop until the cause (rolled-back files, mixed segment order, wrong restart) is identified.

The boundary frame is a witness, not a proof. Identical coordinates can come from a copied frame, a reused starting structure, or a replay. A shared filename is likewise only a naming convention.

## Engine-Specific Continuation Checks

Use these to decide what the checkpoint or state actually guarantees. Exact flags, field names, and version-dependent commands are in [the evidence reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-verify-run-continuity/references/evidence.md).

| Engine | Checkpoint or state mechanism | What it guarantees if verified | What it may not carry |
| --- | --- | --- | --- |
| GROMACS | Checkpoint file passed with `-cpi` (default `state.cpt`), queried with `gmx check` and `gmx dump` | Integrator state and the run's file checksums; append of outputs is verified before writing | A rename of the checkpoint for output via `-cpo` must be re-supplied to `-cpi` |
| GROMACS, extension | `gmx convert-tpr -extend` to produce a new `.tpr`, then `-cpi state.cpt` | Same integrator state with a longer run | Changing settings other than length is a protocol change, not a plain extension |
| OpenMM | `saveCheckpoint()` and `loadCheckpoint()` | Identical System, Platform, version, and hardware | Portability across those is not guaranteed |
| OpenMM, state resume | `saveState()` | Portable positions, velocities, and stored state | Random-number-generator internals; expect a different subsequent trajectory |
| AMBER | `irest` and `ntx` in `&cntrl`, checked against the actual restart file contents | A restart MD run from that file under those settings | `irest`/`ntx` label the intent; the file's contents must match |

For GROMACS, the checkpoint is what backs the append-checksum verification: appending "will not work if any output files have been modified or removed after mdrun wrote them," because the checkpoint maintains a checksum per output file. [gmx-continuation-f0020-b01c5447eb2838b1](https://manual.gromacs.org/current/user-guide/managing-simulations.html) The `.partXXXX` numbering written by `-noappend` is monotone in restart count, "does not reflect the number of simulation steps in each part." [gmx-continuation-f0019-955ba9883629fe42](https://manual.gromacs.org/current/user-guide/managing-simulations.html) A `.part0003` next to `.part0001` therefore says three restarts happened, not that the frames are contiguous. For AMBER, `ntx=5` reads a formatted restart with velocities and `irest=1` tells sander to continue from it; a `ntx=7` trajectory-as-start mode is a different operation entirely. [amber-manual-f0026-ebda765cf30f5f7d](https://ambermd.org/doc12/Amber24.pdf)

A protocol change is the fourth column of the first table in disguise. Changing `nstlim`, thermostat, barostat, or topology between segments (via `gmx convert-tpr` and an edited `.mdp`/topology, or by changing `&cntrl` between AMBER restarts) makes the second segment a continuation of the first segment's *state*, not a continuation of its *ensemble*. [gmx-continuation-f0025-a9d75f75ed74ea66](https://manual.gromacs.org/current/user-guide/managing-simulations.html) · [amber-manual-f0012-fd9cb226d3495236](https://ambermd.org/doc12/Amber24.pdf) The step counter continues, but pooled equilibrium averages should not cross the change without being stated.

## What You Can Still Report When the Seam Will Not Hold

If lineage or the boundary cannot be established, you do not have to discard everything. You may report, per segment:

- Within-segment time series, distributions, and frame-local geometry, with each segment's own step and time origin recorded.
- Within-segment sampling diagnostics and uncertainty for observable means, computed separately for each segment.
- A stated list of the evidence you sought (checkpoint, state, restart file), what you found, and which specific check failed.

You may not, without the seam:

- Concatenate segments into one history for correlation times, transport, or barrier-crossing statistics.
- Pool step counters or times into a single axis.
- Treat non-overlapping segment endpoints as a continuous trajectory or as independent samples. Independence is a separate provenance question, and coincidence-of-endpoints is neither continuity nor independence.

## Run the Diagnostic

From this skill's directory run:

```
python3 scripts/check_case.py
```

The [case script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-verify-run-continuity/scripts/check_case.py) uses synthetic frames. The previous segment ends at step 1000, time 2.00 ps. The output stride in the case is 10 steps, with 0.02 ps per frame at the sampled cadence used there. The script classifies each next segment against that previous frame. Interpreting its exact output:

| Next frame | checkpoint_matches | Outcome | Meaning |
| --- | --- | --- | --- |
| step 1000, same witness as previous | True | `duplicate boundary` | The repeated frame is identical; drop one copy |
| step 1000, different witness | True | `inconsistent overlap` | Same step, different values; stop and audit |
| step 1010, time 2.02 | True | `compatible next frame` | Next schedule slot present; seam holds if provenance is the checkpoint |
| step 1030, time 2.06 | True | `missing scheduled frames` | Gap; do not interpolate across it |
| step 1000 (previous itself) | False | `lineage unverified` | Checkpoint not tied to prior segment; treat as separate history |

Each synthetic case classifies one seam from the supplied checkpoint flag, cadence, times, and frame witness. The four checkpoint-matched examples give duplicate, inconsistent overlap, compatible next frame, or missing frames. The last example shows that a matching frame cannot substitute for checkpoint provenance.

### Limits of the case

The case is a synthetic classifier. It assumes one fixed stride, one scalar time axis, and a boolean "checkpoint matches"; it does not test real checkpoint contents, engine-specific file formats, or multi-file append behaviour. It also cannot decide an independent-replicate classification, because that requires knowing the next segment started without any checkpoint, which the case does not model. It says nothing about whether any segment reached equilibrium. Use it as a sanity check on the seam-decision logic, then apply the engine checks above to the real files.

## Report

Record, for each segment pair: file names ordered by step; the state-provenance source (checkpoint, state, or restart file) and what verification was performed; last step/time of the previous segment; first step/time of the next; cadence; overlap and duplicate status; and the classification from the first table. State explicitly which checks passed, which were impossible, and the resulting claim: one history, one state-continued history with a stated protocol change, or separate histories. When the seam is not established, report the per-segment scope permitted above and name the specific evidence that would close it. Record all thresholds that are properties of the pair being examined (stride, time origin); do not reuse thresholds from an unrelated run.
