# Run-Continuity Evidence

Engine-specific fields, commands, and the synthetic case. The decision logic is in [the main skill](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-verify-run-continuity/SKILL.md).

## GROMACS

- Checkpoint file: `state.cpt` by default. `-cpi` points mdrun at it; `-cpo` sets the output checkpoint name. If `-cpo` was used, that same name must be supplied to `-cpi` on the next run. [gmx-continuation-f0017-476e5daa08009109](https://manual.gromacs.org/current/user-guide/managing-simulations.html)
- Inspection: `gmx check` and `gmx dump` query checkpoint contents. [gmx-continuation-f0017-476e5daa08009109](https://manual.gromacs.org/current/user-guide/managing-simulations.html)
- Extension: `gmx convert-tpr -s previous.tpr -extend timetoextendby -o next.tpr`, then `gmx mdrun -s next.tpr -cpi state.cpt`. [gmx-continuation-f0023-1260562a71ece5e4](https://manual.gromacs.org/current/user-guide/managing-simulations.html)
- Append checks: the checkpoint stores a checksum per output file, verified before appending. If an output file was modified or removed, append fails; restore the file, rename to match, or continue with `-noappend`. If the original run used `-deffnm`, continuations must too. [gmx-continuation-f0020-b01c5447eb2838b1](https://manual.gromacs.org/current/user-guide/managing-simulations.html)
- `-noappend` writes `.partXXXX` files; the number increases monotonically with restarts but "does not reflect the number of simulation steps in each part." `simulation-part` can be set manually in `gmx grompp` to recover from file loss. [gmx-continuation-f0019-955ba9883629fe42](https://manual.gromacs.org/current/user-guide/managing-simulations.html)
- Restarts without checkpoint: not permitted now; previously possible but "unreliable or unphysical." [gmx-continuation-f0028-370f9ce52d10aa85](https://manual.gromacs.org/current/user-guide/managing-simulations.html)
- Changing settings: edit the `.mdp` or topology, then re-run `gmx grompp` before restarting; converting `.tpr` with `-extend` is only for length. [gmx-continuation-f0025-a9d75f75ed74ea66](https://manual.gromacs.org/current/user-guide/managing-simulations.html) · [gmx-continuation-f0022-66c41eedf7c327e0](https://manual.gromacs.org/current/user-guide/managing-simulations.html)

Note: the GROMACS manual URL cites the "current" user guide; the passages were retrieved at a specific date and their version is not stated here. Check against the version the user actually runs before quoting flag names.

## OpenMM

- `saveCheckpoint()` preserves a binary checkpoint, including internal state. Loading depends on the matching System, Platform, OpenMM version, and hardware. Checkpoint compatibility is required, and identical subsequent trajectories are not promised. [OpenMM Simulation](https://docs.openmm.org/latest/api-python/generated/openmm.app.simulation.Simulation.html)
- `saveState()` stores a portable State, including coordinates and velocities, without preserving internal random-number generator state. The subsequent trajectory can differ. [OpenMM Simulation](https://docs.openmm.org/latest/api-python/generated/openmm.app.simulation.Simulation.html)

Record whether the restart restores an engine checkpoint or starts from a State. Record step/time and protocol changes independently of that distinction.

## AMBER

- Restart MD: `imin=0, irest=1, ntx=5` — the `ntx=5` requests a formatted restart file with velocities; `irest=1` sets restart mode. [amber-manual-f0012-fd9cb226d3495236](https://ambermd.org/doc12/Amber24.pdf)
- Fresh MD: `imin=0, irest=0, ntx=1` — starts from the initial coordinates, not a restart. [amber-manual-f0013-95a1291f3cf48e80](https://ambermd.org/doc12/Amber24.pdf)
- Trajectory-as-start (`imin=5` / equivalent trajectory mode): differs from a restart. If `nstlim=0` it is single-point energy per frame; otherwise each frame becomes a restart-equivalent start. Velocities are used only if the trajectory stored them (`ntwv=-1`); otherwise velocities are assigned from `tempi`. If `ig=-1`, each frame gets a new random seed; otherwise all frames share `ig`. The `ig, irest, ntx, nstlim, tempi` needed to reproduce are written to `mdout` before each starts. [amber-manual-f0026-ebda765cf30f5f7d](https://ambermd.org/doc12/Amber24.pdf)
- Starts from different trajectory frames are separate initializations. They can still share history and correlations. Read the actual restart fields and runtime output to establish what was loaded.
- Amber trajectory `.crd` and cpptraj handling: `cpptraj` treats `.crd` as the Amber coordinate format by default if the extension is not otherwise recognized. [cpptraj-files-f0003-983793aa3da42b68](https://amberhub.chpc.utah.edu/cpptraj/trajectory-file-commands/)

## Sampling and Uncertainty when the Seam Holds

Once two segments are one history, the concatenated record still must be analysed with correlation-aware methods: "sequential configurations are highly correlated because one configuration is generated from the preceding one, and estimating the degree of correlation is essential to understanding overall simulation quality." Uncertainty on an observable mean must be quantified with confidence intervals, and the procedure reported in enough detail to reproduce it. [sampling-f0045-f42f7853a8f2b7d3](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) When the seam cannot be established, those computations are per segment, not pooled. The sibling outputs that own those decisions are `md-assess-sampling` and `md-estimate-transport`; the project-wide scope is owned by `md-audit-study` with planning by `md-plan-study`. Enhanced-sampling designs change how a "shared history" is defined for the boundary of a biased run; see `md-assess-biased-estimate`.

## Synthetic Case: `scripts/check_case.py`

Run from this skill's directory:

```
python3 scripts/check_case.py
```

The script defines a `Frame(step, time_ps, witness)` record and a `seam(previous, next_frame, checkpoint_matches, stride)` classifier. The previous frame is `Frame(1000, 2.0, "frame-at-1000")`; the stride is 10.

| Expected case | Next frame | checkpoint_matches | Classifier output |
| --- | --- | --- | --- |
| duplicate boundary | same `previous` | True | `duplicate boundary` |
| inconsistent overlap | `Frame(1000, 2.0, "different-frame")` | True | `inconsistent overlap` |
| compatible next frame | `Frame(1010, 2.02, "next")` | True | `compatible next frame` |
| missing scheduled frames | `Frame(1030, 2.06, "later")` | True | `missing scheduled frames` |
| lineage unverified | same `previous` | False | `lineage unverified` |

Exact observed output:

```
Next step 1000, checkpoint matches=True: duplicate boundary
Next step 1000, checkpoint matches=True: inconsistent overlap
Next step 1010, checkpoint matches=True: compatible next frame
Next step 1030, checkpoint matches=True: missing scheduled frames
Next step 1000, checkpoint matches=False: lineage unverified
```

The classifier decides in this order: lineage first (checkpoint match), then step equality (duplicate vs. inconsistent by full-frame equality), then a decrease in step or non-positive time increment (`inconsistent time axis`), then a stride overshoot (`missing scheduled frames`), otherwise `compatible next frame`. The "witness" string is the only thing distinguishing the duplicate from the inconsistent-overlap case; in real data the witness is the per-file record identity (e.g. `.part` file, source hunk, checksum entry), and the equivalents must be present.

### Limits of the case

- One stride, one time convention, one fixed "checkpoint matches" boolean. It does not test the engine checks above.
- It has no branch for an independent replicate with no checkpoint (that is the `checkpoint_matches=False` branch reported as `lineage unverified`, not as "independent" — the script does not claim a positive independent-replicate label).
- It does not test that `next_frame.time_ps` increments are strictly consistent with the step difference; the `compatible next frame` case happens to satisfy the expected 0.02 ps cadence, but the classifier only checks `>` on step, `<=` on time, and `>` on stride.
- It says nothing about whether frames are equilibrated or decorrelated. Continuity is not stationarity.
