# Evidence for the MD Study Audit

This reference carries engine fields, version-dependent commands, exact schemas, and detailed procedures the main audit file defers. Interpretive decisions stay in the [main Skill](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-audit-study/SKILL.md). Route sibling decisions through the links below; do not duplicate their logic here.

## Sibling Decisions This Audit Depends On

- `md-verify-model-inputs`: whether effective inputs describe the intended physical model.
- `md-design-dynamics`: ensemble, integration protocol, and required output for a target observable.
- `md-diagnose-instability`: localizing a numerical instability before protocol changes.
- `md-verify-run-continuity`: whether outputs are segments of the same simulation history.
- `md-assess-sampling`: production interval and uncertainty supportable by the sampled data.
- `md-estimate-transport`: equilibrium self-diffusion or shear-viscosity estimators.
- `md-interpret-periodic-trajectory`: coordinate and displacement semantics under periodic boundaries.
- `md-plan-study`: designing a fresh study from scratch.
- `md-design-enhanced-sampling`, `md-assess-biased-estimate`, `md-design-alchemical-estimate`, `md-assess-alchemical-estimate`: biased and alchemical branches.

## gmx check: What the Command Reports

`gmx check` reads a trajectory (`.tng`, `.trr`, `.xtc`), an energy file (`.edr`), or an index file (`.ndx`) and prints useful information about them. [gmx check, Description ¶11](https://manual.gromacs.org/current/onlinehelp/gmx-check.html)

- Given a trajectory and a `.tpr` with `-s1`, it checks whether bond lengths defined in the `.tpr` are correct in the trajectory. A mismatch can indicate non-matching files due to deshuffling or virtual-site problems; this is a quick non-matching test. [Description ¶13](https://manual.gromacs.org/current/onlinehelp/gmx-check.html)
- With `-c` it checks for presence of coordinates, velocities, and box; reports close contacts (smaller than `-vdwfac` and not bonded between `-bonlo` and `-bonhi`, relative to summed van der Waals radii) and atoms outside the box (often harmless). If velocities are present, an estimated temperature is printed. [Description ¶12](https://manual.gromacs.org/current/onlinehelp/gmx-check.html)

Command invocation differs by version; read the help for the installed version before relying on any flag behavior. These checks verify file consistency and field presence, not estimator validity.

## Record Inventory Schema

Record each effective input with the fields used. The fields below are the ones this audit inspects; do not assume defaults that do not appear in a file.

| Field | Meaning | Where it decides a claim |
| --- | --- | --- |
| Topology atom/molecule count and order | Identity and grouping | Structure and displacement; deshuffling fails identity |
| Per-frame box | Periodic lattice for that frame | Frame-local periodic distances |
| Coordinate representation | Cartesian vs scaled; wrapped vs continuous; image flags | Displacement and MSD |
| Image record | Integer image counters or unwrap log | Cross-boundary displacement |
| Frame times and units | Physical clock | Diffusion; lag-time construction |
| Segment boundaries | Restart or override points | Seam verification |
| Velocities | Kinetic information | Temperature estimate; rarely the claimed observable |

Only the fields the specific claim needs are load-bearing. Presence of an unrelated field should not open a claim whose own prerequisites fail.

## Continuity and Coordinates

Wrapped endpoints do not determine a displacement. In a fixed box every displacement compatible with the endpoints takes the form `Δx = x₂ − x₁ + kL`, with integer `k`. Independent image information or a bound must select a candidate. LAMMPS `dump` exports wrapped (`x`) and unwrapped (`xu`) coordinates with image indices (`ix`, `iy`, `iz`); reconstructing `xu` from `x`, image index, and box in the same frame validates the field interpretation but does not by itself prove continuity across a restart counter reset. For GROMACS output, confirm whether the export wrote wrapped or continuous coordinates and whether image handling differs by conversion step. [MDAnalysis NoJump](https://docs.mdanalysis.org/stable/documentation_pages/transformations/nojump.html)

`NoJump` unwraps so that particles never move more than half a periodic box length between frames, using molecular motion between frames to build the unwrapped trajectory. It requires a box dimension set on every frame, can transform to an orthonormal unit cell, and warns when non-sequential timesteps are transformed; apply it sequentially over all frames and select analysis frames afterward. It is suitable as a preprocessing step for diffusion or for keeping multi-domain structures whole. [MDAnalysis NoJump, description](https://docs.mdanalysis.org/stable/documentation_pages/transformations/nojump.html) · [requirements and warnings](https://docs.mdanalysis.org/stable/documentation_pages/transformations/nojump.html)

A smooth unwrapped curve is consistent with the algorithm's choices, not proof of the true displacement. Validate the seam with an independent record or overlapping frame before integrating across it. In practice, a `NoJump` transform on a wrapped trajectory that visibly splits a molecule across a boundary should be applied sequentially to every frame; when a box is missing on some frame it errors instead of guessing.

## Sampling and Estimation

Self-diffusivity expressions require unwrapped coordinates; applying periodic boundary conditions underestimates self-diffusivity. Prefer molecular center-of-mass coordinates, because short-time vibrational displacements of individual atoms do not contribute to diffusion and are better behaved at the center of mass. State clearly whether `N` counts atoms or molecules and use the matching value. [Maginn et al., §4.2.2](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

Replicates smooth noise in the Einstein slope or Green-Kubo integral, and their mean standard error falls as the inverse square root of the number of replicates; they also support rigorous uncertainty estimates, with bootstrapping recommended. [Maginn et al., §4.2.3](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

Equilibration precedes statistical sampling. Inspect time series of simple scalars such as potential energy, system size, temperature (NVE), and density (NpT); if a series is systematically changing, sampling has not begun. [Grossfield et al., §5 ¶53](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595) Use all available data unless there is an objective reason to exclude it, and report the uncertainty procedure in enough detail to reproduce it. [Grossfield et al., §4 ¶44, §7 ¶45](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5067/913/2595)

A well-prepared starting structure reduces equilibration time, but preparation flaws can remain invisible while still being fatal to the intended result. Confirm the effective model and protonation states before trusting any structure claim. [foundations, PDF page 11 ¶74](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729) The standard sequence of preparation, minimization/relaxation, equilibration, and production is a guide; the boundaries are sometimes hard to define unambiguously. [foundations, PDF page 11 ¶71](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e5957/939/2729)

## Detailed Case Procedure

The runnable case is `scripts/check_case.py`; run it with `python3 scripts/check_case.py` from the Skill directory. It is synthetic and reads no trajectory. The claim-to-evidence map is:

- local structure: `matched_topology`, `same_frame_box`
- within-segment displacement: `stable_ids`, `continuous_coordinates`
- cross-segment MSD: `stable_ids`, `continuous_coordinates`, `verified_seam`, `physical_time`

The script asserts the missing-evidence set at each stage and prints the three status lines quoted in the main file. The interpretation table in the main file is the authoritative reading; this reference records the exact map and notes that the third line is a caution, not a result. Starting evidence is `matched_topology`, `same_frame_box`, `stable_ids`, `physical_time`; the re-export adds `continuous_coordinates`; a verified seam is added last. The case cannot detect a wrong model, an instability, or a drifting time series, and passing these gates does not establish estimator convergence or uncertainty.
