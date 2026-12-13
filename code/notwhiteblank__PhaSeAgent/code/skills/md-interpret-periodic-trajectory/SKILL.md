---
name: md-interpret-periodic-trajectory
description: "Determines which geometric and displacement observables are identifiable from a periodic molecular dynamics trajectory. Use when molecules appear split, distances cross a box boundary, or wrapped coordinates need to be assessed for displacement or MSD."
---

# What Can a Periodic Trajectory Tell You?

First establish whether the user needs a shape or distance within one frame, or the displacement of the same object over time. A trajectory can establish a nearest-neighbor distance while leaving the displacement ambiguous.

## Choose Coordinates for the Observable

| Observable | Coordinates or method | Evidence to check |
| --- | --- | --- |
| Intramolecular bond lengths, conformation, or shape | Make the molecule whole within each frame using its connectivity | Check that the topology matches the trajectory. Inspect the restored connectivity and bond vectors for a molecule that visibly spans a boundary |
| Nearest periodic distance within a frame | Find the nearest image in the actual periodic lattice for that frame | Check both object IDs, the periodic axes, and the box matrix |
| Conformation comparison or visualization | Center or align whole molecules as needed and record the transformation | Record the reference structure, fit selection, and intended use of the transformed output |
| Particle or center-of-mass displacement, or input to MSD analysis | Use time-continuous coordinates for the same object in a consistent reference frame | Check frame times, stable identities, image history, and restart boundaries |

Suppose two unconnected particles in one frame have positions 9.75 and 0.25 along a periodic axis of length 10. Their nearest-image separation along that axis is 0.50. If those positions instead come from consecutive frames of one particle, +0.50 is only one possible displacement. The first question requires the frame's lattice geometry. The second requires evidence about the image history.

Making a molecule whole requires connectivity. A molecule ID identifies a group, while connectivity determines how to assemble it. For center-of-mass displacement, record the grouping, masses, and identities across frames, and check that the constituent coordinates use a consistent molecular representation. For MSD, state whether the sampled objects are atoms or molecular centers of mass and average over the corresponding count. Frame-by-frame centering or alignment changes the reference frame. Interpret displacements in the frame that defines the observable. [MDAnalysis trajectory transformations](https://userguide.mdanalysis.org/stable/examples/transformations/center_protein_in_box.html) · [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)

## Audit the Available Trajectory Data

| Check | Evidence | If evidence is missing |
| --- | --- | --- |
| Stable identity | Match adjacent frames by atom ID or verified stable ordering. Check the mapping after topology reordering | Withhold per-particle or per-molecule time analysis. Continue with frame-local geometry where the identities within each frame are trustworthy |
| Coordinate representation | Inspect the original fields and export steps for Cartesian, scaled, wrapped, or continuous coordinates and image flags | Keep the original numbers and establish the representation before converting distances or displacements |
| Box and periodic directions | Record the true origin, box vectors, periodic axes, and how they change by frame. Verify that a box is fixed before reusing its metadata | Withhold calculations that require the periodic lattice. Existing trustworthy continuous Cartesian coordinates may support a direct difference under their documented definition |
| Frames and physical time | Check frame order, restart boundaries, and time units. Use the actual endpoint frames for a displacement. Rates and transport also require physical time | Check frame-local geometry independently. Withhold a diffusion coefficient if lag times or the time scale are unknown |
| Transformation history | Check whether the trajectory has been centered, fitted, rewrapped, subsetted, or exported in segments | Recover the original frames or specify which reference frame the available output can support |

Use the [coordinate and tool reference](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-interpret-periodic-trajectory/references/coordinate-formats.md) for field names, box headers, and transformation order in LAMMPS, GROMACS, and MDAnalysis. Spot-check a pair of frames across a boundary and a likely restart boundary. Record file names, frames, and object IDs so someone else can reproduce the checks. [LAMMPS dump](https://docs.lammps.org/stable/dump.html) · [MDAnalysis NoJump](https://docs.mdanalysis.org/stable/documentation_pages/transformations/nojump.html)

## Displacement in a Fixed Box

### Continuous Coordinates or Image Flags Are Available

Subtract continuous coordinates at the two times for the same object. If the trajectory stores wrapped positions and image indices, use `Δx = (x₂ − x₁) + L(i₂ − i₁)` along a periodic axis in a fixed orthogonal box. For a fixed triclinic box, multiply the integer image-index difference vector by the box basis matrix. Before reconstructing coordinates, check the periodic directions and whether the image indices retain the same meaning across segments. [LAMMPS dump, coordinates and image flags](https://docs.lammps.org/stable/dump.html#description)

Spot-check `xu` against the value reconstructed from `x`, `ix`, and the box in the same output. Agreement checks the interpretation and conversion of the fields because they use the same image count. To establish continuity through a possible counter reset, inspect the original restart state or an independent record with known provenance. If the boundary remains unresolved, restrict the analysis to segments with consistent evidence and defer the cross-segment displacement.

**Restart example.** The box length is 10. One segment ends with `x=9.75, ix=0, xu=9.75`. The next begins with `x=0.25, ix=0, xu=0.25`. Each frame satisfies `xu = x + ixL`, even if the restart reset the image counter. Check where the restart state came from, whether the segments share a frame, and whether a continuous export can verify the image indices. If those checks leave the boundary unresolved, report within-segment results. Both −9.50 and +0.50 depend on information the boundary records have yet to establish.

### Only Wrapped Coordinates Are Available

In a fixed one-dimensional box, every displacement compatible with the endpoint observations has the form `Δx = x₂ − x₁ + kL`, where `k` is any integer. The endpoints give the displacement modulo `L`. A raw difference of 0.25 can correspond to a true displacement of 10.25 when `L = 10`. The frame interval alone cannot identify which candidate occurred.

Use independent evidence to select among candidates.

- A reliable upper bound on the inter-frame displacement can rule out some candidates. Average speeds or typical displacements can guide the choice of output frequency. They do not bound every inter-frame displacement. Identify a displacement under the bound only when exactly one candidate remains. In a fixed one-dimensional box, a bound strictly below half the box length permits at most one candidate. If the bound allows exactly half the box and the observed difference is at that boundary, both signs remain possible.
- Independent continuous coordinates, trustworthy image flags, or denser original records can provide a comparison. Match the object, initial periodic image, and exact frame times. The denser record itself must resolve the crossings under review.
- If only wrapped endpoints are available and there is no independent evidence, treat nearest-image unwrapping as a reconstruction contingent on its assumptions. Report frame-local geometry and compatible displacement candidates, or obtain trustworthy image information by exporting the simulation again if possible. Establish displacement identifiability before reporting a quantitative diffusion result.

`NoJump` selects periodic images according to its algorithm. Small reconstructed jumps, a smooth curve, and recovery of the original frames after wrapping all check consistency with the selected images. Use independent records or constraints to validate the physical displacement. When applying the transform, process frames sequentially, verify that each frame has a valid box, and select analysis frames afterward. [MDAnalysis NoJump, algorithm and frame requirements](https://docs.mdanalysis.org/stable/documentation_pages/transformations/nojump.html)

## Tilted or Time-Varying Boxes

Convert scaled coordinates with the true box basis matrix `H` and origin `o` using `r = o + Hs`. Check the conversion against a Cartesian column from the same frame when available. In a tilted box, find the nearest image using Cartesian distance in the actual lattice. [LAMMPS dump, triclinic boxes](https://docs.lammps.org/stable/dump.html#description)

Rounding each fractional component can select the wrong nearest image. In a two-dimensional tilted box, let `a = (10, 0)`, `b = (4, 8)`, and the difference in fractional coordinates be `(0.45, 0.40)`. Both components are within half a cell, giving a Cartesian difference of `(6.1, 3.2)`. Subtracting one `a` yields the shorter vector `(−3.9, 3.2)`. Use this example to test whether a distance routine searches the periodic lattice.

When the box changes with time, specify the reference frame for the target displacement and whether its definition includes box deformation. Check the per-frame boxes and image records against the export algorithm. When comparing approaches for the same observable, check that both handle box transformations and reference frames consistently. A column labeled `unwrapped` needs a documented construction before it can support the intended diffusion estimate. The fixed-box cases illustrate periodic-image ambiguity. A changing box requires evidence about the relevant algorithm and observable. [Kulke and Vermaas, 2022](https://doi.org/10.1021/acs.jctc.2c00327) · [MDAnalysis NoJump](https://docs.mdanalysis.org/stable/documentation_pages/transformations/nojump.html)

## Run the Diagnostic Examples

From this Skill's directory, run the demonstration.

```bash
python3 scripts/check_fixed_box.py
```

The [script](https://github.com/notwhiteblank/PhaSeAgent/blob/HEAD/skills/md-interpret-periodic-trajectory/scripts/check_fixed_box.py) uses exact rational arithmetic. The examples have a fixed periodic axis of length 10, with known object identity and frame order. When there is no independent displacement evidence, the script reports the full set of candidates with an integer parameter. The table gives examples from that set.

| Wrapped coordinates | Additional evidence | Output and interpretation |
| --- | --- | --- |
| 9.75 → 0.25 | Trustworthy image indices 0 → 1 | `from-images +0.50`. The indices identify the crossing direction |
| Same | None | `ambiguous`. −9.50, +0.50, and +10.50 are three compatible candidates |
| Same | Independent bound of 0.75 | `unique-under-bound +0.50`. Exactly one candidate satisfies the bound |
| 1.00 → 1.25 | None | `ambiguous`. −9.75, +0.25, and +10.25 are all compatible despite the small raw difference |
| 2.00 → 7.00 | Independent bound of 5.00 | `ambiguous`. Both −5.00 and +5.00 satisfy the bound |
| 9.75 → 0.25 | Trustworthy image indices 0 → 1 and a claimed independent bound of 0.25 | `conflicting-evidence`. Recheck the sources of the bound, times, and image indices |

## Report What the Data Support

Record the object selection, frame range, units, box, and reference frame. Identify the original fields and any independent comparison behind the chosen coordinate representation. Report evidence gaps by observable. A trajectory may support within-segment displacement and frame-local structure while cross-segment MSD still needs evidence about the restart boundary. Once displacement is established, transport analysis still requires a time scale, a suitable fit window, and an uncertainty estimate. [Maginn et al., §5](https://livecomsjournal.org/index.php/livecoms/article/download/v1i1e6324/937/2725)
