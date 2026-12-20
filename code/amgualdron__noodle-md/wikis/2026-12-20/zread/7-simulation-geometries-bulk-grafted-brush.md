

This page explains how noodle-md places a protein in space — the geometry layer that sits between the force field (bead parameters, pair potentials) and the dynamics (integrator, thermostat). A single keyword, `geometry`, selects one of two coordinate setups: a free chain in a periodic box (**bulk**) or a chain tethered to a flat surface (**grafted**). The **brush** is not a third keyword but an extension of `grafted`: setting `grafting_density` above zero replicates the chain on a square lattice of anchors, turning a periodic patch into an infinite polymer brush. The page covers the box construction math, the wall potentials and their electrostatics, the geometry-specific initialization algorithms, how geometry rewires forces and observables, and the cost model per geometry. Every geometry decision funnels through one function, `system_geometry` in `simulate.py`, which returns the box dimensions plus, for grafted systems, the surface height, ceiling height, anchor particle indices and lattice spacing.

Sources: [simulate.py](src/simulate.py#L81-L113), [physics.yaml](physics.yaml#L13-L15), [REFERENCE.md](REFERENCE.md#L127-L130)

## One Selector, Three Experimental Situations

The geometry of every task is fixed by its frozen physics set. `physics.yaml` ships a hierarchy of named sets, each written as a minimal diff over its parent via `extends:`, so `grafted`, `brush`, and `brush_charged` inherit everything from `baseline` except what they explicitly change. At launch, these sets are resolved and copied in full into `runs/<run name>/physics.yaml`, meaning editing the repository-level file later never alters a launched run — geometry settings are immutable per study. The inheritance tree below shows how the shipped sets relate; validation resolves each set against `baseline` (bulk) or `grafted` (grafted) to check for missing settings.

```mermaid
flowchart TD
    BASE["baseline<br/>geometry: bulk<br/>free chain, 500 nm periodic cube"]
    G["grafted<br/>geometry: grafted<br/>N-terminus anchor, neutral repulsive wall<br/>grafting_density: 0 → single chain"]
    GC["grafted_charged<br/>wall_charge_density: -0.1 e/nm²"]
    GR["grafted_reversed<br/>graft_terminus: C"]
    B["brush<br/>grafting_density: 0.05 /nm²<br/>100 chains = 10 × 10 lattice<br/>production_multiplier: 3"]
    BC["brush_charged<br/>wall_charge_density: -0.1 e/nm²"]
    BASE -->|"extends"| G
    G -->|"extends"| GC
    G -->|"extends"| GR
    G -->|"extends"| B
    B -->|"extends"| BC
```

The named sets map directly onto the experimental situations the tool models. Note that `grafting_density: 0` (the default inherited from `grafted`) means a single grafted chain in a box `box_size` wide — the brush behavior only activates for positive densities:

| Physics set | Geometry | Anchored end | Surface charge | Chains | Production ×N^2.2 | Frames |
|---|---|---|---|---|---|---|
| `baseline` | bulk | — | — | 1 | 6 (provisional) | 3000 |
| `grafted` | grafted, ρ = 0 | N | 0 | 1 | 8 (measured) | 2000 |
| `grafted_charged` | grafted, ρ = 0 | N | −0.1 e/nm² | 1 | 8 | 2000 |
| `grafted_reversed` | grafted, ρ = 0 | C | 0 | 1 | 8 | 2000 |
| `brush` | grafted, ρ = 0.05/nm² | N | 0 | 100 | 3 (provisional) | 500 |
| `brush_charged` | grafted, ρ = 0.05/nm² | N | −0.1 e/nm² | 100 | 3 | 500 |

Sources: [physics.yaml](physics.yaml#L4-L7), [physics.yaml](physics.yaml#L48-L82), [physics.yaml](physics.yaml#L99-L115), [launch_run.py](launch_run.py#L50-L53)

## Bulk: One Chain in a Large Periodic Cube

The bulk branch of `system_geometry` is a one-liner: a cubic periodic box `[box_size] × [box_size] × [box_size]`, with `box_size` defaulting to 500 nm in `baseline`. The physical requirement is only that the chain never interacts with its own periodic image, so the box is deliberately oversized (an IDP of a few hundred residues has Rg of a few nm — three orders of magnitude smaller than the box). There are no walls, no anchors, and no geometry-specific forces; the entire configuration is the standard HPS pair potentials in an empty periodic volume. For initialization the chain starts as a straight line of beads spaced one bond length `r0 = 0.38 nm` apart along x, centered in the box; equilibration dissolves this artificial conformation into a random coil before any production frame is saved.

The bulk run length is explicitly flagged as provisional: `baseline` uses `production_multiplier: 6` with the comment that a free chain should relax *faster* than a grafted one, whose relaxation has been measured. To close this gap, the repository includes a dedicated `length_test_bulk` set — same multiplier 6 but 6000 frames (twice as densely sampled) — which is meant to be run on a varied protein panel and then checked via `noodle analyze`: the `tau_rg_tu` column divided by N^2.2 gives the relaxation coefficient c, and `independent_samples` and `drift` verify the production was long enough. The comment derives the recipe directly: a multiplier of `2 × c × (independent samples wanted)` suffices for a target sample count.

Sources: [simulate.py](src/simulate.py#L95-L96), [physics.yaml](physics.yaml#L29-L46), [physics.yaml](physics.yaml#L117-L131), [REFERENCE.md](REFERENCE.md#L129-L130)

## Grafted: Surface, Ceiling, and the Anchor

For `geometry: grafted`, `system_geometry` computes a box that is periodic in x and y (width × width, from `brush_size`) but bounded in z by two planes. The lower plane (the surface) sits at `z_wall = −box_z/2 + 0.5`, near the bottom; the upper plane (the ceiling) sits at `z_wall + height`, where `height = contour + wall_headroom` — the contour length is `(N − 1) × 0.38 nm`, the fully stretched chain, plus a 2 nm headroom margin. The total box height then adds one interaction cutoff (`max(lj_r_cut, yukawa_r_cut, wall_r_cut)`) plus 1.0 nm of deliberately empty space *above* the ceiling. This padding is the geometric trick that makes the periodic box safe in z: no bead can reach over the ceiling to interact with the surface through the boundary, because a full interaction range of vacuum separates them.

```
z ↑  ───────────────────────────  box top (periodic wrap in z)
         ~  vacuum, ≥ 1 cutoff + 1 nm  ~
     ═══════════════════════════  ceiling  (z_ceiling, repulsive only)
              ↑ headroom 2 nm
              | chain (≤ contour length)
              ●  ← anchor bead (immobile, at contact distance)
     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓  surface  (z_wall, core + optional tail + charge)
      ← periodic →          ← periodic →   (in x, y)
      box width = box_size (single chain) or √(chains/ρ) (brush)
```

The **anchor** is the grafted residue itself — the first bead for `graft_terminus: N`, the last for `C`. Two mechanisms immobilize it: it is placed exactly at its `wall_contact_distance` (the minimum of the wall potential, where the repulsive core exerts zero force), and it is removed from the Langevin integrator via `hoomd.filter.SetDifference`, so it feels forces (and can in principle transmit them to neighbors) but its position never updates. Everything above the anchor is free.

Sources: [simulate.py](src/simulate.py#L82-L113), [simulate.py](src/simulate.py#L198-L201), [REFERENCE.md](REFERENCE.md#L132-L139), [forcefield.py](forcefield.py#L153-L161)

### The Wall Potentials

The surface interaction reuses the Ashbaugh-Hatch construction of the residue-residue force field, with `wall_attraction` playing the role that mean hydropathy plays between beads. HOOMD's generic Mie wall covers both selectable surface models through the `WALL_EXPONENTS` table: `lj93` (the 9-3 potential obtained by integrating 12-6 LJ sites over a solid half-space — the standard smooth, featureless substrate) or `lj126` (the plain 12-6 form, as between two beads). Each residue type gets three components:

| Component | Potential | Depth | Cutoff | Notes |
|---|---|---|---|---|
| Core (surface) | Mie (n, m) | ε(1 − λᵢ) | contact distance | shifted to zero; `r_extrap = 0.1σ` linearly extrapolates the force instead of diverging |
| Tail (surface) | Mie (n, m) | ε·λᵢ | `wall_r_cut` (3.5 nm), or r_cut = 0 if λᵢ ≤ 0 | optional; λᵢ = `wall_attraction` × residue hydropathy (`hydropathy` scale) or plain `wall_attraction` (`uniform`) |
| Ceiling | Mie (n, m) | ε (full) | contact distance | always present, always purely repulsive, out of the chain's reach |

The combined diameter is σ = (σ_residue + `wall_sigma`)/2 with `wall_sigma: 0.5 nm`, and `wall_epsilon: 0.1 kcal/mol` matches the residue-pair LJ depth. Because the repulsive core is cut at the potential minimum (the contact distance), a bead resting exactly there feels no force at all — which is precisely where the anchor sits. The tail is switched off per amino-acid type when its scaled λᵢ is not positive, mirroring the optimization that skips Yukawa pairs with zero charge product. The default `wall_attraction: 0.0` yields a purely repulsive wall; values in (0, 1] turn on an adsorption well that can be hydropathy-weighted per residue or uniform.

Sources: [forcefield.py](forcefield.py#L143-L161), [forcefield.py](forcefield.py#L164-L218), [physics.yaml](physics.yaml#L54-L65), [REFERENCE.md](REFERENCE.md#L141-L150)

### A Charged Surface via Linearized Poisson-Boltzmann

Setting `wall_charge_density` to a nonzero value adds screened electrostatics between the plane and each residue. The physics is linearized Poisson-Boltzmann for a plane carrying σs charges per nm² with salt on one side only: a residue of charge q at height h feels `U(h) = A·exp(−κh)` with `A = 4π·l_B·kT·q·σs/κ`, using the *same* Bjerrum length and Debye screening as the residue pairs — so the surface is screened exactly like the chain. Image-charge corrections from the dielectric jump at the surface are neglected, standard at this coarse-graining level.

> [!TIP]
> HOOMD has no wall potential of this exact form, so `charged_surface` smuggles it into a Morse wall: with α = κ and the reference point r0 = −OFFSET/κ placed 30/kT-scales *below* the surface, the Morse potential's second exponential term becomes exactly A·exp(−κh) after choosing D0 = −(A/2)·exp(OFFSET), while the first term is suppressed by a factor ~5×10⁻¹⁴. Running this as a native HOOMD wall instead of a Python-computed force makes charged-surface runs ~3× faster, and `check_physics.py` verifies the constructed force against the closed-form expression.

The linearization has a hard validity boundary: it is accurate while the dimensionless surface potential |eψ/kT| = 4π·l_B·|σs|/κ stays below ~1, and *overestimates* the electrostatic pull beyond that. At 298 K and 150 mM salt, −0.1 e/nm² gives 0.7 kT/e and −0.2 gives 1.4 — which is why `noodle launch` prints this number for every charged physics set (and warns above 1). The sign flips the selectivity: a negative surface attracts K, R (and H at +0.5) and repels D, E.

| σs at 150 mM, 298 K | Surface potential | Regime |
|---|---|---|
| 0.05 e/nm² | 0.35 kT/e | linearization accurate |
| 0.1 e/nm² | 0.71 kT/e | linearization accurate (shipped default) |
| 0.2 e/nm² | 1.41 kT/e | overestimates attraction — raise salt or lower σs |

Sources: [forcefield.py](forcefield.py#L221-L255), [physics.yaml](physics.yaml#L84-L92), [REFERENCE.md](REFERENCE.md#L151-L158)

## Brush: An Infinite Brush from a Periodic Patch

A brush materializes when `grafting_density` ρ > 0. `brush_size` — the single source of truth for how many chains a task simulates and how wide its box is — computes the lattice: `chains` (a square number, 100 = 10 × 10 by default) anchors at the centers of square cells, giving a box width of √(chains/ρ). At ρ = 0.05/nm² this is 44.7 nm with anchors ~4.5 nm apart; the box repeats periodically in x and y, so the simulated patch is a window into an infinite brush.

| Grafting density ρ (chains/nm²) | Box width for 100 chains | Regime |
|---|---|---|
| 0.01 | 100 nm | mushroom-to-brush crossover region |
| 0.05 | 44.7 nm | shipped default (`brush` set) |
| 0.3 | 18.3 nm | strongly stretched; only ~10 relaxation times per chain at multiplier 3 |
| 1.0 | 10 nm | validation maximum |

One subtlety guards against double counting: if the box were narrower than twice the largest interaction range (plus a 0.5 nm margin, i.e. 2 × (cutoff + 0.5) nm ≈ 8 nm at shipped cutoffs), a residue could feel the *same* neighbor twice through the periodic boundary. The `while` loop in `brush_size` therefore grows the lattice side to the next square number of chains until the width clears this floor — mathematically never triggered with 100 chains and ρ ≤ 1, but the invariant is enforced rather than assumed. Validation mirrors this: `grafting_density` must lie in [0, 1] (above ~1 chain/nm² the grafting points would be closer than two residues are wide) and `chains` must be a perfect square.

Sources: [runs.py](runs.py#L329-L347), [REFERENCE.md](REFERENCE.md#L162-L170), [launch_run.py](launch_run.py#L95-L118), [physics.yaml](physics.yaml#L76-L82)

> [!TIP]
> Geometry also selects the neighbor-list algorithm in `add_forces`: a single chain in a huge, mostly empty box uses a Tree list, while a brush (chains > 1) switches to a Cell list because its box is densely filled — measured at ~1.3× faster for brushes. Since brushes are the most expensive geometry (cost scales as N^3.2: 100 chains × N residues × N^2.2 steps), this choice compounds meaningfully at scale.

Sources: [simulate.py](src/simulate.py#L192-L195), [REFERENCE.md](REFERENCE.md#L194-L205)

## Initialization: Building Non-Overlapping Starting States

Each geometry has its own starting configuration, and in both cases the start is constructed to need *no* relaxation of overlaps before dynamics can begin. The decision flow runs once per task, inside `system_geometry` before any force is registered:

```mermaid
flowchart TD
    A["system_geometry(sequence, physics)"] --> B{"geometry?"}
    B -->|bulk| C["box = box_size³<br/>no walls, no anchors"]
    B -->|other| D["raise ValueError:<br/>use bulk or grafted"]
    B -->|grafted| E{"graft_terminus ∈ {N, C}?"}
    E -->|no| F["raise ValueError"]
    E -->|yes| G["chains, width = brush_size(physics)"]
    G --> H["height = (N−1)·r0 + wall_headroom<br/>box_z = height + cutoff + 1.0<br/>z_wall = −box_z/2 + 0.5"]
    H --> I["anchors = k·N + (0 or N−1)<br/>spacing = width / side"]
```

**Bulk** starts from a straight line along x — beads at `i·r0 − n·r0/2` for residue i — which equilibration turns into a coil. **Grafted** chains are grown by `grafted_start_positions`: each chain's anchor sits at its contact distance above the surface, and each subsequent bead is placed one bond length away in a random direction with the z-component forced positive (an upward half-space random walk), retried up to 10,000 times until it is at least 0.5 nm from every earlier bead of the chain. In a brush, each chain grows confined inside its own lattice column — kept `spacing/2 − 0.25` nm from the column sides — so beads of *different* chains are also born at least 0.5 nm apart at any density, eliminating inter-chain overlap cleanup entirely. For C-terminal grafting, the whole chain is grown anchor-outward and then reversed (`grown[::-1]`), so the sequence order along the chain is preserved relative to particle indexing: chain k always holds particles k·N … k·N + N−1 in sequence order.

The assembled HOOMD snapshot is then geometry-uniform: per-particle type, mass, charge and diameter arrays are the sequence repeated `chains` times, and bonds connect `k·n + i` to `k·n + i + 1` for every chain k — one chain or one hundred share the same construction code path, differing only in the `chains` count inherited from the geometry dict.

Sources: [simulate.py](src/simulate.py#L116-L153), [simulate.py](src/simulate.py#L156-L185), [simulate.py](src/simulate.py#L82-L93)

## What the Geometry Changes Downstream

Geometry is not just a starting configuration — it propagates through force assembly, integration, bookkeeping and analysis. `add_forces` appends the wall force objects (core surface, ceiling, optional attractive tail, optional charged surface) only when `geometry == "grafted"`, and simultaneously excises the anchor beads from the Langevin thermostat's filter, so the moving-particle set differs between bulk and grafted tasks. The job file records `chains` per task row, so monitoring tools report brush progress (with a printout naming the density and box width) identically to single chains.

| Concern | bulk | grafted (single) | brush |
|---|---|---|---|
| Wall forces registered | none | core + ceiling (+ tail, + charge if set) | same as grafted |
| Particles moved by integrator | all | all except anchor(s) | all except 100 anchors |
| Neighbor list | Tree | Tree | Cell |
| Observables tier | chain only | chain + grafted | chain + grafted + brush |
| Manifest `grafted_only` columns | empty | recorded | recorded |
| `chains` in job file / manifest | 1 | 1 | `chains` (e.g. 100) |

The observable tiers are declared centrally in `runs.py` and consumed by the analysis pipeline: heights (`com_height_nm`, `end_height_nm`, `max_height_nm`, `height_95_nm`), anisotropy relative to the wall (`rg_perp_nm`, `rg_par_nm`, `tilt_cos`), `bond_order` and `adsorbed_fraction` are computed for any grafted system, while brush-only columns (`brush_height_nm`, `concentration_mg_ml`, `interchain_contacts_per_residue`, `lateral_heterogeneity`) exploit the 100-chain ensemble. The manifest carries the geometry conditions (`geometry`, `graft_terminus`, `wall_charge_density`, `wall_attraction`, `grafting_density`) on every row so pooled results are self-describing regardless of which physics set produced them — with the grafted-only fields left empty for bulk rows.

Sources: [simulate.py](src/simulate.py#L188-L206), [runs.py](runs.py#L261-L269), [runs.py](runs.py#L312-L326), [observables.py](src/observables.py#L10-L13)

## Run Length and Cost per Geometry

Run lengths scale with the chain's relaxation time, `steps = multiplier × N^2.2 / dt`, and the multipliers carry very different epistemic status per geometry. The grafted value is the only *measured* one: a dedicated run over 35 proteins (N = 22–239) found the Rg autocorrelation time τ = c·N^2.2 with c = 0.006–0.062 (median 0.021, expanded chains slowest), so a multiplier of 8 guarantees ≥ 64 independent Rg samples per replicate with Rg errors of ~0.3–2.6%. Bulk (6) and brush (3) are provisional — the brush multiplier leans on the fact that every frame already averages 100 chain conformations (500 frames × 100 chains = 50,000 conformations per task), and its comment warns that at ρ = 0.3/nm² only ~10 relaxation times per chain are covered, so the multiplier should be raised there. For Ree and height observables, replicates are the cheaper route to tighter error bars than longer productions.

| Geometry | production_multiplier | Basis | Frames | Practical note |
|---|---|---|---|---|
| `grafted*` | 8 | measured, 35 proteins | 2000 | ~5 frames per Rg relaxation time at median c |
| `baseline` (bulk) | 6 | provisional; relaxes faster than grafted | 3000 | verify with `length_test_bulk` + `independent_samples` |
| `brush*` | 3 | provisional; 100 chains per frame | 500 | raise at ρ ≥ ~0.3/nm² |

Cost separates the geometries more than anything else: a brush task simulates 100 × N residues for N^2.2-scaled steps, i.e. N^3.2 total. On one core at ~1 million residue-steps/s, the shipped brush settings cost roughly 1.9 h for N = 50 but 61 days for N = 400 — a 770× jump over the same protein in bulk.

| N | single chain | 10 × 10 brush | brush trajectory size |
|---|---|---|---|
| 50 | 5 min | 1.9 h | 30 MB |
| 100 | 50 min | 17 h | 60 MB |
| 200 | 8 h | 6.7 days | 120 MB |
| 400 | 3 days | 61 days | 240 MB |

Sources: [runs.py](runs.py#L350-L356), [physics.yaml](physics.yaml#L66-L73), [physics.yaml](physics.yaml#L103-L110), [REFERENCE.md](REFERENCE.md#L172-L205)

## Choosing and Validating a Geometry

Geometry choices are validated up front, at launch, before anything is written to disk. The checker accepts only `geometry: bulk` or `grafted`, resolves the physics set against its reference set (`baseline` for bulk, `grafted` for grafted) to catch missing settings, checks all enumerated choices (`graft_terminus` ∈ {N, C}, `wall_potential` ∈ {lj93, lj126}, `wall_attraction_scale` ∈ {hydropathy, uniform}), and enforces the brush constraints (ρ ∈ [0, 1]; `chains` a perfect square). Misspellings get "did you mean" suggestions, and any problem aborts the launch cleanly. Because physics sets are frozen into the run folder at first launch, a geometry is a permanent property of a study — to change it, create a new run.

| Validation rule | Applies to | Error behavior |
|---|---|---|
| `geometry` must be `bulk` or `grafted` | every set | launch aborted with message |
| Settings compared against `baseline`/`grafted` reference | every set | unknown / missing settings listed |
| `graft_terminus`, `wall_potential`, `wall_attraction_scale` choices | grafted | enumerated options shown |
| `grafting_density` ∈ [0, 1] | grafted | 0–1 chains/nm² enforced |
| `chains` a square number (4, 9, 16, 25, …) | brush | non-squares rejected |

For a deeper dive into adjacent machinery, the natural reading order from here is: the residue-level physics behind the wall construction in [HPS Model and Force Field](6-hps-model-and-force-field), the measured relaxation statistics behind the multipliers in [Run Length Scaling and Statistics](8-run-length-scaling-and-statistics), the full settings surface including every wall parameter in [Physics Sets Configuration Reference](17-physics-sets-configuration-reference), how these validation checks slot into the launch pipeline in [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation), and how the geometry-tiered observables acquire their error bars in [Observables and Block Errors](14-observables-and-block-errors).
