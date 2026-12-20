

This page is the complete reference for **physics sets** — the named, reusable simulation definitions that live in `physics.yaml` at the repository root. It documents every setting a set may contain, the `extends` inheritance mechanism, the derived quantities the launcher computes from each set, the validation rules applied at launch, the built-in catalog of sets, and the freeze semantics that decide what a launched run can and cannot change. For the physics behind the settings (the HPS model itself), see [HPS Model and Force Field](6-hps-model-and-force-field); for how sets are chosen in `run.yaml`, see [Command Reference](4-command-reference).

## How Physics Sets Work: Definition to Simulation

A physics set is a YAML mapping of settings under a name. A run picks one or more sets **by name** in its `run.yaml` (`physics: baseline` or a list such as `[baseline, grafted, brush]`), and the launcher resolves, validates and then *freezes* the fully-written-out sets into the run folder before any simulation starts. Editing `physics.yaml` after a run has been launched never changes that run — its tasks consume the frozen copy. This snapshot model makes every result reproducible against exactly the conditions recorded in the run folder.

```mermaid
flowchart TD
    A["physics.yaml<br/>named sets + extends chains"] --> B["run.yaml<br/>physics: one name or a list"]
    B --> C{"noodle launch<br/>(first launch only)"}
    C --> D["resolve_physics<br/>flattens extends"]
    D --> E["check_physics_set<br/>keys, enums, ranges"]
    E --> F["run_lengths<br/>steps from N and multipliers"]
    F --> G["write_tasks<br/>freeze runs/&lt;name&gt;/physics.yaml + tasks.csv"]
    G --> H["manifest.csv<br/>conditions per protein x set"]
    G --> I["simulate.py reads the frozen copy"]
    I --> J["forcefield.py builds HOOMD forces"]
```

Sources: [physics.yaml](/physics.yaml#L1-L12), [launch_run.py](/src/launch_run.py#L225-L258), [simulate.py](/src/simulate.py#L14-L27)

## The `extends` Inheritance System

A set that begins with `extends: <other set>` starts from every setting of that other set and only lists what it changes. Resolution is recursive and shallow-merging: `resolve_physics` loads the named set, pops its `extends` key, resolves the parent, and merges the child on top (`{**parent, **child}`), so a child overrides only the keys it names and inherits everything else. Asking for a set that does not exist stops the launch with a listing of the available set names.

```mermaid
graph TD
    baseline["baseline<br/>(bulk reference set)"] --> grafted["grafted"]
    baseline --> length_test_bulk["length_test_bulk"]
    baseline --> test_bulk["test_bulk"]
    grafted --> grafted_charged["grafted_charged"]
    grafted --> grafted_reversed["grafted_reversed"]
    grafted --> brush["brush"]
    grafted --> test_grafted["test_grafted"]
    grafted_charged --> test_grafted_charged["test_grafted_charged"]
    brush --> brush_charged["brush_charged"]
    brush --> test_brush["test_brush"]
```

Runs may also define **run-local sets** in `runs/<run name>/physics_sets.yaml`, using the same format and the same `extends` mechanism — including extending the shared sets. Local sets may not redefine names that already exist in `physics.yaml`; a clash stops the launch with an explicit error, so a set only one run needs never crowds the shared file.

Sources: [launch_run.py](/src/launch_run.py#L216-L223), [launch_run.py](/src/launch_run.py#L196-L214), [physics.yaml](/physics.yaml#L1-L7)

## Complete Settings Reference

The two tables below cover every recognized setting. Which settings a set *must* list depends on its `geometry`: bulk sets are validated against `baseline` as the reference set, grafted sets against `grafted` (the constants `REFERENCE_SETS` define this pairing). Unknown keys are always flagged, using the grafted set as the universe of known names — with a "did you mean …" suggestion for close misspellings.

### Common settings (bulk and grafted)

| Setting | Type / allowed values | Baseline value | Effect |
|---|---|---|---|
| `geometry` | `bulk` \| `grafted` | `bulk` | Free chain in a periodic cube vs. chain(s) above a surface |
| `temperature_K` | number (K) | `298` | Sets kT, water dielectric, Bjerrum length and Debye screening |
| `ionic_concentration_M` | number (mol/L) | `0.150` | Salt concentration; fixes the Debye length (~0.79 nm at 150 mM) |
| `epsilon_lj` | number (kcal/mol) | `0.1` | LJ well depth of the Ashbaugh–Hatch residue attraction |
| `lj_r_cut` | number (nm) | `2.0` | Range of the attractive LJ tail; tail beyond 2 nm is < 0.005 kT per residue |
| `yukawa_r_cut` | number (nm) | `3.5` | Cutoff of the screened-Coulomb term (~4.4 Debye lengths at 150 mM) |
| `harmonic_k` | number (kcal/mol/nm²) | `1920` | Backbone bond stiffness |
| `harmonic_r0` | number (nm) | `0.38` | Backbone bond length; also the contour-length unit for ceilings |
| `box_size` | number (nm) | `500` | Cubic box for bulk; box width for a single grafted chain (a brush's width follows from its density) |
| `dt` | number (time units) | `0.02` | Time step; HOOMD's time unit is 0.489 ps, so 0.02 ≈ 9.8 fs |
| `rouse_multiplier` | number | `2` | Equilibration length: steps = multiplier × N^2.2 / dt |
| `production_multiplier` | number | `6` (baseline), `8` (grafted), `3` (brush) | Production length, same scaling |
| `equilibration_steps` | empty or integer | — | Explicit step count overrides the multiplier |
| `production_steps` | empty or integer | — | Explicit step count overrides the multiplier |
| `frames` | integer | `3000` (baseline), `2000` (grafted), `500` (brush) | Frames saved, evenly spaced over production |

Sources: [physics.yaml](/physics.yaml#L14-L47), [launch_run.py](/src/launch_run.py#L51-L65)

### Surface settings (grafted geometry only)

| Setting | Type / allowed values | `grafted` value | Effect |
|---|---|---|---|
| `graft_terminus` | `N` \| `C` | `N` | Which chain end is anchored to the surface |
| `wall_potential` | `lj93` \| `lj126` | `lj93` | 9-3 continuum surface vs. plain 12-6 LJ form |
| `wall_sigma` | number (nm) | `0.5` | Combined with each residue's sigma for the wall pair distance |
| `wall_epsilon` | number (kcal/mol) | `0.1` | Wall interaction strength, same scale as residue pairs |
| `wall_attraction` | number, 0 to 1 | `0.0` | 0 = purely repulsive; > 0 opens an attractive well of depth ε·λᵢ |
| `wall_attraction_scale` | `hydropathy` \| `uniform` | `hydropathy` | λᵢ = attraction × residue hydropathy, or the same well for every residue |
| `wall_r_cut` | number (nm) | `3.5` | Range of the attractive part of the wall potential |
| `wall_charge_density` | number (e/nm²) | `0.0` | Surface charge; screened Debye-Hückel with the same l_B and κ as the chain; 0 = neutral |
| `wall_headroom` | number (nm) | `2.0` | Ceiling sits at contour length + this above the surface |
| `grafting_density` | number, 0 to 1 (chains/nm²) | `0` | 0 = single chain; > 0 makes the set a brush |
| `chains` | square integer (4, 9, 16, …) | `100` | Number of brush chains on a square lattice (100 = a 10 × 10 patch) |

Sources: [physics.yaml](/physics.yaml#L49-L84), [launch_run.py](/src/launch_run.py#L98-L118)

> [!TIP]
> The wall's attractive tail is HOOMD-shifted to zero at `wall_r_cut`, which makes the implemented well ~1% shallower than ε·λᵢ while leaving forces untouched — `check_physics.py` asserts the depth against this expectation, so a mismatch there means the wall implementation, not the YAML, drifted.

Sources: [forcefield.py](/src/forcefield.py#L163-L216), [check_physics.py](/src/check_physics.py#L149-L176)

## Built-in Physics Set Catalog

`physics.yaml` ships with eleven sets in three families: physically meaningful production sets, one run-length calibration set, and four smoke tests that are explicitly **not** physically meaningful. The production chain is deliberately arranged so each family member differs from its parent by the minimum: `grafted_charged` only flips on a charged surface, `brush` only adds a lattice of chains, and the `test_*` sets only pin short fixed step counts.

| Set | Extends | Geometry | Purpose |
|---|---|---|---|
| `baseline` | — | bulk | Single free chain, HPS model, 298 K, 150 mM salt |
| `grafted` | baseline | grafted | N-terminally grafted to a neutral, purely repulsive surface |
| `grafted_charged` | grafted | grafted | Same, on a surface at −0.1 e/nm² |
| `grafted_reversed` | grafted | grafted | Same, grafted by the C-terminus |
| `brush` | grafted | grafted brush | 10 × 10 chains at 0.05 chains/nm², neutral surface |
| `brush_charged` | brush | grafted brush | Same brush on a −0.1 e/nm² surface |
| `length_test_bulk` | baseline | bulk | Run-length calibration: baseline production at 6000 frames |
| `test_bulk` | baseline | bulk | Smoke test, a few seconds per task |
| `test_grafted` | grafted | grafted | Smoke test |
| `test_grafted_charged` | grafted_charged | grafted | Smoke test |
| `test_brush` | brush | grafted brush | Smoke test (fewer steps: 100 chains per task) |

Sources: [physics.yaml](/physics.yaml#L14-L161), [physics.yaml](/physics.yaml#L126-L137)

## Derived Quantities: What the Launcher Computes

Physics sets deliberately contain no step counts by default. Instead, the launcher derives them from chain length with the scaling **steps = multiplier × N^2.2 / dt**, which tracks the chain's Rouse relaxation time for a chain with excluded volume; an explicit `equilibration_steps` / `production_steps` value overrides the multiplier. The interval between saved frames is `production_steps // frames`, and a set whose `frames` exceeds its production raises an error at launch. Because lengths scale with N, `noodle analyze` reports how many independent samples each run actually obtained (`independent_samples`) so the multipliers can be checked against reality.

Electrostatics are likewise derived, never hard-coded. From `temperature_K` and `ionic_concentration_M`, `debye_huckel` computes the water dielectric (empirical fit, ~78.5 at 298 K), the Bjerrum length (~0.71 nm at room temperature) and κ = 1/Debye length (~0.79 nm at 150 mM); **every** charged interaction in the model — residue pairs and charged walls alike — uses these same two numbers, which is what makes a surface "screened exactly like the chain". For charged sets, the launch plan also prints the reduced surface potential e·ψ/kT = 4π·l_B·σ/κ (−0.1 e/nm² → 0.7 kT/e; −0.2 → 1.4), because linearised Debye-Hückel is only accurate while this stays below ~1.

Sources: [runs.py](/src/runs.py#L350-L367), [forcefield.py](/src/forcefield.py#L53-L96), [launch_run.py](/src/launch_run.py#L304-L316), [physics.yaml](/physics.yaml#L86-L97)

Two geometric quantities are also computed rather than configured. For brushes, the box width is √(chains / grafting_density); if that would be narrower than twice the interaction range (plus a 0.5 nm margin, so a residue would not feel two copies of one neighbour through the periodic boundary), the lattice grows to the next square number of chains until it is wide enough — this is why `chains` must be a square number. For grafted sets, the ceiling sits at contour length ((N−1)·`harmonic_r0`) + `wall_headroom`, with one extra interaction cutoff of empty space above it so beads near the ceiling never interact with beads near the surface through the periodic boundary in z.

Sources: [runs.py](/src/runs.py#L330-L348), [simulate.py](/src/simulate.py#L84-L120)

> [!TIP]
> The N^2.2 exponent means run cost is acutely sensitive to chain length, and for brushes the cost grows roughly as N^3.2 — which is exactly why `run.yaml` exposes `max_residues` as a budget guard for brush-heavy runs. When in doubt, tune sample count with `replicates`, not with `production_multiplier`.

Sources: [physics.yaml](/physics.yaml#L60-L75), [run_template.yaml](/src/run_template.yaml#L28-L43)

## Validation Rules Applied at Launch

Before anything is written, `check_physics_set` screens every set the run uses. The rules are mechanical and exhaustively checkable:

| Rule | Condition that fails the launch |
|---|---|
| Known geometry | `geometry` must be `bulk` or `grafted` |
| No unknown settings | Any key not present in the grafted reference set (with "did you mean" hints) |
| No missing settings | Any key of the geometry-appropriate reference set (`baseline` for bulk, `grafted` for grafted) absent |
| Enumerated choices | `geometry`, `graft_terminus`, `wall_potential`, `wall_attraction_scale` outside their allowed values |
| Grafting density | Not a number in [0, 1] (0 = single chain) |
| Brush lattice | `chains` not a square integer ≥ 1 |

After per-set validation, the launcher also evaluates the derived run lengths for the shortest sequence in the run, so a set with `frames` greater than its production steps fails before the plan is shown. Errors are collected and reported together, and nothing is launched until all of them are fixed.

Sources: [launch_run.py](/src/launch_run.py#L98-L118), [launch_run.py](/src/launch_run.py#L225-L258), [runs.py](/src/runs.py#L350-L367)

## The Physics Self-Test: `check_physics.py`

Settings can be typed correctly and still be simulated wrongly, so the repository ships a ~1-minute verification suite (run by `setup.sh`) that rebuilds tiny systems and compares every implemented force against its closed-form expression. The checks that guard the settings in this page are:

| What is verified | How |
|---|---|
| Residue pair energies | 8 residue pairs × 6 distances match the written-out HPS formula (Ashbaugh-Hatch + Yukawa) to < 10⁻⁹ kcal/mol |
| Cutoff semantics | A neutral pair interacts with exactly zero energy beyond `lj_r_cut`; a charged pair still interacts there |
| Brush geometry | `chains`/width² equals `grafting_density`; the densest allowed brush (1/nm²) keeps its chain count with a box ≥ 2 × (`yukawa_r_cut` + 0.5); undersized lattices grow to square numbers |
| Electrostatic constants | Bjerrum length 0.69–0.73 nm at 298 K; Debye length 0.76–0.81 nm at 150 mM |
| Neutral walls | Zero energy and force beyond the contact distance; energy monotonic toward the surface, force always repulsive, smoothly zero at contact; a bead past the surface is pushed back |
| Attractive walls | Well depth at contact equals −ε·λᵢ for both `hydropathy` and `uniform` scaling; no force at the well bottom; arginine (hydropathy 0) feels no hydropathy-scaled attraction |
| Charged walls | Energy matches 4π·l_B·kT·q·σ_s/κ · exp(−κh) analytically; force equals −dU/dh; lysine attracted, glutamate repelled |
| End-to-end smoke | Every geometry (`test_*` sets, plus forced attraction/charge/C-terminus/dense-brush variants) completes, keeps anchors fixed, stays inside the box, and analyses into the expected manifest columns |

The charged-wall check is especially notable: HOOMD has no Debye-Hückel wall potential, so the implementation encodes it inside a Morse wall with a far-offset trick; the self-test is what certifies that this equals the analytic formula.

Sources: [check_physics.py](/src/check_physics.py#L91-L128), [check_physics.py](/src/check_physics.py#L130-L196), [check_physics.py](/src/check_physics.py#L198-L250), [forcefield.py](/src/forcefield.py#L218-L256)

## Freeze Semantics and the Run Folder

At the first successful launch, three files are written and never rewritten: `tasks.csv` (one row per protein × physics set × replicate, each with its own random seed), `physics.yaml` (the resolved sets this run uses, with a header stating they were copied at launch time), and the start of `manifest.csv`. Tasks refer to sets by name only; the binding between a name and its numbers is frozen in the run folder's copy.

The manifest records the *conditions*, not the whole set: for every protein × set combination it copies `geometry`, `temperature_K`, `ionic_concentration_M`, `graft_terminus`, `wall_charge_density`, `wall_attraction` and `grafting_density`, plus a computed `chains` column (1, or the brush's chain count). Grafted-only columns stay empty for bulk rows, so any comparison table built later states the conditions per row regardless of what the sets were called. For a one-line human-readable summary of what a set simulates, the launch plan prints a sentence such as "brush: 100 chains at 0.05/nm² …, grafted by the N-terminus to a repulsive, neutral lj93 surface; 298 K, 150 mM salt".

> [!TIP]
> Because sets are frozen at first launch, the safe way to change a running campaign's physics is to create a new run — or, for a set only one run needs, define it in that run's `physics_sets.yaml` before launching. Editing the shared `physics.yaml` only affects runs launched afterwards.

Sources: [launch_run.py](/src/launch_run.py#L260-L290), [runs.py](/src/runs.py#L313-L328), [launch_run.py](/src/launch_run.py#L293-L314), [physics.yaml](/physics.yaml#L3-L6)

## Adding a Custom Set: The Minimal Recipe

To simulate, say, an attractive surface, define a child of `grafted` and change only what differs — everything else (thermodynamic state, force field, run length) is inherited:

```yaml
grafted_attractive:
  extends: grafted
  description: "N-terminally grafted, hydrophobic attractive surface (well 0.5 x lambda)"
  wall_attraction: 0.5
  wall_attraction_scale: hydropathy
```

Then reference it in `run.yaml` (`physics: [baseline, grafted_attractive]`). Put shared, reusable sets directly in `physics.yaml`; put one-off experimental sets in `runs/<run name>/physics_sets.yaml` — they may extend shared sets but must use fresh names. On the first `noodle launch`, the plan will show the resolved conditions and the derived step counts before anything is frozen, and any typo, missing key, or out-of-range value is reported with nothing launched.

Sources: [physics.yaml](/physics.yaml#L49-L63), [run_template.yaml](/src/run_template.yaml#L33-L43), [launch_run.py](/src/launch_run.py#L196-L214)

## Where to Go Next

The settings above are the control surface of two deeper topics: the mathematical model behind `epsilon_lj`, hydropathy scaling and Debye-Hückel electrostatics is developed in [HPS Model and Force Field](6-hps-model-and-force-field), and the geometry semantics of `bulk`, `grafted` and brush sets (including ceilings, anchors and periodic boundaries) in [Simulation Geometries: Bulk, Grafted, Brush](7-simulation-geometries-bulk-grafted-brush). The evidence behind the `production_multiplier` choices is covered in [Run Length Scaling and Statistics](8-run-length-scaling-and-statistics); what `noodle launch` does with a validated set in [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation); and how to add whole new force terms in [Extending and Developing the Code](18-extending-and-developing-the-code).
