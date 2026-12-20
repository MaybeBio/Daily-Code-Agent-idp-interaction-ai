

This page is the developer's map of noodle-md: every supported extension surface, the contracts you must honor when you touch it, and the safety rails that keep extensions from breaking existing runs. The codebase is deliberately shaped so that the most common extensions — new physics sets, new wall chemistries, new measured quantities — require little or no code, while structural extensions (a new geometry, a new force term, a new command) land in well-marked seams. Before changing anything, understand the three rules that govern the whole design: physics lives in data before it lives in code, every output file has exactly one writer process, and everything a run depends on is frozen at launch time.

Sources: [runs.py](src/runs.py#L1-L30), [physics.yaml](physics.yaml#L1-L10), [launch_run.py](src/launch_run.py#L1-L26)

## Architecture: The Dependency Layers

The codebase is a flat set of scripts with an enforced, implicit layering. `forcefield.py` sits at the bottom: it knows the physics of the model (residue parameters, electrostatics, every force) but reads no files and knows nothing about runs — it is pure function-of-numbers code, which is what makes it safe to import from commands that never simulate. `runs.py` is the shared infrastructure layer: the file protocol, the run registry, and the canonical column lists. Everything else — `simulate.py` (the job runner), `launch_run.py` (planning and validation), `observables.py` (analysis), and the individual commands — composes these two. `check_physics.py` sits on top as a cross-layer verification harness, importing from all of them.

```mermaid
graph TD
    subgraph L1["Layer 1 — pure physics, no I/O, no runs"]
        FF["forcefield.py<br/>AA_PARAMS, electrostatics,<br/>residue_pair_forces, wall_forces"]
    end
    subgraph L2["Layer 2 — shared run infrastructure"]
        RUNS["runs.py<br/>file protocol, registry,<br/>OBSERVABLES / DIAGNOSTICS lists"]
        DESC["descriptors.py<br/>sequence-only statistics"]
    end
    subgraph L3["Layer 3 — simulation and commands"]
        SIM["simulate.py<br/>geometry + job runner"]
        LAUNCH["launch_run.py<br/>validation, physics resolution"]
        OBS["observables.py<br/>analyse_task"]
        CMD["new / status / cancel /<br/>export / clean / analyze"]
    end
    CFG["physics.yaml<br/>(data, not code)"]
    CHECK["check_physics.py<br/>numerical regression suite"]
    FF --> RUNS
    FF --> DESC
    FF --> SIM
    FF --> OBS
    RUNS --> SIM
    RUNS --> LAUNCH
    RUNS --> OBS
    OBS --> SIM
    CFG --> LAUNCH
    CHECK --> FF
    CHECK --> LAUNCH
    CHECK --> SIM
    CHECK --> OBS
    LAUNCH --> CMD
```

One import discipline is load-bearing here: HOOMD is imported only inside the functions that build forces. Loading HOOMD can take up to minutes on a cluster's shared filesystem, and several commands (`noodle analyze`, `export`, `clean`, and launch's planning phase) never simulate at all — they only need the residue table and the formulas. For the same reason, the observable column names live in `runs.py`, *not* in `observables.py`: commands that only read results can list columns without paying for numpy and scipy, which alone can cost half a minute from a shared filesystem.

Sources: [forcefield.py](src/forcefield.py#L1-L27), [runs.py](src/runs.py#L250-L269), [check_physics.py](src/check_physics.py#L17-L27)

> [!TIP]
> When adding a new module, decide first which layer it belongs to and whether it needs HOOMD or numpy. If it can be written without them (like the column lists in `runs.py`), keep it that way — cluster login-node latency makes "cheap to import" a real architectural constraint here, not a micro-optimization.

## Extension Map: Where Changes Land

Every extension type has a designated landing zone. The table below is the index to the rest of this page; note how the two most common extensions — a new physics set and a new observable variant of an existing geometry — touch only data or two well-defined locations.

| You want to… | Primary file(s) | Code required? | Verified by |
|---|---|---|---|
| New named physics set (variant of existing geometry) | `physics.yaml` (or run-local `physics_sets.yaml`) | No | `check_physics_set` at launch |
| New force term / changed residue parameters | `src/forcefield.py` | Yes | `check_physics.py` numerics suite |
| New measured quantity | `src/runs.py` + `src/observables.py` | Two locations | Re-`analyze` + `OBSERVABLES.md` doc |
| New sequence descriptor | `src/descriptors.py` | One function | `manifest.csv` output |
| New simulation geometry | `src/simulate.py` + `src/launch_run.py` | Dispatch + validation wiring | `system_geometry` + launch checks |
| New CLI command | `noodle` wrapper + `src/<command>.py` | One bash case | `noodle help <command>` |

Sources: [physics.yaml](physics.yaml#L1-L10), [forcefield.py](src/forcefield.py#L33-L57), [runs.py](src/runs.py#L261-L269), [descriptors.py](src/descriptors.py#L100-L108), [simulate.py](src/simulate.py#L81-L117), [noodle](noodle#L27-L38)

## Adding a Physics Set: The Data-Driven Path

Physics sets are the primary extension mechanism, and they are pure YAML. A set is a named block of settings in `physics.yaml`; a run selects one or more by name in its `run.yaml`. The `extends:` key implements single-parent inheritance: a set that declares `extends: <other>` starts from every setting of the parent and only lists what it changes. Resolution is a recursive dictionary merge in `resolve_physics()` — the child's keys override the parent's, and the chain bottoms out at a complete set like `baseline`.

Sources: [physics.yaml](physics.yaml#L1-L10), [physics.yaml](physics.yaml#L12-L56), [launch_run.py](src/launch_run.py#L213-L219)

The existing sets demonstrate the intended usage pattern: `grafted` extends `baseline` changing only geometry and wall settings; `grafted_charged` and `grafted_reversed` each change exactly one key of `grafted`; `brush` changes the grafting density and run length. This is the shape you should copy — a new experimental condition (a different temperature, salt concentration, wall charge, or attraction regime) is a three-line set, not a code change.

Sources: [physics.yaml](physics.yaml#L58-L90), [physics.yaml](physics.yaml#L92-L107), [physics.yaml](physics.yaml#L109-L135)

**Run-local sets.** Sets that only one run needs do not have to crowd the global file. A run folder may contain its own `physics_sets.yaml` in the same format; `launch_run.py` merges it over the global sets at planning time. The only constraint is naming: a run-local set may *extend* a global set but may not *redefine* its name — a name clash aborts the launch with an explicit error listing the offending names.

Sources: [launch_run.py](src/launch_run.py#L197-L210)

**Freezing semantics.** When a run launches, the sets it uses are resolved to their full form and copied into `runs/<run name>/physics.yaml`. From that moment, `simulate.py` reads only the frozen copy — editing `physics.yaml` (or the run's `physics_sets.yaml`) later never changes a run that already exists. This is the same philosophy applied to sequences: the sequences a run uses are written into its `tasks.csv` at the first launch, so replacing a shared CSV in `sequences/` cannot silently alter launched runs. Treat it as a hard invariant: launching a run is an immutability boundary.

Sources: [physics.yaml](physics.yaml#L5-L7), [launch_run.py](src/launch_run.py#L5-L15), [launch_run.py](src/launch_run.py#L148-L161)

```mermaid
flowchart TD
    A["run.yaml: physics: my_set"] --> B{"runs/&lt;name&gt;/physics_sets.yaml<br/>defines my_set?"}
    B -- yes --> C["merge run-local sets<br/>(name clash with global → abort)"]
    B -- no --> D["global physics.yaml"]
    C --> E["resolve_physics():<br/>recursively inline every extends chain"]
    D --> E
    E --> F["check_physics_set():<br/>unknown keys? missing keys vs geometry reference?<br/>invalid enum values? brush constraints?"]
    F -- problems --> G["launch aborts, itemised fix list"]
    F -- clean --> H["freeze fully-resolved set into<br/>runs/&lt;name&gt;/physics.yaml"]
    H --> I["simulate.py reads only the frozen copy"]
```

**Validation gates.** Two layers of checking protect a new set. At launch, `check_physics_set()` rejects unknown settings (with a "did you mean" suggestion), missing settings (checked against the *reference set* for the geometry — `baseline` for bulk, `grafted` for grafted, via `REFERENCE_SETS`), and invalid enum values listed in `CHOICES` (`geometry`, `graft_terminus`, `wall_potential`, `wall_attraction_scale`). It also enforces brush constraints: `grafting_density` in [0, 1] and `chains` a perfect square. Deeper physical correctness is the job of `check_physics.py`, described below. If you add a new setting key or a new allowed value, you must update `REFERENCE_SETS`, `CHOICES`, and the reference sets in `physics.yaml` together — they are the schema of the YAML, expressed in code.

Sources: [launch_run.py](src/launch_run.py#L57-L70), [launch_run.py](src/launch_run.py#L99-L119)

## Modifying the Force Field

All physics lives in `forcefield.py`, and its structure is intentionally boring: constants at the top, closed-form functions in the middle, HOOMD force objects at the bottom. The residue table `AA_PARAMS` holds the 20 standard amino acids with mass, charge, sigma (bead diameter in nm), and hydropathy λ (0–1); the type list `AMINO_ACIDS` is derived from it and defines particle-type order in every simulation. Electrostatics is centralized in `debye_huckel()`, which returns the Bjerrum length and inverse Debye length used by *every* charged interaction — residue pairs and the charged wall alike. Units are fixed throughout: nm, kcal/mol, g/mol, elementary charge, with the model time unit of 0.489 ps following from these.

Sources: [forcefield.py](src/forcefield.py#L29-L89)

Changing the model means touching one of three functions. `residue_pair_forces()` builds the non-bonded HPS potential — an Ashbaugh-Hatch LJ split into a purely repulsive core (`epsilon·(1−λ)`, cut at the minimum) and an attractive tail (`epsilon·λ`, out to `lj_r_cut`) — plus Debye-Hückel electrostatics and harmonic bonds. `wall_forces()` builds the residue-surface interaction with the same core/tail split, where `wall_attraction` plays the role of λ and scales either with residue hydropathy or uniformly. Note that both functions take a plain `physics` dict — the resolved settings from the frozen YAML — so a force-field change automatically applies to every physics set without touching `physics.yaml`.

Sources: [forcefield.py](src/forcefield.py#L91-L140), [forcefield.py](src/forcefield.py#L151-L200)

> [!TIP]
> When adding a pair force, follow the built-in cutoff trick: set `r_cut = 0` for particle pairs where the force is provably zero (the code does this for Yukawa pairs that are not charged on both sides). HOOMD evaluates each force for every pair within its cutoff even when the result is zero, so this makes the pair phase of runs ~1.5× faster — the single biggest performance lever in the codebase.

**The regression harness is mandatory.** `check_physics.py` is a numerical test suite that validates the HOOMD force objects against independently written closed-form formulas: pair energies are compared to the HPS formula written out by hand across 8 residue pairs at 6 distances (agreement to 1e-9 kcal/mol), wall energies and forces are probed for monotonicity and zero-beyond-contact behavior, brush geometry arithmetic and the electrostatics constants (Bjerrum length ≈ 0.71 nm, Debye length ≈ 0.79 nm at 150 mM) are checked against literature values. It runs during `setup.sh` (whose success message is literally "All physics checks passed") and on demand via `noodle check`. **Any change to `forcefield.py` must extend this suite** — add a `check()` call comparing your new term against its formula. The suite's `pair_energy()` / `wall_energy_and_force()` helpers show the pattern: build a minimal snapshot, attach the forces, and compare against the analytic expectation.

Sources: [check_physics.py](src/check_physics.py#L1-L8), [check_physics.py](src/check_physics.py#L37-L98), [README.md](README.md#L33-L41)

## Adding a New Observable

Adding a measured quantity touches exactly two files, in this order — and the order matters, because the column lists in `runs.py` are the schema for every CSV downstream.

**Step 1 — register the column in `runs.py`.** The module defines four ordered lists: `CHAIN_OBSERVABLES` (every chain), `GRAFTED_OBSERVABLES` (grafted geometry), `BRUSH_OBSERVABLES` (brushes), concatenated into `OBSERVABLES`, plus `DIAGNOSTICS`. These lists define the column order of job files and the manifest, and are kept in `runs.py` (not `observables.py`) so read-only commands need not import numpy. Place your column in the list matching its applicability; every observable additionally gets an auto-generated `<name>_err` column.

**Step 2 — compute it in `analyse_task()`.** The function in `observables.py` is a streaming accumulator: it reads the trajectory in `CHUNK_FRAMES`-frame chunks through `read_chunks()` (which also un-wraps the periodic coordinates), calls `add(name, values)` per frame to accumulate `[frames, chains]` arrays, and only at the end concatenates and averages. Follow the established conventions:

| Convention | Meaning | Example |
|---|---|---|
| `add("name", …)` | a per-frame, per-chain series that becomes an averaged output column | `add("rg_sq_nm2", rg_sq)` |
| `add("_name", …)` | underscore prefix = internal series, feeds derived observables, never output | `_rg_perp_sq` → `rg_perp_nm` |
| `average(name, values)` | emits `name` and `name_err` (block-averaged standard error, `BLOCKS = 10`) | the assembly block |
| Geometry gating | skip whole sections with early `continue`: free-chain / `if not grafted` / `if not brush` | heights computed only when grafted |
| Error bars | via `block_error()` on per-chain means; non-Gaussian derived quantities (e.g. `rh_nm`, RMS quantities) propagate the error analytically | `rh_nm_err` = error of 1/⟨inverse⟩ |

Sources: [runs.py](src/runs.py#L250-L269), [observables.py](src/observables.py#L1-L24), [observables.py](src/observables.py#L26-L44), [observables.py](src/observables.py#L113-L148), [observables.py](src/observables.py#L260-L307)

**Step 3 — diagnostics and assembly.** The final block computes diagnostics (`tau_rg_tu`, `tau_ree_tu` via integrated autocorrelation; `independent_samples`; a `drift` flag that compares series halves at 3 standard errors) and then builds the return dict **in the exact order of the registered lists**, inserting `None` where a column does not apply — heights of a free chain, for instance. This is why the lists and the computation must stay in lockstep: the schema and the producer are two views of one contract. Document the exact definition, units, and error bar of your new column in `OBSERVABLES.md`, as the module header requires of every column. Note also what deliberately does *not* go here: curves (density profiles, distance distributions) are excluded because with thousands of tasks they would dwarf everything else; they are computed post-hoc from trajectories.

Sources: [observables.py](src/observables.py#L298-L307), [observables.py](src/observables.py#L67-L81), [observables.py](src/observables.py#L260-L267)

## Adding a Sequence Descriptor

Descriptors are pre-simulation statistics attached to every protein in the manifest. The contract is a single function: `descriptors(sequence)` takes a one-letter sequence string and returns a flat `{column: value}` dict. Because it reads its charges and hydropathies from `AA_PARAMS` in `forcefield.py`, descriptors can never drift from the model actually being simulated — histidine's +0.5 charge, for example, is shared. The existing implementations (`scd`, `shd`, `kappa`) are self-contained vectorized functions with the Das & Pappu blob convention held in one constant, `KAPPA_BLOBS`; `kappa` is carefully normalized against the most segregated arrangement of the same charges, following localCIDER. To add a descriptor: implement it as a module function, add the key to the returned dict, and document it in the module docstring — which is the format documentation, and deliberately matches the column names of the group's `idp-rg` project so tables can be joined directly.

Sources: [descriptors.py](src/descriptors.py#L1-L26), [descriptors.py](src/descriptors.py#L100-L108), [descriptors.py](src/descriptors.py#L66-L97)

## Adding a Simulation Geometry

Geometry is the deepest extension, because three layers must agree. The single dispatch point is `system_geometry(sequence, physics)` in `simulate.py`: it switches on `physics["geometry"]`, and an unrecognized value raises immediately. It returns a geometry dict — the box dimensions, and for grafted systems the wall and ceiling heights, chain count, lattice spacing, and the particle indices of the anchors — which flows into both the initial configuration builder (`grafted_start_positions`) and, unchanged, into `analyse_task()` as the `geometry` argument. That reuse is deliberate: analysis never re-derives geometry, so an analysis change cannot desynchronize from simulation.

Sources: [simulate.py](src/simulate.py#L81-L117), [observables.py](src/observables.py#L115-L131)

Wiring a new geometry name through requires touching, at minimum:

| Location | Change |
|---|---|
| `src/simulate.py` `system_geometry()` | new branch returning the geometry dict; extend `grafted_start_positions` or add an analogous starter |
| `src/launch_run.py` `CHOICES["geometry"]` | add the name, so launch validates it |
| `src/launch_run.py` `REFERENCE_SETS` | map the new geometry to the complete physics set that lists its required settings |
| `physics.yaml` | add a reference set (or extend `grafted`) exercising the geometry |
| `src/observables.py` `analyse_task()` | gate any geometry-specific observables the same way `grafted`/`brush` are gated |
| `src/check_physics.py` | add geometric invariants to the suite (box sizing, anchor placement) |

Sources: [launch_run.py](src/launch_run.py#L57-L70), [launch_run.py](src/launch_run.py#L99-L119), [simulate.py](src/simulate.py#L88-L141)

Two invariants to respect from the existing code: the grafted geometry places a purely repulsive ceiling above the fully stretched contour length plus `wall_headroom`, with one interaction cutoff of empty space beyond it, so no bead can interact with its own periodic image — replicate that reasoning for any new box geometry. And `brush_size()` in `runs.py` is the shared authority for chain count and box width: it auto-grows the lattice to the next square number of chains when the box would be narrower than twice the interaction range, and both launch planning and analysis call it rather than recomputing.

Sources: [simulate.py](src/simulate.py#L82-L93), [runs.py](src/runs.py#L329-L347)

## Adding a Command to the CLI

The `noodle` wrapper is a thin bash dispatcher: it exports the caller's directory as `NOODLE_CWD`, moves to the repository root, and maps a command name to its program via a single `case` statement in `program_of()`. Adding a command is therefore two edits: a `case` entry mapping the name to `src/<your_script>.py`, and a line in the help text. Help is generated from your script's module docstring — the wrapper extracts it with `ast.get_docstring` — so the docstring *is* the documentation, and every command's module docstring opens with its usage line for exactly this reason. Follow the house pattern of the existing commands: read settings with the helpers in `runs.py`, and respect the file-ownership protocol below.

Sources: [noodle](noodle#L8-L21), [noodle](noodle#L27-L38), [noodle](noodle#L55-L75)

## Development Conventions: The Non-Negotiables

**Single-writer file protocol.** The run folder is a small distributed system: `noodle` commands run on the login node while jobs run on compute nodes, concurrently. Safety comes from a strict ownership rule — every file has exactly one program that writes it at any given time:

| File | Sole writer |
|---|---|
| `run.yaml` | you |
| `tasks.csv`, `physics.yaml` (run folder) | `launch_run.py`, once, at the first launch |
| `manifest.csv` | `launch_run.py` creates; `analyze_run.py` adds averages |
| `jobs/submitted.csv` | `launch_run.py` |
| `jobs/job_NNNN.csv` | `launch_run.py` writes it; from then on only the job itself (`simulate.py`) updates it |
| `log.csv` | `status.py` |
| `analysis/` | `analyze_run.py` |
| `runs/runs.csv` | noodle commands only — never jobs |

A task's current state is its row in the *newest* job file listing it; older rows are history. If your new code writes to a run folder, it must claim a file no one else writes, or append to the protocol above.

Sources: [runs.py](src/runs.py#L1-L30), [runs.py](src/runs.py#L296-L303)

**Freeze-at-launch.** Beyond physics sets and sequences (covered above), note the same pattern in run-length computation: `run_lengths()` derives equilibration/production steps from the Rouse scaling law (`multiplier × N^2.2 / dt`) unless fixed `*_steps` override, and the speed model used for launch-time estimates is a single measured constant, `RESIDUE_STEPS_PER_SECOND`, later replaced by the run's own measured speeds. Estimates are advisory; frozen data is authoritative.

Sources: [runs.py](src/runs.py#L40-L50), [runs.py](src/runs.py#L350-L367), [runs.py](src/runs.py#L370-L402)

**Verification loop.** The development cycle for any physics-affecting change is: edit → extend `check_physics.py` with an analytic comparison → run `noodle check` (or a fresh `setup.sh`, which gates on "All physics checks passed") → validate a new set with a smoke-test run against one of the deliberately non-physical `test_bulk`/`test_grafted` sets (seconds per task) → `noodle analyze` and confirm `independent_samples` and `drift` before trusting production lengths. The smoke-test sets exist precisely so extension work never has to wait on a real simulation.

Sources: [check_physics.py](src/check_physics.py#L1-L8), [check_physics.py](src/check_physics.py#L17-L35), [physics.yaml](physics.yaml#L152-L161), [physics.yaml](physics.yaml#L138-L149)

## Where to Go Next

For the physical meaning of everything you have just learned to extend, read [HPS Model and Force Field](6-hps-model-and-force-field) and [Simulation Geometries: Bulk, Grafted, Brush](7-simulation-geometries-bulk-grafted-brush). The complete inventory of existing physics sets and every setting key is in [Physics Sets Configuration Reference](17-physics-sets-configuration-reference); the exact definition of every observable column is in [Observables and Block Errors](14-observables-and-block-errors); and the surrounding orchestration machinery you will interact with when testing extensions is detailed in [Launch Workflow and Run Validation](9-launch-workflow-and-run-validation), [Checkpointing and Resume](12-checkpointing-and-resume), and [Run Folder File Protocol](16-run-folder-file-protocol).