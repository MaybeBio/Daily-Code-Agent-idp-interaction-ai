

The simulation engine is the temperature-agnostic core of TOPO: a thin, carefully factored layer that turns a parsed `md.ini` control file into a running OpenMM `Simulation` and back into a complete set of artifacts (trajectory, checkpoint, final structure, run metadata). This page dissects that layer — the build/setup/finalize lifecycle in [topo/engine.py](topo/engine.py#L1-L18), the stage-based temperature protocol machinery in `topo.mdrun.protocol`, the model-construction pipeline that assembles the force field, and the supporting subsystems for multi-copy replication, reporting, and run provenance. Force-field mathematics, configuration keys, and user-facing restart workflows are documented on their own pages; here we focus on *how the machine is wired*.

Sources: [engine.py](topo/engine.py#L1-L18), [mdrun.py](topo/mdrun/mdrun.py#L1-L22)

## Architectural Separation: Engine vs. Runner

TOPO's engine follows a deliberate split: **everything that does not depend on the temperature protocol lives in `topo.engine`, while the temperature *schedule* lives with each runner.** The module docstring states this explicitly — `build_system`, `setup_simulation`, and `finalize_simulation` are shared by every run mode, whereas constant-temperature equilibrium vs. annealing/quenching logic belongs to the runner (`topo.mdrun.protocol`). Because equilibrium is mathematically just a degenerate one-stage schedule, both protocols reuse the identical engine helpers. The docstring also records the design's forward compatibility: a future nascent-chain (translation) runner can reuse the same build/setup/finalize helpers and supply its own driver loop — which is exactly what the CSP synthesis runner does.

Sources: [engine.py](topo/engine.py#L1-L18), [mdrun.py](topo/mdrun/mdrun.py#L1-L22)

The module-level interaction map below shows how a canonical `topo-mdrun` invocation flows through the engine and its collaborators:

```mermaid
flowchart TD
    CLI["topo-mdrun CLI<br/>(python -m topo.mdrun -f md.ini)"] --> CFG["topo.utils.config<br/>read_simulation_config()"]
    CLI --> ENG["topo.engine"]
    CFG -->|"SimulationConfig"| ENG
    ENG --> B["build_system(cfg)"]
    B --> MODELS["topo.core.models<br/>buildCoarseGrainModel()"]
    MODELS --> SYS["topo.core.system<br/>(OpenMM System + force assembly)"]
    MODELS --> NB["topo.utils.nonbonded<br/>contact matrices"]
    B --> MC["topo.utils.multichain<br/>make_noninteracting_copies()"]
    ENG --> S["setup_simulation(cfg, built)"]
    CFG -->|"make_platform(), checkpoint_path()"| S
    S --> RI["topo.utils.runinfo<br/>write_run_start()"]
    ENG --> R["attach_reporters(cfg, sim)"]
    R --> REP["topo.reporter<br/>topoReporter"]
    CLI --> P["topo.mdrun.protocol<br/>run_protocol(sim, schedule)"]
    P --> SIM["mm.app.Simulation<br/>(OpenMM context stepping)"]
    ENG --> F["finalize_simulation(cfg, ctx)"]
    F --> RI2["runinfo.write_run_end()"]
```

Sources: [mdrun.py](topo/mdrun/mdrun.py#L29-L32), [engine.py](topo/engine.py#L20-L55)

## The Four-Stage Run Lifecycle

The canonical runner `mdrun()` in `topo.mdrun` implements a strict four-stage pipeline: **(1)** parse config and prepare the output folder, **(2)** `engine.build_system(cfg)`, **(3)** `engine.setup_simulation(cfg, built)` followed by protocol execution, and **(4)** `engine.finalize_simulation(...)`. Each stage is a pure function of the previous stage's output, which is what makes the same machinery reusable across runners.

```mermaid
flowchart TD
    A["read_simulation_config()<br/>prepare_output_dir()"] --> B["build_system(cfg)<br/>returns BuiltSystem"]
    B --> C["setup_simulation(cfg, built)<br/>returns RunContext"]
    C --> D{"anneal = yes?"}
    D -->|"no"| E["attach_reporters(suffix='')<br/>run_protocol(production)"]
    D -->|"yes"| F{"restart_active?"}
    F -->|"yes (fresh)"| G["quench: attach_reporters('_quench')<br/>run_protocol(quench)<br/>reset step/time clocks"]
    F -->|"yes (restart)"| H["skip quench<br/>prod_done = ctx.done_steps"]
    G --> I["production: attach_reporters('')<br/>run_protocol(prod, prod_done)"]
    H --> I
    E --> J["finalize_simulation()<br/>checkpoint + _final.pdb + runinfo end"]
    I --> J
```

Sources: [mdrun.py](topo/mdrun/mdrun.py#L35-L125), [engine.py](topo/engine.py#L57-L104)

### Stage 1 — `build_system`: model construction and multi-copy replication

`build_system` first delegates to `topo.models.buildCoarseGrainModel(cfg.pdb_file, **cfg.build_kwargs())`, which returns a coarse-grain model holding an OpenMM `system`, `topology`, and `positions`. If `n_copies > 1`, the single-chain system is replicated into non-interacting copies via `topo.make_noninteracting_copies` with an x-shift of `cfg.copy_shift` nanometers; otherwise the model's own system/topology/positions pass through unchanged. The function then writes three topology artifacts: the single-chain PSF (always `<outname>.psf`), a CA-only coarse-grained native reference PDB named from the *input* basename (e.g. `P0CX28_clean.pdb` → `P0CX28_clean_CA.pdb`, used for aligning trajectories to the native CG state), and — for multi-copy runs only — a combined `<outname>_multi.psf` via ParmEd. Finally, a `CMMotionRemover` is added **only** when `nstcomm` is explicitly set, because COM removal suits a single chain but would couple the drift of independent chains.

Sources: [engine.py](topo/engine.py#L57-L104), [multichain.py](topo/utils/multichain.py#L1-L24)

### Stage 2 — `setup_simulation`: integrator, platform, restart, provenance

`setup_simulation` creates a `mm.LangevinIntegrator(cfg.ref_t, cfg.tau_t, cfg.dt)`, applies `cfg.constraint_tolerance`, obtains the execution platform from `cfg.make_platform()` (returning platform + properties; `device` selects CPU — with `ppn` threads — or GPU), and constructs the `mm.app.Simulation`. It then resolves the checkpoint path (defaulting to `<output_dir>/<outname>.chk`) and branches on restart state. A notable subtlety documented in the source: the integrator's *initial* temperature is irrelevant to the run because the protocol calls `setTemperature` before the first step — `ref_t` is used only so equilibrium runs are byte-for-byte reproducible.

Sources: [engine.py](topo/engine.py#L107-L210), [config.py](topo/utils/config.py#L497-L501)

### Stage 3 — `attach_reporters`: phase-scoped output plumbing

Reporters are deliberately **not** attached during setup. Instead, `attach_reporters(cfg, simulation, suffix, append, total_steps, checkpoint, trajectory)` atomically replaces `simulation.reporters` so each protocol phase can write to its own file set: `suffix='_quench'` produces `<outname>_quench.dcd`/`.log`, `suffix=''` produces `<outname>.dcd`/`.log`. The `append` flag prevents log-header rewrites on restart; `checkpoint=False` is used for the quench phase (short, never restarted); and `trajectory=False` exists for the CSP nascent-only path so its own `NascentDCDReporter` can own the trajectory file without double-opening the same path.

Sources: [engine.py](topo/engine.py#L213-L265)

### Stage 4 — `finalize_simulation`: closing out the run

Finalization saves the checkpoint, writes the last conformation to `<outname>_final.pdb` (fetching positions with `enforcePeriodicBox` per the `pbc` setting) so it can seed a later run via `init_position`, appends the `[result]` section to the runinfo log, and prints wall time.

Sources: [engine.py](topo/engine.py#L268-L287)

## The Engine's Data Contracts

Two small dataclasses make the engine's data flow explicit and composable:

| Dataclass | Producer | Fields | Consumer |
|---|---|---|---|
| `BuiltSystem` | `build_system` | `cgModel`, `system`, `topology`, `positions` | `setup_simulation`, runners |
| `RunContext` | `setup_simulation` | `simulation`, `checkpoint`, `restart_active`, `done_steps`, `runinfo_path` | runners, `finalize_simulation` |

Sources: [engine.py](topo/engine.py#L38-L55)

The `RunContext.done_steps` field deserves emphasis: it records steps **already completed** (0 unless restart) and is measured *relative to the current schedule*, not globally. This single number is what allows `run_protocol` to resume a restart mid-schedule — see the protocol execution section below.

Sources: [engine.py](topo/engine.py#L47-L55), [protocol.py](topo/mdrun/protocol.py#L62-L94)

## Coordinate and Velocity Sourcing: Fresh Start vs. Restart

`setup_simulation` encodes a precise decision matrix for initial state, summarized here:

| Condition | Positions from | Velocities from | `done_steps` |
|---|---|---|---|
| `restart=yes` and checkpoint file exists | checkpoint (`loadCheckpoint`) | checkpoint | step count from loaded state |
| Fresh run, `init_position` set (atom count validated against system) | `init_position` PDB | Boltzmann at `ref_t` | 0 |
| Fresh run, no `init_position` | built model coordinates (`pdb_file`) | Boltzmann at `ref_t` | 0 |
| `restart=yes` but checkpoint missing | falls back to `init_position` or `pdb_file`, with a printed warning | Boltzmann at `ref_t` | 0 |

Sources: [engine.py](topo/engine.py#L128-L172)

Two documented design decisions are worth internalizing. First, fresh-start coordinates are used **as-is, with no automatic shift into the positive octant**, because a translation would corrupt carefully placed geometry — multi-copy layouts and translation/ribosome setups depend on absolute positions. Second, on restart the engine reports the energy of the *loaded checkpoint state* rather than the input structure, because the build-time force check was skipped (`cfg.build_kwargs()` sets `check_forces=False` on restart) — the loaded state, not the PDB geometry, is what actually gets simulated.

Sources: [engine.py](topo/engine.py#L145-L168), [models.py](topo/core/models.py#L200-L205)

> [!TIP]
> Restart state is **production-relative by construction**: the quench phase attaches reporters with `checkpoint=False`, so the checkpoint file only ever holds production state, and a restart never replays the quench. This invariant is what lets `mdrun` unconditionally skip the quench and resume production from `ctx.done_steps`.

## Model Construction Pipeline: Force Assembly Order

`buildCoarseGrainModel` is the engine's gateway into the force field. Its build sequence is strictly ordered and worth knowing at the architectural level (parameter values live in [Per-Residue Parameters](10-per-residue-parameters) and [Gō-like Energy Function](8-go-like-energy-function)):

1. Instantiate `topo.core.system.system(structure_file, model)` and extract the alpha-carbon-only topology: `getCAlphaOnly` → `getAtoms` → `getBonds` → `getAngles`.
2. Resolve the bond-constraint mode — `'AllBonds'` (rigid) or `None` (flexible) — which is **mutually exclusive**: a bond is never both constrained and harmonic.
3. Assign per-residue mass and charge, set bond force constants.
4. Add forces: distance constraints (rigid) *or* harmonic bonds (flexible), Gaussian angle forces, periodic torsions.
5. Configure periodic box vectors when `box_dimension` is given (cubic for a float, rectangular for `[x, y, z]`), then add Yukawa electrostatics.
6. Build the structure-based contact matrices (`rmin_matrix`, `energy_matrix`) via `build_nonbonded_interaction`, and partition non-bonded pairs when disorder is present.

Sources: [models.py](topo/core/models.py#L30-L198), [system.py](topo/core/system.py#L107-L150)

The rigid/flexible bond trade-off is a genuine architectural choice, not a parameter detail:

| Aspect | `constraints = 'AllBonds'` (rigid) | `constraints = None` (flexible) |
|---|---|---|
| Bond treatment | Distance constraint at equilibrium length | Harmonic bond force |
| Redundancy | No harmonic term (it would contribute ~0 energy and show misleading bond energy on unconstrained input) | No constraints |
| Constraint tolerance | Meaningful (`constraint_tolerance`, default 1e-5) | Not applicable |

Sources: [models.py](topo/core/models.py#L77-L111), [config.py](topo/utils/config.py#L402-L408)

The contact/non-bonded stage is treated as **load-bearing and fatal-on-failure**: the source wraps `build_nonbonded_interaction` in a `try/except` that re-raises as `RuntimeError`, with the comment explaining that without the structure-based term there are no native/Go contacts, no H-bond/sidechain energies, and no domain scaling — a failure must be fatal rather than silently yielding an incomplete force field. When IDR residues are detected, pairs are partitioned across two `CustomNonbondedForce` objects with disjoint interaction groups (12-10-6 restricted to folded×folded; Ashbaugh-Hatch for every pair touching an IDR bead) — a partition computed once at build time and never widened afterward. The mechanics of these potentials belong to [Intrinsically Disordered Regions](15-intrinsically-disordered-regions); here, note only that the *engine-level consequence* is a system that may carry two non-bonded forces with claimed interaction groups — which matters enormously during replication.

Sources: [models.py](topo/core/models.py#L168-L198)

The pipeline terminates in `createSystemObject(minimize, check_bond_distances=True, check_large_forces=check_forces)`: the bond-distance check always runs (it validates built geometry), but the large-force/initial-energy check is skipped on restart since the loaded checkpoint state is what matters.

Sources: [models.py](topo/core/models.py#L200-L208)

## Temperature Protocol Execution

A *protocol* in TOPO is simply a **list of `(temperature, n_steps)` stages**. Two builders produce them: `quench_schedule(cfg)` (empty when annealing is off) and `production_schedule(cfg)`, which always returns the single stage `[(ref_t, md_steps)]`. The runner executes schedules through `run_protocol(simulation, schedule, done_steps)`, which steps the simulation stage by stage, calling `simulation.integrator.setTemperature(temperature)` at each stage boundary.

Sources: [protocol.py](topo/mdrun/protocol.py#L1-L51), [protocol.py](topo/mdrun/protocol.py#L62-L94)

The resume logic inside `run_protocol` is four lines of arithmetic with big consequences: for each stage, if `stage_end <= done_steps` the stage is skipped entirely; otherwise it runs exactly `stage_end - max(consumed, done_steps)` steps. This means a restart landing in the *middle* of a stage runs only that stage's remainder — for the single-stage equilibrium protocol it degenerates to `simulation.step(n - done_steps)`.

Sources: [protocol.py](topo/mdrun/protocol.py#L63-L94)

The quench schedule has two shapes:

| Mode | Stages produced | Quench-to-`ref_t` timing |
|---|---|---|
| `anneal_ramp = jump` (default) | `[(t_high, anneal_steps)]` | At the phase boundary — the delta T-jump lands exactly between the `_quench.*` and production files |
| `anneal_ramp = linear` | Hold at `t_high`, then `anneal_ramp_increments` discrete cooling stages spanning `anneal_ramp_steps`, decreasing `t_high → ref_t` | Gradual, with the final increment landing exactly on `ref_t` and the division remainder assigned to the last increment |

Sources: [protocol.py](topo/mdrun/protocol.py#L24-L46), [protocol.py](topo/mdrun/protocol.py#L48-L51)

Critically, `anneal_steps` is **separate** from `md_steps` — the grand total is `quench_steps() + md_steps`, and there is no separate `t_low` key (`ref_t` is always the low/refold temperature). The runner prints a human-readable schedule summary via `describe_schedule`, e.g. `600 K x 100000 -> 300 K x 900000`.

Sources: [protocol.py](topo/mdrun/protocol.py#L14-L21), [protocol.py](topo/mdrun/protocol.py#L53-L60), [config.py](topo/utils/config.py#L81-L94)

Between the quench and production phases on a fresh run, the runner performs an explicit **clock reset**: `sim.context.setStepCount(0)`, `sim.context.setTime(0.0)`, `sim.currentStep = 0`. Positions and velocities carry over within the same context, so a `jump` ramp is literally the hot structure suddenly thermostatted at `ref_t`. This reset is why every phase's `total_steps` reporting is a phase length rather than a grand total.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L88-L103), [engine.py](topo/engine.py#L228-L244)

> [!TIP]
> The quench→production handoff is a three-clock affair (context step count, context time, and `simulation.currentStep`); all three are reset together. If you write a custom runner that adds phases, mirror all three resets, or restart arithmetic and log `remaining-time` columns will silently drift.

## Multi-Copy Replication Mechanics

`topo.utils.multichain` solves a GPU-utilization problem: coarse-grained protein models are tiny (a few hundred beads), so a single chain badly underuses a device. The module packs N independent copies into one OpenMM `System` — bonded terms are duplicated per copy with atom-index offsets, and every `CustomNonbondedForce` is restricted to intra-copy interactions via `addInteractionGroup`, so copy *i* never sees copy *j*. After the run, copy *k*'s atoms occupy the contiguous block `[k*n_atoms : (k+1)*n_atoms]`, making trajectory splitting trivial.

Sources: [multichain.py](topo/utils/multichain.py#L1-L35)

The replication loop dispatches on force type (`HarmonicBondForce`, `CustomAngleForce`, `PeriodicTorsionForce`, `CustomTorsionForce`, `CustomNonbondedForce`), copying force names, force groups, PBC flags, global/per-particle parameters, and deep-copying tabulated functions. Unsupported force types raise `NotImplementedError` rather than being dropped, and `CMMotionRemover` is skipped (the engine adds a fresh one to the combined system if `nstcomm` requests it).

Sources: [multichain.py](topo/utils/multichain.py#L37-L178)

The interaction-group handling contains the module's most subtle logic, and the source documents the hazard explicitly: a `CustomNonbondedForce` **without** interaction groups gets a blanket `{copy} × {copy}` group per copy (the correct fallback for an unclaimed force). But a force that **already carries groups** — e.g. the contact force restricted to `{folded} × {folded}` and the Ashbaugh-Hatch force restricted to IDR-involving pairs — has had its domain *claimed* by its creator, so replication reproduces those groups per copy with an index offset. Asserting a blanket group over them would take the union and silently re-admit exactly the pairs each force was partitioned away from — double-counting them across both forces with no error raised.

Sources: [multichain.py](topo/utils/multichain.py#L178-L212)

User-facing behavior of multi-copy runs is covered in [Multi-copy Parallelism](13-multi-copy-parallelism); the takeaway here is that replication is a *system-transformation* utility the engine calls between model construction and simulation setup, not a simulation-mode flag scattered through the code.

Sources: [engine.py](topo/engine.py#L70-L76), [mdrun.py](topo/mdrun/mdrun.py#L7-L12)

## Observability: Reporters and Run Provenance

Each phase's reporter set consists of up to three OpenMM reporters, each frequency-independent of the others:

| Reporter | File | Frequency | Notes |
|---|---|---|---|
| `CheckpointReporter` | `<outname>.chk` | `nstchk` (defaults to `nstxout` when unset in md.ini) | Omitted for quench (`checkpoint=False`) |
| `DCDReporter` | `<outname>[suffix].dcd` | `nstxout` | `enforcePeriodicBox=bool(cfg.pbc)`; `append` on restart |
| `topoReporter` | `<outname>[suffix].log` | `nstlog` | Fixed-width columns at `log_precision` decimals, two-space separators, machine-parsable via `topo.reporter.readOpenMMReporterFile` |

Sources: [engine.py](topo/engine.py#L243-L265), [config.py](topo/utils/config.py#L380-L383)

The custom `topoReporter` is a deliberate upgrade over OpenMM's stock `StateDataReporter`: every float column uses `log_precision` decimals and is padded to `log_width` characters so columns align while remaining machine-parsable. Its column set (step, time, potential/kinetic/total energy, temperature, remaining time, speed) is fixed at attachment time, with `totalSteps` set per phase.

Sources: [engine.py](topo/engine.py#L255-L265)

Separately from the simulation-affecting reporters, `topo.utils.runinfo` writes a pure **side channel**: `<outname>_runinfo.log`, an INI-like text file with `[run]`, `[software]`, `[hardware]`, `[gpu]` (GPU runs only) and `[result]` sections. The first four sections are written *before* the run begins — so a crashed run still leaves a "what was attempted" file — capturing package versions, hardware, GPU/CUDA details (best-effort, degrading gracefully to "not available"), planned steps, and coordinate/velocity sources; `[result]` is appended at the end with timing and the final structure path. Nothing here changes the simulation; it exists for reproducibility and cross-machine performance debugging. A driver may also point every phase at one shared runinfo file with section labels (the CSP runner does this — one `traj_runinfo.log` per residue with a section per stage).

Sources: [runinfo.py](topo/utils/runinfo.py#L1-L27), [engine.py](topo/engine.py#L188-L206)

## How the CSP Runner Reuses the Engine

The architecture's payoff is visible in `topo.csp`: because the engine only handles temperature-protocol-independent work, the co-translational synthesis runner reuses `build_system`/`setup_simulation`/`finalize_simulation` and supplies its own driver loop. Two engine hooks exist specifically for it: `attach_reporters(..., trajectory=False)` lets the CSP path attach its own `NascentDCDReporter` so the trajectory file is opened exactly once, and the optional `runinfo_path`/`runinfo_append`/`runinfo_section` config attributes let it fold all phases into one shared runinfo file. The synthesis machinery itself is documented in [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models) and [Explicit CG Ribosome Runner](21-explicit-cg-ribosome-runner).

Sources: [engine.py](topo/engine.py#L14-L18), [engine.py](topo/engine.py#L237-L241), [engine.py](topo/engine.py#L192-L204)

## Engine Extensibility Surface

If you are writing a custom runner (as the `examples/` directory does for replica exchange and simulated tempering), the engine exposes a clean contract:

| Extension point | Mechanism | Constraint |
|---|---|---|
| Custom temperature schedule | Build your own list of `(temperature, n_steps)` stages; call `run_protocol` directly | Temperatures are OpenMM unit quantities (Kelvin) |
| Custom phase outputs | Call `attach_reporters` with a distinct `suffix` between phases | Reset all three clocks (context steps, time, `currentStep`) if you want per-phase step counts |
| Custom initial state | Set `init_position` in config, or manipulate `ctx.simulation.context` after setup | Atom count must match `built.system.getNumParticles()` |
| New force types | Add them inside `topo.core.system`/`models` before replication | `replicate_system_intra_only` raises `NotImplementedError` for unknown force classes — extend it or strip the force before copying |

Sources: [mdrun.py](topo/mdrun/mdrun.py#L35-L125), [protocol.py](topo/mdrun/protocol.py#L62-L94), [engine.py](topo/engine.py#L140-L150), [multichain.py](topo/utils/multichain.py#L208-L212)

Direct Python-API construction — bypassing `md.ini` entirely by calling `topo.read_simulation_config`/`buildCoarseGrainModel`/`make_noninteracting_copies` yourself — is demonstrated in the package docstrings and covered in [Python API Usage](30-python-api-usage).

Sources: [multichain.py](topo/utils/multichain.py#L14-L24), [config.py](topo/utils/config.py#L4-L16)

## Design Principles Summary

Three principles recur throughout this layer, and recognizing them makes the rest of the codebase legible. **Protocol/parameterization separation**: the engine knows nothing about temperature schedules; runners own schedules as data (lists of stages), so equilibrium, annealing, and future nascent-chain drivers share one code path. **Phase-scoped side effects**: outputs (reporter sets), clocks, and even checkpointing policy are scoped per phase and re-attached explicitly, eliminating hidden global state. **Fail loudly on load-bearing steps**: contact-matrix failure is fatal; unsupported force types refuse to replicate silently; restart-with-missing-checkpoint prints an explicit warning stating exactly what source it fell back to. Where user-facing behavior depends on these internals — restart mechanics, annealing recipes, multi-copy workflows — the dedicated pages below pick up the story.

Sources: [engine.py](topo/engine.py#L1-L18), [models.py](topo/core/models.py#L168-L183), [multichain.py](topo/utils/multichain.py#L184-L207)

## Where to Go Next

The engine is the hub; these catalog pages cover its spokes in depth:

- [Architecture Overview](6-architecture-overview) — the full package map this engine sits inside
- [md.ini Configuration Reference](11-md-ini-configuration-reference) — every key the engine reads
- [Restart & Checkpointing](12-restart-and-checkpointing) — user-level semantics of the checkpoint logic dissected above
- [Multi-copy Parallelism](13-multi-copy-parallelism) — running and analyzing replicated systems
- [Annealing & Quench Protocols](14-annealing-and-quench-protocols) — recipes built on the schedule machinery
- [Gō-like Energy Function](8-go-like-energy-function), [Contact Matrix Construction](9-contact-matrix-construction) — the mathematics behind the force-assembly pipeline
- [Custom Force Fields](29-custom-force-fields) — extending the system beyond the default TOPO model
