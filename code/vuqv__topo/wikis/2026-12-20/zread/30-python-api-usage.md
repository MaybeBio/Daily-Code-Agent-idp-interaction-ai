

This page documents TOPO's programmatic interface — everything the `topo-mdrun` console command does internally is available as a documented Python function, so you can build models, inspect forces, script custom temperature protocols, or post-process trajectories from your own code. The page covers the three-layer API architecture, the model builder, the reusable engine pipeline, and the utility APIs for multi-copy runs, native-contact scoring, and log parsing.

## The Three-Layer API Architecture

TOPO's Python surface is deliberately stratified. At the bottom, `topo.core.models.buildCoarseGrainModel` turns a structure file into an OpenMM-ready system. Above it, `topo.engine` provides the build → setup → report → finalize pipeline shared by every run mode. At the top, `topo.mdrun.protocol` drives that pipeline through temperature schedules — this is the layer the `topo-mdrun` CLI wraps. You can enter at any layer: use only the builder for custom analysis, only the engine for a custom protocol, or compose all three to reproduce a full runner.

```mermaid
graph TB
    subgraph "Your Script"
        CFG["read_simulation_config<br/>(md.ini → SimulationConfig)"]
    end
    subgraph "Layer 3: Protocol Driver"
        PROTO["topo.mdrun.protocol<br/>run_protocol · schedules"]
    end
    subgraph "Layer 2: Engine Pipeline"
        ENG["topo.engine<br/>build_system · setup_simulation<br/>attach_reporters · finalize_simulation"]
    end
    subgraph "Layer 1: Model Builder"
        CORE["topo.core.models<br/>buildCoarseGrainModel"]
        SYS["topo.core.system.system<br/>OpenMM System + force objects"]
    end
    subgraph "OpenMM"
        OMM["Simulation · Context · Reporters"]
    end
    CFG -->|"build_kwargs()"| CORE
    CORE --> SYS
    ENG -->|"calls"| CORE
    ENG -->|"creates"| OMM
    PROTO -->|"steps Simulation"| OMM
    YourScript["Custom MD script"] -.-> ENG
    YourScript -.-> PROTO
```

The layering is enforced by import order: `topo/engine.py` is imported last in the package `__init__` because it references `topo.<...>` names only at call time, avoiding circular imports.
Sources: [topo/\_\_init\_\_.py](topo/__init__.py#L55-L58), [topo/engine.py](topo/engine.py#L1-L19)

## Public Names Exported by the topo Package

All commonly used names are re-exported at the top level, so `import topo` is sufficient for most workflows — no deep module paths required:

| Category | Exported names |
|---|---|
| Model building | `topo.models`, `topo.system`, `topo.geometry` |
| Configuration | `topo.read_simulation_config`, `topo.SimulationConfig` |
| Reporting | `topo.topoReporter`, `topo.runinfo` |
| Multi-copy / splitting | `topo.make_noninteracting_copies`, `topo.replicate_system_intra_only`, `topo.replicate_topology`, `topo.replicate_positions`, `topo.split_indices`, `topo.split_chains` |
| Native-contact (Q) analysis | `topo.load_domains`, `topo.reference_residue_geometry`, `topo.build_native_contacts`, `topo.fraction_native_contacts` |
| Mirror / chirality | `topo.kabsch_proper`, `topo.mirror_rmsd`, `topo.local_chirality`, `topo.chirality_agreement`, `topo.segment_endpoints_from_stride`, `topo.segment_endpoints_from_file`, `topo.classify_mirror` |
| Engine pipeline | `topo.engine` (built, setup, reporters, finalize) |

Sources: [topo/\_\_init\_\_.py](topo/__init__.py#L28-L58)

## Building a Coarse-Grained Model

`topo.models.buildCoarseGrainModel` is the single entry point for model construction. It reads a PDB/CIF structure, keeps only Cα atoms, and assembles the full force field — bonds, angles, periodic torsions, Yukawa electrostatics, and structure-based contacts — returning a `topo.core.system.system` object that holds the OpenMM `System`, `Topology`, and `positions`.

```python
import topo

cg = topo.models.buildCoarseGrainModel(
    "P0CX28_clean.pdb",
    domain_def="domain.yaml",       # per-domain contact scaling
    constraints="AllBonds",         # rigid bonds (default); None -> flexible
    box_dimension=None,             # None -> no PBC; float or [x,y,z] -> PBC
)
print(cg.n_chains, "chains,", cg.n_atoms, "CA beads")
```

Verified argument semantics:

| Argument | Default | Meaning |
|---|---|---|
| `structure_file` | *required* | Input PDB/CIF; defines topology, force field, native contacts |
| `domain_def` | `None` | `domain.yaml` for per-domain/interface sidechain-contact scaling |
| `stride_output_file` | `None` | Precomputed STRIDE file; `None` runs STRIDE and caches `<prefix>_stride.dat` |
| `constraints` | `'AllBonds'` | Rigid bonds (distance constraints, no harmonic force) or `None`/`'none'` for flexible harmonic bonds — the two modes are mutually exclusive; any other value raises `ValueError` |
| `box_dimension` | `None` | No PBC; a float = cubic box (nm); `[x,y,z]` = rectangular |
| `minimize` | `False` | Energy-minimize the input geometry |
| `check_forces` | `True` | Build-time energy/large-force check; set `False` on restart |
| `model` | `'topo'` | Only `'topo'` is currently supported |

The returned `system` object exposes both the OpenMM plumbing and per-force handles for inspection or mutation: `cg.system` / `cg.topology` / `cg.positions` feed a `Simulation`; `cg.n_atoms`, `cg.n_bonds`, `cg.n_angles`, `cg.n_torsions` give geometry counts; `cg.forceGroups` is an ordered map of force name → force object (one per log column); and `harmonicBondForce`, `gaussianAngleForce`, `gaussianTorsionForce`, `yukawaForce`, `custom_non_bonded_force`, `idr_non_bonded_force` are the individual OpenMM force objects. Serialization helpers include `dumpTopology("model.psf")`, `dumpStructure("model.pdb")`, `dumpForceFieldData("ff.txt")`, and `reportEnergy(simulation, header=...)`.
Sources: [topo/core/models.py](topo/core/models.py#L17-L91), [topo/core/system.py](topo/core/system.py#L18-L104)

## The Engine Pipeline: build → setup → report → finalize

`topo.engine` implements everything protocol-independent, and it is the layer that makes custom scripting cheap. Two dataclasses carry state between steps: `BuiltSystem` (`cgModel`, `system`, `topology`, `positions`) and `RunContext` (`simulation`, `checkpoint`, `restart_active`, `done_steps`, `runinfo_path`).

```mermaid
flowchart LR
    A["cfg = read_simulation_config<br/>(md.ini)"] --> B["engine.build_system(cfg)<br/>→ BuiltSystem<br/>[EDIT: add custom forces]"]
    B --> C["engine.setup_simulation<br/>(cfg, built)<br/>→ RunContext"]
    C --> D["engine.attach_reporters<br/>(cfg, sim)"]
    D --> E["run_protocol(sim, schedule)<br/>[EDIT: custom schedule<br/>or segmented loop]"]
    E --> F["engine.finalize_simulation<br/>(cfg, ctx, topology, t0)"]
```

Step-by-step responsibilities, as implemented in the engine module:

| Function | Does |
|---|---|
| `engine.build_system(cfg)` | Builds the CG model, replicates into `n_copies` non-interacting copies when requested, dumps the PSF topology and the CA-only native structure, adds `CMMotionRemover` only when `nstcomm` is set |
| `engine.setup_simulation(cfg, built, control_file=None)` | Creates the Langevin integrator at `ref_t`, selects platform via `cfg.make_platform()`, handles restart/checkpoint loading or fresh coordinates + Boltzmann velocities, writes run-metadata header |
| `engine.attach_reporters(cfg, simulation, ...)` | Replaces `simulation.reporters` with checkpoint / DCD / fixed-width TOPO-log reporters; `suffix='_quench'` switches the whole output file set for an annealing phase |
| `topo.mdrun.protocol.run_protocol(sim, schedule, done_steps=0)` | Steps through a schedule — a list of `(temperature, n_steps)` stages — calling `setTemperature` at each stage boundary |
| `engine.finalize_simulation(cfg, ctx, topology, start_epoch)` | Saves the final checkpoint, writes `<outname>_final.pdb`, closes run metadata, prints wall time |

> [!TIP]
> Custom OpenMM forces (restraints, pulling potentials) must be added to `built.system` **between** `build_system` and `setup_simulation` — once `setup_simulation` creates the `Simulation`, the OpenMM `Context` is frozen and late force additions are ignored. The `custom_md.py` example marks this window with `# === EDIT: modify the system before it is handed to OpenMM ===`.

Sources: [topo/engine.py](topo/engine.py#L38-L102), [topo/engine.py](topo/engine.py#L105-L210), [topo/engine.py](topo/engine.py#L213-L265), [examples/custom_md/custom_md.py](examples/custom_md/custom_md.py#L50-L75)

## Custom Temperature Protocols and the Hackable Runner

A *protocol* in TOPO is just a list of `(temperature, n_steps)` stages — plain Python data, no class hierarchy. `run_protocol` sets the integrator temperature per stage and steps the simulation; passing `done_steps` lets a restart resume mid-schedule, skipping completed stages and running only the remainder of a partially completed stage. Equilibrium is the degenerate one-stage schedule `[(cfg.ref_t, cfg.md_steps)]`, which is exactly what `production_schedule(cfg)` returns; `quench_schedule(cfg)` builds the annealing hold/ramp stages when `anneal = yes`.

```python
schedule = [(500 * unit.kelvin, 200000),     # step-cooling ramp
            (400 * unit.kelvin, 200000),
            (cfg.ref_t,         cfg.md_steps)]
run_protocol(sim, schedule, done_steps=ctx.done_steps)
```

Rather than writing a runner from scratch, copy the repository's `examples/custom_md/custom_md.py` — the *open* version of `topo-mdrun` that reproduces the runner's exact flow using only public API, with customization points marked `# === EDIT: ... ===`. It reads the same `md.ini` as the console command, so an edited copy behaves identically except where you change it. The three worked customizations are: injecting an extra OpenMM force into the built system, defining a custom temperature schedule, and running in segments with an energy-analysis callback between them.
Sources: [topo/mdrun/protocol.py](topo/mdrun/protocol.py#L24-L94), [examples/custom_md/custom_md.py](examples/custom_md/custom_md.py#L1-L129)

> [!TIP]
> When scripting parameter sweeps, remember that `cfg.build_kwargs()` automatically sets `check_forces=False` whenever `restart` is active — the build-time energy check is skipped because the loaded checkpoint state, not the input PDB geometry, is what actually gets simulated. Replicate this convention if you build models manually for restart runs.

## Scripted Configuration with SimulationConfig

`topo.read_simulation_config("md.ini")` parses a control file into a `SimulationConfig` dataclass with OpenMM units already applied (`dt`, `ref_t`, `tau_t`, `ref_p`). The dataclass carries every runner field — run control (`md_steps`, `dt`, `nstxout`, `nstlog`, `nstchk`, `nstcomm`), thermostat settings (`ref_t`, `tau_t`, annealing parameters), output naming (`output_dir`, `outname`), and hardware (`device`, `ppn`) — plus convenience methods that resolve paths and platforms:

| Method | Returns |
|---|---|
| `cfg.build_kwargs()` | Keyword dict ready for `buildCoarseGrainModel` (passes `domain_def`/`stride_output_file` only when set) |
| `cfg.output_path('.dcd')` | `<output_dir>/<outname><suffix>` as `str`, e.g. `traj/traj.dcd` |
| `cfg.checkpoint_path()` | Explicit `checkpoint` override, else `<output_dir>/<outname>.chk` |
| `cfg.make_platform()` | `(platform, properties)` — `GPU` → CUDA mixed precision device 0; otherwise CPU with `ppn` threads |
| `cfg.quench_steps()` / `cfg.total_steps()` | Annealing phase step count (0 if off) / grand total across phases |
| `cfg.prepare_output_dir()` | Creates the output directory (parents included) |

```python
import topo

cfg = topo.read_simulation_config("md.ini")
cg = topo.models.buildCoarseGrainModel(cfg.pdb_file, **cfg.build_kwargs())
```

This is the pattern to use for sweeps: parse one `md.ini`, mutate `SimulationConfig` fields programmatically, and rebuild.
Sources: [topo/utils/config.py](topo/utils/config.py#L44-L138), [topo/utils/config.py](topo/utils/config.py#L140-L218)

## Utility APIs: Multi-copy, Q-Score, and Log Parsing

Three utility groups round out the scripting surface. **Multi-copy replication** packs independent copies of a chain into one system — bonded terms are duplicated per copy and each `CustomNonbondedForce` is restricted to intra-copy interaction groups, so the total energy is exactly `n_copies ×` the single-chain energy — and `topo.split_chains` streams the combined DCD back into one file per copy:

```python
system, topology, positions = topo.make_noninteracting_copies(
    cg.system, cg.topology, cg.positions,
    n_copies=10, shift=5.0*unit.nanometer)
# ... run, producing a combined traj.dcd ...
topo.split_chains("traj.dcd",
                  [f"traj_{k}.dcd" for k in range(10)],
                  center=True)
```

**Native-contact scoring** is fully scriptable via `topo.build_native_contacts` and `topo.fraction_native_contacts` (with `topo.load_domains` for domain-aware setups). **Log parsing** recovers the fixed-width TOPO log into a machine-readable dict via `readOpenMMReporterFile`, e.g. `data["Potential Energy (kJ/mole)"]`.
Sources: [docs/usage/python_api.rst](docs/usage/python_api.rst#L200-L254), [topo/engine.py](topo/engine.py#L65-L74)

## Where to Go Next

A logical reading progression from here:

1. **[Simulation Engine Internals](7-simulation-engine-internals)** — the full walkthrough of what `build_system` and `setup_simulation` do under the hood.
2. **[md.ini Configuration Reference](11-md-ini-configuration-reference)** — the config options each `buildCoarseGrainModel` argument mirrors.
3. **[Restart & Checkpointing](12-restart-and-checkpointing)** — restart semantics that `RunContext.done_steps` and `run_protocol` implement.
4. **[Multi-copy Parallelism](13-multi-copy-parallelism)** — deep dive into the `make_noninteracting_copies` mechanics.
5. **[Custom Force Fields](29-custom-force-fields)** — extending the force field from your own script.
6. **[Native Contact Q Analysis](25-native-contact-q-analysis)** — the complete scripted Q-analysis workflow.
7. **[Outputs & Log Files](5-outputs-and-log-files)** — interpreting the columns `readOpenMMReporterFile` returns.