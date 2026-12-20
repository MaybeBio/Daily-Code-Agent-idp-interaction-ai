

TOPO ships a single built-in coarse-grained force field — but it is deliberately constructed so that the field is *assembled, not hidden*. The package docstring states the design contract directly: the library "offers flexibility for creating CG models that can be customised to implement different potential models" and "offers methods to tailor forcefield parameters for each force term." In practice, "custom force field" in TOPO means one of two operations on the plain `openmm.System` that the builder returns: **injecting new OpenMM force objects** alongside the default terms, or **re-parameterizing / replacing** the existing terms before the simulation `Context` is created. The canonical demonstration is `examples/custom_md/`, described as "the open, hackable folded-protein workflow" — the from-scratch version of the `topo-mdrun` console command that spells out every step of the `build → setup → run → finalize` flow using only the public API (`topo`, `topo.engine`).

Sources: [topo/__init__.py](topo/__init__.py#L1-L23), [README.md](examples/custom_md/README.md#L1-L15)

## The Default Force Field You Are Extending

Every customization starts from a known baseline. `buildCoarseGrainModel` composes an alpha-carbon system from six force families: rigid (or harmonic) bonds, Gaussian angle terms, sequence-dependent periodic torsions, Yukawa electrostatics, and the structure-based contact non-bonded term — optionally split into a folded-folded 12-10-6 force and an Ashbaugh-Hatch force for pairs touching disordered residues. The build sequence runs top-to-bottom in one function, which is exactly why it is easy to intercept: each family is created by a dedicated method on the `system` class, and each resulting OpenMM force object is retained as a named attribute (`harmonicBondForce`, `gaussianAngleForce`, `periodicTorsionForce`, `yukawaForce`, `custom_non_bonded_force`, `idr_non_bonded_force`, plus a `forceGroups` registry).

| Force family | OpenMM object | Role | Builder (`topo/core/system.py`) | Stored attribute |
|---|---|---|---|---|
| Backbone bonds | `mm.System` constraints (rigid) *or* `mm.HarmonicBondForce` (flexible) | connectivity; with `constraints='AllBonds'` no harmonic term is created at all | `addHarmonicBondForces` | `harmonicBondForce` |
| Angles | `mm.CustomAngleForce` | bimodal double-Gaussian with basins at θ_α = 91.7° and θ_β = 130.0° | `addGaussianAngleForces` | `gaussianAngleForce` |
| Torsions | `mm.PeriodicTorsionForce` | 4-periodicity terms; constants/phases keyed on the two central residues | `addPeriodicTorsionForce` | `periodicTorsionForce` |
| Electrostatics | `mm.CustomNonbondedForce` | Debye-Hückel Yukawa (ε_r = 78.5, l_D = 1.0 nm), 2.0 nm cutoff / 1.8 nm switch | `addYukawaForces` | `yukawaForce` |
| Native contacts | `mm.CustomNonbondedForce` | 12-10-6 Gō-type potential with per-pair ε_ij and R_ij supplied via `Discrete2DFunction` tables | `addCustomNonBondedForce` | `custom_non_bonded_force` |
| IDR contacts | `mm.CustomNonbondedForce` | Ashbaugh-Hatch 12-6 split for every pair touching a disordered bead (`None` for fully-folded builds) | `addIDRNonBondedForce` | `idr_non_bonded_force` |

Sources: [models.py](topo/core/models.py#L26-L31), [models.py](topo/core/models.py#L73-L126), [models.py](topo/core/models.py#L188-L198), [system.py](topo/core/system.py#L64-L90), [system.py](topo/core/system.py#L496-L529), [system.py](topo/core/system.py#L531-L572), [system.py](topo/core/system.py#L577-L610), [system.py](topo/core/system.py#L613-L677), [system.py](topo/core/system.py#L681-L780), [system.py](topo/core/system.py#L783-L799)

Two inputs feed the contact term and matter when you customize around it. The per-pair well positions and depths come as (n_atoms × n_atoms) matrices from `build_nonbonded_interaction`, which applies hydrogen-bond, backbone-sidechain, and domain-scaled sidechain-sidechain energies plus a soft non-native repulsion; the contact force then reads them through tabulated `eps_table(id1, id2)` / `R_table(id1, id2)` lookups keyed on a per-particle `id` parameter. The design intent is explicit in the build code: a failure while constructing the structure-based term is **fatal**, never silently swallowed, "otherwise the simulation runs an incomplete force field" — a guarantee your own code inherits for free if you keep this call intact.

Sources: [nonbonded.py](topo/utils/nonbonded.py#L1-L30), [nonbonded.py](topo/utils/nonbonded.py#L53-L63), [system.py](topo/core/system.py#L752-L766), [models.py](topo/core/models.py#L153-L169)

## The Public Customization Seam

The engine layer decomposes a run into three protocol-free functions — `build_system`, `setup_simulation`, and `finalize_simulation`, with `attach_reporters` handling per-phase output — precisely so custom logic can be interleaved. `build_system` returns a `BuiltSystem` dataclass exposing `.cgModel`, `.system`, `.topology`, and `.positions`; `setup_simulation` returns a `RunContext` with the live `simulation`, checkpoint path, restart state, and completed-step count. The example workflow `custom_md.py` mirrors the canonical runner exactly but leaves three marked `# === EDIT: ... ===` points: (1) add your own OpenMM force before the `Context` exists, (2) define a custom temperature schedule as a list of `(temperature, n_steps)` stages, (3) run in segments with an analysis callback between them.

```mermaid
flowchart TD
    A["read_simulation_config('md.ini')"] --> B["engine.build_system(cfg)<br/>CoarseGrainModel -> openmm.System<br/>(constraints, angles, torsions,<br/>Yukawa, 12-10-6 contacts, IDR force)"]
    B --> C{{"EDIT POINT 1<br/>inject / re-parameterize forces<br/>on built.system and built.cgModel"}}
    C --> D["engine.setup_simulation(cfg, built)<br/>LangevinIntegrator + platform + Context"]
    D --> E["engine.attach_reporters(cfg, sim)<br/>DCD / log / checkpoint"]
    E --> F{{"EDIT POINTS 2 + 3<br/>custom schedule,<br/>segmented run + callback"}}
    F --> G["run_protocol(sim, schedule)<br/>or sim.step(n) loop"]
    G --> H["engine.finalize_simulation(cfg, ctx, ...)<br/>final checkpoint + PDB + runinfo"]
```

Sources: [engine.py](topo/engine.py#L1-L19), [engine.py](topo/engine.py#L38-L53), [engine.py](topo/engine.py#L57-L64), [engine.py](topo/engine.py#L105-L115), [custom_md.py](examples/custom_md/custom_md.py#L21-L24), [README.md](examples/custom_md/README.md#L32-L49)

Because every call is exported from `topo` or `topo.engine`, the same seam supports the more specialized example workflows — the replica-exchange and simulated-tempering examples "build on exactly this same flow" — so patterns you establish here transfer directly.

Sources: [README.md](examples/custom_md/README.md#L11-L15), [topo/__init__.py](topo/__init__.py#L24-L35)

## Seam 1 — Injecting a New Force Before Context Creation

The timing rule is absolute: `setup_simulation` is where `mm.app.Simulation(topology, system, integrator, platform, properties)` constructs the `Context`, and an OpenMM `System` cannot accept new forces once it is inside a `Context`. Hence the first EDIT block sits between `engine.build_system(cfg)` and `engine.setup_simulation(cfg, built)`. Since `built.system` is a plain `openmm.System`, any OpenMM force class works — the shipped example demonstrates a harmonic positional restraint pinning the first bead to its built coordinates:

```python
restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
restraint.addGlobalParameter("k", 1000.0)  # kJ/mol/nm^2
for p in ("x0", "y0", "z0"):
    restraint.addPerParticleParameter(p)
x0, y0, z0 = built.positions[0].value_in_unit(unit.nanometer)
restraint.addParticle(0, [x0, y0, z0])
built.system.addForce(restraint)
```

> [!TIP]
> Everything the build produced — including the per-pair contact tables — already lives inside the `System` at this point. Your injected force simply joins the energy expression; nothing about the default terms needs to be rebuilt or re-derived, and reporters, restart plumbing, and run metadata downstream remain untouched.

Sources: [custom_md.py](examples/custom_md/custom_md.py#L59-L76), [engine.py](topo/engine.py#L116-L122), [engine.py](topo/engine.py#L38-L44)

## Seam 2 — Re-parameterizing the Existing Terms

Modification works at two levels. At the **configuration level**, the domain definition file is itself a force-field knob: `nscale` is the global scale factor applied to sidechain-sidechain native-contact well depths, and the example's calibrated value `2.5044` exists precisely because the unscaled `1.0` leaves P0CX28 under-stabilized at 300 K. At the **model level**, the `system` class exposes setter methods that feed from the per-model parameter table — `setBondForceConstants` pulls `bond_force_constant` from `model_params[self.model]`, and `setParticlesMass` / `setParticlesRadii` / `setParticlesCharge` accept either a float (uniform) or a list (per-residue) — while every force object remains reachable as a named attribute for direct edits after the build returns.

| Level | Mechanism | What it touches | Grounding |
|---|---|---|---|
| Config (`domain.yaml`) | `nscale` per domain (and `inter_domains` pair scales) | SS contact well depths ε_ij inside the energy matrix | domain.yaml, nonbonded.py |
| Model setters | `setBondForceConstants`, `setParticlesMass`, `setParticlesRadii`, `setParticlesCharge` | bond force constants; per-particle mass, Rmin/2, charge | system.py |
| Direct attribute access | `built.cgModel.harmonicBondForce`, `.custom_non_bonded_force`, `.yukawaForce`, … | any OpenMM force object's parameters, exclusions, or cutoffs | system.py attributes, engine.py `BuiltSystem` |

One sequencing subtlety: the build-time energy/large-force check (`check_forces=True` by default) runs *inside* `build_system`, evaluating only the default terms on the input structure. Your injected forces are therefore never part of that check — and on restart the check is skipped entirely (`build_kwargs()` sets `check_forces=False`), because the checkpoint state, not the PDB geometry, is what gets simulated.

Sources: [domain.yaml](examples/custom_md/domain.yaml#L1-L18), [nonbonded.py](topo/utils/nonbonded.py#L15-L19), [system.py](topo/core/system.py#L413-L430), [system.py](topo/core/system.py#L432-L490), [system.py](topo/core/system.py#L64-L90), [models.py](topo/core/models.py#L55-L59), [engine.py](topo/engine.py#L143-L146)

## Seam 3 — Custom Protocols Around the Modified Field

A force field is only half the story; TOPO's protocol layer is equally open. A schedule is just a list of `(temperature, n_steps)` stages consumed by `run_protocol` (imported from `topo.mdrun.protocol` alongside `describe_schedule`); the default in the example is the degenerate single-stage `[(cfg.ref_t, cfg.md_steps)]` constant-T production, and the commented alternative shows a step-cooling ramp through 500 K and 400 K. For tighter control, the second EDIT block replaces `run_protocol` with a segmented loop that steps in fixed chunks and probes `context.getState(getEnergy=True)` between segments for on-the-fly analysis or adaptive control. Throughout, the same `md.ini` still governs system, integration, thermostat, and output settings — customization changes *what forces act* and *how the schedule drives them*, not the configuration plumbing.

```python
# Custom schedule: step-cooling ramp
schedule = [(500 * unit.kelvin, 200000),
            (400 * unit.kelvin, 200000),
            (cfg.ref_t,         cfg.md_steps)]
run_protocol(sim, schedule, done_steps=ctx.done_steps)

# Or: segmented driver with an energy callback
segment = 10000
sim.integrator.setTemperature(cfg.ref_t)
done = 0
while done < cfg.md_steps:
    n = min(segment, cfg.md_steps - done)
    sim.step(n)
    done += n
    pe = sim.context.getState(getEnergy=True).getPotentialEnergy() \
             .value_in_unit(unit.kilojoule_per_mole)
```

Sources: [custom_md.py](examples/custom_md/custom_md.py#L36-L39), [custom_md.py](examples/custom_md/custom_md.py#L87-L104), [custom_md.py](examples/custom_md/custom_md.py#L106-L120), [md.ini](examples/custom_md/md.ini#L6-L13)

## Constraints and Failure Modes

The seam has few rules, but violating them fails quietly rather than loudly — the table below collects the ones the code itself documents.

| Rule | Why it exists | If violated |
|---|---|---|
| Add/modify forces only between `build_system` and `setup_simulation` | `setup_simulation` creates the `Context` from the finished `System` | Late additions are impossible without rebuilding the whole system |
| Never widen the interaction groups of `custom_non_bonded_force` on an IDR build | OpenMM takes the **union** of a force's interaction groups; the build code states its groups "are set here and nowhere else" and downstream code may restrict only when it carries no groups | IDR-owned pairs are silently re-admitted and evaluated by *both* contact forces at once, with no error raised |
| Keep the contact-build call intact and fatal | The structure-based term is a core part of the model; catching its exception would silently produce an incomplete force field | A simulation runs with missing native contacts/H-bond energies and no diagnostic |
| Keep edit-point code deterministic | On restart, `build_system` re-runs and the checkpoint restores only positions/velocities (and the build-time force check is skipped) | A resumed trajectory evolves under a different field than the one that produced the checkpoint |

> [!TIP]
> The interaction-group ownership rule deserves emphasis when *your* custom force is itself a `CustomNonbondedForce` on a mixed folded/IDR system: partition your own pairs with your own groups, and leave the two built-in contact forces' group domains exactly as the builder set them.

Sources: [engine.py](topo/engine.py#L116-L122), [engine.py](topo/engine.py#L139-L148), [system.py](topo/core/system.py#L728-L746), [models.py](topo/core/models.py#L153-L169)

## Where the Seams Sit in the Architecture

The layering behind the seam is compact: configuration and structure inputs flow through the parameters and non-bonded matrix builders into the force constructors on `system`, and the engine merely orchestrates the resulting `System`. Customization can enter at any arrow below — `domain.yaml` values, `model_parameters` tables, matrix construction, force objects, or the driver loop — which is why the same example serves as the base for both restraint-style hacks and entirely new potential models.

```mermaid
flowchart LR
    subgraph Inputs
        CFG["md.ini<br/>(SimulationConfig)"]
        DOM["domain.yaml<br/>(nscale, disordered:)"]
    end
    subgraph Build["models.buildCoarseGrainModel"]
        NB["utils.nonbonded<br/>rmin_matrix / energy_matrix"]
        SYS["core.system<br/>force constructors<br/>(bonds, angles, torsions,<br/>Yukawa, contacts, IDR)"]
    end
    subgraph Engine["topo.engine"]
        BS["BuiltSystem<br/>(.cgModel .system .topology .positions)"]
        RC["RunContext<br/>(.simulation .done_steps ...)"]
    end
    CFG --> BS
    DOM --> NB --> SYS --> BS
    BS -->|"EDIT: add/edit forces"| RC
```

Sources: [engine.py](topo/engine.py#L38-L53), [engine.py](topo/engine.py#L57-L102), [models.py](topo/core/models.py#L17-L31), [nonbonded.py](topo/utils/nonbonded.py#L23-L30), [system.py](topo/core/system.py#L18-L23)

## Where to Go Next

Run the example directly from its directory (`python custom_md.py -f md.ini`, or `jupyter lab custom_md.ipynb` to inspect each intermediate object cell by cell); for the fully-featured runner this example is distilled from — anneal/quench, restart, multi-copy plumbing — read the canonical sources `topo/mdrun/mdrun.py` and `topo/engine.py`. For the deeper theory behind the terms you are modifying, see [Gō-like Energy Function](8-go-like-energy-function), [Contact Matrix Construction](9-contact-matrix-construction), and [Per-Residue Parameters](10-per-residue-parameters); for the configuration surface that survives customization, see [md.ini Configuration Reference](11-md-ini-configuration-reference) and [Annealing & Quench Protocols](14-annealing-and-quench-protocols). To push the same seam further — full replica-exchange drivers built on this identical flow — continue to [Replica Exchange Examples](28-replica-exchange-examples), and round out the public-API picture with [Python API Usage](30-python-api-usage).
