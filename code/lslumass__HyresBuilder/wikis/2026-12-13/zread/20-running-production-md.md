

This page covers the end-to-end execution of coarse-grained molecular dynamics with HyresBuilder: the driver scripts that orchestrate minimization, equilibration, and production, the seven-stage system assembly performed by `utils.setup()`, output reporter configuration, checkpoint-based resumption, and system-specific run variants (Mg²⁺, rG4 G-quadruplexes, metabolites). It assumes you already have a coarse-grained PDB/PSF pair — if not, start with [System Setup Pipeline](19-system-setup-pipeline) and [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids).

## Production MD at a Glance

Every production run in HyresBuilder follows the same four-phase execution pattern. A **driver script** (one of the `run_latest*.py` scripts) parses command-line arguments, delegates system assembly to `utils.setup()`, then steps the OpenMM `Simulation` through minimization → equilibration → production while a battery of reporters writes trajectories, logs, and checkpoints. This separation means the force-field engine is identical across all system types — only the driver script and the setup entry point change.

```mermaid
flowchart LR
    A["CLI args\n(c/p/o/t/b/s/e/m)"] --> B["utils.setup(params)\n7-stage assembly"]
    B --> C["XML serialize\nsystem snapshot"]
    C --> D["Energy\nminimization"]
    D --> E["Equilibration\ndt = 0.0001–0.001 ps"]
    E --> F["Attach reporters\nDCD/XTC · PDB · log · chk"]
    F --> G["Production\ndt = 0.008 ps"]
    G --> H["Final checkpoint"]
    H -.->|"interrupt"| I["run_resume.py\nloadCheckpoint + append"]
    I --> G
```

The diagram shows how the flow works: `setup()` returns a ready `(system, sim)` tuple, the system is serialized to XML for inspection, and the three dynamic phases run sequentially against the same context. The dashed path is the recovery route — production phase state survives in the checkpoint file and can be continued with the dedicated resume script.

Sources: [run_latest.py](/scripts/run_latest.py#L59-L95), [run_resume.py](/scripts/run_resume.py#L51-L77), [utils.py](/HyresBuilder/utils.py#L201-L267)

## Choosing the Right Driver Script

All five driver scripts share the same execution skeleton; they differ in which setup entry point they call and which extra force-field parameters they inject. Pick the script that matches your system composition:

| Script | Setup entry point | Extra parameter | Target system |
|---|---|---|---|
| `run_latest.py` | `utils.setup()` | — | HyRes protein + iConRNA mixed (default) |
| `run_resume.py` | `utils.setup()` + `loadCheckpoint()` | `-r/--chk` | Continue an interrupted run |
| `run_latest_Mg.py` | `utils.setup()` | `params.lmd` | RNA systems with Mg²⁺ |
| `run_latest_rG4s.py` | `utils.rG4s_setup(GG=...)` | `-g/--GG` | G-quadruplex RNA |
| `run_latest_Metabolite.py` | `utils.setup(modification=mod)` | metabolite forces | Systems containing metabolites |

The metabolite variant is structurally identical to the default script except that it wraps `modify_metabolite(...)` into a callable and passes it through the `modification` hook — the canonical extension mechanism shared by all setup functions.

Sources: [run_latest.py](/scripts/run_latest.py#L59-L59), [run_resume.py](/scripts/run_resume.py#L28-L33), [run_latest_Mg.py](/scripts/run_latest_Mg.py#L47-L59), [run_latest_rG4s.py](/scripts/run_latest_rG4s.py#L28-L72), [run_latest_Metabolite.py](/scripts/run_latest_Metabolite.py#L59-L62), [utils.py](/HyresBuilder/utils.py#L241-L246)

## Command-Line and Script Parameters

### CLI arguments (shared by all driver scripts)

All scripts expose an identical `argparse` interface. The two truly required inputs are the coarse-grained coordinate file and its PSF topology; everything else has a physical default:

| Flag | Default | Meaning |
|---|---|---|
| `-c/--pdb` | `conf.pdb` | Input CG coordinate file |
| `-p/--psf` | `conf.psf` | Input CHARMM PSF topology |
| `-o/--out` | `system` | Prefix for all outputs (`.dcd/.xtc`, `.pdb`, `.log`, `.chk`, `.xml`) |
| `-t/--temp` | `303` K | Temperature |
| `-b/--box` | — | Box edges in nm; one value = cubic, three = orthorhombic |
| `-s/--salt` | `150.0` mM | NaCl ionic strength |
| `-e/--ens` | `NVT` | Ensemble: `NPT`, `NVT`, or `non` |
| `-m/--Mg` | `0.0` mM | Mg²⁺ concentration |
| `-r/--chk` (resume only) | `None` | Checkpoint file to resume from |

Note that `-b` is not optional in practice: without it, `params.box` is `None` and any `NPT`/`NVT` setup will fail when it tries to read box lengths. The `non` ensemble is the only mode that ignores the box.

Sources: [run_latest.py](/scripts/run_latest.py#L20-L29), [run_resume.py](/scripts/run_resume.py#L20-L29), [run_latest_rG4s.py](/scripts/run_latest_rG4s.py#L28-L29), [simulation.rst](/docs/source/simulation.rst#L22-L53)

### Hard-coded simulation parameters (edit in-script)

These live at the top of each driver script rather than on the command line — tuning a run means editing the script:

| Parameter | `run_latest.py` | `run_resume.py` | `run_latest_rG4s.py` | Role |
|---|---|---|---|---|
| `dt_equil` | 0.0001 ps | — | 0.0001 ps | Equilibration time step |
| `dt_prod` | 0.008 ps | 0.008 ps | **0.004 ps** | Production time step |
| `equil_step` | 10,000 | — | 10,000 | Equilibration length |
| `prod_step` | 1.25 × 10⁹ | 2.5 × 10⁸ | 2.5 × 10⁸ | Production length |
| `log_freq` | 1,250 | 1,250 | 1,250 | Log write interval |
| `traj_freq` | 25,000 | 5,000 | 5,000 | Trajectory frame interval |
| `pdb_freq` | 1.25 × 10⁷ | 1.25 × 10⁷ | 1.25 × 10⁷ | PDB snapshot interval |
| `chk_freq` | 125,000 | 125,000 | 125,000 | Checkpoint interval |
| `pressure` | 1 atm | 1 atm | 1 atm | NPT barostat target |
| `friction` | 0.1 ps⁻¹ | 0.1 ps⁻¹ | 0.1 ps⁻¹ | Langevin friction |
| `er_ref` | 60.0 | 60.0 | 60.0 | Reference dielectric |
| `gpu_id` | `"0"` | `"0"` | `"0"` | CUDA device index |

The rG4s script is deliberately more conservative — its production step is 4 fs rather than 8 fs, reflecting the stiffer bonded network of the G-quadruplex force field. The friction value of 0.1 ps⁻¹ is characteristic of coarse-grained Langevin dynamics, where the solvent bath doubles as the thermostat and momentum sink.

Sources: [run_latest.py](/scripts/run_latest.py#L32-L47), [run_resume.py](/scripts/run_resume.py#L37-L49), [run_latest_rG4s.py](/scripts/run_latest_rG4s.py#L33-L46), [simulation.rst](/docs/source/simulation.rst#L56-L104)

## Inside `utils.setup()`: The Seven-Stage System Assembly

Calling `utils.setup(params)` executes a documented seven-stage pipeline that turns a `params` namespace into a production-ready OpenMM context. Understanding these stages matters because several run-time behaviors (box validation, dielectric scaling, precision) are decided here, not in the driver script:

1. **Parse parameters** — extracts `pdb`, `psf`, `temp`, `salt` (converted mM → M), `lmd` (defaulting to 0 via `getattr`), `ens`, `dt`, `er_ref`, `pressure`, `friction`, `gpu_id`.
2. **Configure PBC** — expands 1 or 3 box values into `Vec3` lattice vectors; rejects `lmd ≠ 0` combined with the `non` ensemble ("Mg ion cannot be run in non-periodic system").
3. **Compute solution-condition parameters** — temperature-scaled dielectric `er = cal_er(T) · er_ref/77.6`, Debye-Hückel length `dh = cal_dh(c_ion, T)`, and `lmd`, packed into a `DH_params` dict.
4. **Load force field files** — five `CharmmParameterSet` inputs: Protein, RNA, DNA, AGs, and Metabolite top/param pairs resolved from the installed package.
5. **Import coordinates/topology** — `PDBFile` + `CharmmPsfFile`; periodic systems get `setBox` + periodic box vectors on both topology and system.
6. **Build the custom force field** — `buildSystem(psf, system, DH_params, modification=...)` attaches the HyRes/iConRNA custom forces on top of the base `psf.createSystem(...)` output (cutoff 1.2 nm, switch from 1.1 nm, `constraints=HBonds`).
7. **Attach dynamics** — `MonteCarloBarostat` (NPT only, applied every 25 steps), `LangevinIntegrator`, CUDA platform with **mixed precision**, then `setPositions` + `setVelocitiesToTemperature`.

```mermaid
flowchart TD
    P["params namespace"] --> S1["1. Parse"]
    S1 --> S2{"2. PBC?\nens = NPT/NVT"}
    S2 -->|yes| B["Box vectors\n(a, b, c)"]
    S2 -->|non| NP["CutoffNonPeriodic"]
    S1 --> S3["3. er · dh · lmd\nDH_params dict"]
    S3 --> S4["4. CharmmParameterSet\n5 FF bundles"]
    S4 --> S5["5. PDBFile + CharmmPsfFile"]
    B --> S6
    NP --> S6["6. buildSystem\n+ modification hook"]
    S6 --> S7{"7. Ensemble"}
    S7 -->|NPT| BAR["MonteCarloBarostat\n1 atm, freq 25"]
    S7 -->|NVT| INT
    BAR --> INT["LangevinIntegrator\nCUDA · mixed precision"]
    INT --> OUT["(system, sim)\npositions + velocities ready"]
```

The function returns `(system, sim)` with velocities already drawn at the target temperature — the driver scripts never touch particle initialization.

> [!TIP]
> Setup functions for other system flavors swap out stage 6 and the integrator class: `rG4s_setup` calls `rG4sSystem` and adds the `GG` G-G pairing strength to `DH_params` and uses `LangevinMiddleIntegrator`; the Mg path calls `buildMgSystem`; `iConDNA_setup` calls `iConDNASystem`. The original `iConRNA_setup` uses the wider non-mixed cutoff pair (1.8 nm cutoff / 1.6 nm switch) and legacy `top_RNA.inp` files. If a run misbehaves, check which integrator/cutoff family your setup entry point actually uses before adjusting time steps.

Sources: [utils.py](/HyresBuilder/utils.py#L201-L267), [utils.py](/HyresBuilder/utils.py#L269-L321), [utils.py](/HyresBuilder/utils.py#L323-L356), [utils.py](/HyresBuilder/utils.py#L358-L378), [utils.py](/HyresBuilder/utils.py#L560-L596), [utils.py](/HyresBuilder/utils.py#L612-L619), [utils.py](/HyresBuilder/utils.py#L728-L752), [utils.py](/HyresBuilder/utils.py#L897-L920), [utils.py](/HyresBuilder/utils.py#L1076-L1077)

## Ensemble Selection and Periodic Boundaries

The `-e` flag selects one of three thermodynamic environments, and the setup stage branches on it for both the nonbonded method and the barostat:

| Ensemble | Nonbonded method | Barostat | Box required | Typical use |
|---|---|---|---|---|
| `NPT` | `CutoffPeriodic` | `MonteCarloBarostat` every 25 steps | Yes (1 or 3 values) | Bulk condensates at fixed density behavior |
| `NVT` | `CutoffPeriodic` | None | Yes (1 or 3 values) | Slabs, films, fixed-volume condensate studies |
| `non` | `CutoffNonPeriodic` | None | No | Single chains, gas-phase/infinite-dilution reference |

Box specification is deliberately minimal: `-b 10` gives a 10 × 10 × 10 nm cube; `-b 15 15 50` gives an orthorhombic slab (the documented condensate geometry). One hard guard exists at this stage: Mg²⁺ charge scaling (`lmd ≠ 0`) with `ensemble='non'` terminates with an error, because the Debye-Hückel treatment of phosphate–Mg interactions presupposes periodicity.

Sources: [utils.py](/HyresBuilder/utils.py#L284-L304), [utils.py](/HyresBuilder/utils.py#L339-L352), [utils.py](/HyresBuilder/utils.py#L360-L369), [simulation.rst](/docs/source/simulation.rst#L160-L176)

## Execution Phases: Minimization, Equilibration, Production

After setup, the driver script serializes the system to `<out>.xml` and prints a force inventory (name + force group for every force in the system) — a quick sanity check that your custom forces and modification hooks actually landed. Then the three dynamic phases run in sequence:

**Phase 1 — Minimization.** Up to 500,000 iterations at a 0.01 kJ/mol tolerance, with potential energy printed before and after as a build-sanity indicator. A system that minimizes to a reasonable energy relative to its size is usually safe to heat.

**Phase 2 — Equilibration.** 10,000 steps at the small equilibration time step. This is where fragile starting geometries — freshly built helices, packed condensates, converted all-atom structures — relax without blowing up. The in-script comment is explicit: *for bad configuration, use 0.0001 ps*.

**Phase 3 — Production.** Reporters are attached *after* equilibration completes, so neither phase contaminates the trajectory. The integrator's step size is then switched to `dt_prod` on the live context (`sim.integrator.setStepSize(dt_prod)`) and the production step count executes.

This **two-timestep ramp** (0.1 fs equilibration → 8 fs production) is the central stability idiom of these scripts: identical `Simulation` object, same context, only the integrator's step size changes at the phase boundary.

| Output file | Reporter | Written | Contents |
|---|---|---|---|
| `<out>.xml` | manual `XmlSerializer` | at setup, before dynamics | Full serialized system (inspect all force parameters) |
| `<out>.log` | `StateDataReporter` | every 1,250 steps | Step, progress, temperature, total energy, speed |
| `<out>.dcd` | `DCDReporter` | every 25,000 steps | Main trajectory (swap for `XTCReporter` on the adjacent line) |
| `<out>.pdb` | `PDBReporter` | every 12.5 × 10⁶ steps | Sparse full snapshots for visualization |
| `<out>.chk` | `CheckpointReporter` + final `saveCheckpoint` | every 125,000 steps and at exit | Restart state |

Both trajectory and checkpoint cadence are production-oriented: at 8 fs steps, DCD frames land every 200 ps and checkpoints every 1 ns, bounding your maximum loss on a crash to about a nanosecond.

> [!TIP]
> Force inventory printing (`for force in system.getForces()`) immediately after setup is your primary debugging instrument — every custom HyRes force (bonded tables, Debye-Hückel electrostatics, stacking terms) appears here with its force group. If a restraint or modification force is missing from this list, it was never added; if it appears, force-group-based energy decomposition becomes possible during analysis.

Sources: [run_latest.py](/scripts/run_latest.py#L66-L95), [run_latest.py](/scripts/run_latest.py#L33-L40), [run_latest_Mg.py](/scripts/run_latest_Mg.py#L86-L100), [simulation.rst](/docs/source/simulation.rst#L108-L155), [simulation.rst](/docs/source/simulation.rst#L206-L224)

## Resuming Interrupted Runs

`run_resume.py` reconstructs a running simulation from a checkpoint without repeating minimization or equilibration. Its flow has three defining characteristics:

1. **Checkpoint resolution and validation** — the checkpoint path comes from `-r` or defaults to `<out>.chk`; a missing file raises `FileNotFoundError` immediately, before any expensive setup.
2. **Rebuild-then-restore** — `utils.setup(params)` is called exactly as in a fresh run (the system, forces, and context must exist in memory before state can be restored), and then `sim.loadCheckpoint(chk_file)` overwrites positions, velocities, and integrator state.
3. **Append-mode reporting** — the XTC reporter, `StateDataReporter`, and checkpoint reporter are all constructed with `append=True`, so trajectory frames, log lines, and checkpoint rotation continue seamlessly from where the interrupted run stopped. The equilibration timestep and minimization are skipped entirely; `params.dt` is set to `dt_prod` from the start.

The critical operational constraint is **parameter identity**: the checkpoint stores dynamical state, but the forces are rebuilt from your current CLI arguments. Re-running with a different `-b` box, `-s` salt, `-t` temperature, or `lmd` produces a system whose energy function differs from the one that generated the checkpoint — the state will load, but the physics will have silently changed. Keep a record of the original invocation (the `<out>.xml` and `<out>.log` from the first run serve this purpose).

Sources: [run_resume.py](/scripts/run_resume.py#L32-L49), [run_resume.py](/scripts/run_resume.py#L51-L57), [run_resume.py](/scripts/run_resume.py#L63-L77)

## Adapting Runs to Specialized Systems

### Mg²⁺-containing RNA systems

`run_latest_Mg.py` adds one line of physics: the Mg²⁺–phosphate charge-scaling factor `lmd`, which must be computed before setup. Two supported strategies are documented in the script itself:

- **Well-defined systems** (analogous to the published PNAS protocol): `lmd = utils.nMg2lmd(params.Mg, params.temp, RNA='rA')` — Hill-function fits are bundled for `rA`, `rU`, and `CAG` sequence contexts.
- **Rough estimation**: `lmd = utils.estimate_lmd(params.salt, params.Mg, RNA_length, RNA_Rg, params.temp)` — an empirical Mg-association model requiring chain length and radius of gyration.

The Mg execution path uses `buildMgSystem` and `LangevinMiddleIntegrator` in its dedicated setup function, with a slightly larger equilibration step (0.001 ps) than the default script.

### G-quadruplex runs

`run_latest_rG4s.py` exposes `-g/--GG` (default 3.0 kcal/mol) to tune G–G pair interaction strength, forwards it to `utils.rG4s_setup(params, GG=params.GG)`, and halves the production timestep to 4 fs. The rG4s setup loads the dedicated `param_rG4s.inp` alongside RNA topology (covered in depth in [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension)).

### Metabolite-containing systems

`run_latest_Metabolite.py` demonstrates the canonical `modification` hook pattern: define a function taking the `System`, and pass it through setup:

```python
def mod(system):
    modify_metabolite(CharmmPsfFile(params.psf), system)

system, sim = utils.setup(params, modification=mod)
```

The hook is invoked inside stage 6 after all built-in forces — this is also the pattern for any custom force of your own ([Extensibility & Modification Hooks](29-extensibility-and-modification-hooks)).

### Post-setup force edits

If you modify forces *after* `setup()` returns (rather than through the hook), you must call `sim.context.reinitialize(preserveState=True)` for the changes to take effect — both the scripts' inline docstrings and the official docs call this out as a required follow-up line.

Sources: [run_latest_Mg.py](/scripts/run_latest_Mg.py#L47-L59), [utils.py](/HyresBuilder/utils.py#L145-L181), [utils.py](/HyresBuilder/utils.py#L897-L920), [run_latest_rG4s.py](/scripts/run_latest_rG4s.py#L28-L72), [run_latest_Metabolite.py](/scripts/run_latest_Metabolite.py#L59-L67), [run_latest.py](/scripts/run_latest.py#L48-L64), [simulation.rst](/docs/source/simulation.rst#L180-L202)

## Troubleshooting Common Failures

| Symptom | Root cause | Fix |
|---|---|---|
| Crash (NaN / explosion) during early equilibration | Fragile starting geometry | Keep `dt_equil = 0.0001 ps` (the script's documented fallback); lengthen `equil_step` |
| `Error: Mg ion cannot be run in non-periodic system.` | `-e non` combined with nonzero `lmd` | Use `NVT`/`NPT`, or run without Mg |
| `Error: You must provide either one or three values for box.` | `-b` with 2 values, or omitted for NPT/NVT | Pass one (cubic) or three (orthorhombic) values |
| `FileNotFoundError: Checkpoint file ... not found` | Resume path wrong, or first run never saved | Verify `-r` path and `<out>.chk` existence |
| Modified force has no effect | System changed after context creation | Add `sim.context.reinitialize(preserveState=True)` after edits |
| Wrong trajectory format | DCD vs XTC choice | Toggle the commented reporter lines (docs note: comment `DCDReporter`, uncomment `XTCReporter`) |
| Resumed run behaves physically differently | CLI params differ from original run | Re-run resume with identical `-b/-s/-t` and `lmd`; compare `<out>.xml` |

Sources: [utils.py](/HyresBuilder/utils.py#L284-L304), [utils.py](/HyresBuilder/utils.py#L296-L303), [run_resume.py](/scripts/run_resume.py#L32-L35), [run_latest.py](/scripts/run_latest.py#L33-L33), [simulation.rst](/docs/source/simulation.rst#L221-L224), [simulation.rst](/docs/source/simulation.rst#L196-L202)

## Where to Go Next

Production execution sits in the middle of the simulation workflow. Natural continuations, in the order most projects encounter them:

- Before production: if your starting structure is fragile, apply the dedicated gentle-relaxation protocol in [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation), and pin reference regions with [Positional & Domain Restraints](22-positional-and-domain-restraints).
- During system assembly: the upstream construction of what `setup()` consumes is detailed in [System Setup Pipeline](19-system-setup-pipeline), with the underlying force construction in [Custom OpenMM Force Construction](14-custom-openmm-force-construction) and electrostatics parameters in [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions).
- After production: turn trajectories into free energies with [Umbrella Sampling Workflow](25-umbrella-sampling-workflow) and [WHAM PMF Computation](26-wham-pmf-computation), or convert back to all-atom detail via [Backmapping & Analysis Scripts](27-backmapping-and-analysis-scripts).