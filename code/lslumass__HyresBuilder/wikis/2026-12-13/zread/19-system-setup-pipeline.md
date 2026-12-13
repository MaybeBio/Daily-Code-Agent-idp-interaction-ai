

The **System Setup Pipeline** is the assembly line that converts a prepared coarse-grained structure pair — a CG coordinate file (`.pdb`) and a CHARMM topology file (`.psf`) — into a fully initialized, GPU-ready OpenMM simulation `(system, sim)`. This page walks through the entire workflow end-to-end: the seven-stage `utils.setup` assembly sequence, the custom force-field substitution performed by `buildSystem`, ensemble and platform configuration, and the driver-script contract that takes the assembled system through minimization and equilibration into production. Deep force-field mathematics, relaxation protocols, and restraint schemes are deliberately out of scope here and are linked where relevant.

Sources: [utils.py](/HyresBuilder/utils.py#L1-L9), [run_demo.py](/scripts/run_demo.py#L1-L6)

## Pipeline at a Glance

The pipeline has three cognitive phases: **structure preparation** (upstream builders produce the PDB/PSF pair), **system assembly** (a seven-stage sequence inside `utils.setup` that returns `(system, sim)`), and **simulation staging** (minimization → equilibration → production in a driver script such as `scripts/run_demo.py`). The module docstring in `utils.py` explicitly documents the two setup functions as sharing "the same seven-stage pipeline — parse parameters, configure PBC, compute force field parameters, load topology files, import PSF/PDB, build the custom force field, attach the integrator and barostat" (the notation below: `-->` is data flow between stages; `subgraph` groups one phase).

```mermaid
flowchart TD
    subgraph P["Phase 1 — Structure Preparation (upstream builders)"]
        SEQ["Sequence or all-atom PDB"] --> PB["PeptideBuilder / iConBuilder<br/>or Convert2CG at2cg"]
        PB --> CGPDB["CG coordinates: conf.pdb"]
        CGPDB --> GP["GenPsf.genpsf<br/>(segment IDs + terminus charges)"]
        GP --> PSF["CHARMM topology: conf.psf"]
    end
    subgraph S["Phase 2 — utils.setup: Seven-Stage Assembly"]
        PSF --> ST1["1. Parse params namespace"]
        ST1 --> ST2["2. PBC / box vectors"]
        ST2 --> ST3["3. Solution conditions:<br/>cal_er · cal_dh · lmd"]
        ST3 --> ST4["4. load_ff → CharmmParameterSet"]
        ST4 --> ST5["5. Import PDB+PSF<br/>psf.createSystem"]
        ST5 --> ST6["6. buildSystem force substitution"]
        ST6 --> ST7["7. Barostat + Langevin +<br/>CUDA context, positions, velocities"]
    end
    ST7 --> OUT["(system, sim) tuple"]
    subgraph D["Phase 3 — Driver Script Staging"]
        OUT --> MIN["Energy minimization<br/>≤ 500,000 iterations"]
        MIN --> EQ["Equilibration<br/>10,000 steps at 0.0001 ps"]
        EQ --> PROD["Production + reporters"]
    end
```

Sources: [utils.py](/HyresBuilder/utils.py#L44-L56), [utils.py](/HyresBuilder/utils.py#L201-L215)

## Phase 1 — Structure Prerequisites: The PDB + PSF Contract

`utils.setup` consumes exactly two files, and both must already be in coarse-grained HyRes/iConRNA representation. The coordinate file is produced either **de novo** from sequence (via `PeptideBuilder.build_peptide(name, sequence)`) or **by conversion** from an all-atom structure (via `Convert2CG.at2cg`, which maps sidechains to CB–CF beads for protein and nucleotides to P/C1/C2/NA–ND beads for RNA and DNA). The topology file is produced by `GenPsf.genpsf(pdb, psf, terminal="neutral"|"charged")`, which splits the input PDB into per-chain files, detects molecule types from residue names, assigns four-character segment IDs (`P001`, `R001`, `D001`, `I001`, …), registers each chain with `psfgen` using the appropriate bundled topology, and writes the PSF.

| Input artifact | Produced by | Role in the pipeline |
|---|---|---|
| CG `.pdb` | `PeptideBuilder` (from sequence) or `Convert2CG.at2cg` (from all-atom) | Initial positions for `sim.context.setPositions` |
| CG `.psf` | `GenPsf.genpsf` via `psfgen` | Bond/angle/dihedral lists + atom typing consumed by `CharmmPsfFile` and `CharmmParameterSet` |
| `terminal` state | `GenPsf.set_terminus` | Neutral vs. charged termini, decided at build time |

The builders are documented in detail elsewhere — see [Peptide Building from Sequence](9-peptide-building-from-sequence), [All-Atom to CG Conversion](11-all-atom-to-cg-conversion), and [PSF Generation & Segment IDs](12-psf-generation-and-segment-ids). For this page, the contract that matters is simply: **one CG PDB, one matching PSF, termini already resolved**.

Sources: [GenPsf.py](/HyresBuilder/GenPsf.py#L11-L19), [GenPsf.py](/HyresBuilder/GenPsf.py#L21-L39), [Convert2CG.py](/HyresBuilder/Convert2CG.py#L26-L42), [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L216-L224)

## Phase 2 — The Seven Stages of `utils.setup`

`setup(params, modification=None)` is the primary entry point: it accepts a parameter namespace and an optional modification hook, and returns `(system, sim)` with positions set from the PDB and velocities drawn at temperature `T`. The function's docstring enumerates the seven stages, which the implementation follows with numbered comment banners.

### Stage 1 — Parameter Parsing

The first block unpacks the `params` namespace. Everything downstream is derived from these eleven attributes, so this table doubles as the full calling contract for `setup`:

| Attribute | Type | Meaning |
|---|---|---|
| `pdb`, `psf` | `str` | Input coordinate and topology file paths |
| `temp` | `float` | Temperature in Kelvin |
| `salt` | `float` | NaCl concentration in mM (converted internally to M: `c_ion = salt/1000`) |
| `lmd` | `float` | Mg²⁺–RNA charge-scaling factor; retrieved via `getattr(params, "lmd", 0)` so it is optional and defaults to 0 |
| `ens` | `str` | Ensemble: `'NPT'`, `'NVT'`, or `'non'` (non-periodic) |
| `box` | `list[float]` | Box dimensions in nm — one value (cubic) or three (orthorhombic) |
| `dt` | `Quantity` | Integration time step |
| `er_ref` | `float` | Reference dielectric used to rescale the temperature-dependent dielectric |
| `pressure` | `Quantity` | Pressure for the NPT barostat |
| `friction` | `Quantity` | Langevin friction coefficient |
| `gpu_id` | `str` | CUDA device index |

Sources: [utils.py](/HyresBuilder/utils.py#L217-L239), [utils.py](/HyresBuilder/utils.py#L269-L282)

### Stage 2 — PBC and Box Configuration

For periodic ensembles (`NPT`/`NVT`), the box list is validated to contain either one value (replicated to `lx=ly=lz`) or exactly three; orthogonal box vectors are then constructed as `Vec3(lx,0,0)`, `Vec3(0,ly,0)`, `Vec3(0,0,lz)`. A hard guard rejects Mg²⁺ in non-periodic systems (`lmd != 0` with `ens == 'non'` exits immediately), and any ensemble string outside the three valid choices terminates setup.

Sources: [utils.py](/HyresBuilder/utils.py#L284-L304)

### Stage 3 — Solution-Condition Parameters

Three helper functions translate experimental conditions into the electrostatic parameters the force field consumes: `cal_er(T)` fits the water dielectric to a cubic polynomial (`87.74 − 0.4008·Td + 9.398e-4·Td² − 1.41e-6·Td³`); `cal_dh(c_ion, T)` computes the Debye–Hückel screening length from the Bjerrum length (`16710/(er·T)` nm); and `lmd` scales Mg²⁺–phosphate interactions (empirical converters `estimate_lmd` and `nMg2lmd` map Mg²⁺ concentrations onto it via Hill functions). The rescaled dielectric is `er = cal_er(T) · er_ref/77.6`, and the three values are packed into the `DH_params` dictionary — the single argument that carries solution chemistry into `buildSystem`.

| Helper | Signature | Output |
|---|---|---|
| `cal_er` | `(T)` | Temperature-dependent relative dielectric constant |
| `cal_dh` | `(c_ion, T)` | Debye–Hückel screening length (`unit.nanometer`) |
| `estimate_lmd` | `(cNa, cMg, length, Rg, T)` | `lmd` from chain length + radius of gyration |
| `nMg2lmd` | `(cMg, T, …, RNA='rA')` | `lmd` from Hill-function fits for rA, rU, CAG, or custom RNA |

The full physics of these terms belongs to [Debye-Hückel Electrostatics & Solution Conditions](15-debye-huckel-electrostatics-and-solution-conditions); here we only note that stage 3 is where they are computed.

Sources: [utils.py](/HyresBuilder/utils.py#L306-L321), [utils.py](/HyresBuilder/utils.py#L184-L195), [utils.py](/HyresBuilder/utils.py#L145-L181)

### Stage 4 — Force Field File Loading

Stage 4 calls `load_ff` five times — for `'Protein'`, `'RNA'`, `'DNA'`, `'AGs'`, and `'Metabolite'` — and constructs a single `CharmmParameterSet` from all ten `.inp` files. `load_ff` resolves paths through `importlib.resources` inside the installed package, so no manual path management is needed regardless of installation location. Note that the parameter set passed to `createSystem` in this function combines the RNA, protein, AGs (antibiotics), and metabolite topologies; the DNA files are loaded but not included in this particular set, while specialized setups (below) compose them differently.

Sources: [utils.py](/HyresBuilder/utils.py#L323-L330), [utils.py](/HyresBuilder/utils.py#L77-L143)

### Stage 5 — Coordinate/Topology Import and `createSystem`

The PDB and PSF are loaded via OpenMM's `PDBFile` and `CharmmPsfFile`, then `psf.createSystem` generates the *stock* OpenMM system. Nonbonded treatment branches on ensemble: `CutoffNonPeriodic` for `'non'`, or `CutoffPeriodic` preceded by `psf.setBox`, `top.setPeriodicBoxVectors`, and `system.setDefaultPeriodicBoxVectors` for `NPT`/`NVT`. The fixed nonbonded geometry is a 1.2 nm cutoff with a switch function starting at 1.1 nm, and `constraints=HBonds` (which in a CG model primarily preserves bond lengths involving explicit backbone hydrogens).

Sources: [utils.py](/HyresBuilder/utils.py#L331-L352), [utils.py](/HyresBuilder/utils.py#L307-L308)

### Stage 6 — Custom Force Field Construction

A single line hands the stock system to the force-field engine: `system = buildSystem(psf, system, DH_params, modification=modification)`. This call *replaces* the standard `HarmonicAngleForce` and *reworks* the `NonbondedForce` with the HyRes/iConRNA interaction set; the details are the next section's subject.

Sources: [utils.py](/HyresBuilder/utils.py#L354-L356), [FFs.py](/HyresBuilder/FFs.py#L68-L134)

### Stage 7 — Integrator, Platform, and Context Initialization

The final stage attaches thermodynamic machinery and boots the simulation: a `MonteCarloBarostat(pressure, temperature, 25)` is added only for `NPT` (with a 25-step application interval); a `LangevinIntegrator(temperature, friction, dt)` is always created; the `CUDA` platform is selected with `'Precision': 'mixed'` and the requested `DeviceIndex`; and the `Simulation` object is constructed, positioned from the PDB, and velocity-seeded at temperature. The function then returns `(system, sim)` — a simulation that is one `sim.minimizeEnergy()` call away from being stable.

Sources: [utils.py](/HyresBuilder/utils.py#L358-L378)

## Inside `buildSystem` — Force Substitution

The module docstring in `FFs.py` documents the substitution precisely: `buildSystem` "replaces the standard OpenMM force terms generated from a CHARMM PSF/parameter file with the custom interactions that define the HyRes protein and iConRNA coarse-grained models," removing the original `NonbondedForce` and `HarmonicAngleForce` afterward. It first validates that `DH_params` contains all three required keys (`dh`, `lmd`, `er`), raising `ValueError` on any missing one, then locates the `NonbondedForce`, `HarmonicAngleForce`, `PeriodicTorsionForce`, and NBFIX `CustomNonbondedForce` by name before registering six new force terms in a fixed order.

| Order | Force term | OpenMM class | Purpose |
|---|---|---|---|
| 1 | Restricted Bending (ReB) angles | `CustomAngleForce` | Sine-stabilized angle potential; `kReB = 2` for RNA backbone and CA–CB angles, `0` (plain harmonic) otherwise |
| 2 | Debye–Hückel electrostatics | `CustomNonbondedForce` | Screened charges with configurable `dh`, `er`, and protein–RNA scaling `lmd` |
| 3 | 1–4 nonbonded corrections | `CustomBondForce` | LJ + electrostatic terms sourced from the `NonbondedForce` exception list |
| 4 | Backbone hydrogen bonds | `CustomHbondForce` | N–H···O donor–acceptor pairs; proline excluded as donor |
| 5 | RNA base stacking | `CustomCentroidBondForce` | Consecutive-base centroid potential with residue-pair-specific wells |
| 6 | RNA base pairing | `CustomHbondForce` ×3 | A–U, C–G Watson–Crick plus G–U wobble with angular gating |

```mermaid
flowchart LR
    subgraph B["createSystem output (stock)"]
        HA["HarmonicAngleForce"]
        NB["NonbondedForce"]
        PT["PeriodicTorsionForce"]
    end
    subgraph A["after buildSystem"]
        REB["ReBAngleForce"]
        DH["DH electrostatics<br/>(CustomNonbondedForce)"]
        F14["1-4 corrections<br/>(CustomBondForce)"]
        HB["Backbone H-bonds<br/>(CustomHbondForce)"]
        STK["Base stacking<br/>(CustomCentroidBondForce)"]
        BP["Base pairing ×3<br/>(CustomHbondForce)"]
    end
    HA -- "replaced by" --> REB
    NB -- "charges/exceptions reused" --> DH
    NB -- "exception list" --> F14
    NB -- "ultimately removed" --> NBX["LJ w/ NBFIX (renamed, dropped)"]
```

After all forces are added, each one is assigned a **unique force-group index** (0, 1, 2, …) in registration order, enabling per-force energy decomposition during analysis via `Context.getState(getEnergy=True, groups={i})`.

> [!TIP]
> The `modification` callable passed to `setup` is executed *inside* `buildSystem`, after all built-in forces are registered but *before* `NonbondedForce` is removed. This timing is why the driver script notes that changes applied after setup require `sim.context.reinitialize(preserveState=True)` — forces injected through the hook are part of the initial context build and need no reinitialization, while anything you add afterwards does.

Sources: [FFs.py](/HyresBuilder/FFs.py#L1-L66), [FFs.py](/HyresBuilder/FFs.py#L132-L150), [run_demo.py](/scripts/run_demo.py#L46-L60)

## Ensemble and Platform Configuration

The ensemble choice threads through three pipeline stages — box construction (stage 2), nonbonded method (stage 5), and barostat attachment (stage 7) — so it is worth seeing the complete decision matrix:

| Ensemble | Periodic | Nonbonded method | Barostat | Box required | Mg²⁺ (`lmd`) allowed |
|---|---|---|---|---|---|
| `NPT` | Yes | `CutoffPeriodic` | Yes (`MonteCarloBarostat`, 1 atm, interval 25) | Yes (1 or 3 values) | Yes |
| `NVT` | Yes | `CutoffPeriodic` | No | Yes (1 or 3 values) | Yes |
| `non` | No | `CutoffNonPeriodic` | No | No | **No — hard error** |

All three ensembles share the same Langevin thermostat and the CUDA platform in mixed precision (`{'Precision': 'mixed', 'DeviceIndex': gpu_id}`), which is the configuration used throughout the repository's setup functions.

Sources: [utils.py](/HyresBuilder/utils.py#L284-L304), [utils.py](/HyresBuilder/utils.py#L340-L349), [utils.py](/HyresBuilder/utils.py#L360-L374)

## Phase 3 — The Driver Script Contract: `run_demo.py`

`scripts/run_demo.py` is the repository's canonical, self-contained driver: it parses eight CLI flags, invokes `utils.setup`, and stages minimization → equilibration → production with reporters. The quickstart notebook uses exactly this script, guaranteeing that the simulation "matches the published, benchmarked HyRes setup."

### CLI Interface

| Flag | Default | Description |
|---|---|---|
| `-c`, `--pdb` | `conf.pdb` | Input CG coordinate file |
| `-p`, `--psf` | `conf.psf` | Input CHARMM PSF topology |
| `-o`, `--out` | `system` | Prefix for all outputs (`.xtc`, `.pdb`, `.log`, `.chk`, `.xml`) |
| `-t`, `--temp` | `303` | Temperature in Kelvin |
| `-b`, `--box` | — | Box dimensions in nm (one or three values) |
| `-s`, `--salt` | `150.0` | NaCl concentration in mM |
| `-e`, `--ens` | `NVT` | `NPT`, `NVT`, or `non` |
| `-m`, `--Mg` | `0.0` | Mg²⁺ concentration in mM |

Sources: [run_demo.py](/scripts/run_demo.py#L17-L45), [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L248-L253)

### Timing Constants and Simulation Stages

The script sets its simulation clock at the top and then executes the staging sequence. Immediately after `utils.setup` returns, the fully assembled `System` is serialized to `<out>.xml` via `XmlSerializer` — a portable, inspectable record of every force and parameter — and each registered force is echoed to the console with its force group.

| Constant | Value | Role |
|---|---|---|
| `dt_equil` | `0.0001 ps` | Small step for equilibrating bad configurations |
| `dt_prod` | `0.008 ps` | Production time step |
| `equil_step` | `10,000` | Equilibration steps (≈1 ps) |
| `prod_step` | `12,500,000` | Production steps (≈100 ns at 0.008 ps) |
| `log_freq` | `1,250` | Log entries |
| `traj_freq` | `50,000` | XTC trajectory frames |
| `pdb_freq` | `12,500,000` | PDB snapshots |
| `chk_freq` | `125,000` | Checkpoint saves |

```mermaid
flowchart TD
    A["utils.setup returns (system, sim)"] --> B["Serialize system XML<br/>+ print force groups"]
    B --> C["Minimization<br/>maxIterations=500,000, tol=0.01<br/>(energy printed before/after)"]
    C --> D["Equilibration: 10,000 steps<br/>at dt_equil = 0.0001 ps"]
    D --> E["Attach reporters:<br/>PDB, XTC, StateData log, Checkpoint"]
    E --> F["Set integrator step to dt_prod = 0.008 ps"]
    F --> G["Production: 12,500,000 steps"]
    G --> H["sim.saveCheckpoint + finished"]
```

The staging sequence — minimization with `maxIterations=500,000` and `tolerance=0.01`, a 10,000-step equilibration at the cautious small step, reporter attachment, then the step-size switch to `dt_prod` for production — is the transition point into [Running Production MD](20-running-production-md). Note that this script equilibrates *without* a soft-core protocol; configurations that are too distorted for a direct 0.1 fs equilibration should be pre-relaxed first as described in [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation), and restraint forces can be injected through the `modification` hook per [Positional & Domain Restraints](22-positional-and-domain-restraints).

Sources: [run_demo.py](/scripts/run_demo.py#L28-L45), [run_demo.py](/scripts/run_demo.py#L56-L73), [run_demo.py](/scripts/run_demo.py#L75-L96)

## Setup Function Variants

`utils.py` exposes four setup entry points. They share the seven-stage skeleton but differ in force-field composition and integrator choice — a useful map when selecting the right function for a given system type:

| Function | Target system | Force fields loaded | Integrator | Notes |
|---|---|---|---|---|
| `setup` | HyRes protein + iConRNA mixed (primary) | RNA, Protein, AGs, Metabolite | `LangevinIntegrator` | Full `params` contract + `modification` hook |
| `setup2` | Protein + RNA legacy path | RNA, Protein only | `LangevinMiddleIntegrator` | Hardcodes `er = er_t·60/77.6`; separate keyword args instead of namespace |
| `iConRNA_setup` | Original iConRNA-only model (PNAS 2025) | RNA (`top_RNA.inp.pnas` variant) | Langevin | Legacy model; see [iConRNA & DNA Model](8-iconrna-and-dna-model) |
| `rG4s_setup` | RNA G-quadruplex | RNA topology + `param_rG4s` | Langevin | Adds `GG` pair-strength argument (default 3.0 kcal/mol) and `ion_type` energy parameter |

The rG4s variant additionally validates the same ensemble guards and passes `ion_type` through to `rG4sFF.rG4sSystem`; its force-field extension is covered in [G-Quadruplex Force Field Extension](17-g-quadruplex-force-field-extension), and the bundled `.inp` files themselves in [Bundled Topology & Parameter Files](18-bundled-topology-and-parameter-files).

Sources: [utils.py](/HyresBuilder/utils.py#L44-L56), [utils.py](/HyresBuilder/utils.py#L453-L458), [utils.py](/HyresBuilder/utils.py#L493-L500), [utils.py](/HyresBuilder/utils.py#L503-L508)

## Validation Rules and Failure Modes

Setup fails fast and loudly at three gates, all implemented as immediate `exit(1)` calls inside stage 2 — knowing them in advance turns cryptic terminations into one-line fixes:

| Guard | Condition | Failure behavior |
|---|---|---|
| Mg²⁺ in vacuum | `ens == 'non'` and `lmd != 0` | `exit(1)` — Mg²⁺ cannot run in non-periodic systems |
| Bad box spec | `NPT`/`NVT` with `box` length ∉ {1, 3} | `exit(1)` — must provide one or three values |
| Unknown ensemble | `ens` ∉ {`NPT`, `NVT`, `non`} | `exit(1)` — names are case-sensitive |
| Missing DH keys | `DH_params` lacking `dh`, `lmd`, or `er` | `ValueError` raised inside `buildSystem` |
| Unsupported FF model | unknown string to `load_ff` | Error message + `exit(1)` |

Sources: [utils.py](/HyresBuilder/utils.py#L284-L304), [FFs.py](/HyresBuilder/FFs.py#L132-L138), [utils.py](/HyresBuilder/utils.py#L137-L139)

## End-to-End Walkthrough

The quickstart notebook demonstrates the complete pipeline in three commands. First, build the CG structure from sequence: `PeptideBuilder.build_peptide("demo", SEQUENCE)` writes `demo.pdb`. Second, generate the topology: `GenPsf.genpsf("demo.pdb", "demo.psf", terminal="charged")` writes `demo.psf`. Third, assemble and stage the simulation with the driver:

```bash
python -u scripts/run_demo.py -c run/demo.pdb -p run/demo.psf \
    -o run/demo_run -t 298 -e non -s 150
```

This single invocation executes all seven setup stages internally — parameter parsing, ensemble guards, `cal_er`/`cal_dh` evaluation at 298 K and 150 mM, five-model `CharmmParameterSet` loading, `createSystem` in the non-periodic branch, the six-force `buildSystem` substitution, and CUDA context initialization — before minimizing, equilibrating, and producing the trajectory. Everything the script prints about the assembled system (force names + groups) and the `<out>.xml` it serializes are your primary inspection surfaces for verifying the pipeline did what you intended.

> [!TIP]
> When a simulation misbehaves, check `<out>.xml` first: it is the serialized post-`buildSystem` system, so you can confirm whether your modification hook's forces were registered, which force group each custom term received, and what `DH_params` actually landed in the electrostatics — all before running a single MD step.

Sources: [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L216-L224), [HyRes_Quickstart.ipynb](/HyRes_Quickstart.ipynb#L262-L284), [run_demo.py](/scripts/run_demo.py#L62-L73)

## Where to Go Next

With the `(system, sim)` tuple in hand and the staging sequence understood, the natural progression through the Simulation Workflow section is: [Running Production MD](20-running-production-md) for integrator behavior and restart strategy during the production phase; [Soft-Core Pre-Relaxation](21-soft-core-pre-relaxation) for rescuing badly packed or distorted initial configurations before equilibration; and [Positional & Domain Restraints](22-positional-and-domain-restraints) for injecting restraint forces through the `modification` hook introduced in stage 6. If your system includes cofactors or ions, [Metabolites, Ions & Cofactors](23-metabolites-ions-and-cofactors) extends the stage-4 force-field loading, and the hook mechanism itself is generalized in [Extensibility & Modification Hooks](29-extensibility-and-modification-hooks).
