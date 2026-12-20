

TOPO is a Python library for coarse-grained (CG) molecular dynamics of proteins — one bead per residue, structure-based (Gō-like) energetics, executed on the OpenMM toolkit. What makes its architecture distinctive is a deliberate separation between *what a protein is modeled as* (a force field built once from a structure) and *how it is simulated* (pluggable runners with different temperature and synthesis protocols). This page maps the package layer by layer, explains the data flow from `md.ini` to trajectory, and shows where every major subsystem lives. It is the foundation for the deeper dives that follow in this catalog.

![TOPO logo](https://github.com/vuqv/topo/blob/main/docs/_static/logo.svg?raw=true)

## Design Philosophy: One Model, Many Runners

The package docstring states the intent plainly: TOPO is "a unified coarse-grained model for globular and disordered proteins," and the library "automatizes the creation of forces" from an input structure. Architecturally, this translates into three principles visible in the code. First, the force field construction (bonds, angles, torsions, electrostatics, contacts) is decoupled from any specific simulation driver — `topo.models.buildCoarseGrainModel` produces a self-contained OpenMM `System` that any runner can consume. Second, everything that is *protocol-independent* — system building, integrator/platform setup, checkpointing, reporters — is hoisted into a shared `topo.engine` module, so the equilibrium runner, the annealing runner, and the synthesis runners all reuse identical plumbing. Third, the temperature *protocol* is explicitly assigned to each runner: equilibrium is the "degenerate one-stage schedule," while annealing/quenching and codon-resolved synthesis each supply their own driver loops.

Sources: [__init__.py](topo/__init__.py#L1-L23), [engine.py](topo/engine.py#L1-L19), [mdrun.py](topo/mdrun/mdrun.py#L14-L27)

## Layer Map

The package resolves into five concentric layers: **entry points** (console scripts), **runners** (protocol logic), a **shared engine**, the **core modeling stack**, and **cross-cutting services** (configuration, parameters, output, analysis). The following diagram shows the dependency direction — arrows point from consumers to providers:

```mermaid
flowchart TB
    subgraph EP["Entry Points — pyproject console scripts"]
        MDRUN["topo-mdrun"]
        OPT["topo-optimize"]
        CSP["topo-csp"]
        CYL["topo-cylinder"]
        MOVIE["topo-csp-movie / topo-make-mrna"]
    end

    subgraph RUN["Runner Layer (protocols & outer loops)"]
        MDP["mdrun.protocol<br/>quench + production schedules"]
        OPTL["optimize.py<br/>nscale ladder round loop"]
        CSPP["csp.protocol<br/>O'Brien 3-stage per codon"]
        CYLR["csp.cylinder<br/>analytic tunnel runner"]
    end

    subgraph ENG["Shared Engine — topo/engine.py"]
        B["build_system()"]
        S["setup_simulation()"]
        F["finalize_simulation()"]
    end

    subgraph CORE["Core Modeling Stack — topo/core"]
        MODELS["models<br/>buildCoarseGrainModel()"]
        SYS["system<br/>OpenMM force assembly"]
        GEO["geometry<br/>coordinate math"]
    end

    subgraph SVC["Cross-cutting Services — topo/utils, parameters, reporter, analysis"]
        CFG["utils.config<br/>SimulationConfig"]
        NB["utils.nonbonded<br/>contact matrices"]
        MP["parameters<br/>per-AA data tables"]
        MC["utils.multichain<br/>N-copy replication"]
        REP["reporter<br/>topoReporter"]
        ANA["analysis<br/>Q + mirror detection"]
    end

    EXT["Inputs: PDB/CIF · STRIDE · domain.yaml · md.ini / csp.ini"]
    OMM["OpenMM Simulation → DCD / log / checkpoint"]

    MDRUN --> MDP --> ENG
    OPT --> OPTL --> ENG
    CSP --> CSPP --> ENG
    CYL --> CYLR --> ENG
    MOVIE --> CSPP
    ENG --> MODELS --> SYS
    SYS --> GEO
    SYS --> NB
    NB --> MP
    ENG --> CFG
    ENG --> MC
    ENG --> REP
    OPTL --> ANA
    EXT --> CFG
    EXT --> NB
    ENG --> OMM
```

Sources: [pyproject.toml](pyproject.toml#L27-L44), [engine.py](topo/engine.py#L1-L19), [mdrun.py](topo/mdrun/mdrun.py#L24-L27)

> [!TIP]
> The import order in `topo/__init__.py` is deliberate: `engine` is imported **last** because it touches `topo.<...>` attributes only at call time — importing it earlier would create a circular-import failure. When adding new top-level submodules, respect this ordering.

## The Core Modeling Stack (`topo.core`)

Three classes form the modeling foundation, and the package docstring names them explicitly: *geometry*, *models*, and *system*. `geometry` is a thin utility class of static methods for coordinate math (unit conversion, bond-length calculation) used during parameter extraction. `system` is the heavyweight: it parses a PDB/CIF input, reduces it to alpha carbons via `getCAlphaOnly()`, and assembles every OpenMM force object — harmonic bonds, Gaussian angle and torsion potentials, Yukawa (Debye–Hückel) electrostatics, a custom non-bonded force for structure-based native/non-native contacts, and a separate Ashbaugh–Hatch 12-6 force active only on disordered (IDR) beads (`None` for fully folded builds). `models` is the factory facade: `buildCoarseGrainModel(structure_file, ...)` orchestrates the full build sequence — CA topology extraction, constraint resolution ('AllBonds' rigid vs. flexible harmonic, which are mutually exclusive), per-residue mass/charge assignment from the parameter tables, and force registration.

The force inventory of a built `system` object is worth memorizing, because each force maps to one documented page in this catalog:

| Force object | OpenMM type | Physical role |
|---|---|---|
| `harmonicBondForce` | `HarmonicBondForce` | Flexible-bond mode only (suppressed under `AllBonds` constraints) |
| `gaussianAngleForce` | `CustomAngleForce` | Gaussian angle potential (bonded geometry) |
| `gaussianTorsionForce` | `CustomTorsionForce` | Periodic backbone torsions |
| `yukawaForce` | `CustomNonbondedForce` | Debye–Hückel electrostatics |
| `custom_non_bonded_force` | `CustomNonbondedForce` | Structure-based native + non-native contacts |
| `idr_non_bonded_force` | `CustomNonbondedForce` | Ashbaugh–Hatch on disordered beads only |

Sources: [__init__.py](topo/__init__.py#L12-L23), [geometry.py](topo/core/geometry.py#L8-L16), [system.py](topo/core/system.py#L18-L104), [models.py](topo/core/models.py#L17-L120)

## The Shared Engine (`topo.engine`)

`engine.py` is the layer "common to every run mode" and exposes exactly three functions, each returning a typed dataclass. `build_system(cfg)` calls `buildCoarseGrainModel`, optionally replicates the system into `n_copies` non-interacting copies, writes the PSF topology and the CA-only native reference structure, and conditionally adds a `CMMotionRemover`. `setup_simulation(cfg, built)` creates the OpenMM `Simulation` — Langevin integrator at `ref_t`, platform selection, restart/checkpoint loading, starting coordinates, and reporters — and returns a `RunContext` carrying the checkpoint path, restart state, and completed step count. `finalize_simulation` closes out: checkpoint save, final structure write, run metadata, wall time. The design contract is that runners own *only* the temperature schedule and output file naming; everything else is shared.

```mermaid
sequenceDiagram
    participant R as Runner (mdrun / csp / cylinder)
    participant C as SimulationConfig
    participant E as engine
    participant M as models.buildCoarseGrainModel
    participant O as OpenMM
    R->>C: read_simulation_config(ini)
    C->>C: prepare_output_dir()
    R->>E: build_system(cfg)
    E->>M: build (pdb, domain_def, stride)
    M-->>E: cgModel (System/Topology/Positions)
    E->>E: replicate n_copies, dump PSF + native CA
    R->>E: setup_simulation(cfg, built)
    E->>O: LangevinIntegrator + Platform + Reporters
    E-->>R: RunContext (simulation, checkpoint, done_steps)
    R->>R: run protocol stages (setTemperature per stage)
    R->>E: finalize_simulation(ctx)
```

Sources: [engine.py](topo/engine.py#L38-L102), [engine.py](topo/engine.py#L105-L120), [models.py](topo/core/models.py#L67-L110)

## Configuration Subsystem (`topo.utils.config`)

All runners are driven by flat INI control files parsed into a single `SimulationConfig` dataclass. The module docstring explains the motivation: the parsing logic "used to be a ~100-line block copy-pasted into every `run_simulation.py`," and centralizing it lets a script do `cfg = topo.read_simulation_config("md.ini")` and then `buildCoarseGrainModel(cfg.pdb_file, **cfg.build_kwargs())`. Key architectural properties: OpenMM units are applied at parse time (`dt`, `ref_t`, `tau_t`, `ref_p` become `Quantity` objects), booleans use a local `strtobool` replacement (distutils was removed in Python 3.12), and every field carries a documented default — from run control (`md_steps`, `nstxout`, `nstchk`) through temperature protocol (`anneal`, `t_high`, `anneal_ramp`) to multi-copy (`n_copies`, `copy_shift`) and hardware (`device`). Because all runners share this dataclass, one configuration reference covers the whole package.

Sources: [config.py](topo/utils/config.py#L1-L17), [config.py](topo/utils/config.py#L29-L42), [config.py](topo/utils/config.py#L44-L120)

## The Runner Layer

Four console entry points sit above the engine, each owning a different experimental protocol. They differ in *what question they answer*, and the table below maps each to its loop structure and control file:

| Runner | CLI | Control file | Protocol owned | Primary output |
|---|---|---|---|---|
| Equilibrium / annealing MD | `topo-mdrun` | `md.ini` | `quench_schedule` + `production_schedule` (`anneal = yes/no`) | `<outname>.dcd/.log` (+ `_quench.*`) |
| nscale ladder optimizer | `topo-optimize` | `optimize.ini` | Round loop: write `domain.yaml` → mdrun → split → score Q → climb/freeze | `round_N/` with Q CSVs per trajectory |
| Codon-resolved synthesis | `topo-csp` | `csp.ini` | O'Brien 3-stage elongation cycle (A-anchor ×2 → P-anchor) | Per-residue/-stage trajectories + movie |
| Analytic-tunnel synthesis | `topo-cylinder` | `cylinder.ini` | Same codon kinetics, ribosome = cylindrical bore | Trajectory, never jams |

The mdrun runner is the canonical path: it builds via `engine.build_system`, sets up via `engine.setup_simulation`, then drives `production_schedule` — a single `(ref_t, md_steps)` stage — or, when `anneal = yes`, a quench phase written to separate `_quench` files followed by production. The optimizer is architecturally interesting because it is *iterative and closed-loop*: per round it scales `nscale` values on a discrete per-class ladder (alpha, beta, alpha_beta, interface — each 5 levels plus a median fallback), runs a multi-copy MD, scores native-contact Q per domain and interface, and freezes stable units while unstable ones climb. The CSP family separates concerns further: `csp.core` is explicitly "a *library*, not a runner" exposing `run_length` (build/seed/restrain/run one length-L segment) and `precompute_contacts`; `csp.protocol` layers the O'Brien kinetics (three `run_length` calls per residue with the C-terminus restraint switching A→P); `csp.cylinder` reuses the same blocks with an analytic tunnel.

Sources: [mdrun.py](topo/mdrun/mdrun.py#L40-L100), [protocol.py](topo/mdrun/protocol.py#L1-L20), [protocol.py](topo/mdrun/protocol.py#L24-L60), [optimize.py](topo/optimize/optimize.py#L1-L42), [optimize.py](topo/optimize/optimize.py#L70-L76), [core.py](topo/csp/core.py#L1-L39), [protocol.py](topo/csp/protocol.py#L1-L47)

> [!TIP]
> The optimizer's restart limitation is documented in its own module docstring: "the optimization is not resumable — each invocation starts fresh." If you need checkpointing across long nscale searches, you must persist `level[]` yourself between invocations.

## Cross-Cutting Services

Five service modules support every runner and form the connective tissue of the architecture:

- **`topo.parameters`** — a pure data module: the `parameters` dict keyed by model name (only `"topo"` exists) holding per-amino-acid mass, `Rmin_2` (collision radius, combined pairwise by the sum rule), and charge, plus global bond length and force constants. Crucially, the docstring distinguishes two uses of `Rmin_2`: fixed per-type values serve *rigid scenery* beads (ribosome RNA and ribosomal proteins), while mobile chains get *structure-derived* Karanicolas–Brooks radii computed at build time.
- **`topo.utils.nonbonded`** — the contact-matrix builder: consumes PDB + STRIDE hydrogen-bond output + `domain.yaml`, applies the documented energy rules (1 H-bond = 0.75 kcal/mol capped at 1.5; backbone-sidechain = 0.37; sidechain-sidechain from the BT potential shifted by 0.6 kcal/mol; non-native repulsion), and emits the `rmin_matrix`/`energy_matrix` pair that `system` registers as custom non-bonded forces. The `nscale` in `domain.yaml` scales sidechain well depths per domain and per interface.
- **`topo.utils.multichain`** — GPU utilization: replicates a single-chain system into N **non-interacting** copies inside one OpenMM `System`, restricting each `CustomNonbondedForce` to intra-copy interaction groups so copy *i* never sees copy *j*. Copy *k*'s atoms occupy the contiguous block `[k*n : (k+1)*n]`, making trajectory splitting trivial.
- **`topo.reporter`** — `topoReporter` extends OpenMM's `StateDataReporter` with fixed decimal `precision`, aligned column `width`, and optional per-force-group energy columns read from a `topo.core.system` object — the fixed-width log format you will parse in analysis scripts.
- **`topo.analysis`** — post-processing primitives exported at package level: `load_domains`/`build_native_contacts`/`fraction_native_contacts` for Q analysis, and `mirror_rmsd`/`local_chirality`/`classify_mirror` for chirality detection.

Sources: [model_parameters.py](topo/parameters/model_parameters.py#L1-L31), [nonbonded.py](topo/utils/nonbonded.py#L1-L30), [nonbonded.py](topo/utils/nonbonded.py#L53-L74), [multichain.py](topo/utils/multichain.py#L1-L23), [topo_reporter.py](topo/reporter/topo_reporter.py#L13-L32), [__init__.py](topo/__init__.py#L49-L54)

## Runtime Layout and External Assets

A typical invocation produces one self-contained run folder (default `traj/`) containing the DCD trajectory, fixed-width log, PSF topology, checkpoint, the native CA reference structure, and — for multi-copy runs — a `_multi.psf`. Outside the Python package, the repository carries vendored binaries and data under `assets/`: `stride` (secondary-structure assignment, invoked via `topo.utils.external.run_stride`), `pulchra` (all-atom backmapping), and `csp/` (codon dwell-time tables and ribosome preparation inputs). The `examples/` tree demonstrates advanced temperature protocols (parallel tempering with OpenMMTools, simulated tempering, custom MD loops), while `tutorials/` A0–B2 provide the graded hands-on path. Condensed project structure:

```
topo/                  # installable package (shipped via pyproject "topo*")
├── core/              # geometry · models · system   (modeling stack)
├── engine.py          # build / setup / finalize     (shared engine)
├── mdrun/             # mdrun CLI + temperature protocol
├── optimize/          # nscale ladder optimizer
├── csp/               # core · protocol · cylinder · ribosome · kinetics · resume · movie
├── parameters/        # per-AA data tables + dihedral params
├── reporter/          # topoReporter (fixed-width log)
├── utils/             # config · nonbonded · multichain · external · runinfo
└── analysis/          # native_contacts (Q) · mirror (chirality)
assets/                # stride · pulchra · csp data (external binaries/tables)
examples/              # tempering & custom-force-field examples
tutorials/             # A0–A7 (folded/IDR) and B1–B2 (synthesis)
tests/                 # resume, mirror, IDR, config-header tests
docs/                  # Sphinx site + tutorials mirror
```

Sources: [pyproject.toml](pyproject.toml#L16-L25), [pyproject.toml](pyproject.toml#L51-L61), [mdrun.py](topo/mdrun/mdrun.py#L67-L70), [engine.py](topo/engine.py#L76-L93)

## Where to Go Next

This page established the skeleton; the catalog's Deep Dive section fleshes out each organ. For the mechanics inside `engine.build_system` and `setup_simulation`, continue to [Simulation Engine Internals](7-simulation-engine-internals). For the physics behind `custom_non_bonded_force`, see [Gō-like Energy Function](8-go-like-energy-function) and [Contact Matrix Construction](9-contact-matrix-construction) (the `topo.utils.nonbonded` deep dive). For the `SimulationConfig` field-by-field reference, see [md.ini Configuration Reference](11-md-ini-configuration-reference). Runner-specific continuations are [Restart & Checkpointing](12-restart-and-checkpointing), [Multi-copy Parallelism](13-multi-copy-parallelism), [Annealing & Quench Protocols](14-annealing-and-quench-protocols), [nscale Ladder Optimizer](17-nscale-ladder-optimizer), and the synthesis series starting at [Synthesis Overview & Ribosome Models](19-synthesis-overview-and-ribosome-models). If you prefer code-first learning, the tutorials in [Tutorial Roadmap](4-tutorial-roadmap) exercise every runner described above.
