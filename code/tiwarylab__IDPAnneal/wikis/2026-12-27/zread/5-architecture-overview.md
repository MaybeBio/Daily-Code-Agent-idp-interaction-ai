

IDPAnneal is architected as a **convention-driven, five-stage modular pipeline** in which every scientific capability lives in a self-contained module directory, and all cross-module coupling happens through one shared run-directory contract rather than through code dependencies. This page explains the structural decisions behind the framework: the stage decomposition, the per-module anatomy, the three-layer configuration system, the environment isolation strategy, and the safety mechanisms that make stages re-runnable without corrupting downstream results. Detailed behavior of individual stages is deferred to their dedicated deep-dive pages.

![IDPAnneal workflow](https://github.com/tiwarylab/IDPAnneal/blob/main/docs/fig1_idpanneal.png?raw=true)

*The IDPAnneal workflow: (A) build an initial conformation pool (CG-MD + AF2-rMSA), (B) select representative structures by clustering, (C) run multi-temperature all-atom MD, (D) learn the thermodynamics (AMINO feature reduction, SPIB latent space, Thermodynamic Maps generative model), (E) generate atomistic ensembles at any temperature via nearest-neighbour backmapping, with (F) validation MD and (G) ensemble-level evaluation.*

Sources: [README.md](README.md#L33-L40)

## The Five-Stage Pipeline

The framework decomposes the IDP ensemble prediction problem into five sequential stages, each mapped one-to-one onto a repository directory. The decomposition follows a deliberate scientific logic: broad coverage of the energy landscape first (physics- and AI-based pool generation), compression next (clustering to representative seeds), thermodynamic contrast then (short all-atom MD at multiple temperatures), dimensionality reduction after (SPIB finds the slow degrees of freedom and metastable states), and finally generation in the learned low-dimensional space, backmapped to atomistic structures. Because the generative model operates in latent space rather than coordinate space, the pipeline can produce thermodynamically weighted, state-resolved ensembles at out-of-distribution temperatures.

```mermaid
flowchart LR
    FASTA["sequence (FASTA)<br/>+ system YAML"] --> M1
    subgraph M1["Module 1 · conformation_pool_generation"]
        G1["CALVADOS2 / HPS-SS<br/>(coarse-grained MD)"]
        G2["AF2-rMSA<br/>(ColabFold)"]
    end
    M1 -->|"all-atom pool"| M2["Module 2<br/>clustering"]
    M2 -->|"cluster centers<br/>cc_*.pdb"| M3["Module 3<br/>multitemp_aamd<br/>GROMACS prep + OpenMM prod"]
    M3 -->|"multi-T trajectories"| M4["Module 4<br/>learning_thermodynamics<br/>AMINO → SPIB → ThermoMaps"]
    M4 -->|"trained TM model<br/>+ metadata"| M5["Module 5<br/>generation_and_backmapping<br/>sample + nearest-neighbour backmap"]
    M5 --> OUT["state-resolved ensembles<br/>at arbitrary temperatures"]
```

Each module consumes only the previous stage's output and produces a well-defined deliverable, which is the entire inter-module interface — there is no shared Python library that modules import from each other:

| # | Module directory | Responsibility | Key deliverable (consumed by the next stage) |
|---|------------------|----------------|----------------------------------------------|
| 1 | `conformation_pool_generation/` | Diverse candidate structures from CALVADOS2, HPS-SS, AF2-rMSA | All-atom `traj_AA.dcd` + `top_AA.pdb` per generator |
| 2 | `clustering/` | Compact set of representative conformations | `selected_structures/cc_*.pdb` cluster centers |
| 3 | `multitemp_aamd/` | Multi-temperature all-atom MD per center | `rep_<i>/T_<temp>/traj_joined.nc` joined trajectories |
| 4 | `learning_thermodynamics/` | AMINO → SPIB → ThermoMaps (RC, states, generative model) | `tm/models/` + `run_metadata.pt` |
| 5 | `generation_and_backmapping/` | Sample TM at any temperature, backmap to structures | `idpanneal_<seed>.pkl` generated ensembles |

Sources: [README.md](README.md#L3-L31), [README.md](README.md#L60-L66), [schema.md](shared/schema.md#L22-L68)

## Run-Oriented Data Architecture

The central architectural decision in IDPAnneal is that **data, not code, is the coupling mechanism**. All work is organized by a *run*, identified by a `(system, run_id)` pair, and every module writes its output into one shared tree so each stage finds the previous stage's results by path convention alone. No module ever receives a pointer to another module's internals; it receives the system file plus a `--run-id`, and resolves everything else from `runs/<system>/<run_id>/`. This makes any stage independently re-runnable and makes the run tree a complete, self-describing record of the experiment.

```
runs/<system>/<run_id>/
  config/                    per-run stage configs (one YAML per stage)
  conformation_pool/         module 1 outputs
  clustering/                module 2 outputs
  multitemp_aamd/            module 3 outputs
  learning_thermodynamics/   module 4 outputs (amino/  spib/  tm/)
  generation_and_backmapping/ module 5 outputs
```

Sources: [README.md](README.md#L73-L102), [schema.md](shared/schema.md#L1-L21)

Two entry-point scripts bootstrap this structure. `new_run.sh` creates a *system* under `$RUNS` — normalizing the FASTA header into the system name and writing a small system YAML that carries the module-1 choices (ColabFold MSA depths, `cgmd` backend) — then delegates to `init_run.sh`. `init_run.sh` allocates the next `run_NNN` (or a `--run-id`, with `auto` producing a timestamp), creates the run directory with its `config/` folder, and copies every module default into it. A generated per-run `README.md` records the system file, the copied configs, and the exact wrapper commands for that run.

```mermaid
flowchart TD
    F["user FASTA"] --> NR["new_run.sh"]
    NR --> SYS["runs/&lt;system&gt;/&lt;system&gt;.yaml<br/>(system file: fasta, MSA depths, cgmd)"]
    SYS --> IR["init_run.sh"]
    IR --> RUN["runs/&lt;system&gt;/&lt;run_id&gt;/"]
    RUN --> CFG["config/<br/>copied from every module default"]
    RUN --> MD["README.md<br/>(system file + wrapper commands)"]
    CFG --> STAGE["each stage: &lt;wrapper&gt; system.yaml --run-id ID"]
```

Sources: [new_run.sh](new_run.sh#L32-L67), [init_run.sh](init_run.sh#L40-L82)

> [!TIP]
> The system file (`<system>.yaml`) is the single source of truth that every wrapper re-reads at invocation — this is why module-1 choices live there rather than in a per-run config: they define *what was generated*, not *how a stage runs*, and must be identical across all runs of a system for comparability.

## Module Anatomy: A Repeated Internal Contract

Every module directory repeats the same internal layout, which means learning the framework's structure once applies everywhere. Each module ships a `config/` directory with `X.default.yaml` files (the tracked defaults), an `envs/` directory with conda environment specifications, an `install.sh` that builds a self-contained environment under the module's own `tools/` directory, an orchestrator script that sequences the stage, and SLURM batch templates (`.sl`/`.sbatch`) that simply call the same orchestrators — so every stage can run inline or as a batch job with identical behavior.

| Element | Convention | Example |
|---------|------------|---------|
| Defaults | `<module>/config/X.default.yaml` (tracked) | `clustering/config/clustering.default.yaml` |
| Working config | `<module>/config/X.yaml` (gitignored, auto-created) | `conformation_pool_generation/config/calvados.yaml` |
| Environments | `<module>/envs/*.yml`, built into `<module>/tools/<env>` | `multitemp_aamd/envs/omm.yml` → `tools/omm-env` |
| Orchestrator | `run_<stage>.sh <system.yaml> --run-id ID [--force] [--submit]` | `generation_and_backmapping/run_generation.sh` |
| Batch templates | SLURM scripts that call the orchestrator | `multitemp_aamd/slurm/production.sl`, `submit.sbatch` |

Sources: [config.sh](shared/config.sh#L1-L17), [run_pool.sh](conformation_pool_generation/run_pool.sh#L16-L45), [README.md](multitemp_aamd/README.md#L42-L55)

Two structural patterns inside modules deserve attention. First, **pluggable backends**: module 1 selects between coarse-grained generators via the `cgmd:` key (`calvados` or `hps-ss`), where each generator is a self-contained engine directory (e.g., `hps_ss/` ships its HOOMD-blue implementation, force-field parameters, and backmapping preparation) that the orchestrator drives — the README notes new methods can be added to the suite. Second, **nested sub-stages**: module 4 contains three sequential sub-stages in their own directories (`amino/`, `spib/`, `tm/`), each with its own orchestrator, but sharing one environment (`idp-env`); SPIB additionally implements a screening/promotion two-phase pattern where every lag time is trained into `screening_dt/dt_<N>/` and one model is explicitly promoted via `promote_spib.sh` — the promotion decision is deliberately never automatic.

Sources: [hps_ss/README.md](conformation_pool_generation/hps_ss/README.md#L8-L24), [README.md](README.md#L7-L10), [README.md](learning_thermodynamics/README.md#L7-L19), [README.md](learning_thermodynamics/README.md#L44-L55)

## Three-Layer Configuration Architecture

Configuration in IDPAnneal resolves through three distinct layers, each with a clearly separated scope and lifetime. At the bottom, `shared/paths.sh` (copied once from `paths.sh.template`) holds every site-specific location — framework root, `$RUNS` storage target, `MAMBA_BIN`, temp dirs, optional CUDA pins — making the framework cluster-agnostic: all SLURM scripts source this one file and use standard directives otherwise. In the middle, tracked per-module defaults establish the canonical parameter sets. At the top, `init_run.sh` snapshots those defaults into each run's `config/`, so tuning a run never touches the repository and a run is fully reproducible from its own directory.

```mermaid
flowchart TD
    T["shared/paths.sh.template<br/>→ copy → shared/paths.sh<br/>(site-specific, one file)"] -->|"sourced by every<br/>orchestrator at startup"| ORC["module orchestrators"]
    D["&lt;module&gt;/config/X.default.yaml<br/>(tracked defaults)"] -->|"init_run.sh copies<br/>one YAML per stage"| R["runs/&lt;system&gt;/&lt;run_id&gt;/config/X.yaml<br/>(per-run working copy — edit these)"]
    R -->|"record_config"| S["&lt;stage&gt;/X.used.yaml<br/>(provenance snapshot next to output)"]
    W["shared/config.sh<br/>ensure_config / record_config"] -->|"creates from default<br/>if missing"| R
    W --> S
```

| Layer | File | Scope | Written by |
|-------|------|-------|------------|
| Site | `shared/paths.sh` | Cluster locations, env binaries, `$RUNS` | You, once per installation |
| Defaults | `<module>/config/X.default.yaml` | Canonical stage parameters | Repository (tracked) |
| Run | `runs/<system>/<run_id>/config/X.yaml` | Per-run tuning | `init_run.sh` copy, then you |
| Provenance | `<stage>/X.used.yaml`, `run.used.yaml` | Immutable record of what a stage actually read | `record_config` at stage start |

The provenance layer is the mechanism behind the reproducibility guarantee: every orchestrator calls `record_config` before doing work, copying the config it read next to the output it is about to produce. A result therefore always carries the exact settings that produced it, independent of any later edits to the run's working config.

Sources: [paths.sh.template](shared/paths.sh.template#L1-L28), [README.md](README.md#L133-L138), [init_run.sh](init_run.sh#L51-L61), [config.sh](shared/config.sh#L19-L34), [run_pool.sh](conformation_pool_generation/run_pool.sh#L77-L80), [run_generation.sh](generation_and_backmapping/run_generation.sh#L37-L44)

> [!TIP]
> `ensure_config` creates the module-local working copy from the default on first use, so a fresh clone runs with zero setup — but note it records the *file*, not runtime-derived values (e.g., CALVADOS step counts computed from sequence length), so the `.used.yaml` snapshot is complete only for explicitly written keys.

## Environment Isolation and Cross-Module Sharing

Each module's `install.sh` builds self-contained conda environments under that module's own `tools/` directory, so modules never interfere with each other and can be installed, upgraded, or deleted independently. This isolation has one deliberate exception: modules 4 and 5 share a single `idp-env`, because they form one continuous GPU training/inference chain — module 5's generation script points directly into module 4's `tools/idp-env` and adds module 4's embedded `thermodynamic-maps` package to `PYTHONPATH` rather than shipping its own copy. The sharing is implemented by path convention (a framework-relative reference to `$FRAMEWORK/learning_thermodynamics/tm/thermodynamic-maps`), consistent with the framework's overall coupling style.

| Environment | Owner | Shared with | Role |
|-------------|-------|-------------|------|
| `tools/calvados/env`, `tools/cg2all/env`, `tools/hpsss/env` | Module 1 | — | CG generation + cg2all backmapping |
| `tools/colabfold/` (container) | Module 1 | — | AF2-rMSA pool generation |
| `tools/gmx-env` (CPU) | Module 3 | — | System preparation (solvate/ions/NVT-NPT) |
| `tools/omm-env`, `tools/cupotential-env` (CUDA) | Module 3 | — | Equilibration + production (two engine options) |
| `tools/idp-env` (CPU featurization + PyTorch GPU) | Module 4 | Module 5 | AMINO, SPIB, TM training, TM sampling |

Sources: [README.md](README.md#L184-L186), [run_generation.sh](generation_and_backmapping/run_generation.sh#L16-L19), [sample_tm.py](generation_and_backmapping/sample_tm.py#L16-L27), [README.md](learning_thermodynamics/README.md#L36-L39), [README.md](multitemp_aamd/README.md#L42-L48)

An interesting architectural detail is the location of the shared Python helper: `helper.py` lives inside `conformation_pool_generation/`, yet modules 3 and 5 invoke it by framework-relative path for run-spec resolution and run-id handling. There is no `shared/` Python package — the framework's only shared Python code is canonically owned by the first module that needed it.

Sources: [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L29-L31), [run_generation.sh](generation_and_backmapping/run_generation.sh#L19)

## Safety Mechanisms: Collision Policy and Idempotent Orchestration

Because stages are independently re-runnable, the framework needs explicit protection against accidental destruction and against inconsistent state. Both are implemented in the shared helper and enforced uniformly by every orchestrator. The **collision policy** stops a stage whose output directory is already non-empty; `--force` replaces only the selected stage's outputs; and before overwriting, the orchestrator checks for downstream module directories and prints a *staleness warning* naming them — it warns but never deletes, since the staleness of downstream data is a scientific judgment the framework refuses to make silently. Run-id resolution follows a fixed precedence (CLI `--run-id`, including `auto` → timestamp, over the run file's `run_id`, over `default`).

```mermaid
flowchart TD
    START["stage invoked<br/>(maybe with --force)"] --> CHK{"output dir exists<br/>and non-empty?"}
    CHK -->|"no"| GO["create dir, run stage"]
    CHK -->|"yes, no --force"| STOP["stop with collision warning"]
    CHK -->|"yes, --force"| CLEAR["clear THIS stage's output only"]
    CLEAR --> STALE{"later-module dirs<br/>exist under run root?"}
    STOP --> STALE2["(on next successful run:<br/>staleness warning for downstream)"]
    CLEAR --> STALE
    STALE -->|"yes"| WARN["warn downstream may be stale<br/>(not deleted)"]
    STALE -->|"no"| GO2["proceed"]
    WARN --> GO2
```

The second mechanism is **idempotent campaign orchestration** in module 3. `launch_campaign.sh` maps the Cartesian product of cluster centers × temperatures onto SLURM jobs and is safe to re-run repeatedly: each cell is skipped if its `simulation.finished` marker exists, skipped if a matching job sits in the queue, guarded by a per-cell `.resubmit_count` cap against a permanently broken run, and otherwise submitted as a resume-from-checkpoint job. The launcher converges toward all-finished state without ever double-submitting — a retry-safety pattern applied at the campaign level to complement the checkpoint-level restart safety of individual production jobs.

| Mechanism | Behavior | Enforced by |
|-----------|----------|-------------|
| Collision stop | Non-empty output dir without `--force` → stage refuses to run | `check_collision` in `helper.py` |
| Scoped `--force` | Clears only the selected stage's outputs | `check_collision` in `helper.py` |
| Staleness warning | Overwritten stage prints downstream dirs that may now be stale (never deletes) | `warn_downstream_stale` in `helper.py` |
| Engine lock-in | Module 3 bakes the chosen engine into each cell and locks it in `.engine`, since stock/cupotential checkpoints are not interchangeable | `setup.sh` / `production.sl` |
| Resubmit cap | Campaign launcher stops resubmitting a cell after `--max-resubmit` (default 20) | `launch_campaign.sh` |

Sources: [helper.py](conformation_pool_generation/helper.py#L27-L71), [schema.md](shared/schema.md#L70-L77), [launch_campaign.sh](multitemp_aamd/launch_campaign.sh#L3-L21), [README.md](multitemp_aamd/README.md#L61-L72)

## Architectural Traits at a Glance

Pulling the verified patterns together, IDPAnneal's architecture optimizes for four properties. **Convention over wiring**: modules communicate exclusively through the run tree, so adding a stage or a generator means adding a directory that follows the anatomy, not modifying other modules. **Provenance by default**: `.used.yaml` snapshots, the per-run `README.md`, and the run tree itself make every result self-describing. **Inline/SLURM symmetry**: batch scripts are thin wrappers that call the same orchestrators, so local testing and HPC execution cannot diverge. **Fail-safe mutability**: re-runs are allowed but guarded — the framework stops before destroying outputs, and warns rather than deletes when downstream data may be invalidated.

```mermaid
flowchart TB
    subgraph FRAME["Framework layer"]
        NR["new_run.sh / init_run.sh"]
        SH["shared/<br/>paths.sh · config.sh · schema.md"]
    end
    subgraph MODS["Module layer — identical anatomy"]
        direction LR
        M1["module 1"] --- M2["module 2"] --- M3["module 3"] --- M4["module 4"] --- M5["module 5"]
    end
    subgraph DATA["Run data layer"]
        RUNT["runs/&lt;system&gt;/&lt;run_id&gt;/<br/>config/ + one dir per module"]
    end
    FRAME -->|"resolve paths,<br/>seed configs"| MODS
    MODS -->|"read previous stage,<br/>write own stage"| RUNT
    RUNT -.->|"provenance snapshots<br/>.used.yaml"| DATA
```

Sources: [README.md](README.md#L104-L138), [README.md](multitemp_aamd/README.md#L97-L110)

## Where to Go Next

With the architectural skeleton in place, the natural reading progression follows the coupling points you will interact with most. The run directory is the framework's real "API", so the **[Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow)** page formalizes what each stage reads and writes in full detail. Then follow the pipeline in execution order: **[Conformational Pool Generators](7-conformational-pool-generators)** covers the module-1 backend pattern in depth, and **[MD Campaign Orchestration](10-md-campaign-orchestration)** examines the idempotent launcher and checkpoint strategy introduced above. For the configuration conventions summarized here, the **[Configuration Reference](18-configuration-reference)** is the exhaustive key-level catalog, while **[Reproducibility and Config Snapshots](20-reproducibility-and-config-snapshots)** explains the provenance mechanics in depth. If you plan to contribute rather than consume, **[Extending Generators and Force Fields](21-extending-generators-and-force-fields)** builds directly on the plugin-anatomy pattern described in this page.
