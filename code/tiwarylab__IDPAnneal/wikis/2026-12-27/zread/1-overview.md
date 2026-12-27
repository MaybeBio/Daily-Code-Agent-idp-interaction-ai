

Welcome to IDPAnneal. This page gives you a beginner-friendly map of the entire framework: what problem it solves, how its five modules fit together, where your data lives, and how the repository is organized. No prior knowledge of the codebase is assumed — every concept introduced here is expanded in a dedicated page of this documentation.

IDPAnneal is an end-to-end framework for predicting **temperature-dependent, state-resolved ensembles of intrinsically disordered proteins (IDPs)** — proteins that lack a single fixed structure and instead exist as a constantly shifting cloud of conformations. Instead of running one very long simulation, IDPAnneal builds a diverse starting pool of shapes, samples them briefly at several temperatures, learns the thermodynamics from that data, and then *generates* new ensembles at any temperature — including temperatures never simulated.

Sources: [README.md](README.md#L3-L5)

## What IDPAnneal Does

The framework is built around a five-stage workflow, each stage handing its output to the next:

1. **Pool generation** — a suite of physics- and AI-based methods (CALVADOS2, HPS-SS, AF2-rMSA) generates a broad pool of candidate structures that collectively span the rugged IDP energy landscape.
2. **Clustering** — the pool is compressed into a compact set of representative conformations.
3. **Multi-temperature MD** — each representative seeds short all-atom MD simulations at several temperatures, broadening access to poorly sampled basins and providing the thermodynamic contrast needed to learn temperature-dependent state populations.
4. **Learning thermodynamics** — features from these simulations train **SPIB**, which identifies metastable states and slow degrees of freedom; the generative model (**Thermodynamic Maps**) is then trained in this low-dimensional latent space rather than in high-dimensional coordinates, for efficiency.
5. **Generation + backmapping** — the trained model generates samples at arbitrary temperatures, which are backmapped to fully atomistic structures, yielding thermodynamically weighted, state-resolved ensembles — even at *out-of-distribution* temperatures.

Sources: [README.md](README.md#L7-L24)

A design bonus worth knowing early: the underlying Thermodynamic Maps model also supports pressure and chemical potential, so the framework extends to other environmental variables, and any suitable latent-to-structure reconstruction method can be swapped in for backmapping.

Sources: [README.md](README.md#L22-L24)

The figure below is the canonical visual summary of the workflow — from pool building (A), through clustering (B), multi-temperature MD (C), thermodynamic learning (D), generation and nearest-neighbour backmapping (E), to validation MD (F) and ensemble-level evaluation (G).

![IDPAnneal workflow](https://github.com/tiwarylab/IDPAnneal/blob/main/docs/fig1_idpanneal.png?raw=true)

*The IDPAnneal workflow: (A) initial conformation pool (CG-MD + AF2-rMSA), (B) representative structures by clustering, (C) multi-temperature all-atom MD, (D) thermodynamic learning (AMINO feature reduction, SPIB latent space, Thermodynamic Maps generative model), (E) atomistic ensembles at any temperature via nearest-neighbour backmapping, (F) validation MD, (G) ensemble-level evaluation.*

Sources: [README.md](README.md#L31-L33)

## The Pipeline at a Glance

The same workflow as a dependency graph — note how every module consumes exactly one prior artifact, which is the whole key to understanding the codebase:

```mermaid
flowchart TD
    FASTA["Protein sequence<br/>(FASTA file)"] --> M1["Module 1 · Pool generation<br/>AF2-rMSA + CALVADOS / HPS-SS"]
    M1 -- "all-atom pool<br/>traj_AA.dcd + top_AA.pdb" --> M2["Module 2 · Clustering<br/>representative structures"]
    M2 -- "cluster centers<br/>cc_*.pdb" --> M3["Module 3 · Multi-temp all-atom MD<br/>GROMACS prep + OpenMM production"]
    M3 -- "trajectories<br/>rep_i/T_T/traj*.nc" --> M4["Module 4 · Learning thermodynamics<br/>AMINO → SPIB → ThermoMaps"]
    M4 -- "trained generative model<br/>models/ + tm_manifest.json" --> M5["Module 5 · Generation + backmapping<br/>ensembles at any temperature"]
    M5 --> OUT["idpanneal_<seed>.pkl<br/>state-resolved ensemble"]
    OUT -.-> VAL["validation/<br/>ensemble-level figures"]
```

Each module lives in its own directory with its own installation script, conda environment, and config defaults. The module map below is your most-used reference for this whole documentation:

| # | Module directory | Input | Output | Key tools |
|---|------------------|-------|--------|-----------|
| 1 | `conformation_pool_generation/` | sequence | diverse conformational pool | ColabFold/AF2-rMSA, CALVADOS, HPS-SS |
| 2 | `clustering/` | pool | representative initial structures | CV selection + clustering |
| 3 | `multitemp_aamd/` | initial structures | multi-temperature all-atom MD | GROMACS + OpenMM |
| 4 | `learning_thermodynamics/` (`amino/`, `spib/`, `tm/`) | MD trajectories | reaction coordinate, states, generative model | AMINO, SPIB, Thermodynamic Maps |
| 5 | `generation_and_backmapping/` | generative model | generated + backmapped ensembles | TM sampling + backmapping |

Sources: [README.md](README.md#L35-L58), [shared/schema.md](shared/schema.md#L17-L62)

## How Work Is Organized: Systems and Runs

IDPAnneal has no global "project file" to configure. Instead, all work is organized by a **run** — a `(system, run_id)` pair where the *system* is your protein and the *run id* is one experiment on it. Every module writes its output into a shared directory tree, so each stage finds the previous stage's results purely by convention:

```
runs/<system>/<run_id>/
  conformation_pool/
  clustering/
  multitemp_aamd/
  learning_thermodynamics/   amino/  spib/  tm/
  generation_and_backmapping/
```

Sources: [README.md](README.md#L61-L71), [shared/schema.md](shared/schema.md#L1-L14)

Two root scripts bootstrap this structure. `new_run.sh <fasta>` creates a system and its first run: it normalizes the FASTA header, writes a small **system file** (a YAML naming the sequence and your module-1 choices such as `--msa-depths` and `--cgmd`), and then delegates to `init_run.sh`, which creates `run_000/` and copies every module's `config/*.default.yaml` into the run's own `config/` folder. Later experiments on the same protein are added with `init_run.sh` (`run_001`, `run_002`, …, or a timestamp via `--run-id auto`).

Sources: [new_run.sh](new_run.sh#L30-L68), [init_run.sh](init_run.sh#L46-L69), [README.md](README.md#L73-L85)

One convention to internalize immediately: **the system name comes from the FASTA header, not from any file name you choose**. A header `>MyProtein` puts all outputs under `runs/MyProtein/<run_id>/`, and every module resolves that same path from the system file — which is precisely how each one finds the previous module's output.

Sources: [README.md](README.md#L269-L272), [init_run.sh](init_run.sh#L27-L35)

> [!TIP]
> Each run keeps a full provenance trail: `config/` holds the live, editable copies of every stage config, and each stage additionally copies the exact file it read to `<stage>/<name>.used.yaml` beside its output. If you ever edit a config between two stages of the same run, the difference is recoverable from the snapshots.

Sources: [README.md](README.md#L278-L297), [shared/config.sh](shared/config.sh#L20-L35)

## A Framework Built on Conventions

Three small conventions keep the five modules decoupled, and they explain most of the repository's structure.

**One file for all site-specific paths.** `shared/paths.sh` is the single place holding cluster-wide locations — the framework root, where `runs/` lives, your micromamba/conda binary, temp space, and optional CUDA pins. Every module sources it, so making the framework work on your cluster means editing one file.

Sources: [shared/paths.sh.template](shared/paths.sh.template#L1-L28), [README.md](README.md#L117-L121)

**Default config → working copy → used snapshot.** Every module ships a tracked `config/X.default.yaml` as the reference; the first run auto-creates an untracked working copy `config/X.yaml` for you to edit; and each stage snapshots what it actually read as `X.used.yaml`. A fresh clone therefore needs no setup step, and per-system tuning never pollutes the repository.

| File | Tracked in git? | Purpose |
|------|-----------------|---------|
| `config/X.default.yaml` | yes | reference values; never edited in place |
| `config/X.yaml` | no (gitignored) | your working copy — edit this one |
| `<stage output>/X.used.yaml` | n/a | copy of the config that produced that output |
| `runs/<sys>/<rid>/run.used.yaml` | n/a | copy of the system file that produced that run |

Sources: [CONFIG.md](CONFIG.md#L11-L27), [shared/config.sh](shared/config.sh#L5-L19)

**Predictable, non-destructive outputs.** The run schema defines exactly what each stage must produce, and a collision policy enforces safety: absent output directories are created, existing non-empty ones stop the run with a warning, `--force` replaces only the selected stage, and overwriting a stage that feeds later modules prints a staleness warning without deleting anything downstream.

Sources: [shared/schema.md](shared/schema.md#L17-L77)

## Requirements and Design Principles

Before installing, check your environment against this table:

| Requirement | Details |
|-------------|---------|
| OS / hardware | Linux with an NVIDIA GPU (CUDA). GPU stages: MD production, model training, generation. CPU-only stages: featurization, clustering, analysis. |
| Environment manager | [micromamba](https://mamba.readthedocs.io/) recommended (what installs were tested with); conda also works — point `MAMBA_BIN` at it. |
| Scheduler | SLURM assumed by the provided batch scripts, but every stage can also be run directly. |
| Cluster portability | Cluster-agnostic: all site-specific locations live in `shared/paths.sh`; SLURM directives are adjusted for your partitions. |

Sources: [README.md](README.md#L105-L121)

Two architectural principles follow from this setup. First, modules are **isolated environments**: each `install.sh` builds a self-contained environment under that module's `tools/` directory so modules cannot interfere with each other — with the single exception that modules 4 and 5 deliberately share one `idp-env`. Second, the pipeline is **config-driven, not hard-coded**: behaviour is controlled entirely by YAML configs plus the system file, with nothing hard-coded per system.

Sources: [README.md](README.md#L193-L197), [README.md](README.md#L303-L309)

> [!TIP]
> The optional GPU engine `cupotential` (NVIDIA's OpenMM plugin) can speed up module 3, but stock OpenMM is the default — and stock and cupotential checkpoints are *not interchangeable*, so a resumed run must keep the same engine recorded in `.engine`.

Sources: [README.md](README.md#L203-L221), [README.md](README.md#L249-L255)

## Repository Structure at a Glance

The layout mirrors the pipeline exactly — five module directories in workflow order, two bootstrap scripts at the root, one `shared/` contract layer, and a `runs/` tree created as you work:

```
IDPAnneal/
  README.md                       overview, pipeline, installation, usage
  CONFIG.md                       complete configuration reference
  new_run.sh                      create a system and its first run
  init_run.sh                     add a run to an existing system
  shared/
    paths.sh.template             framework-wide locations (copy to paths.sh)
    config.sh                     config working-copy helpers
    schema.md                     per-module output contracts
  conformation_pool_generation/   module 1
  clustering/                      module 2
  multitemp_aamd/                 module 3
  learning_thermodynamics/        module 4  (amino/  spib/  tm/)
  generation_and_backmapping/     module 5
  validation/                     ensemble-level figures and notebooks
  runs/<system>/<run_id>/<module>/  all per-run outputs
```

Sources: [README.md](README.md#L91-L103), [shared/schema.md](shared/schema.md#L4-L14)

Every module directory follows the same internal pattern: a `README.md` documenting its inputs/outputs/config, an `install.sh` for its environment, a `config/` folder with `*.default.yaml` files, an `envs/` folder with the conda spec, and one wrapper script that acts as its orchestrator. Once you've seen one module, you know the shape of all five.

Sources: [README.md](README.md#L299-L301)

## Where to Go Next

This overview gave you the map; the following pages walk the territory in a deliberate order:

1. **[Quick Start](2-quick-start)** — get a minimal end-to-end example running, to anchor the abstractions above in something concrete.
2. **[Installation and Module Environments](3-installation-and-module-environments)** — build the five module environments on your machine or cluster, step by step.
3. **[Running the Pipeline End to End](4-running-the-pipeline-end-to-end)** — drive all five stage orchestrators with the system file and `--run-id`, exactly as sketched in this overview.
4. **[Architecture Overview](5-architecture-overview)** — a deeper structural treatment of the module boundaries and shared contracts introduced here.
5. **[Run Directory Contract and Data Flow](6-run-directory-contract-and-data-flow)** — the full `runs/<system>/<run_id>/` schema, stage-by-stage deliverables, and the collision policy.

When you're ready for the deep dive, follow the pipeline order: [Conformational Pool Generators](7-conformational-pool-generators) → [Clustering and Seed Structure Selection](9-clustering-and-seed-structure-selection) → [MD Campaign Orchestration](10-md-campaign-orchestration) → [SPIB Reaction Coordinates and Metastable States](14-spib-reaction-coordinates-and-metastable-states) → [Thermodynamic Maps Generative Model](15-thermodynamic-maps-generative-model) → [Sampling and Nearest-Neighbour Backmapping](16-sampling-and-nearest-neighbour-backmapping). Keep [Configuration Reference](18-configuration-reference) and [HPC Deployment with SLURM](19-hpc-deployment-with-slurm) open as companions throughout.
