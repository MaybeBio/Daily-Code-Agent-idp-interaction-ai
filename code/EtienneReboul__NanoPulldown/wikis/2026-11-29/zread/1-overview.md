

NanoPulldown is a local, single-machine pipeline for protein–protein interaction screening: you give it a **bait** protein and a list of **prey** candidates (identified by UniProt IDs), and it folds every bait×prey pair into 3D structures, rescores them with physics and statistics, and produces exactly one browsable HTML report. It reuses [AlphaPulldown](https://github.com/KosinskiLab/AlphaPulldown)'s UniProt-ID-driven bait/prey screening strategy but replaces AlphaFold-multimer with **ESMFold2-Fast** — no multiple-sequence alignments (MSA), no templates, no cluster required. It runs end-to-end on a single machine, including a laptop with Apple Silicon.
Sources: [README.md](README.md#L1-L10), [pyproject.toml](pyproject.toml#L5-L13)

This page gives you a map of what the project is, how its pipeline is organized, and where everything lives in the repository — the orientation you need before running your first screen.

## The problem it solves

Experimental affinity-purification mass spectrometry (IP-MS) produces lists of *possible* interactors — dozens to hundreds of proteins per bait — with no structural evidence of which ones physically bind. AlphaPulldown answers this by folding bait×prey pairs with AlphaFold-multimer, but that typically demands a GPU cluster, MSAs, and template databases. NanoPulldown's premise: fold **protein-only complexes** locally with ESMFold2-Fast on Apple Silicon (MLX/Metal) or any CUDA GPU, one seed and one diffusion sample per pair, no pose clustering — then add the analysis layer AlphaPulldown leaves out: OpenMM minimization, interface rescoring (ipSAE / iLIS / Pinc / ipTM), pyDock energies, PLIP contact maps, and decoy-calibrated hit calling, all rolled into **ONE report**.
Sources: [README.md](README.md#L1-L10), [Snakefile](Snakefile#L1-L21)

## How the pipeline works

The entire pipeline is **one `Snakefile` with one `rule all` and one command** — no mid-run checkpoints, no cluster profile required. It flows straight through five phases: input resolution, sequence annotation, GPU folding, structural rescoring, and report generation.

```mermaid
flowchart LR
    subgraph S1["1 · Inputs & Controls"]
        A["baits + preys<br/>(UniProt specs)"] --> B["nanopulldown<br/>inputs expand"]
        B --> C["configs/pairs.parquet"]
        B --> D["+ known-partner<br/>positives"]
        B --> E["+ matched<br/>decoy set"]
    end
    subgraph S2["2 · Preprocessing (internet)"]
        F["Sequence annotation:<br/>domains · disorder · ELM motifs<br/>coiled coils · IDR pairing"]
    end
    subgraph S3["3 · Folding (GPU)"]
        G{"fold.engine?"}
        G -->|esmfold2 default| H["ESMFold2-Fast<br/>MLX/Metal or CUDA"]
        G -->|colabfold| I["AlphaFold2-multimer<br/>+ MMseqs2 MSA"]
    end
    subgraph S4["4 · Rescoring & analysis"]
        J["OpenMM<br/>minimization"] --> K["ipSAE / iLIS / Pinc<br/>pyDock energy"]
        J --> L["PLIP contact<br/>analysis"]
    end
    S1 --> S2 --> S3 --> S4 --> M["5 · ONE report<br/>reports/report.zip"]
```

Every stage is a `nanopulldown` CLI command (from `src/nanopulldown/`), so each step can also be run by hand — useful for debugging or re-running a single pair. The heavy third-party tools (PLIP, AIUPred) run in containers, and each rule declares its own conda environment in `envs/`.
Sources: [Snakefile](Snakefile#L1-L70), [src/nanopulldown/cli.py](src/nanopulldown/cli.py#L1-L21), [README.md](README.md#L23-L40)

Two conventions worth noticing as a beginner: outputs are gzipped structures (`sample_<i>.cif.gz` + a `fold.parquet` score table) that downstream tools read as-is, and both folding engines write the *same* output format, so minimization, PLIP, and reporting are shared regardless of which engine you choose.
Sources: [Snakefile](Snakefile#L40-L48), [README.md](README.md#L252-L262)

> [!TIP]
> The CLI dispatcher (`cli.py`) imports nothing below a command until that command runs — stdlib-only at startup. This is why one controller environment can host commands whose heavy dependencies (OpenMM, MLX, pliparser) live in separate per-rule conda environments. If you ever see an import error, it almost always means the wrong conda env was active for that rule.

## GPU resource guarding: the one thing you must not skip

**`--resources gpu=1` is required on every invocation.** ESMFold2-Fast loads ~25 GB per instance into the GPU's shared memory, and nothing in the pipeline itself prevents Snakemake from loading several models at once — the flag is the only guard telling the scheduler to run one fold job at a time. Omit it with `--cores 4` and four models load concurrently, which typically ends in an out-of-memory crash. A second resource, `docker_heavy=N`, keeps minimization and PLIP containers from running alongside a model load.
Sources: [README.md](README.md#L12-L21), [README.md](README.md#L60-L68)

## What is in the repository

The project has three layers: the **pipeline** (Snakefile + `src/nanopulldown/` package), the **declarative configuration** (YAML files + `configs/`), and **tooling** (conda environments, cookiecutter template, cluster scripts).

```
NanoPulldown/
├── Snakefile                  # the ONE pipeline definition (1,851 lines, heavily documented)
├── config.yaml                # shared defaults: pairs list, engines, controls
├── config_<experiment>.yaml   # per-run overlays (one per experiment)
├── src/nanopulldown/          # the Python package — every rule is a CLI command
│   ├── cli.py                 # command dispatcher (inputs, annotate, fold, plip, plot, ...)
│   ├── inputs/                # resolve baits/preys, fragments, positives, decoys
│   ├── annotate/              # domains, disorder, ELM, coiled coils, IDR pairing
│   ├── fold/                  # esmfold2.py (MLX) + colabfold.py (CUDA)
│   ├── structure/             # minimize, metrics, minipae, pydock, clashes
│   ├── plip/                  # contact parsing & aggregation
│   └── report/                # plots, tables, calibration, report.zip bundle
├── configs/                   # baits/preys/pairs lists, domain curation, _schema.md
├── envs/                      # one conda env per pipeline stage
├── profiles/                  # SLURM profiles for the IFB and CAIUS clusters
├── cookiecutter/              # project template for starting a new screen
├── scripts/                   # cluster setup + launch helpers (IFB, CAIUS, ColabFold)
├── notebooks/                 # exploratory analysis notebooks
└── report/                    # report templates (datavzrd tables, figures)
```

Sources: [Snakefile](Snakefile#L71-L110), [src/nanopulldown/cli.py](src/nanopulldown/cli.py#L23-L80)

The Python package mirrors the pipeline stages exactly, which makes the codebase navigable: `inputs/` produces the pair table, `annotate/` and `structure/` hold the science, `plip/` and `report/` hold the analysis outputs. The core dependencies are deliberately tiny (stdlib + pyyaml + pyarrow); every stage's heavy dependencies live only in its own conda environment.
Sources: [pyproject.toml](pyproject.toml#L12-L20), [src/nanopulldown/cli.py](src/nanopulldown/cli.py#L1-L21)

The pipeline produces rich per-pair and global figures — domain×domain confidence heatmaps, interface-metric distributions, minimization energy traces, and PLIP contact maps:

![Interface metric distributions across a screen](https://github.com/EtienneReboul/NanoPulldown/blob/main/presentation/figures/pipe_metric_violins.png?raw=true)

![PLIP contact analysis between bait and prey domains](https://github.com/EtienneReboul/NanoPulldown/blob/main/presentation/figures/pipe_plip_contacts.png?raw=true)

## One experiment, one overlay: the run-config pattern

The repository ships many `config_<experiment>.yaml` files because each scientific screen is expressed as a lightweight **run overlay** on top of the shared `config.yaml`. An overlay sets a run name, redirects all output directories, and declares its `inputs:` (bait/prey lists, IP-MS tables, GO/InterPro queries); everything else inherits. Run it by setting `NANOPULLDOWN_RUN_CONFIG=config_<run>.yaml`.
Sources: [config_bpm6_curated.yaml](config_bpm6_curated.yaml#L1-L14), [config.yaml](config.yaml#L7-L16)

Adding a new screen should require **only** (1) an overlay YAML and (2) a bait/prey list — the pair table is generated for you by `nanopulldown inputs expand`, which also attaches automatic **controls**: each bait's known direct partners as positive controls (evidence-tiered from UniProt/IntAct/BioGRID data) and a length- and composition-matched decoy set as negatives, enabling decoy-calibrated hit calling.
Sources: [config.yaml](config.yaml#L8-L15), [README.md](README.md#L347-L361)

## Where it runs

The same pipeline runs unchanged on three platforms; only the fold backend, container runtime, and scheduler differ:

| Aspect | Mac (default) | IFB cluster | CAIUS (Strasbourg) |
| --- | --- | --- | --- |
| Folding backend | MLX/Metal (`envs/esmfold2.yaml`) | torch/CUDA (`envs/esmfold2_cuda.yaml`) | torch/CUDA, H200 nodes |
| Scheduler | none — one machine | SLURM (`profiles/ifb`) | SLURM (`profiles/caius`) |
| Containers | `docker run` | `apptainer run` (`.sif` images) | `apptainer run` |
| Distinctive strength | simplicity, laptop-scale runs | 5-sample ensembles, ~9× per-pair compute | 24 h walltime chunks, micromamba setup |

Sources: [README.md](README.md#L142-L160), [README.md](README.md#L200-L216)

## Starting a new project

You do not edit this repository to start a screen — you instantiate it. The bundled **cookiecutter template** asks for project name, baits, preys, organism, and whether you want fragment mode and controls, then writes a ready-to-run project: a fresh run overlay, your bait/prey lists, and a copy of the pipeline at the current commit.
Sources: [README.md](README.md#L42-L45), [cookiecutter/README.md](cookiecutter/README.md#L1-L16)

> [!TIP]
> The template copies tracked files from the git checkout it lives in (`hooks/post_gen_project.py`), so it never carries a second copy of the pipeline code. Pin a pipeline version per project with `cookiecutter --checkout <tag>`; a project also records its source commit in `.nanopulldown-template.json` for reproducibility.

## Where to go next

Read in this order, following your goal:

| Your goal | Start here |
| --- | --- |
| Run your first screen on a Mac | [Quick Start](2-quick-start) |
| Set up a new bait×prey project from scratch | [Cookiecutter Project Template](3-cookiecutter-project-template) |
| Launch a multi-day production run safely | [Launching Long Runs Safely](4-launching-long-runs-safely) |
| Understand the codebase and data flow | [Architecture Overview](5-architecture-overview) |
| Choose a folding engine or run on a cluster | [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine), [HPC Cluster Profiles](25-hpc-cluster-profiles) |
