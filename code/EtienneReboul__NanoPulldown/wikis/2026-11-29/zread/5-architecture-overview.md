

NanoPulldown is a protein–protein interaction discovery pipeline that folds bait–prey complexes with modern structure prediction engines, rescores the resulting interfaces, mines contacts, and reports everything in a single HTML bundle. This page maps the system's architecture: how the Snakemake workflow layer, the `nanopulldown` Python package, the configuration system, and the cluster deployment machinery fit together. It is the entry point for the Deep Dive section — every stage documented afterward is one node of the graphs below.

Sources: [Snakefile](Snakefile#L1-L13), [Snakefile](Snakefile#L84-L97)

## The Two-Tier Design: Snake Over Python

The repository separates **orchestration** from **implementation**. The root `Snakefile` owns the DAG, scheduling policy, and engine selection, but almost no logic: every rule is a thin shell block that invokes a `nanopulldown` CLI command. All real work lives in the package under `src/nanopulldown/`, organized by pipeline phase (`annotate/`, `fold/`, `structure/`, `plip/`, `report/`) plus shared foundations (`core/`, `services/`). The Snakefile injects the package into each job via a `PYTHONPATH=src` prefix baked into the command string — jobs never pip-install the package into their conda environments.

```mermaid
flowchart TB
    subgraph ORCH["Orchestration Layer"]
        SNAKE["Snakefile<br/>DAG · engine swap · digests · resources"]
        PROF["profiles/ifb · profiles/caius<br/>SLURM executor settings"]
    end
    subgraph BUS["Command Bus"]
        CLI["nanopulldown CLI<br/>lazy dispatcher, stdlib only"]
    end
    subgraph PKG["nanopulldown package (src/)"]
        INPUTS["inputs/<br/>pairs · decoys · controls · fragments"]
        ANN["annotate/<br/>domains · disorder · ELM · coils · IDR"]
        FOLD["fold/<br/>esmfold2 · colabfold"]
        STRUCT["structure/<br/>minimize · metrics · clashes · minipae · pydock"]
        PLIP["plip/<br/>chain_split · cxc_config · aggregate"]
        REPORT["report/<br/>plots · tables · bundle · calibration"]
        CORE["core/<br/>config · containers · specs · proteins · fold_table"]
    end
    subgraph INFRA["Execution Infrastructure"]
        CONDA["envs/*.yaml<br/>one conda env per rule"]
        OCI["container_runtime<br/>docker / apptainer (PLIP, AIUPred)"]
    end
    SNAKE -- "PYTHONPATH=src python -m nanopulldown" --> CLI
    CLI --> INPUTS & ANN & FOLD & STRUCT & PLIP & REPORT
    CORE --> SNAKE
    CONDA -.-> ORCH
    OCI -.-> ANN & PLIP
```

Sources: [Snakefile](Snakefile#L103-L116), [cli.py](src/nanopulldown/cli.py#L1-L14)

> [!TIP]
> The `PYTHONPATH` prefix goes *inside* the shell command (`NP = f'PYTHONPATH="{REPO / "src"}" python -m nanopulldown'`) rather than into `os.environ`, because Snakemake strips conflicting environment variables from conda jobs (`conda_block_conflicting_envvars`). This single decision is why the pipeline needs no per-environment package installation.

## The Pipeline as a Two-Stage DAG

The workflow is a straight-through, checkpoint-free pipeline in two stages. **Stage 1 (preprocessing)** annotates sequences — domains, disorder, coiled coils, ELM motifs, IDR complementarity — and is deliberately organized around *unique sequences* rather than pairs: since the bait appears in every pair, per-pair annotation jobs would duplicate identical web-service calls and AIUPred container runs roughly 2× per pair. Batch rules fill a per-sequence cache (`data/annotation/_cache/`), and a cheap per-pair `merge_annotation` rule assembles from it. **Stage 2 (folding)** is per pair: fold → OpenMM minimization → interface metrics (ipSAE/iLIS/Pinc) → PLIP contact analysis → pyDock energy → figures, culminating in the run's only report artifact, `report.zip`, built by an `onsuccess` hook.

```mermaid
flowchart TD
    subgraph S1["Stage 1 · Preprocessing (internet, CPU)"]
        A1["annotate_domains_batch"] --> C(("annotation/_cache/"))
        A2["annotate_disorder_batch"] --> C
        A3["annotate_coils_batch"] --> C
        C --> M["merge_annotation<br/>(per pair)"]
        C --> ELM["fetch_elm / annotate_elm"]
        C --> IDR["fetch_idr_reference /<br/>idr_compatibility"]
    end
    subgraph S2["Stage 2 · Folding & Rescoring (GPU)"]
        FE{"fold.engine"}
        F2["run_esmfold2<br/>or run_colabfold_chunk_NNN"]
        FE --> F2
        F2 --> MIN["minimize_cif (OpenMM)"]
        MIN --> MET["compute_metrics<br/>ipSAE · iLIS · Pinc"]
        MIN --> PL["run_plip → plip_parse →<br/>aggregate_plip"]
        MIN --> PYD["pydock_energy"]
        PL --> MP["slim_minipae"]
    end
    subgraph RPT["Reporting (per bait)"]
        TAB["collect_results_table"]
        CAL["decoy_calibration"]
        DZ["datavzrd tables"]
        FIGS["per-pair figures"]
        ZIP(("report.zip"))
    end
    M --> FE
    ELM --> TAB
    IDR --> TAB
    MET & PYD & MP --> TAB
    TAB --> CAL & DZ & FIGS
    CAL & DZ & FIGS --> ZIP
```

The default target `rule all` enumerates every deliverable — annotation files, per-pair heatmaps, contact CSVs, per-bait report pages — with two ColabFold-only MSA figures conditionally appended. Run-wide sequence analyses (ELM, IDR, min-iPAE) are wired in as optional output lists whose membership is decided by feature flags (`annotate.elm.enabled`, `annotate.deepcoil.enabled`, `minipae.enabled`) at parse time.

Sources: [Snakefile](Snakefile#L14-L48), [Snakefile](Snakefile#L416-L429), [Snakefile](Snakefile#L381-L404), [Snakefile](Snakefile#L1849-L1851)

## The Command Bus: Lazy CLI Dispatch

`cli.py` is intentionally minimal: stdlib-only, no framework, a single `COMMANDS` registry mapping `group → command → ("module:function", help)`. Nothing below a command is imported until that command runs, so every per-rule conda environment — minimize has no plotting stack, for one — can load the dispatcher and pull in only its own dependencies. Each command is a module-level `main()` that parses its own `sys.argv`, which also keeps the modules runnable standalone.

| Group | Responsibility | Representative commands | Implementation modules |
|---|---|---|---|
| `inputs` | Build the run's pairs (before Snakemake, internet) | `expand`, `resolve`, `fragments`, `decoys`, `positives` | `inputs.expand`, `inputs.decoys`, `inputs.controls` |
| `annotate` | Sequence annotation | `domains`, `disorder`, `merge`, `elm`, `idr-pairs`, `cdd` | `annotate.batch`, `annotate.elm`, `annotate.idr_pairs` |
| `colabfold` | MSA-based engine | `msa`, `fold`, `convert`, `tidy` | `fold.colabfold` |
| *(top-level)* | Folding & structure analysis | `fold`, `minimize`, `metrics`, `minipae`, `clashes`, `pydock`, `calibrate` | `fold.esmfold2`, `structure.*`, `report.calibration` |
| `plip` | Contact analysis | `split-chains`, `restore-chains`, `cxc-config`, `aggregate` | `plip.*` |
| `plot` / `table` / `report` | Figures, tables, HTML bundle | `domain-heatmap`, `violins`, `results`, `build` | `report.plots.*`, `report.tables`, `report.bundle` |

Sources: [cli.py](src/nanopulldown/cli.py#L22-L90), [cli.py](src/nanopulldown/cli.py#L92-L115)

## Dual Folding Engines: Conditional Rule Generation

The pipeline ships two interchangeable folding backends selected by `fold.engine` in config — `esmfold2` (default) or `colabfold`. The Snakefile resolves this at parse time and uses *conditional rule generation*: an `if ENGINE == "colabfold":` block defines the MSA + chunk rule set, an `elif PAIRS_PER_LOAD <= 0:` branch defines the single-pair-per-job `run_esmfold2` rule, and chunk rules for ColabFold are generated dynamically in a `for` loop with names like `run_colabfold_chunk_000`. Crucially, both engines converge on an identical output contract — `results/<pair>/raw/sample_<i>.cif.gz` plus a `fold.parquet` score table (schema in `core/fold_table.py`) — so every downstream rule (minimize, metrics, PLIP) is engine-agnostic and written exactly once.

| Dimension | ESMFold2-Fast (default) | ColabFold / AlphaFold2-multimer |
|---|---|---|
| MSAs / templates | None | Paired + unpaired MSA, MMseqs2 web server or local MMseqs2-GPU |
| Hardware | Apple Silicon MLX/Metal, or CUDA (`backend: torch` → `esmfold2_cuda` env) | CUDA only |
| Sampling | `num_seeds` × `num_diffusion_samples` | `num_models` × `num_seeds` per pair |
| Job granularity | 1 pair per job, or chunks via `pairs_per_load` | Always chunked (`fold_chunks_colabfold.json` plan) |
| Rule set | `run_esmfold2` | `colabfold_msa` + generated `run_colabfold_chunk_NNN` |
| Conda env | `envs/esmfold2.yaml` / `esmfold2_cuda.yaml` | `envs/colabfold.yaml`, `envs/colabfold_msa.yaml` |

![ESMFold2 architecture (project presentation assets)](https://github.com/EtienneReboul/NanoPulldown/blob/main/presentation/figures/esmfold2_arch.png?raw=true)

Because both engines write to the same `results/<pair>/raw/` layout, a finished fold from one engine looks finished to the other — the Snakefile's documented remedy is to give each engine its own `dirs:` via a per-run config overlay.

Sources: [Snakefile](Snakefile#L50-L67), [Snakefile](Snakefile#L131-L142), [Snakefile](Snakefile#L906-L979), [Snakefile](Snakefile#L981-L999)

## Configuration: Three Layers and a Lazy Reader

Configuration is a deep-merge of up to three YAML layers, resolved identically by the Snakefile and by every CLI job: the base `config.yaml`, an optional machine-specific `config.local.yaml`, and an optional per-run overlay named by `$NANOPULLDOWN_RUN_CONFIG` (e.g. `config_bpm6_full.yaml`), which carries a run's own `pairs:` and `dirs:`. All paths are relative to the repo root, discovered by searching upward from the cwd for a directory holding `config.yaml` and `configs/` — or pinned via `$NANOPULLDOWN_REPO`. A `LazyConfig` mapping defers `load_config()` until first key access, so modules holding a module-level `CFG` read no file at import time and correctly pick up a `--run-config` set after import.

| Layer | File | Purpose | Activation |
|---|---|---|---|
| 1. Base | `config.yaml` | Defaults, engine, dirs, scheduling | Always |
| 2. Machine | `config.local.yaml` | Site-specific overrides (git-ignored) | Deep-merged when present |
| 3. Run | `config_<run>.yaml` | Per-run pairs + output dirs + engine | `$NANOPULLDOWN_RUN_CONFIG` / `--run-config` |

Sources: [config.py](src/nanopulldown/core/config.py#L1-L15), [config.py](src/nanopulldown/core/config.py#L26-L64), [config.py](src/nanopulldown/core/config.py#L68-L89), [Snakefile](Snakefile#L118-L128)

## Cross-Platform Execution: Conda First, Containers for Two Tools

The dependency strategy is uniform across machines: *every* rule runs in a conda env from `envs/*.yaml` (`--use-conda`), on the Mac and on the SLURM clusters alike, with only the fold env differing per backend. Exactly two third-party tools ship as container images — PLIP and AIUPred — and both route through one abstraction, `core/containers.py`, which turns `execution.container_runtime` into either `docker run` (Mac) or `apptainer run/bind` (clusters without a docker daemon), normalizing mounts, workdir, GPU flags (`--gpus all` vs `--nv`), and entrypoints. This keeps the portability problem small: swapping a Mac run for an IFB run changes one config value and the profile, not the rules.

Sources: [Snakefile](Snakefile#L138-L142), [containers.py](src/nanopulldown/core/containers.py#L1-L17), [containers.py](src/nanopulldown/core/containers.py#L35-L67)

## Scheduling, Digests, and Resource Guarding

This is where the architecture earns its keep for long, expensive runs. Four mechanisms interlock:

**Content-digest rerun triggers.** Rules do not take the shared specs file as input — that would mark every job outdated whenever any pair is added. Instead each rule carries SHA-1 content digests as params: `SPEC_KEY` (chains/sequences/roles), `CUR_KEY` (curated domains), `LABEL_KEY` (display names). Snakemake's params rerun-trigger then reruns *exactly* the jobs whose pair changed.

> [!TIP]
> After folding begins, adding pairs re-chunks the fold plan. To stop jobs from re-parsing a moved plan, the controller writes its chunk layout to JSON (`fold_plan()`) and remote jobs — which re-parse the Snakefile on each node — read that file back instead of recomputing it; dry runs never write it, so a parallel inspection cannot swap the plan under queued jobs.

**GPU resource guarding.** Folding claims the string resource `gpu=1` as a *hard cap*, not a hint: the ESMFold2-Fast checkpoint loads ~25 GB into Apple Silicon's unified memory, and concurrent model loads OOM-crashed the machine. CPU-heavy container work claims `docker_heavy`, whose total pool (`scheduling.docker_heavy_pool`) keeps PLIP/minimize from overlapping a model load. On SLURM, `fold_resources()` maps each chunk's largest pair to a *GPU class* (model, memory, partition, walltime from a measured `t(n) = base + coef·(n/600)^exp` time fit), and a profile-level cap (`gpu=25` on IFB) throttles concurrent GPU jobs.

**SLURM job packing.** Seconds-long CPU steps are grouped (`annot`, `protein_fig`, `pair_plip`, `pair_post`, `bait_report`) so a profile with `group-components` packs N connected components into one `sbatch` — the job asks for the sum of members' CPUs/memory and the longest member's runtime. Folding and minimization deliberately stay outside the groups.

| Mechanism | Guarded resource | Where configured |
|---|---|---|
| `gpu=1` fold claim | Concurrent model loads (unified-memory OOM) | Rule resources + `--resources gpu=1` |
| `docker_heavy` pool | Container-heavy CPU steps vs model loads | `scheduling.docker_heavy_pool` |
| GPU classes | Which GPU model a chunk lands on | `hpc.gpu_classes` (max_tokens tiers) |
| Time-fit walltime | SLURM `runtime` per fold job | `hpc.fold_time_fit` / `colabfold.time_fit` |
| Token limit | Pairs dropped before folding (quadratic memory) | `esmfold2.max_tokens` / `colabfold.max_tokens` |

Sources: [Snakefile](Snakefile#L176-L189), [Snakefile](Snakefile#L295-L310), [Snakefile](Snakefile#L859-L903), [Snakefile](Snakefile#L991-L999), [Snakefile](Snakefile#L144-L149)

## Deployment Topology: One Workflow, Three Runtimes

The same Snakefile runs on an Apple Silicon Mac (local executor), the IFB Core Cluster, and CAIUS, each behind a `profiles/<site>/config.yaml`. A profile pins the executor (`slurm`), software deployment (prebuilt conda envs), global caps, and per-rule SLURM sizing — GPU fold jobs take their partition/model/walltime from the config's `hpc:` block instead, because chunk rule names only exist at parse time and cannot be listed under `set-resources`. Container runtime flips from `docker` to `apptainer` per site, and pre-downloaded model weights (`esmfold2.hf_home`, `HF_HUB_OFFLINE=1`) let offline GPU nodes skip the internet.

| Concern | Mac (local) | IFB cluster | CAIUS cluster |
|---|---|---|---|
| Launch | `snakemake --use-conda --cores 4` | `snakemake --profile profiles/ifb` | `scripts/caius/run.sh` |
| Folding | MLX/Metal | CUDA H200/L40S | CUDA (public GPU partition) |
| Containers | Docker Desktop | Apptainer | Apptainer |
| Job packing | n/a | Groups only | Groups + `group-components` |
| Web-dependent steps | Anywhere | Login node setup scripts | Login node (`scripts/caius/setup.sh`) |

Sources: [Snakefile](Snakefile#L92-L96), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L1-L37), [profiles/ifb/config.yaml](profiles/ifb/config.yaml#L39-L73), [Snakefile](Snakefile#L765-L781)

## Repository Map

The top-level layout mirrors the architecture directly — orchestration at the root, the package under `src/`, infrastructure under `envs/`/`profiles/`, and run definitions as `config_*.yaml` overlays at top level with their bait/prey/pair/decoy lists under `configs/`:

```
NanoPulldown/
├── Snakefile                  # orchestration: DAG, engine swap, digests, scheduling
├── config.yaml                # base config (layer 1)
├── config_<run>.yaml …        # per-run overlays (layer 3), one per experiment
├── profiles/
│   ├── ifb/config.yaml        # SLURM profile: executor, caps, set-resources
│   └── caius/config.yaml      # SLURM profile with group-components packing
├── envs/                      # per-rule conda envs (analysis, esmfold2(+_cuda),
│   …                          #   colabfold(+_msa), minimize, pydock, deepcoil, sparrow…)
├── configs/                   # run inputs: baits/preys/pairs txt, decoys,
│   …                          #   curated_domains.yaml, pairs.parquet, skipped_too_long tsv
├── src/nanopulldown/          # the package (command bus targets)
│   ├── cli.py                 # lazy dispatcher registry
│   ├── core/                  # config, containers, specs, proteins, fold_table
│   ├── inputs/ annotate/ fold/ structure/ plip/ report/ services/
├── report/                    # RST captions + datavzrd table configs for report.zip
├── scripts/                   # per-site setup/run/supervise shell scripts
├── notebooks/, presentation/  # exploratory analysis, slide figures
└── cookiecutter/              # new-project template (own run config + configs/)
```

The `cookiecutter/` tree generates a fresh experiment directory — a `config_<run>.yaml` overlay plus its `configs/` — encoding the run-overlay pattern as the sanctioned way to start a new analysis without forking the base config.

Sources: [Snakefile](Snakefile#L240-L264), [cli.py](src/nanopulldown/cli.py#L92-L100)

## Where to Read Next

With the layering in place, follow the data: the DAG's Stage 1 is dissected in [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing); the two Stage 2 engines in [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine) and [ColabFold Alternative Engine](8-colabfold-alternative-engine); the post-fold chain in [Minimization and Interface Rescoring](9-minimization-and-interface-rescoring) and [PLIP Contact Analysis](10-plip-contact-analysis). For the input side, see [Pair Specification Schema](11-pair-specification-schema) and [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting); for operational deep dives, [GPU Resource Guarding](24-gpu-resource-guarding) and [HPC Cluster Profiles](25-hpc-cluster-profiles). The full command surface and config keys are catalogued in [CLI Command Reference](23-cli-command-reference) and [Configuration Reference](22-configuration-reference).
