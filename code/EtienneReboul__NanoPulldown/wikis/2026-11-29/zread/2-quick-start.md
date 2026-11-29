

This page takes you from a fresh clone to your first completed folding run and its final report, on a single machine. NanoPulldown is a local, protein-protein-only bait/prey screening pipeline: it reuses AlphaPulldown's UniProt-ID-driven screening strategy, folds every bait×prey pair **locally with ESMFold2-Fast** on Apple Silicon (MLX/Metal) — no MSA, no templates, no cluster — then rescores with OpenMM minimization, pyDock energy and PLIP contact analysis, and produces **one report at the end**.

The entire workflow is deliberately simple to drive: one `Snakefile`, one `rule all`, one command — everything runs on one machine straight through from sequence annotation to the final report. Your involvement reduces to two actions: **expand your input proteins into pair specs** (one `nanopulldown` CLI call), then **launch Snakemake** (one command).

Sources: [README.md](README.md#L1-L12), [README.md](README.md#L14-L18), [Snakefile](Snakefile#L92-L96)

## The Big Picture: What One Run Does

Before typing anything, it helps to know what the command you are about to run will actually do. Every run has two stages, executed back-to-back by a single `snakemake` invocation:

```mermaid
flowchart TD
    subgraph S1["Stage 1 — Preprocessing (needs internet)"]
        A1["Sequence annotation<br/>domains (InterProScan/ScanProsite)<br/>disorder + MoRF (AIUPred)<br/>ELM motifs · coiled coils · IDR×IDR"]
        A2["data/annotation/&lt;pair&gt;/annotation.yaml<br/>(proposed domains — curation optional)"]
        A1 --> A2
    end
    subgraph S2["Stage 2 — Folding (Apple Silicon GPU via MLX/Metal)"]
        B1["run_esmfold2<br/>1 seed × N diffusion samples<br/>no MSA, no templates"] --> B2["OpenMM minimization"] --> B3["Rescoring<br/>ipSAE / iLIS / Pinc + pair ipTM<br/>pyDock energy"] --> B4["PLIP contact analysis"]
    end
    R["reports/report.zip<br/>(unzip → report.html) — the ONE report"]
    A2 --> B1
    B4 --> R
```

Conceptually, the pipeline mirrors a biochemical pulldown experiment computationally — a bait protein is used to "catch" interacting preys from a candidate pool, and structure prediction decides which pairs look like real binders:

![Pulldown concept](https://github.com/EtienneReboul/NanoPulldown/blob/main/presentation/figures/pulldown.png?raw=true)

![AF2 pipeline](https://github.com/EtienneReboul/NanoPulldown/blob/main/presentation/figures/af2_pipeline.png?raw=true)

Every step of both stages is a `nanopulldown` CLI command (`src/nanopulldown/`, run as `python -m nanopulldown` with `src/` on `PYTHONPATH`, so no per-env install is needed); `nanopulldown --help` lists them all, and each can also be run by hand the same way Snakemake runs it.

Sources: [README.md](README.md#L28-L50), [README.md](README.md#L41-L47), [Snakefile](Snakefile#L88-L90)

## Prerequisites

The default configuration targets one specific hardware profile. Verify you have all four before starting:

| Requirement | Detail | Why |
| --- | --- | --- |
| Apple Silicon Mac | Folding runs on the unified-memory GPU via MLX/Metal | ESMFold2-Fast loads ~25 GB per model instance into shared memory |
| Docker Desktop | Runs the PLIP and AIUPred containers | PLIP's image has no arm64 build — enable "Use Rosetta for x86/amd64 emulation" |
| Internet access | Preprocessing calls UniProt, InterProScan, ELM web services | Folding itself is local and offline |
| Conda (miniconda/miniforge) | Creates the controller env and all per-rule envs via `--use-conda` | Snakemake builds each rule's env automatically on first use |

> [!TIP]
> The DeepCoil coiled-coil step needs one extra manual action on Apple Silicon: its env targets Python 3.7, which conda-forge does not build for osx-arm64. Build it once under Rosetta with `CONDA_SUBDIR=osx-64 conda env create -p ~/miniconda3/envs/nanopulldown-deepcoil -f envs/deepcoil.yaml`, then point `annotate.deepcoil.conda_env` at that prefix in `config.local.yaml` (nothing needed on Linux).

If you are not on a Mac, the same pipeline runs on SLURM clusters (IFB, CAIUS) with CUDA folding — see [HPC Cluster Profiles](25-hpc-cluster-profiles); this page focuses on the single-machine path.

Sources: [README.md](README.md#L82-L85), [README.md](README.md#L649-L662), [README.md](README.md#L145-L152)

## Step 0 — Install the Controller Environment

The controller environment drives Snakemake orchestration for both stages; the per-rule compute environments (`envs/esmfold2.yaml`, `envs/minimize.yaml`, …) are built automatically by `--use-conda` the first time each rule runs. Create it and install the `nanopulldown` command:

```bash
conda env create -f envs/controller.yaml && conda activate nanopulldown
pip install -e .        # or, without installing: PYTHONPATH=src python -m nanopulldown ...
```

The env carries Python 3.11, Snakemake ≥ 8.4, pyarrow (the Snakefile reads `configs/pairs.parquet`), pandas, requests, datavzrd and mamba. `pip install -e .` puts the `nanopulldown` CLI on your PATH (it maps to `nanopulldown.cli:main`); the package itself is deliberately light — only pyyaml and pyarrow — because each command pulls in its own heavy dependencies only when it runs.

Verify the CLI works:

```bash
nanopulldown --help
```

Sources: [README.md](README.md#L62-L67), [envs/controller.yaml](envs/controller.yaml#L1-L30), [pyproject.toml](pyproject.toml#L10-L22), [src/nanopulldown/cli.py](src/nanopulldown/cli.py#L103-L115)

## Step 1 — Per-Machine Configuration

Copy the example file to `config.local.yaml` (gitignored, never committed). The Snakefile deep-merges it on top of `config.yaml` when present. One field is mandatory:

```bash
cp config.local.yaml.example config.local.yaml
```

```yaml
annotate:
  interproscan:
    email: "you@yourinstitute.org"   # REQUIRED — EBI rejects requests with no contact address
```

> [!TIP]
> Without this e-mail the very first preprocessing step fails: the EBI InterProScan API rejects requests with no contact address. This is the single most common first-run blocker — set it before anything else. This is also exactly what the cookiecutter template asks you for when generating a new project.

The same file optionally carries the DeepCoil env prefix (see the tip above) and an AIUPred docker platform override if the image lacks an arm64 build.

Sources: [config.local.yaml.example](config.local.yaml.example#L1-L13), [README.md](README.md#L578-L598)

## Step 2 — Declare the Proteins to Screen

NanoPulldown needs to know your baits and preys. It uses **AlphaPulldown spec syntax**, one protein per line:

| Spec | Meaning |
| --- | --- |
| `ID` | full-length protein by UniProt accession, e.g. `Q9M548` |
| `ID:N` | N copies of the protein (oligomerization state) |
| `ID:start-stop` | a region only, 1-based inclusive |
| `ID:N:start-stop` | N copies of a region |

You have two ways to declare inputs:

1. **Default lists (simplest):** put one spec per line in `configs/baits.txt` and `configs/preys.txt`. Without any `inputs:` block, the expander computes their cross product, following AlphaPulldown's bait-file × prey-file convention.
2. **A run overlay's `inputs:` block (recommended for real runs):** declare sources in a `config_<run>.yaml` — file lists, inline accessions, UniProt GO/InterPro queries, or IP-MS result tables. A minimal example:

```yaml
# config_myrun.yaml
run_name: "myrun"
inputs:
  baits:
    - list: configs/baits.txt
  preys:
    - list: configs/old_preys.txt
pairs_file: configs/pairs_myrun.txt
```

A run overlay also redirects outputs to `*_myrun` directories (annotation, results, reports, logs) so parallel runs never overwrite each other's data — and it is selected everywhere with `--run-config config_myrun.yaml` (equivalently `$NANOPULLDOWN_RUN_CONFIG`).

Note two things you get *for free*: every run automatically receives **controls** — the baits' known direct partners as positive controls and a matched decoy set as negatives (configurable or disable-able in `config.yaml`'s `controls:` block). Also, re-running expansion only *adds* new pairs; it never rewrites existing rows.

Sources: [README.md](README.md#L69-L81), [config_bpm6_curated.yaml](config_bpm6_curated.yaml#L1-L37), [configs/_schema.md](configs/_schema.md#L3-L10), [README.md](README.md#L337-L343), [src/nanopulldown/cli.py](src/nanopulldown/cli.py#L12-L14)

## Step 3 — Expand Inputs into Pair Specs

This one CLI command resolves every accession to its UniProt sequence, assigns chains, computes per-pair token counts, and writes the pair table Snakemake will execute. Preview first, then expand:

```bash
nanopulldown --run-config config_myrun.yaml inputs expand --dry-run   # preview counts, writes nothing
nanopulldown --run-config config_myrun.yaml inputs expand
```

The expansion produces (all generated, gitignored):

| Output | Content |
| --- | --- |
| `configs/pairs.parquet` | one row per pair: accessions, chain copies, regions, chain sequences, `n_tokens` |
| `configs/proteins.parquet` | UniProt names/gene/organism per accession — the display names reports use |
| `configs/inputs_<run>.parquet` | which input source selected each protein, plus IP-MS columns |
| `configs/pairs_<run>.txt` | the run's pair list — point your config's `pairs_file:` at it |

Pairs whose combined length exceeds `esmfold2.max_tokens` are **skipped** (memory grows roughly quadratically with pair length). You can also preview individual controls before committing: `nanopulldown inputs positives` lists the baits' known partners with evidence tiers, and `nanopulldown inputs decoys` previews the matched decoy set.

**Watch the decoy cost.** Each decoy is paired with every bait — the default 500 decoys × 10 bait fragments = 5,000 extra pairs to fold. For an exploratory first run, lower `n` or disable decoys with `controls: {decoys: {enabled: false}}` in your overlay.

Sources: [README.md](README.md#L75-L81), [README.md](README.md#L394-L424), [README.md](README.md#L426-L435), [configs/_schema.md](configs/_schema.md#L12-L31), [src/nanopulldown/cli.py](src/nanopulldown/cli.py#L22-L31)

## Step 4 — Run the Pipeline

One command runs both stages end to end:

```bash
NANOPULLDOWN_RUN_CONFIG=config_myrun.yaml snakemake --use-conda --cores 4 \
  --resources gpu=1 docker_heavy=2 --keep-going --retries 2 --rerun-incomplete
```

Each flag matters for a first run:

| Flag | Purpose |
| --- | --- |
| `--use-conda` | builds each rule's environment automatically on first use (the fold env download is the slow part of a first run) |
| `--cores 4` | local parallelism |
| `--resources gpu=1` | **REQUIRED, every invocation** — caps `run_esmfold2` at one concurrent model load |
| `docker_heavy=2` | concurrency cap for minimize/PLIP containers; keeps them from running alongside a model load |
| `--keep-going` | one failed pair's downstream steps are skipped instead of idling the whole run |
| `--retries 2` | reruns transiently failing jobs (docker, OpenCL, web services) |
| `--rerun-incomplete` | reruns jobs a crash left half-written |

> [!TIP]
> `--resources gpu=1` is not optional, despite looking like a tuning knob. ESMFold2-Fast loads ~25 GB per instance into Apple Silicon's shared unified memory, and nothing in the pipeline itself guards against concurrent loads — no lock, no safety net. Omit the flag and `--cores 4` will happily load 4 models at once, which will likely OOM-crash your machine. Start `docker_heavy` low (2) and watch Activity Monitor before raising it.

Sources: [README.md](README.md#L82-L97), [README.md](README.md#L20-L26), [Snakefile](Snakefile#L92-L96)

## Step 5 — Read the One Report

When the run finishes, everything lands in a single artifact:

```bash
unzip reports_myrun/report.zip   # → report.html
```

The report (a Snakemake report bundled with datavzrd tables and a dark theme) contains the run-wide results table, per-pair domain×domain confidence heatmaps, minimization energy traces, PLIP contact heatmaps, ELM/SPARROW/min-iPAE analyses, and — if controls were on — the decoy-calibrated hit calling per bait (conformal p-values, BH q-values, and recall of the positive controls). Interactive tables are browsable via the bundled datavzrd entries; CSVs sit alongside every figure section.

A good sanity target for a very first run is the kept smoke-test pair: `example_toy__example_toy`, a ubiquitin homodimer, whose curated entry in `configs/curated_domains.yaml` is the worked reference for a reviewed annotation.

Sources: [README.md](README.md#L44-L47), [README.md](README.md#L422-L424), [README.md](README.md#L631-L636), [Snakefile](Snakefile#L82-L86)

## Alternative: Generate a Ready-to-Run Project Instead

Rather than editing configs by hand, the cookiecutter template asks you a short questionnaire and writes a complete, runnable project — its own run overlay, bait/prey lists, a `config.local.yaml` pre-filled with your e-mail, and a copy of the pipeline itself at the current commit:

```bash
pipx install cookiecutter   # or pip install / conda install -c conda-forge cookiecutter
cookiecutter gh:EtienneReboul/NanoPulldown --directory cookiecutter
```

| Prompt | What it sets |
| --- | --- |
| Project name / slug / run name | directory and the `config_<run>.yaml` suffix |
| Author e-mail | InterProScan contact address (required) |
| Baits / preys | comma-separated AlphaPulldown specs → `configs/baits_<run>.txt`, `configs/preys_<run>.txt` |
| Organism taxon | NCBI taxon id for the decoy pool and same-organism partners |
| Fragment mode | cut baits/preys into their annotated domains (two-hybrid style) |
| Positive controls / decoys | known partners and/or a matched decoy set, folded against every bait |
| `max_tokens` | ESMFold2 limit on total residues per pair (default 1050) |
| `docker_heavy_pool` | concurrent minimize/PLIP jobs |
| `init_git` | `git init` the new project |

Answers are validated before generation (lowercase slug, whole numbers, well-formed specs). After generation, the new project already contains everything this page describes — skip to Step 3 with its generated overlay. Details: [Cookiecutter Project Template](3-cookiecutter-project-template).

Sources: [README.md](README.md#L52-L60), [cookiecutter/README.md](cookiecutter/README.md#L5-L33), [cookiecutter/cookiecutter.json](cookiecutter/cookiecutter.json#L1-L50)

## Visual Map of the Files You Will Touch

A beginner's first run only ever touches the paths on the left column — everything under `data/`, `results/`, `logs/`, `reports/` is generated:

```text
NanoPulldown/
├── Snakefile                  # the whole pipeline, one default rule all — you never edit this
├── config.yaml                # shared defaults (pairs:, engines, controls) — rarely edit
├── config.local.yaml          # YOUR machine: e-mail, DeepCoil env — you create this
├── config_<run>.yaml          # your run overlay: inputs:, dirs:, pairs_file:
├── configs/
│   ├── baits.txt, preys.txt   # default bait/prey lists (AlphaPulldown specs)
│   ├── pairs.parquet          # GENERATED — what Snakemake actually runs
│   ├── proteins.parquet       # GENERATED — display names for reports
│   └── curated_domains.yaml   # optional hand curation; never blocks a run
├── envs/                      # conda envs, built by --use-conda
├── src/nanopulldown/          # the package behind every rule's command
├── data/  results/  logs/  reports/   # GENERATED runtime outputs
└── cookiecutter/              # the project template
```

Sources: [README.md](README.md#L578-L598), [README.md](README.md#L600-L624), [config.yaml](config.yaml#L4-L14)

## Common First-Run Failures

| Symptom | Cause | Fix |
| --- | --- | --- |
| Machine swaps / OOM-crashes mid-folding | missing `--resources gpu=1`, so several ~25 GB models load at once | always pass `--resources gpu=1` |
| Annotation jobs fail at InterProScan | no contact e-mail configured | set `annotate.interproscan.email` in `config.local.yaml` |
| PLIP containers fail to start | arm64 Mac, no Rosetta emulation | enable "Use Rosetta for x86/amd64 emulation" in Docker Desktop |
| `run_esmfold2` dies on `No module named 'mlx'` | controller env's python placed on `PATH` by hand, shadowing rule envs | activate the env with `conda activate nanopulldown`, never export PATH manually |
| One failing pair idles the whole run | missing `--keep-going` | include the long-run flag set shown in Step 4 |

Sources: [README.md](README.md#L20-L26), [README.md](README.md#L118-L130), [README.md](README.md#L652-L655), [config.local.yaml.example](config.local.yaml.example#L9-L10)

## Where to Go Next

You now have the minimal loop working: declare inputs → `inputs expand` → `snakemake`. The natural reading order from here:

1. **[Cookiecutter Project Template](3-cookiecutter-project-template)** — generate real projects instead of hand-editing configs
2. **[Launching Long Runs Safely](4-launching-long-runs-safely)** — the detached `nohup`/`caffeinate` pattern for multi-day screens
3. **[Architecture Overview](5-architecture-overview)** — how the stages, rules and package layers fit together
4. **[Pair Specification Schema](11-pair-specification-schema)** — every column of `configs/pairs.parquet` and the curation workflow
5. **[Configuration Reference](22-configuration-reference)** — every key in `config.yaml` and the overlays
6. **[CLI Command Reference](23-cli-command-reference)** — the full command surface hinted at by `nanopulldown --help`
7. **[GPU Resource Guarding](24-gpu-resource-guarding)** — the full story behind the `gpu=1` and `docker_heavy` resource flags
