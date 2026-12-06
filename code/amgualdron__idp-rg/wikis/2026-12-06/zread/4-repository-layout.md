

This page is your map of the `idprg` repository. It explains what every top-level directory contains, how the pieces relate to each other, and — crucially for beginners — which files are *source code you edit* versus *artifacts the code generates*. After reading it, you will know where to look when you want to make a prediction, inspect a result, retrain a model, or find the paper's figures.

## The Big Picture: One Repository, Two Roles

The repository serves two purposes at once. First, it is an installable **Python package** — the `idprg/` directory — that predicts the full equilibrium distribution P(R_g) of the radius of gyration of an intrinsically disordered protein (IDP) from its amino-acid sequence. Second, it is a **research compendium**: the data, pre-trained models, result tables, experiment scripts, and LaTeX sources that reproduce every number in the accompanying write-ups. The two predictors inside the package — an MLP network and a 21-parameter closed form — both output the same two-exponent distribution, and their released weights live in `model/` [Sources: [README.md](README.md#L1-L16), [pyproject.toml](pyproject.toml#L4-L5)]

The flow from input to output crosses exactly three zones: your sequence enters the package, the package reads the checked-in model artifacts, and the CLI writes scored outputs to `results/`. Everything else in the repository orbits this pipeline.

```mermaid
flowchart LR
    SEQ["Amino-acid sequence"] --> DESC
    subgraph pkg["idprg/ — the package"]
        DESC["descriptors.py<br/>9 sequence descriptors"]
        NET["network.py<br/>MLP → lnA, S_m, u"]
        CF["closed_form.py<br/>21 params → lnA, S_m, u"]
        DIST["distribution.py<br/>P(Rg): pdf, moments, quantiles"]
        CLI["cli.py<br/>idprg predict / evaluate / train / ..."]
    end
    subgraph art["Checked-in artifacts"]
        MODEL["model/<br/>network.eqx · closed_form.json"]
        DATA["data/<br/>proteins.csv · md_fits.csv"]
        RES["results/<br/>generated score tables"]
    end
    MODEL --> NET
    MODEL --> CF
    DESC --> NET
    DESC --> CF
    NET --> DIST
    CF --> DIST
    DIST --> CLI
    DATA --> CLI
    CLI --> RES
```

Sources: [idprg/__init__.py](idprg/__init__.py#L17-L35), [idprg/cli.py](idprg/cli.py#L14-L16), [README.md](README.md#L97-L108)

## Top-Level Directory Map

Here is the complete top-level layout. The first four entries are what you touch as a *user* of the package; the rest are research material.

```
idp-rg/
├── pyproject.toml      package metadata, dependencies, the `idprg` command
├── README.md           overview: install, use, accuracy, a repo table
├── MODEL.md            the model card (scope, architecture, validity)
├── idprg/              THE PACKAGE — library modules + CLI
├── model/              released weights: network.eqx, network.json, closed_form.json
├── data/               protein tables, MD fits, benchmark, proteome FASTA, data/README.md
├── results/            generated score tables (metrics.json, *_val.csv, ablations.csv, ...)
├── paper/              LaTeX write-ups, figure scripts, generated figures/
├── experiments/        side projects (STARLING comparison, closed-form u-term tests)
├── proteome/           proteome-wide profiling scripts + proteome/results/
├── runs/               training/fit outputs (mostly untracked; runs/starling/ is tracked)
└── tests/              test_reproduce.py — frame-free reproduction checks
```

Sources: [README.md](README.md#L97-L108), [pyproject.toml](pyproject.toml#L17-L22)

## `idprg/` — The Package Core

This is the only directory that becomes an installable package: `pyproject.toml` declares exactly `packages = ["idprg"]` and registers the console script `idprg = "idprg.cli:main"`, so installing the project puts the `idprg` command on your PATH [Sources: [pyproject.toml](pyproject.toml#L11-L22)]

Each module has one responsibility, and their names mirror the pipeline stages of the diagram above:

| Module | Responsibility |
|---|---|
| `descriptors.py` | Computes the sequence descriptors (SCD parts, SHD, contact energy, FCR, charge patches, N) from the amino-acid sequence alone; the inputs to both predictors |
| `network.py` | The default predictor: an MLP (9 → 512 → 512 → 2, GELU) mapping standardized descriptors to the distribution parameters, plus its amplitude law |
| `closed_form.py` | The alternative predictor: linear regressions on four descriptors and ln N, fitted by maximum likelihood; documented in full in `paper/closed_form.tex` |
| `distribution.py` | The two-exponent distribution itself — normalisation, moments, CDF and quantiles by quadrature; numpy functions for users, JAX functions for training |
| `data.py` | Loads the `data/` tables, defines the evaluation splits (standard, test, length, sticky) and locates the MD frame store via `IDPRG_FRAMES` |
| `metrics.py` | Scores a predicted distribution against MD frames: NLL, moment errors, Wasserstein-1 percentage |
| `mdfit.py` | Per-protein maximum-likelihood fits (free and law-constrained) backing `data/md_fits.csv` |
| `ablations.py` | The ablation grid: retrains/refits with one change each, writing `results/ablations.csv` |
| `cli.py` | The `idprg` command with subcommands `predict`, `evaluate`, `train`, `fit-closed-form`, `fit-md`, `ablations` |

Two small files complete the package. `__init__.py` exposes the one-function user API — `idprg.predict(sequences)` returns a DataFrame with mean, standard deviation, skewness, excess kurtosis, ν, S_m and lnA per sequence — and `__main__.py` makes `python -m idprg` work as an alias for the CLI [Sources: [idprg/__init__.py](idprg/__init__.py#L1-L35), [idprg/__main__.py](idprg/__main__.py#L1-L4), [idprg/cli.py](idprg/cli.py#L1)]

> [!TIP]
> Notice the boundary between `distribution.py` and the predictors: `network.py` and `closed_form.py` only produce the parameter triple (lnA, ln S_m, u); everything you actually see — densities, moments, quantiles — comes from `distribution.py`. If you want to plot P(R_g), you never touch the model modules; you call `distribution.pdf(rg, lnA, ln S_m, nu)` with the values `predict()` returned [Sources: [idprg/__init__.py](idprg/__init__.py#L22-L30), [idprg/distribution.py](idprg/distribution.py#L9-L10)]

## `model/` and `data/` — The Checked-In Ground Truth

`model/` holds the released predictors exactly as shipped: `network.eqx` (the Equinox weights), `network.json` (the specification, which includes the weights' SHA-256 digest), and `closed_form.json` (the 21 fitted parameters). Nothing in this directory is regenerated by you unless you deliberately retrain [Sources: [README.md](README.md#L99-L100), [MODEL.md](MODEL.md#L8-L9)]

`data/` holds the scientific ground truth the models were trained against: `proteins.csv` (the cleaned table of 4,609 simulated proteins with their MD moments, split labels and cluster IDs), `md_fits.csv` (per-protein maximum-likelihood distribution fits), `benchmark.csv` and `benchmark_methods.csv` (the experimental SAXS benchmark and other methods' predictions), and the human proteome FASTA. Its `README.md` is essential reading — it documents the HPS1 simulations (298 K, 150 mM salt), the three-step cleaning that produced 4,609 proteins from 4,743 runs, and the cluster-based split (3,223 training / 695 validation / 691 test proteins) [Sources: [README.md](README.md#L101-L102), [data/README.md](data/README.md#L3-L12), [data/README.md](data/README.md#L15-L44)]

## `results/` and `paper/` — Generated Outputs, Still Checked In

`results/` contains every score the project quotes: `metrics.json` (all summary numbers), per-protein score tables named `<model>_<set>.csv` for the validation, test, length, sticky and benchmark sets, plus `ablations.csv` and `ce_threshold_cv.csv`. You do not edit these files by hand — the CLI's `evaluate` and `ablations` commands write them [Sources: [README.md](README.md#L103-L104), [idprg/cli.py](idprg/cli.py#L14-L16)]

`paper/` is where numbers become documents. The write-ups (`summary.tex`, `formulas.tex`, `closed_form.tex`, `captions.tex`) quote every number through macros in `numbers.tex`, which is *generated* by `paper/make_numbers.py` from `results/`, `model/` and `data/` — no MD frames needed. Figures are produced by `paper/make_figures.py` into `paper/figures/` (PNG at 300 dpi plus PDF), with the numbers they quote stored in `figure_metrics.json`. This is what the pipeline produces:

![A predicted P(Rg) distribution for one validation protein](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig0_intro_example.png?raw=true)

Sources: [README.md](README.md#L105-L106), [paper/make_numbers.py](paper/make_numbers.py#L1-L8), [paper/make_figures.py](paper/make_figures.py#L1-L9)

> [!TIP]
> The generated files are checked in, and the test suite polices them: `python paper/make_numbers.py --check` exits with an error if any generated table is out of date, and the README states plainly that "the tests fail while a generated file is out of date." So after rerunning anything that writes to `results/`, rerun `make_numbers.py` before running the tests [Sources: [paper/make_numbers.py](paper/make_numbers.py#L7), [README.md](README.md#L92-L94)]

## `experiments/`, `proteome/`, `runs/` — The Research Workbenches

These three directories are downstream analyses, deliberately kept out of the package's critical path. `experiments/` holds self-contained side projects, each with its own README. The STARLING comparison samples a diffusion-model ensemble generator for the benchmark proteins and writes to `runs/starling/`; the `u_terms` directory tests extended closed-form parameterizations and is described explicitly as "working material, not part of the release." Both READMEs state the same discipline: their scripts **do not touch `model/` or `results/`** [Sources: [experiments/starling/README.md](experiments/starling/README.md#L1-L6), [experiments/u_terms/README.md](experiments/u_terms/README.md#L4-L8)]

`proteome/` scales the predictors up to the human proteome: `disorder.py` predicts disordered regions first, then `characterize.py` runs both predictors over whole proteins and cut-out IDRs, writing `proteome/results/predictions.csv` (plus `.parquet`) with descriptors, both predictors' parameters, and out-of-range flags. The other scripts (`rg_groups.py`, `size_vs_nu.py`, `nu_pair.py`, `domain_map.py`, `shuffle_*.py`) produce the analysis plots stored alongside in `proteome/results/`. The `runs/` directory holds training and fit outputs and is generally untracked — with the single exception of `runs/starling/`, which is tracked because the STARLING ensembles are shared results [Sources: [proteome/characterize.py](proteome/characterize.py#L1-L12), [experiments/starling/README.md](experiments/starling/README.md#L4-L6)]

## Root Files: `pyproject.toml`, `README.md`, `MODEL.md`, and `tests/`

The three root documents divide their labor cleanly. `pyproject.toml` defines the package: Python ≥ 3.10, the scientific stack (numpy, scipy, pandas, jax, equinox, optax), the optional `[paper]` extra that adds matplotlib, and the `idprg` console script. `README.md` is the practical entry point — install, usage examples, and an accuracy table — while `MODEL.md` is the formal model card covering what the model predicts, its scope (HPS1 at 298 K and 150 mM salt, *not* experiment), and every architectural constant [Sources: [pyproject.toml](pyproject.toml#L8-L14), [README.md](README.md#L32-L45), [MODEL.md](MODEL.md#L3-L18)]

`tests/test_reproduce.py` is a single file of frame-free reproduction checks: it verifies the shipped `network.eqx` matches the SHA-256 recorded in `network.json`, that `descriptors.table()` reproduces the protein table to 1e-12, that non-standard residues are rejected, and that the released models re-score to the stored `results/` tables within 1e-10. Running `python -m pytest tests/` is therefore the fastest way to confirm your installation reproduces the release exactly [Sources: [tests/test_reproduce.py](tests/test_reproduce.py#L1-L2), [tests/test_reproduce.py](tests/test_reproduce.py#L19-L44)]

![Domain map of disordered regions across the human proteome, produced by proteome/domain_map.py](https://github.com/amgualdron/idp-rg/blob/main/proteome/results/domain_map.png?raw=true)

## Where to Go Next

With the layout in hand, a natural reading path through this catalog is:

1. **Make your first prediction** — follow [Quick Start](2-quick-start), then study the programmatic interface in [Python Prediction API](3-python-prediction-api).
2. **Understand how the code fits together** — continue to [Architecture Overview](5-architecture-overview), which expands the diagram above into the design of the package.
3. **Learn the data conventions** — the splits and tables you just saw in `data/` are detailed in [MD Frame Store and Tables](15-md-frame-store-and-tables) and [Cluster-Based Split Discipline](16-cluster-based-split-discipline).
4. **Drive everything from the terminal** — every command the CLI offers is documented in [CLI Command Reference](21-cli-command-reference).
5. **See how the whole thing reproduces** — the generated-versus-checked-in contract and the sealed test split are the subject of [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).
