

This page introduces **idprg**, a Python package and command-line tool that predicts how large and how variable an intrinsically disordered protein (IDP) is, given only its amino-acid sequence. Rather than outputting a single number, `idprg` predicts the **full equilibrium distribution P(R_g)** of the radius of gyration R_g — the mean, the width, the skewness, and the tails. All predictions reproduce HPS1 coarse-grained molecular-dynamics simulations at 298 K and 150 mM salt, and the repository ships with the trained models, the data tables, the results, and a reproduction test suite.

Sources: [README.md](/README.md#L1-L15), [idprg/\_\_init\_\_.py](/idprg/__init__.py#L1-L10), [MODEL.md](/MODEL.md#L1-L12)

## What the Package Predicts

The scientific core is a **two-exponent distribution** (the Victor–Lhuillier form). Writing s = R_g / S_m, the density is

```
p(s) ∝ exp(−A [s^δ/δ + s^−g/g]),   δ = 1/(1−ν),   g = 3/(3ν−1)
```

where **S_m** is the most probable R_g (the mode), **A** sets the width, and **ν ∈ (1/3, 1)** sets the asymmetry: the s^−g term is the excluded-volume wall that keeps the chain from collapsing to zero size, and the s^δ term is the stretched tail at large R_g. Everything a beginner needs to know about a prediction fits into three learned numbers — (ln A, ln S_m, u), where ν is derived from u — and every summary statistic (mean, standard deviation, skewness, excess kurtosis, quantiles) is then computed from that density by numerical quadrature.

Sources: [README.md](/README.md#L10-L15), [idprg/distribution.py](/idprg/distribution.py#L1-L12), [MODEL.md](/MODEL.md#L15-L20)

The figure below illustrates the flagship idea: from one protein's sequence (top left, α-synuclein) to its predicted R_g distribution, compared against the simulated ensemble.

![Intro example: sequence to P(Rg)](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig0_intro_example.png?raw=true)

## One Output, Two Predictors

`idprg` ships two interchangeable predictors that share the same output distribution, so you can trade a little accuracy for interpretability or speed:

| | **The network** (default) | **The closed form** |
|---|---|---|
| Parameter count | 268,808 (an MLP of 9 → 512 → 512 → 2, plus 6 law coefficients) | 21 (19 linear coefficients + 2 threshold constants) |
| Input | 9 standardized sequence descriptors | 4 descriptors + ln N + s₊/N, linearly |
| Released artifact | `model/network.eqx` (JAX/Equinox) + `model/network.json` | `model/closed_form.json` (also written in full in `paper/closed_form.tex`) |
| Training method | Maximum likelihood on stored MD frames of 3,223 proteins | Maximum likelihood on all 30,000 stored frames per training protein, with a weak ridge penalty |
| Retraining cost | ~1 minute on CPU | ~10 minutes on CPU |
| Validation ⟨R_g⟩ error | 1.84% | 2.53% |
| Best for | Accuracy as the default predictor | Inspectability — every coefficient is readable in LaTeX |

Sources: [README.md](/README.md#L7-L8), [MODEL.md](/MODEL.md#L23-L56), [idprg/descriptors.py](/idprg/descriptors.py#L26-L28)

Both predictors are trained the same way (maximum likelihood against molecular-dynamics frames), which is what makes their results directly comparable. The nine descriptors they consume — charge-decorations (SCD), hydropathy decoration (SHD), a contact-energy window score, charge fraction, patchiness, and stickiness — are all computed from the sequence alone using the HPS1 residue parameters (charge q and hydropathy λ for each of the 20 amino acids).

Sources: [idprg/descriptors.py](/idprg/descriptors.py#L1-L28), [idprg/descriptors.py](/idprg/descriptors.py#L33-L35)

## How a Prediction Flows Through the Code

The architecture is deliberately linear: a sequence goes in, descriptors are computed, a model maps them to distribution parameters, and the distribution module turns those parameters into moments and densities. The diagram below shows both the prediction path (what you will use) and the training path (what regenerates the released models).

```mermaid
flowchart LR
    subgraph prediction["Prediction (works offline, models included)"]
        A["Amino-acid sequence"] --> B["idprg.descriptors<br/>9 sequence descriptors<br/>(SCD, SHD, contact energy, ...)"]
        B --> C{"predictor"}
        C -->|default| D["network.eqx<br/>MLP 9→512→512→2"]
        C -->|--closed-form| E["closed_form.json<br/>21 linear coefficients"]
        D --> F["ln A, ln S_m, u"]
        E --> F
        F --> G["idprg.distribution<br/>two-exponent p(s),<br/>quadrature on ln s"]
        G --> H["mean_rg, std_rg,<br/>skew, exkurt"]
        G --> I["P(R_g) grid,<br/>quantiles"]
    end
    subgraph training["Training / refitting (needs the MD frame store)"]
        J["data/: proteins.csv,<br/>md_fits.csv, frame store"] --> K["idprg train /<br/>idprg fit-closed-form"]
        K --> L["model/ artifacts<br/>(bit-identical to release)"]
    end
    L -.-> D
    L -.-> E
```

Sources: [idprg/\_\_init\_\_.py](/idprg/__init__.py#L25-L35), [idprg/distribution.py](/idprg/distribution.py#L14-L30), [idprg/cli.py](/idprg/cli.py#L1-L11)

> [!TIP]
> The `network.eqx` artifact is an [Equinox](https://docs.kidger.site/equinox/) model — a neural-network library built on JAX. You do not need to know JAX to *use* `idprg`, but it explains why training and evaluation run in float64 and reproduce bit-identically from a fixed seed.

The same three parameters (ln A, ln S_m, u) appear everywhere: the Python API returns them as columns of a pandas DataFrame, the CLI prints them per sequence, and the distribution module consumes them. This one-parameterization-fits-all design is what lets `idprg predict --density` plot full probability curves and `idprg evaluate` score them against simulation frames with the same code.

Sources: [idprg/\_\_init\_\_.py](/idprg/__init__.py#L25-L35), [idprg/cli.py](/idprg/cli.py#L32-L45)

## Accuracy at a Glance

All errors below are measured against HPS1 simulations of proteins that share **no 30%-identity sequence cluster** with any training protein — a strict protection against memorization. ⟨R_g⟩ and σ errors are mean absolute relative errors; W₁ is the median Wasserstein-1 distance between predicted and simulated distributions, as a percentage of ⟨R_g⟩.

| Model | Split | Proteins | ⟨R_g⟩ error | σ error | W₁ | NLL per frame |
|---|---|---|---|---|---|---|
| network | validation | 695 | 1.84% | 4.73% | 1.47% | 1.1525 |
| closed form | validation | 695 | 2.53% | 5.81% | 1.79% | 1.1620 |
| network | test | 691 | 2.02% | 4.69% | 1.53% | 1.1379 |
| closed form | test | 691 | 2.53% | 5.09% | 1.82% | 1.1462 |

Sources: [README.md](/README.md#L55-L76)

An important framing for beginners: **the model predicts what HPS1 gives, not experiment**. Against an experimental benchmark of 122 SAXS-measured proteins, both predictors deviate from experiment by about the same amount as the HPS1 simulation itself does (~13% error vs. 12.5% for the simulation) — so the predictor faithfully inherits the force field, strengths and biases included. Weak regimes are also documented: very sticky chains (high contact energy) and compact chains are where errors grow.

Sources: [MODEL.md](/MODEL.md#L110-L130), [README.md](/README.md#L70-L76)

![Validation distributions: predicted vs. simulated](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig2_val_distributions.png?raw=true)

## What Is in the Repository

The repository is organized into five layers, each independently explorable: the installable package, the frozen released models, the data, the computed results, and the paper-generation pipeline.

```
idp-rg/
├── idprg/          ← the Python package (predict, descriptors, distribution, network, closed_form, ...)
├── model/          ← released artifacts: network.eqx, closed_form.json (+ hashes & specs in .json)
├── data/           ← proteins.csv (4,609 proteins), md_fits.csv, benchmark.csv; frame store fetched separately
├── results/        ← metrics.json, per-protein score CSVs, ablations.csv — every quoted number lives here
├── paper/          ← LaTeX write-ups, figures, and scripts that regenerate every number and figure
├── proteome/       ← whole-proteome analysis scripts (disorder, size-vs-ν maps, shuffle controls)
├── experiments/    ← external-comparison studies (STARLING) and contact-energy fitting notebooks
├── tests/          ← frame-free reproduction checks (hashes, descriptors, distribution numerics)
└── pyproject.toml  ← pip-installable; provides the `idprg` console command
```

Sources: [README.md](/README.md#L96-L111), [pyproject.toml](/pyproject.toml#L16-L21)

| Path | Role | Key contents |
|---|---|---|
| `idprg/` | The package — everything imports from here | `descriptors`, `distribution`, `network`, `closed_form`, `data`, `metrics`, `mdfit`, `ablations`, `cli` |
| `model/` | Frozen released predictors | `network.eqx`, `network.json` (SHA-256 of the weights), `closed_form.json` |
| `data/` | Simulation data tables | 4,609 proteins split 3,223 / 695 / 691 (train / val / test) by sequence cluster |
| `results/` | All scored outputs | `metrics.json`, `network_val.csv`, `closed_form_test.csv`, `ablations.csv`, ... |
| `paper/` | Write-ups and their generators | `summary.tex`, `formulas.tex`, `closed_form.tex`, `make_figures.py`, `make_numbers.py` |

Sources: [README.md](/README.md#L96-L111), [data/README.md](/data/README.md#L30-L43)

## Built-In Principles Worth Knowing Early

Three design decisions shape everything else in this repository, and they are unusual enough to flag upfront.

**Reproducibility is enforced, not aspirational.** Retraining with `idprg train --split standard --seed 42` reproduces the released network bit for bit (SHA-256-checked), and the test suite verifies hashes, descriptor values, and distribution numerics *without* needing the large frame store.

Sources: [README.md](/README.md#L78-L94), [tests/test_reproduce.py](/tests/test_reproduce.py#L1-L13)

**The test split is treated as a scarce resource.** Sequences were clustered at 30% identity and whole clusters assigned to splits, so no test protein resembles a training one. The test set was scored exactly once per released model, after freezing — there is an explicit log of every opening. This is why the numbers above are trustworthy estimates of real-world performance rather than optimistic artifacts.

Sources: [data/README.md](/data/README.md#L30-L43), [data/README.md](/data/README.md#L107-L129)

> [!TIP]
> The large MD frame store (`idp_rg_frames.npy`, 543 MiB) is intentionally *not* in the repository — only scripts that retrain or rescore need it, via `--frames PATH` or the `IDPRG_FRAMES` environment variable. Prediction with the released models works without it.

Sources: [data/README.md](/data/README.md#L84-L93)

**Generated numbers have a single source of truth.** Tables in the README and model card are rewritten by `paper/make_numbers.py` from `results/`; hand-editing them is forbidden and the tests fail while a generated file is stale.

Sources: [README.md](/README.md#L93-L94), [MODEL.md](/MODEL.md#L77-L79)

## Your First Prediction

Installation is a single editable pip install (Python ≥ 3.10; dependencies: numpy, scipy, pandas, jax, equinox, optax), and the CLI accepts either a raw sequence or a FASTA file:

```bash
pip install -e .
idprg predict MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA
```

which prints one CSV row per sequence with `mean_rg`, `std_rg` (nm), `skew`, `exkurt`, and the distribution parameters `nu`, `S_m`, `lnA`. From Python, `idprg.predict([...])` returns the same table as a DataFrame, and `idprg.distribution.pdf(rg, lnA, ln S_m, nu)` gives you the full density for plotting.

Sources: [README.md](/README.md#L17-L53), [pyproject.toml](/pyproject.toml#L12-L21)

## Where to Go Next

This documentation follows a learning path from hands-on usage to research depth. The recommended progression:

| Step | Page | Why read it |
|---|---|---|
| 1 | [Quick Start](2-quick-start) | Install, first predictions, and the CLI in practice |
| 2 | [Python Prediction API](3-python-prediction-api) | `idprg.predict()`, densities, quantiles from Python |
| 3 | [Repository Layout](4-repository-layout) | A guided tour of every directory |
| 4 | [Architecture Overview](5-architecture-overview) | How the modules fit together internally |
| 5 | [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) | The mathematics behind p(s) |
| 6 | [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law) / [21-Parameter Closed Form](13-21-parameter-closed-form) | Deep dives into each predictor |
| 7 | [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics) | Why the evaluation numbers can be trusted |

If your goal is applied prediction, follow steps 1–3 and stop. If you want to extend, retrain, or audit the science, continue through the Deep Dive section in catalog order.
