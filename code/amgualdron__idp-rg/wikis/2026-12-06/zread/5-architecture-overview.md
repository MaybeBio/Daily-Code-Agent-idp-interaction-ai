

This page maps the internal architecture of `idprg` for developers who have already run the [Quick Start](2-quick-start) and browsed the [Repository Layout](4-repository-layout). The design is a deliberately narrow pipeline: **sequence → descriptors → predictor → two-exponent distribution → moments**. Two predictors (a neural network and a 21-parameter closed form) compete for the same role, and everything downstream of them is shared. Reading this page gives you the layer map, the central interface contract, and the data flows you need before diving into the statistical or model internals.

![Example predicted distribution for a disordered protein](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig0_intro_example.png?raw=true)

Sources: [README.md](README.md#L1-L18), [MODEL.md](MODEL.md#L3-L10)

## Design at a Glance

The package `idprg/` is organized as six layers with strict downward dependencies: the interface layer calls descriptors, descriptors feed predictors, predictors feed the distribution, and the data layer plus the fitting/evaluation layer wrap all of it. No layer reaches past its neighbor — for example, the network never touches raw MD frames directly; it receives standardized descriptors in and emits distribution parameters out.

```mermaid
flowchart TB
    SEQ["amino-acid sequence, 20 standard residues"]

    subgraph IFACE["Interface layer"]
        PY["idprg.predict()"]
        CLI["CLI: predict / evaluate / train / fit-closed-form / fit-md / ablations"]
    end

    subgraph DESC["Descriptor layer - descriptors.py"]
        T9["9 standardized inputs + mean lambda"]
    end

    subgraph PRED["Predictor layer - interchangeable heads"]
        NET["network.py: MLP 9-512-512-2 + 6-term amplitude law"]
        CF["closed_form.py: 21 linear parameters"]
    end

    subgraph DIST["Distribution layer - distribution.py"]
        PDF["two-exponent p(s): normaliser, moments, CDF, quantiles by quadrature"]
    end

    OUT["DataFrame: mean_rg, std_rg, skew, exkurt, nu, S_m, lnA"]

    subgraph DATA["Data layer - data.py"]
        TAB["proteins.csv / md_fits.csv / benchmark.csv"]
        FR["MD frame store: float32 4743 x 30000, memory-mapped"]
        SPL["split(): standard / test / length / sticky"]
    end

    subgraph FIT["Fitting and evaluation layer"]
        MD["mdfit.py: per-protein MLE"]
        TR["network.train / cf.fit: global fits"]
        ME["metrics.py: score / summary"]
        AB["ablations.py: one-change grid"]
    end

    SEQ --> PY
    PY --> T9
    CLI --> T9
    T9 --> NET
    T9 --> CF
    NET -->|"ln A, ln S_m, u"| PDF
    CF -->|"ln A, ln S_m, u"| PDF
    PDF --> OUT
    TAB --> SPL
    SPL --> TR
    FR --> MD
    MD --> TAB
    FR --> TR
    TR --> ME
    AB --> TR
```

The package sits at the center of the repository; `proteome/`, `experiments/`, and `paper/` are application layers that consume `idprg` rather than extend it.

Sources: [idprg/\_\_init\_\_.py](idprg/__init__.py#L1-L15), [README.md](README.md#L84-L104), [idprg/cli.py](idprg/cli.py#L1-L17)

## The Shared Contract: (ln A, ln S_m, u)

Every architectural decision in this codebase follows from one interface: **a predictor is any function from a descriptor table to the triple `(ln A, ln S_m, u)`** — the log-width, log-mode, and logit-space asymmetry parameters of the two-exponent distribution. The CLI formalizes this with a `_model()` helper that wraps either predictor into the identical signature `descriptor table → (ln A, ln S_m, u)`, and `idprg.predict()` selects between them with a single boolean flag. Downstream, `u` is mapped to the exponent `ν = 1/3 + (2/3)·expit(u)`, and moments come from quadrature — so predictor internals never leak into evaluation or output code.

The distribution module deliberately exposes **two parallel APIs** for this contract:

| API | Parameterization | Consumers |
|---|---|---|
| numpy (`logpdf`, `moments`, `cdf`, `quantiles`) | `(ln A, ln S_m, ν)` — interpretable | `predict()`, CLI `--density` output |
| JAX (`jax_logpdf`, `jax_logpdf_flat`) | `(ln A, ln S_m, u)` — differentiable | `network.train`, `cf.fit`, `metrics.score` |

> [!TIP]
> The u-versus-ν split is a differentiability boundary, not an inconsistency: training gradients must flow through the sigmoid that confines ν to (1/3, 1), so the JAX API takes unbounded u directly — while every scoring and reporting path sees the physical parameter.

Sources: [idprg/\_\_init\_\_.py](idprg/__init__.py#L17-L35), [idprg/cli.py](idprg/cli.py#L50-L56), [idprg/distribution.py](idprg/distribution.py#L1-L12), [idprg/distribution.py](idprg/distribution.py#L84-L118)

## Layer-by-Layer

### Interface Layer: `predict()` and the CLI

The public Python surface is a single function, `idprg.predict(sequences, closed_form=False)`, returning a pandas DataFrame with `mean_rg`, `std_rg`, `skew`, `exkurt`, `nu`, `S_m`, `lnA` per sequence. Loaded models are memoized in a module-level cache so repeated calls do not re-read the artifacts. The CLI (`cli.py`) is the orchestration layer for everything heavier: six subcommands cover prediction, evaluation against the frame store, network training, closed-form fitting, per-protein MD refits (parallelized with a process pool), and the ablation grid. Evaluation results are appended to a single `results/metrics.json` keyed by model and split.

Sources: [idprg/\_\_init\_\_.py](idprg/__init__.py#L14-L35), [idprg/cli.py](idprg/cli.py#L1-L2), [idprg/cli.py](idprg/cli.py#L64-L87), [idprg/cli.py](idprg/cli.py#L152-L226)

### Descriptor Layer: Sequence to Numbers

`descriptors.py` is a pure functional front-end: given a sequence, it produces the nine network inputs (`INPUTS`, a fixed-order tuple) plus the amplitude-law covariate `mean_hydro`. It embeds the HPS1 residue charges and hydropathies, the SCD/SHD pair decorations, the windowed contact-energy score with its frozen standardization constants, and simple composition statistics. Two properties matter architecturally: the module raises on non-standard residues (no silent fallbacks), and all constants — including the float32 rounding of residue parameters — are frozen, making the descriptor table a **deterministic, version-stable function of the sequence**. This is what allows released artifacts to remain valid indefinitely.

Sources: [idprg/descriptors.py](idprg/descriptors.py#L1-L13), [idprg/descriptors.py](idprg/descriptors.py#L24-L40), [idprg/descriptors.py](idprg/descriptors.py#L102-L126)

### Predictor Layer: Two Interchangeable Heads

Both predictors implement the same contract, differing in capacity and structure rather than in role:

| | Network (`network.py`) | Closed form (`closed_form.py`) |
|---|---|---|
| Structure | MLP 9→512→512→2 (GELU) + 6-coefficient amplitude law | Linear regressions for ln S_m (9), u (6), ln A (4) + 2 threshold constants |
| Total parameters | 268,808 (268,802 MLP + 6 law) | 21 |
| Fitting | AdamW + cosine decay, MLE on 1,024 redrawn frames per protein per batch | L-BFGS-B on all 30,000 frames, ridge on slopes |
| Cost | ~1 min on CPU | ~10 min on CPU |
| Artifact | `model/network.eqx` + `network.json` (spec: inputs, standardization, offsets, law) | `model/closed_form.json` (regression coefficients + CE threshold) |
| Validation ⟨R_g⟩ error | 1.84% | 2.53% |

Both share the same scaffolding: ln S_m is anchored to the Flory scaling law (`ln S_m = b_S + ν_F ln N + correction`), ln A rides a physical law on `[1, ν, ν², 1/N, ⟨λ⟩, s₊]`, and initialization comes from the per-protein maximum-likelihood fits in `data/md_fits.csv` — least-squares for the law, means for the offsets.

![Surrogate predictor summary: network versus closed form](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig20_surrogate_summary.png?raw=true)

> [!TIP]
> The MLP's last layer is initialized to zero, so an untrained network emits exactly the population-average distribution for every sequence — maximum-likelihood training then learns *deviations* from that baseline, which is why a 1-minute CPU run converges reliably.

Sources: [idprg/network.py](idprg/network.py#L28-L47), [idprg/network.py](idprg/network.py#L71-L78), [idprg/closed_form.py](idprg/closed_form.py#L1-L14), [idprg/closed_form.py](idprg/closed_form.py#L53-L65), [MODEL.md](MODEL.md#L26-L54), [README.md](README.md#L47-L68)

### Distribution Layer: One Place Where Probability Lives

`distribution.py` is the single implementation of the two-exponent density. Its normalizer, moments, CDF, and quantiles are all computed by trapezoid quadrature on a fixed grid `t = ln s ∈ [−3, 2]` with 4,001 points, so there is no sampling and no Monte Carlo noise anywhere in the pipeline. Every predicted quantity the user sees — means, widths, skewness, densities, quantiles — flows through `grid()` and `moments()`, making numerical behavior uniform and auditable across both predictors.

Sources: [idprg/distribution.py](idprg/distribution.py#L21-L25), [idprg/distribution.py](idprg/distribution.py#L58-L82)

### Data Layer: Tables, Splits, and the Frame Store

`data.py` owns three assets. First, the CSV tables: `proteins.csv` (the protein table with `frame_row` links), `md_fits.csv`, and `benchmark.csv`. Second, the split function, which resolves four named splits into `(fit rows, evaluation rows)` index pairs — with cluster-mate exclusion applied for the extrapolation splits:

| Split | Fit set | Evaluation set |
|---|---|---|
| `standard` | 3,223 training proteins | 695 validation (fold −1), or 3-fold cluster CV inside training |
| `test` | 3,223 training proteins | 691 test proteins |
| `length` | training, N ≤ 200 | training, N ≥ 300 (cluster mates dropped) |
| `sticky` | training, contact energy ≤ q75 | training, contact energy ≥ q90 (cluster mates dropped) |

Third, the MD frame store: a memory-mapped float32 array of shape (4743, 30000), one row per protein's stored R_g trajectory, located via the `IDPRG_FRAMES` environment variable or `--frames`. The module also defines the two global physical constants (`NU_F`, `LN_A_F` — the Flory fit of the training proteins) that anchor the model's scaling behavior, and the `compress()`/`packed()` helpers that turn rounded frame values into count-weighted data for the JAX objectives.

Sources: [idprg/data.py](idprg/data.py#L1-L24), [idprg/data.py](idprg/data.py#L31-L45), [idprg/data.py](idprg/data.py#L47-L89)

### Fitting and Evaluation Layer

Three modules form the learning loop. `mdfit.py` fits the two-exponent distribution to each protein's frames independently (free and law-constrained variants, multi-start L-BFGS-B + Nelder-Mead), producing `data/md_fits.csv` — the statistical bedrock that seeds both global models. `network.train` and `cf.fit` then perform the global maximum-likelihood fits described above. Finally, `metrics.score()` is the **only** path by which any model is scored: it computes per-protein NLL, moment errors, and exact Wasserstein-1 distance against the stored frames, and `metrics.summary()` folds those into the JSON summaries that populate `results/`. `ablations.py` drives the one-change-at-a-time retraining grid over this same machinery.

Sources: [idprg/mdfit.py](idprg/mdfit.py#L1-L9), [idprg/mdfit.py](idprg/mdfit.py#L42-L77), [idprg/network.py](idprg/network.py#L80-L127), [idprg/closed_form.py](idprg/closed_form.py#L137-L181), [idprg/metrics.py](idprg/metrics.py#L23-L64), [idprg/ablations.py](idprg/ablations.py#L31-L40)

## End-to-End Data Flow

The architecture supports two flows, and keeping them separate is central to the project's reproducibility discipline:

```mermaid
flowchart LR
    subgraph INFER["Inference path - no frames needed"]
        S["sequence"] --> D["descriptors.table"]
        D --> P["network.parameters or cf.parameters"]
        P --> M["distribution.moments"]
        M --> O["CSV / DataFrame / density grid"]
    end

    subgraph LEARN["Training and evaluation loop - frames required"]
        FR["frame store"] --> MLE["network.train / cf.fit"]
        MF["md_fits.csv"] --> MLE
        PS["proteins.csv + split()"] --> MLE
        MLE --> EV["metrics.score on the evaluation split"]
        EV --> R["results/*.csv + metrics.json"]
        R --> MK["paper/make_numbers.py"]
        MK --> DOC["README.md / MODEL.md number tables"]
    end
```

The inference path touches only `descriptors`, one predictor, and `distribution` — which is why `idprg predict` runs without the frame store. The learning path additionally requires the frames and always terminates in scored CSVs under `results/`; every number quoted in `README.md` and `MODEL.md` between `<!-- numbers -->` markers is regenerated from those CSVs by `paper/make_numbers.py`, and the test suite fails if any generated file is stale.

Sources: [README.md](README.md#L66-L84), [idprg/cli.py](idprg/cli.py#L64-L115), [MODEL.md](MODEL.md#L59-L66)

## Artifacts as Interfaces

Released artifacts are themselves architectural contracts — each has one writer and predictable readers:

| Artifact | Written by | Consumed by |
|---|---|---|
| `model/network.eqx` + `network.json` | `idprg train` / `network.save` | `predict()`, `evaluate`, SHA-256 reproducibility check |
| `model/closed_form.json` | `idprg fit-closed-form` / `cf.fit` | `predict --closed-form`, `evaluate` |
| `data/md_fits.csv` | `idprg fit-md` / `mdfit.py` | law and offset initialization, closed-form starting point |
| `results/<model>_<set>.csv`, `metrics.json` | `evaluate`, `train`, `ablations` | `paper/make_numbers.py`, tests |
| `paper/figures/`, `numbers.tex` | `make_figures.py`, `make_numbers.py` | the write-ups (`summary.tex`, `formulas.tex`) |

Sources: [README.md](README.md#L84-L104), [idprg/network.py](idprg/network.py#L53-L64), [idprg/cli.py](idprg/cli.py#L104-L115)

## Architectural Invariants

Four properties hold across the entire codebase and explain much of its shape. **Float64 everywhere in JAX**: importing `idprg` imports `distribution` first, which enables `jax_enable_x64` — training, fitting, and scoring all rely on it. **Frozen functions**: descriptor standardization constants and residue parameter rounding are fixed at release time, so a saved model plus this code reproduces its predictions forever. **Determinism by construction**: seed 42 retraining reproduces `model/network.eqx` bit for bit, verified against the SHA-256 recorded in `network.json`. **Single scoring path**: there is exactly one implementation of every metric, and exactly one sanctioned test-split scoring per released model — the architecture enforces the evaluation ethics rather than hoping for them.

Sources: [idprg/\_\_init\_\_.py](idprg/__init__.py#L8-L12), [idprg/distribution.py](idprg/distribution.py#L14-L19), [MODEL.md](MODEL.md#L59-L66), [MODEL.md](MODEL.md#L79-L92)

## Where to Go Next

From here, the natural descent follows the layers in order of the data flow:

- The probability core: [Two-Exponent Polymer Distribution Theory](6-two-exponent-polymer-distribution-theory) and [Quadrature, Moments and Quantile Computation](7-quadrature-moments-and-quantile-computation)
- The descriptor vocabulary: [HPS1 Residue Parameters](8-hps1-residue-parameters), [Charge and Hydropathy Sequence Decorations](9-charge-and-hydropathy-sequence-decorations), [Contact Energy Window Descriptor](10-contact-energy-window-descriptor)
- The two predictors in depth: [Network Architecture and Amplitude Law](11-network-architecture-and-amplitude-law), [Maximum-Likelihood Frame Training](12-maximum-likelihood-frame-training), [21-Parameter Closed Form](13-21-parameter-closed-form), [Per-Protein MD Distribution Fits](14-per-protein-md-distribution-fits)
- Data and evaluation discipline: [MD Frame Store and Tables](15-md-frame-store-and-tables), [Cluster-Based Split Discipline](16-cluster-based-split-discipline), [Evaluation Metrics Reference](17-evaluation-metrics-reference)
- Operational reference: [CLI Command Reference](21-cli-command-reference)