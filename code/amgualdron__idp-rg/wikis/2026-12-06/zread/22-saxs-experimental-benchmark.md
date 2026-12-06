

The SAXS experimental benchmark is the repository's only ground truth that did not come from simulation: **122 proteins with an experimental radius of gyration R_g measured by small-angle X-ray scattering**, compiled from the literature. It is deliberately quarantined — no fitting, model selection, or tuning ever touches it — and it serves three roles: a blind size test for the two released predictors (`idprg evaluate --set benchmark`), the substrate for the paper's method-vs-method comparison table, and the distribution-level shape comparison against both the HPS1 simulation and external ensemble generators. This page documents the benchmark's data contract, its scoring entry points, and the statistics built on top of it.

Sources: [README.md](/data/README.md#L82-L100), [cli.py](/idprg/cli.py#L73-L83)

## Position in the Evaluation Stack

Every other evaluation target in `idprg/data.py` (validation, test, length, sticky) scores a predictor's *distribution* against stored MD frames from the same simulation pipeline. The benchmark inverts this: it scores a scalar — the predicted ⟨R_g⟩ — against a laboratory measurement, and uses family-structured statistics because the 122 proteins are not independent samples (they include dozens of A1-LCD variants, Tau constructs, p27 permutants, and polyomavirus swaps). The following diagram shows how the benchmark table fans out into the repository's three consumers:

```mermaid
flowchart LR
    subgraph DATA["data/"]
        B["benchmark.csv<br/>122 proteins, SAXS + HPS1 Rg"]
        M["benchmark_methods.csv<br/>6 external methods"]
    end
    subgraph MODELS["model/"]
        NET["network.eqx"]
        CF["closed_form.json"]
    end
    EV["idprg evaluate<br/>--set benchmark"]
    RB["results/<br/>network_benchmark.csv"]
    CB["results/<br/>closed_form_benchmark.csv"]
    MN["paper/make_numbers.py<br/>agree.* / signtest.*"]
    MF["paper/make_figures.py<br/>fig13 parity + fig4 W1"]
    SS["experiments/starling/<br/>score_shape.py"]
    RS["runs/starling/benchmark/<br/>rg_samples.npz"]
    B --> EV
    NET --> EV
    CF --> EV
    EV --> RB
    EV --> CB
    RB --> MN
    CB --> MN
    M --> MN
    RB --> SS
    RS --> SS
    B --> SS
    MN --> TEX["paper/numbers.tex"]
```

Note that `paper/make_figures.py` does *not* consume `results/*_benchmark.csv`; it recomputes the network's parameters directly from the model weights over the benchmark sequences, because it additionally needs the full predicted distributions (for the exact-W1 panel of fig4) rather than only their moments.

Sources: [data.py](/idprg/data.py#L34-L35), [make_figures.py](/paper/make_figures.py#L146-L180), [make_numbers.py](/paper/make_numbers.py#L151-L164), [score_shape.py](/experiments/starling/score_shape.py#L205-L224)

## The Benchmark Tables

`data/benchmark.csv` holds one row per unique sequence. Literature entries that share a sequence are merged and their SAXS values averaged, with `n_entries` recording how many were folded in and `aliases` preserving the merged names. Proteins are grouped into `family` — linked by sequence identity ≥ 0.6 or identical composition — which is the unit of statistical independence throughout the benchmark analyses. Alongside `saxs_rg_nm`, each row carries `hps1_rg_nm` (the mean of the protein's own HPS1 simulation) and the `trajectories` column listing the trajectory files backing that mean. One documented quirk: the compiled literature table gives hNHE1cdt 130 residues, missing the initial methionine present in `sequence`.

| column | content |
|---|---|
| `name` | protein name (filesystem-safe) |
| `family` | sequence family (identity ≥ 0.6 or same composition) |
| `aliases`, `n_entries` | merged literature entries and their count |
| `N` | chain length |
| `saxs_rg_nm` | experimental R_g from the literature |
| `hps1_rg_nm` | ⟨R_g⟩ of the protein's HPS1 simulation |
| `trajectories`, `n_frames` | source trajectory files and their total frames |
| `sequence` | one-letter amino-acid sequence |

Sources: [README.md](/data/README.md#L82-L100), [benchmark.csv](/data/benchmark.csv#L1)

`data/benchmark_methods.csv` has exactly the same rows in the same order (both consumers assert this alignment before computing), and adds ⟨R_g⟩ from six external methods, converted from the literature table's Ångström to nm: ALBATROSS (network trained on Mpipi-GG), idpGAN (generative ensembles), Zheng et al. (2020), AFRC (analytical Flory random coil — sequence-length only), Mpipi-GG simulations, and CALVADOS 2 simulations. The file exists solely for the paper's methods comparison; nothing in `idprg/` reads it.

| method column | method |
|---|---|
| `albatross_rg_nm` | ALBATROSS (Mpipi-GG-trained network) |
| `idpgan_rg_nm` | idpGAN (generative ensemble model) |
| `zheng_rg_nm` | Zheng et al. 2020 sequence predictor |
| `afrc_rg_nm` | AFRC analytical random coil |
| `mpipi_gg_rg_nm` | Mpipi-GG coarse-grained simulations |
| `calvados2_rg_nm` | CALVADOS 2 simulations |

Sources: [README.md](/data/README.md#L102-L116), [benchmark_methods.csv](/data/benchmark_methods.csv#L1-L5)

## Scoring the Released Models

The entry point is `idprg evaluate --model network|closed-form --set benchmark`. Unlike every other evaluation set, this branch **requires no MD frame store**: it computes the descriptors from the sequences alone, pushes them through the model's parameter function, and compares the resulting distribution moments against the two scalar references already in the table (`saxs_rg_nm` and `hps1_rg_nm`). This is why the benchmark scores in `results/metrics.json` were reproducible in CI without the 543 MiB frame file.

> [!TIP]
> The benchmark branch of `cmd_evaluate` short-circuits before `data.frames()` is ever called — the per-protein CSV it writes contains `lnA, lnSm, nu, mean, std, skew` but no likelihood or W1 columns, because there is no simulated distribution to compare against. If you extend scoring to distribution-level metrics here, you must first join the benchmark proteins' trajectory files listed in the `trajectories` column (held outside this repository).

Per-protein output lands in `results/network_benchmark.csv` and `results/closed_form_benchmark.csv` (columns: `name, family, N, saxs_rg_nm, hps1_rg_nm, lnA, lnSm, nu, mean, std, skew`), and a summary dict is merged into `results/metrics.json` under the model's key:

| summary metric | meaning |
|---|---|
| `mean_err_vs_saxs_pct` / `bias_vs_saxs_pct` | mean absolute / signed % error of ⟨R_g⟩ against SAXS |
| `mae_vs_saxs_nm` | mean absolute error in nm against SAXS |
| `mean_err_vs_hps1_pct` / `bias_vs_hps1_pct` / `mae_vs_hps1_nm` | the same three, against the HPS1 simulation |
| `hps1_mae_vs_saxs_nm` | the force field's own accuracy — the bar the model is measured against |

The HPS1-vs-SAXS row is the crucial calibration: on these 122 proteins HPS1 itself sits at MAE 0.385 nm (+0.193 nm bias, 12.6%, r = 0.884), so a predictor trained on HPS1 cannot be expected to beat its teacher's systematic offset from experiment.

Sources: [cli.py](/idprg/cli.py#L68-L91), [cli.py](/idprg/cli.py#L171-L178), [README.md](/experiments/starling/README.md#L15-L20)

## Method-vs-Method Agreement Statistics

`paper/make_numbers.py` turns the three benchmark tables into the paper's comparison numbers, emitted as LaTeX macros in `paper/numbers.tex`. Two families of keys are produced. `agree.<method>.*` computes, for every method in the table plus the two released models and HPS1, the mean absolute ⟨R_g⟩ difference against SAXS and against each simulation — once plain, and once **family-weighted**, where each protein contributes with weight 1/(its family's size) so that the 27 A1-LCD variants cannot outvote 122 proteins' worth of diversity. `signtest.<student>_<teacher>.*` answers the sharper question — *is the predictor closer to SAXS than the simulation it was trained on?* — by averaging absolute errors within families, running a two-sided binomial sign test across families (with ties excluded), and correlating the deviation (predictor − simulation) with the force field's own offset (simulation − SAXS) to see whether model error tracks force-field error. Two student–teacher pairs are evaluated: network-vs-HPS1 and ALBATROSS-vs-Mpipi-GG.

> [!TIP]
> The benchmark's statistical unit is the *family*, not the protein — `methods_comparison` groups by `b.family` for both the weighted MAE and the sign test, and `score_shape.py` likewise bootstrap-resamples whole families for its confidence intervals. Any new benchmark statistic you add should follow this convention or it will silently inflate its own significance.

Number formatting is key-driven: `agree.*`/`signtest.*` values in nm print to three decimals, sign-test p-values to two significant figures, and the `--check` mode (run by the test suite) exits 1 if `numbers.tex` drifts from a recomputation.

Sources: [make_numbers.py](/paper/make_numbers.py#L151-L192), [make_numbers.py](/paper/make_numbers.py#L16-L19), [make_numbers.py](/paper/make_numbers.py#L52-L56), [make_numbers.py](/paper/make_numbers.py#L89-L94)

## Experimental Parity in the Paper

Figure 13 (`fig13_experiment_parity`) is the benchmark's visual summary: predicted ⟨R_g⟩ (network) and simulated ⟨R_g⟩ (HPS1) against SAXS, one point per protein, coloured by sequence family. It is produced by `paper/make_figures.py`, whose `collect()` stage re-derives the network's parameters over the benchmark sequences and additionally loads each protein's HPS1 trajectory (the `<name>_pooled_timeseries.csv` files named in benchmark.csv's `trajectories` column) to compute the exact Wasserstein-1 distance between predicted and simulated *distributions* — those feed fig4 (`W1 against the HPS1 trajectories of the benchmark`). Every number the figures quote is written to `paper/figure_metrics.json` under `fig13`, and the per-protein values are exported to `paper/figures/fig13_per_protein.csv`.

![Experiment parity, Figure 13](https://github.com/amgualdron/idp-rg/blob/main/paper/figures/fig13_experiment_parity.png?raw=true)

Sources: [make_figures.py](/paper/make_figures.py#L7-L16), [make_figures.py](/paper/make_figures.py#L167-L177), [make_figures.py](/paper/make_figures.py#L732-L756), [README.md](/data/README.md#L118-L125)

## Shape-Level Evaluation on the Benchmark

⟨R_g⟩ alone says nothing about whether the predicted *distribution* is right. `experiments/starling/score_shape.py` evaluates shape by normalising each R_g distribution by its own mean and comparing quantile functions with Wasserstein-1 (reported ×100, i.e. as % of ⟨R_g⟩): `W1 = ∫₀¹ |Q_a(u) − Q_b(u)| du`. The network's curve comes from `dist.quantiles` at its fitted `(lnA, lnSm, nu)`; HPS1's from the pooled trajectory frames. Three methodological safeguards make the comparison honest. First, a **noise floor**: sampling alone produces a nonzero W1 even between identical distributions, so the script draws bootstrap samples from the network's curve and calibrates HPS1's effective sample count via Geyer's integrated autocorrelation time and a split-half correction (`n_w1 = n_eff / c²`), because raw n_eff overstates W1's noise. Second, an **equal-noise comparison**: the network is an exact curve while STARLING contributes 2000 discrete samples, so `w1_net2000_hps1` re-scores the network as 20 sets of 2000 samples for a like-for-like comparison. Third, a **shared-shape baseline**: one average quantile function built from other families' HPS1 shapes, which any predictor must beat to demonstrate sequence-specific shape.

| 121 proteins, shape W1 (% of ⟨R_g⟩) | median | 95% family-bootstrap interval | 90th pct | noise floor |
|---|---:|---:|---:|---:|
| network vs HPS1 | 0.51 | 0.49–0.55 | 1.11 | 0.31 |
| network as 2000 samples vs HPS1 | 0.66 | — | 1.16 | 0.53 |
| network vs STARLING | 0.92 | 0.70–1.06 | 1.61 | 0.42 |
| STARLING vs HPS1 | 1.05 | 0.74–1.27 | 1.80 | 0.53 |
| one shared shape vs HPS1 | 0.56 | 0.48–1.02 | 1.92 | 0.31 |

The headline readings: at equal noise the network is closer to HPS1 than STARLING on 82 of 121 proteins (the exact-curve comparison's 101/121 overstates the gap); a single shared shape matches the network at the median, so most disordered chains share one shape, and among the 66 proteins measurably away from it the network wins on 53; STARLING tracks HPS1's protein-to-protein variation in width and asymmetry far less well (Spearman 0.38 vs 0.74 for CV), with part of its gap attributable to the Mpipi-GG-vs-HPS1 force-field offset rather than model error. Two proteins — stath_NTD and RS-peptide — have N below the network's stated minimum of 20 and are drawn as open points; `p27_v78` and `p27_v56` are flagged as genuine misses where both predictors overshoot the (narrower) HPS1 shape.

Sources: [score_shape.py](/experiments/starling/score_shape.py#L1-L27), [score_shape.py](/experiments/starling/score_shape.py#L41-L114), [score_shape.py](/experiments/starling/score_shape.py#L205-L250), [README.md](/experiments/starling/README.md#L166-L200)

Note the scaffold dependency: `score_shape.py` reads the `family` column from `results/network_benchmark.csv` and the network's parameters via `idprg.predict`, so the benchmark scoring step of the previous section is a prerequisite for reproducing the shape table. The STARLING ensembles themselves (`runs/starling/benchmark/rg_samples.npz`, committed) come from the separate generation pipeline described in [STARLING Comparison Study](23-starling-comparison-study).

Sources: [score_shape.py](/experiments/starling/score_shape.py#L208-L216), [README.md](/experiments/starling/README.md#L9-L13)

## Reproducing the Benchmark Analyses

The full chain runs without the MD frame store, with one external-asset exception — the benchmark proteins' HPS1 trajectories (referenced by `benchmark.csv`'s `trajectories` column, e.g. `runs/adopt/traj/<name>_pooled_timeseries.csv`), which are not committed and are needed by `score_shape.py` (default `--trajectories runs/adopt/traj`) and by `make_figures.py` (`--trajectories`) on first run.

| step | command | output |
|---|---|---|
| score both models | `idprg evaluate --model network --set benchmark` (repeat with `--model closed-form`) | `results/{network,closed_form}_benchmark.csv`, `results/metrics.json` |
| paper numbers | `python paper/make_numbers.py` (`--check` for CI) | `paper/numbers.tex` (`agree.*`, `signtest.*`) |
| figures | `python paper/make_figures.py --trajectories DIR --only fig13 fig4` | `paper/figures/fig13_experiment_parity.*`, `paper/figures/fig13_per_protein.csv` |
| shape scoring | `mamba run -n idp-proteome python experiments/starling/score_shape.py runs/starling/benchmark > runs/starling/benchmark/shape_w1.txt` | `shape_w1.csv`, `shape_w1.png`, `shape_w1.txt` |

Two holdout guarantees are documented and verifiable: the benchmark "was not used for any fitting or selection" ([README.md](/data/README.md#L99)), and no benchmark sequence appears in the network's MD training data — confirmed by `score_shape.py`, whose size-included network W1 values reproduce `paper/figure_metrics.json` exactly. The split-discipline ethics around this are covered in [Reproducibility and Test-Split Ethics](20-reproducibility-and-test-split-ethics).

Sources: [cli.py](/idprg/cli.py#L171-L178), [make_numbers.py](/paper/make_numbers.py#L1-L8), [make_figures.py](/paper/make_figures.py#L4-L9), [score_shape.py](/experiments/starling/score_shape.py#L205-L250), [README.md](/experiments/starling/README.md#L171-L173)

## Where to Go Next

The benchmark page closes the *Evaluation and Validation* thread and opens the *Benchmark Comparisons* one. The natural progression:

- [STARLING Comparison Study](23-starling-comparison-study) — how the STARLING ensembles in `runs/starling/benchmark/` were generated (2000 conformations, 45 DDIM steps, weight-digest verification) and their ⟨R_g⟩ agreement against SAXS, Mpipi-GG and HPS1.
- [Alternative Predictor Landscape](24-alternative-predictor-landscape) — the six external methods in `benchmark_methods.csv` in context.
- [Evaluation Metrics Reference](17-evaluation-metrics-reference) — the metric definitions (W1, moments, error conventions) used throughout the benchmark scoring.
- [Paper and Figure Generation](27-paper-and-figure-generation) — the full figure/numbers pipeline that fig13 and `numbers.tex` belong to.