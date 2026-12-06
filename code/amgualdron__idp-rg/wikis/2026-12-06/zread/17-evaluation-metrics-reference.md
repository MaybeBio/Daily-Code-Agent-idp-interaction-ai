

This page is the authoritative reference for every metric used to evaluate predictors in **idp-rg**: how each number is defined, computed, and where it lands in the result artifacts. The metric system has a deliberate single-source-of-truth design — one scoring function (`metrics.score`), one aggregation function (`metrics.summary`), and one benchmark scorer — reused identically by the CLI, training loops, the ablation grid, and the paper's number generation. All distributional metrics score a predicted *distribution* p(R_g) against all 30,000 stored MD frames per protein, not just a point estimate; point-estimate metrics are reserved for the experimental benchmark, where only ⟨R_g⟩ references exist.

Sources: [metrics.py](idprg/metrics.py#L1-L8), [cli.py](idprg/cli.py#L1-L11)

## Metric Landscape and Data Flow

Evaluation answers three distinct questions, each with its own metric family and reference data:

| Layer | Question | Reference data | Implementation | Output artifact |
|---|---|---|---|---|
| **Distributional** (MD frames) | Does the predicted p(R_g) match the simulation's full R_g ensemble? | 30,000 MD frames per protein | `metrics.score` + `metrics.summary` | `results/<model>_<set>.csv` + `results/metrics.json` |
| **Benchmark point estimates** | Does predicted ⟨R_g⟩ match HPS1 and SAXS measurements? | `data/benchmark.csv` (122 proteins) | `cmd_evaluate` benchmark branch | `results/<model>_benchmark.csv` + `metrics.json` |
| **Experimental shape** | Does the *shape* (width/asymmetry) of p(R_g) match simulations, beyond sampling noise? | HPS1 trajectories + STARLING samples | `experiments/starling/score_shape.py` | `shape_w1.csv` in the run directory |

```mermaid
flowchart LR
    subgraph refs["Reference data"]
        F["MD frame store<br/>4743 x 30000 frames"]
        B["benchmark.csv<br/>SAXS + HPS1"]
        H["HPS1 / STARLING<br/>trajectories"]
    end
    subgraph models["Predictor"]
        P["(ln A, ln S_m, u)<br/>per protein"]
    end
    P --> S["metrics.score<br/>per-protein rows"]
    F --> S
    S --> SUM["metrics.summary<br/>dataset aggregates"]
    SUM --> MJ["results/metrics.json"]
    P --> BE["benchmark scorer<br/>cmd_evaluate"]
    B --> BE
    MJ --> MN["make_numbers.py<br/>net.set.metric keys"]
    BE --> MN
    MJ --> AB["ablations.csv"]
    P --> SS["score_shape.py<br/>shape W1 + noise floors"]
    H --> SS
```

The same key vocabulary (`nll`, `mean_err_pct`, `w1_pct_median`, …) flows through every consumer, so a number quoted in the paper is traceable to exactly one computation.

Sources: [metrics.py](idprg/metrics.py#L23-L53), [cli.py](idprg/cli.py#L61-L91), [make_numbers.py](paper/make_numbers.py#L251-L268), [data.py](idprg/data.py#L62-L71)

## Distributional Scoring: `metrics.score`

The core function scores `(ln A, ln S_m, u)` parameter triples against MD frames in batches of 64 proteins. It produces one DataFrame row per protein containing raw measurements and derived errors:

| Column | Definition | Computation |
|---|---|---|
| `nll` | −ln p(R_g), averaged over all 30,000 stored frames | `-logp(np.log(fr), *p).mean(1)` — density in R_g units (nm⁻¹), frames log-transformed before evaluation |
| `mass` | Total probability captured by the quadrature grid | `np.trapezoid(dm, x)` — the numerical-health indicator |
| `mean`, `std`, `skew` | Moments of the predicted distribution by quadrature | Trapezoid integrals of d mass/d ln R_g on a 10,001-point grid |
| `w1_pct` | Exact Wasserstein-1 distance to the frame distribution, as % of MD ⟨R_g⟩ | `100 * w1 / md_mean` where `w1 = ∫ \|CDF_pred − CDF_emp\| dR_g` |

Two design choices deserve attention. **The grid is relative, not absolute**: `GRID = linspace(-3.0, 2.0, 10001)` spans ln(R_g / MD⟨R_g⟩), so the same 10,001 points cover R_g values within a factor e³ ≈ 20 below to e² ≈ 7.4 above the protein's own MD mean — this keeps quadrature accurate across the two-plus decades of R_g spanned by the 4,743-protein table. **The W1 distance is exact, not sampled**: the predicted CDF comes from a cumulative trapezoid of the density, and the empirical CDF comes from `np.searchsorted` over sorted frames — no Monte Carlo error enters either side.

The derived error columns are computed after batching: `mean_err_pct = 100·(mean/md_mean − 1)`, `std_err_pct` analogously, `skew_err = skew − md_skew` (absolute, not relative, since skewness is dimensionless), and the **compactness flag**: a protein is `compact` when its MD ⟨R_g⟩ falls below 0.8 × the Flory baseline exp(LN_A_F + NU_F·ln N), with NU_F = 0.57874 and LN_A_F = −1.56603 fitted on training proteins. Compact proteins form the reported hard subset (`compact_mean_err_pct`).

> [!TIP]
> The `mass` column and the aggregate `max_mass_dev` (max |mass − 1|) are the quadrature normalization self-check. In `results/metrics.json` the validation value is ~1.6×10⁻¹³ — if you ever see this drift toward 1e-3, the predicted distribution has escaped the ±e³/e² grid window and all quadrature metrics for that protein are silently wrong.

Sources: [metrics.py](idprg/metrics.py#L16-L53), [data.py](idprg/data.py#L23-L23), [cli.py](idprg/cli.py#L87-L88)

## Dataset-Level Summary: `metrics.summary`

`summary(d)` collapses the per-protein table into the canonical dictionary written to `metrics.json`. Every key, its aggregation rule, and the released network's validation values:

| Key | Aggregation over proteins | Network, val (n=695) |
|---|---|---|
| `n` | count | 695 |
| `n_compact` | count of compact-flagged proteins | 37 |
| `nll` | **mean** (unsigned) | 1.1525 |
| `mean_err_pct` | mean of **abs** % error in ⟨R_g⟩ | 1.836 |
| `bias_pct` | **signed** mean % error in ⟨R_g⟩ | +0.353 |
| `std_err_pct` | mean of abs % error in σ(R_g) | 4.729 |
| `skew_mae` | mean abs skewness error | 0.0933 |
| `w1_pct_median` / `w1_pct_mean` / `w1_pct_p90` | median / mean / 90th percentile of W1 (% of ⟨R_g⟩) | 1.471 / 2.023 / 4.243 |
| `compact_mean_err_pct` | mean abs % error restricted to compact proteins | 4.905 |
| `max_mass_dev` | max \|mass − 1\| (numerics check) | 1.6×10⁻¹³ |

Note the systematic asymmetry: central-tendency errors are reported both as absolute-mean (`mean_err_pct`) and signed-mean (`bias_pct`), because a model can be accurate on average yet systematically biased; spread and W1 errors are reported with robust statistics (median, p90) because their per-protein distributions are heavy-tailed. The extrapolation stress sets show the expected degradation in the same vocabulary — the sticky set (fit ≤ CE 75th percentile, eval ≥ 90th) worsens to `std_err_pct` 15.6 and `w1_pct_median` 3.94, and the length set (fit N ≤ 200, eval N ≥ 300) to `w1_pct_median` 1.69 (see [Length and Stickiness Extrapolation](18-length-and-stickiness-extrapolation)).

Sources: [metrics.py](idprg/metrics.py#L56-L64), [results/metrics.json](results/metrics.json#L1-L53), [data.py](idprg/data.py#L38-L59)

## Benchmark Point-Estimate Metrics

For the 122-protein experimental benchmark there are no MD frames — only ⟨R_g⟩ references from SAXS and from HPS1 simulation. The `evaluate --set benchmark` branch therefore reduces each predicted distribution to its quadrature mean and reports:

| Key | Definition |
|---|---|
| `mean_err_vs_hps1_pct` | mean abs % error of ⟨R_g⟩ against HPS1 ⟨R_g⟩ |
| `bias_vs_hps1_pct` | signed % bias against HPS1 |
| `mae_vs_hps1_nm` | mean absolute error in nm against HPS1 |
| `mean_err_vs_saxs_pct` / `bias_vs_saxs_pct` / `mae_vs_saxs_nm` | same three, against SAXS |
| `hps1_mae_vs_saxs_nm` | HPS1's own error vs SAXS — the reference ceiling |

For the released network this yields `mean_err_vs_hps1_pct` 1.73, `mae_vs_saxs_nm` 0.416, versus HPS1's own `hps1_mae_vs_saxs_nm` 0.386 — i.e., the network is statistically indistinguishable from the simulation it distills (see [SAXS Experimental Benchmark](22-saxs-experimental-benchmark)). Because benchmark CSVs carry per-protein predictions, `make_numbers.py` adds derived keys on top: median/max of the % error vs HPS1, and Pearson `r_vs_hps1` / `r_vs_saxs`.

Sources: [cli.py](idprg/cli.py#L73-L83), [make_numbers.py](paper/make_numbers.py#L257-L264), [results/metrics.json](results/metrics.json#L17-L26)

## Experimental Shape Scoring with Noise Floors

`experiments/starling/score_shape.py` measures whether the *shape* of the predicted distribution — width and asymmetry, with size differences divided out — beats sampling noise and a no-skill baseline. Each distribution is normalized by its own mean and compared via the quantile-form W1: W1 = ∫₀¹ \|Q_a(u) − Q_b(u)\| du × 100 (% of ⟨R_g⟩), evaluated at 20,000 midpoints.

Three statistical controls make the comparison defensible:

- **Noise floor**: for each protein, 200 bootstrap draws from the network's quantile function estimate the W1 that sampling alone produces if the two shapes were identical — reported as median and 95th percentile per pair. HPS1's effective sample count uses **Geyer's initial-positive-sequence** integrated autocorrelation time (`tau_geyer`), summed over trajectory segments, then calibrated once across proteins via split-half W1 so the floor is not overstated.
- **Equal-noise comparison**: since the network is an exact curve while STARLING contributes only 2,000 samples, `w1_net2000_hps1` recomputes the network side as 20 sets of 2,000 samples — a like-for-like W1.
- **Family bootstrap and sign tests**: 95% intervals come from resampling whole protein **families** (variants of one protein are not independent), and paired claims (e.g., "network closer to HPS1 than STARLING is") use a two-sided Wilcoxon test plus per-family sign tests.

Per-protein rows also carry `cv_net` / `cv_hps1` (coefficient of variation) and `skew_net` / `skew_hps1`, compared by median ratio and Spearman ρ, and a **shared-shape baseline** — the average HPS1 quantile function of *other* families — that a predictor must beat to demonstrate sequence-specific shape. Significance details and outcomes belong to the dedicated study (see [STARLING Comparison Study](23-starling-comparison-study)).

Sources: [score_shape.py](experiments/starling/score_shape.py#L1-L26), [score_shape.py](experiments/starling/score_shape.py#L49-L107), [score_shape.py](experiments/starling/score_shape.py#L110-L114)

## Downstream Consumption and Key Naming

Every consumer reads the same metric dictionaries, following one naming grammar. In `make_numbers.py`, metrics.json entries become `<model>.<set>.<metric>` with model ∈ {`net`, `cf`}, set ∈ {`val`, `test`, `cv`, `length`, `sticky`, `benchmark`}; per-protein breakdowns add `.by.<group>` with groups defined by N bins (≤50, 51–100, 101–200, 201–300, >300), contact-energy quantile bins (≤ q75, q75–q90, ≥ q90), and compact/not-compact. Within each breakdown the same aggregation keys reappear (`nll`, `mean_err_pct`, `bias_pct`, `std_err_pct`, `skew_mae`, `w1_pct_median`), plus whole-set extras: median/p90/max of abs % error, `within5_pct` (fraction of proteins within 5%), and moment correlations `r_mean`/`r_std`/`r_skew` (figure-level r²/r/mae/bias live in `paper/figure_metrics.json` and surface as `fig.*` keys — on validation, ⟨R_g⟩ reaches r² = 0.994 while excess kurtosis, outside the two-exponent model's parameterization, reaches only r² = 0.246).

The ablation grid reuses `metrics.summary` verbatim, persisting a fixed subset of keys (`nll`, `mean_err_pct`, `bias_pct`, `std_err_pct`, `skew_mae`, `w1_pct_median`, `compact_mean_err_pct`) plus `n_parameters` into `results/ablations.csv` — so ablation rows are directly comparable to released-model rows in `metrics.json` (see [Ablation Study Grid](19-ablation-study-grid)). Formatting conventions in `make_numbers.fmt` are metric-aware: `bias` keys are signed, `pct` keys get 2 decimals, `nll` gets 4, skew errors get 3, and scientific notation is rendered as LaTeX powers.

> [!TIP]
> The reproduction guarantee runs through metrics too: `tests/test_reproduce.py::test_paper_numbers_are_current` re-executes `make_numbers.py` and asserts `numbers.tex`, `MODEL.md` and `README.md` match `results/` byte-for-byte — so a stale table is a failing test, and any metric value quoted in the paper can be regenerated end-to-end from stored artifacts without MD frames.

Sources: [make_numbers.py](paper/make_numbers.py#L119-L148), [make_numbers.py](paper/make_numbers.py#L251-L268), [ablations.py](idprg/ablations.py#L66-L70), [figure_metrics.json](paper/figure_metrics.json#L18-L46), [test_reproduce.py](tests/test_reproduce.py#L76-L82)

## Running an Evaluation

The CLI command `idprg evaluate` produces both artifacts (per-protein CSV + `metrics.json` update) in one invocation. Split selection is mapped by `SET_SPLIT`: `val`, `test`, `length`, `sticky`, and `cv0`–`cv2` (cross-validation folds inside the training split); the MD frame store must be provided via `--frames` or the `IDPRG_FRAMES` environment variable. Typical invocations:

```bash
# released network on the validation split (writes results/network_val.csv + metrics.json["network"]["val"])
idprg evaluate --model network --set val --frames $IDPRG_FRAMES

# closed form on the experimental benchmark
idprg evaluate --model closed-form --set benchmark

# a candidate model trained elsewhere, scored on the sticky extrapolation set
idprg evaluate --model network --path runs/mymodel --set sticky
```

Evaluation-time split semantics (cluster-deconflicted fit/eval membership, fold assignment) are specified in [Cluster-Based Split Discipline](16-cluster-based-split-discipline); the full command surface including `train`/`ablations`, which internally call the same `metrics.score`/`summary` pair, is catalogued in [CLI Command Reference](21-cli-command-reference).
