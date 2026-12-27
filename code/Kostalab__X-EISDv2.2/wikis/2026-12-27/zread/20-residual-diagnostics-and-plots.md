

This page documents X-EISDv2.2's **optional final-ensemble SAXS residual reporting layer**: how it is activated, how it reproduces (rather than reinvents) the scored state, which residual coordinates it exposes, what artifacts it writes, and — critically — which conclusions those artifacts can and cannot support. The entire subsystem lives in one self-contained module, [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L1-L6), plus a covariance-mode companion in [covariance_diagnostics.py](/src/xeisd/components/covariance_diagnostics.py#L1-L3). The design principle stated in the module docstring governs everything below: use the original observation order and the exact scoring profile, and never rescale experimental errors or residuals to obtain a "nice" histogram.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L1-L6), [residuals.rst](/docs/residuals.rst#L1-L8)

## Opt-In Reporting Interface and Invariance Contract

Reporting is activated by appending `--residual-plots` to an existing `score`, `optimize`, `cov score`, or `cov optimize` command, with an optional `--residual-label` supplying the scientific system and condition used in figure titles. Both flags are registered by a single shared helper, `add_residual_arguments`, which is attached identically to the score and optimize parsers (and mirrored in the covariance workflow), so the reporting surface is uniform across entry points.

```bash
xeisd score -df /path/to/inputs -nc 20 -nr 112 -o score.json \
    --residual-plots --residual-label 'Protein X, pH 7 SEC-SAXS'

xeisd optimize -df /path/to/inputs -nc 20 -nr 112 -fc 2 -eps 5 \
    --output-folder new_search --residual-plots \
    --residual-label 'Protein X, pH 4 SAXS and chemical shifts'
```

Sources: [libcli.py](/src/xeisd/libs/libcli.py#L555-L566), [score_args.py](/src/xeisd/clis/score_args.py#L57), [residuals.rst](/docs/residuals.rst#L9-L19)

The contract is explicit: **reporting does not change the likelihood, random choices, exchange acceptance, or requested number of exchange attempts**. A run ending after *N* attempts is not proof of a local optimum — the plots are diagnostics of the final state, not convergence certificates. Reporting also imposes a data precondition: a finite, strictly increasing q grid and strictly positive experimental uncertainties are validated before any figure is produced.

Sources: [residuals.rst](/docs/residuals.rst#L20-L24), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L94-L101)

## Report Generation Pipeline

The reporting layer is a **streaming, score-gated copy of the scoring computation**. `ResidualReports` accepts one candidate state at a time via `add()`, reproduces the SAXS score from the merged profile, plots, and finally seals the report with an index and best-state selection in `finish()`. No rejected proposal or exchange trajectory is ever averaged into a final profile.

```mermaid
flowchart TD
    CLI["CLI flags<br/>--residual-plots / --residual-label"] --> INIT["ResidualReports.__init__<br/>reject nonempty dir · verify source<br/>write provenance.json"]
    INIT --> STREAM["add() per candidate state<br/>validate weights · rebuild merged profile<br/>reproduce scorer"]
    STREAM --> REPRO{"reproduced score ≈<br/>saved score?"}
    REPRO -- "no" --> FAIL["raise ValueError<br/>report aborts"]
    REPRO -- "yes" --> ART["candidate_NNNNNN/<br/>residuals.npz · summary.json<br/>q_residuals · distributions · discrepancy"]
    ART --> STREAM
    STREAM --> FIN["finish()<br/>re-hash source → STALE.json guard<br/>index.json · best_summary.json<br/>copy best_XX figures"]
```

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L311-L368), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L370-L403)

Because searches can produce many states, the class deliberately holds only bookkeeping rows in memory (`self.rows`) and writes each candidate directory as it arrives. `finish()` then selects, **per comparison group**, the row with the maximum *actual* selection objective — the sum of optimized module scores for ordinary searches, the weighted total for reweight-driven swaps, or the weighted SAXS score for SAXS-only runs — retaining the first state on ties.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L321-L322), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L380-L384), [residuals.rst](/docs/residuals.rst#L96-L100)

## The Score Reproduction Gate

> [!TIP]
> The single most important architectural guarantee: `residual_arrays()` re-executes the *selected scorer* (`saxs_profile_score` or `CovarianceLikelihood.score_batch`) on the merged profile, and `add()` asserts the reproduced score matches the saved score within `rtol=1e-10, atol=1e-8` before plotting. The reporting layer therefore cannot drift from scoring logic — if the two ever disagree, the report aborts with `ValueError` instead of drawing misleading figures.

The reproduction also determines the amplitude. `residual_arrays` fits or reads the amplitude *through the scorer* (fixed, experimental-error least squares, or covariance GLS), and the residual is defined as r_i = I_exp(q_i) − α·B_i where B_i = Σ_c w_c·I_c(q_i) uses the exact saved weights and member ordering. Members are always merged before amplitude fitting; a per-member scale is never applied.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L92-L110), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L347-L351), [residuals.rst](/docs/residuals.rst#L36-L40)

A subtle convention split is recorded in metadata rather than hidden: the native scorer adds `1e-10` to each Gaussian penalty variance and applies the Shannon factor γ to quadratic penalties ([normal_loglike](/src/xeisd/components/scorers.py#L26-L56), [calc_gamma](/src/xeisd/components/scorers.py#L68-L79)), whereas the *descriptive* standardized residuals use the declared uncertainties without γ or the offset. Two extra arrays, `z_after_likelihood` and `z_delta_prior_likelihood`, preserve the offset-adjusted native penalty coordinates so that their squared sums × γ reproduce the native quadratic penalty exactly. These conventions are stored explicitly in `summary.json` (`likelihood_variance_offset`, `gamma`) and must not be mixed in comparisons.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L112-L124), [residuals.rst](/docs/residuals.rst#L62-L66)

## A Taxonomy of Residual Coordinates

The module deliberately exposes **four distinct meanings of "residual"** plus likelihood-preserved variants, because each answers a different diagnostic question. For Gaussian covariance models the whitening uses the frozen Cholesky factor, C = L·Lᵀ, via `solve_triangular`; for Student-t models no Gaussian discrepancy posterior is fabricated.

| Coordinate | Definition | Plotted against | Diagnostic question | Key caveat |
|---|---|---|---|---|
| `z_exp` | r_i / σ_exp,i | q | Closest counterpart to a BioXTAS RAW BIFT normalized residual | Predictions are the candidate ensemble, not a BIFT fit |
| `z_total` | r_i / √C_ii, C_ii = σ²_exp,i + σ²_bc,i (covariance mode: diagonal of frozen total covariance) | q | Agreement under the *declared* error model | Excludes σ_bc entirely when pointwise correction is `off` |
| `z_after` | (r_i − δ_i) / σ_exp,i | q | Residual after the fitted discrepancy correction | **Shrunk by fitting δ** — not independent standard-normal samples |
| `z_whitened` | L⁻¹ r (Gaussian covariance models only) | transformed coordinate **index**, not q | Serial correlation under the full covariance | Marginal standardization alone does not remove correlation |
| `z_after_likelihood`, `z_delta_prior_likelihood` | offset-adjusted native penalty coordinates | q (in arrays) | Exact recomposition of the native quadratic penalty | Different variance convention (σ²+1e-10); never mix with descriptive ones |

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L125-L152), [residuals.rst](/docs/residuals.rst#L42-L66)

> [!TIP]
> `z_whitened` is a **coordinate transformation**, not a restandardization: whitened values are plotted against their transformed coordinate index rather than physical q because whitening mixes observations across q. Reading a whitened "trend" as a function of q is a category error the plotting code actively prevents by relabeling the axis.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L130-L134), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L256-L262)

## Output Layout and Artifacts

Output placement follows the invoking command so reports always sit beside the result they describe: ordinary `score` writes `<output-stem>_residuals/`, ordinary `optimize` writes `<output-folder>/residuals/`, and covariance commands write `<output>/residuals/`. Existing nonempty residual directories are **rejected, not overwritten**, via `check_residual_output` — a deliberate tripwire against silently mixing artifacts from different runs.

Sources: [residuals.rst](/docs/residuals.rst#L68-L72), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L30-L34)

Each state lands in a zero-padded `candidate_000000/` directory:

| Artifact | Contents |
|---|---|
| `q_residuals.png/.pdf` | Curves overlay + residual sequences vs. q, references at 0, ±1, ±2 |
| `distributions.png/.pdf` | Sequence, histogram, normal Q–Q, centered autocorrelation per coordinate |
| `discrepancy.png/.pdf` | Fitted δ(q) with posterior ±1σ band (when defined) |
| `residuals.npz` | Authoritative float64 arrays: q, experimental intensities/errors, merged & active profiles, residuals, all z coordinates; covariance reports add total covariance matrices |
| `summary.json` | Member ordering and weights, reproduced score, amplitude, error convention, q bounds, per-coordinate statistics, settings |

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L355-L362), [residuals.rst](/docs/residuals.rst#L74-L88)

At the report root, `provenance.json` identifies immutable inputs; `index.json` maps candidate/epoch IDs to directories; and `best_summary.json` points to the best actual state in each group with its selection objective, explicitly recording `trajectory_averaged: False`, `epochs_averaged: False`, and that a local optimum is not guaranteed. The best group's figures are copied to the root as `best_00_<group>_q_residuals.png` (and matching PDF/distribution/discrepancy files) so the most relevant plots can be opened without descending into candidate directories.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L324-L331), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L385-L403), [residuals.rst](/docs/residuals.rst#L82-L92)

Which states get reported depends on the mode: `score` retains the exact selected SAXS indices including random subset selection (`score_with_indices` reuses the same draw rather than re-sampling); `--grid-search-1` adds one report per scored monad; grid search 2 reports only its saved best SAXS profile and best combined-score pair — not millions of pair plots; dual-backend runs keep reports and best summaries separate per backend; `score --reweight` adds a report reconstructing the saved weighted profile. Each optimization epoch receives a final uniform report and, when reweighting is enabled, a second report with its saved reweighting vector, grouped as `epochs_uniform` and `epochs_reweighted`.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L19-L23), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L433-L462), [residuals.rst](/docs/residuals.rst#L94-L98)

## Figure Anatomy

**`q_residuals`** is a 4-panel, shared-x figure: (1) experimental error bars against the final ensemble prediction on a symlog intensity scale (linear threshold at the median experimental σ), with the corrected prediction drawn dashed when pointwise correction is active; (2) `z_exp` vs. q; (3) `z_total` vs. q; (4) either `z_after` vs. q or, when δ is undefined (correction disabled, or Student-t where no separate δ posterior exists), the raw residual in input units. All residual panels carry reference lines at 0, ±1, ±2, and **no residuals are clipped** — what you see is exactly the computed array.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L186-L247), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L182-L186), [residuals.rst](/docs/residuals.rst#L74-L79)

**`distributions`** grows one row per coordinate series (`z_exp`, `z_total`, plus `z_whitened` where available), each row containing four panels: sequence, a density-normalized histogram with an unfitted N(0,1) reference (Student-t `z_total` histograms additionally show the variance-matched Student-t reference with the model's ν), a normal Q–Q plot with the observed quantiles **not rescaled**, and a centered-autocorrelation stem plot. **`discrepancy`** plots the fitted δ(q) in intensity units with the Gaussian posterior marginal ±1σ band when available, titled to state it is a conditional correction for *this* ensemble.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L249-L291), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L292-L308), [residuals.rst](/docs/residuals.rst#L79-L83)

## Provenance and Integrity Guarantees

Observation preservation is enforced mechanically, not by convention. `experimental_provenance()` re-parses the original experimental CSV, matching every observation passed to scoring — in original q order — against exact source lines, with an independent `Decimal`-to-`float` parsing cross-check that fails if numeric interpretation differs. The manifest records the resolved source path, SHA-256 of the raw bytes, the row rule, row count, first/last exact rows, and every selected line. The experimental source is never rewritten.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L37-L88), [residuals.rst](/docs/residuals.rst#L26-L33)

Integrity is checked at both ends of the report's lifetime. At construction, SHA-256 hashes of the three implementation files (`saxs_residuals.py`, `scorers.py`, `covariance.py`) are stored in `provenance.json`, so a report identifies exactly which code produced it. At `finish()`, the experimental source is re-hashed: if the bytes changed during reporting, a `STALE.json` file marked `usable_for_production: False` is written and the run raises — the reports exist but are flagged as stale rather than silently trusted.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L324-L331), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L370-L379)

Ensemble inputs are validated symmetrically: `add()` rejects non-finite, negative, or non-normalized weight vectors (tolerance `atol=1e-12` on the sum) and any mismatch between weight count and member count. `add_legacy_candidate()` reconstructs the merged profile from the ordered member indices and saved weights (`w @ profiles[indices]`), falling back to `TES_<index>` naming when no name table is supplied, and γ is computed once per report context from the aligned stack via the Shannon relation N_s/N_q (with optional physical Dmax replacing the residue-count proxy).

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L333-L340), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L406-L430), [scorers.py](/src/xeisd/components/scorers.py#L68-L79), [residuals.rst](/docs/residuals.rst#L26-L33)

## Descriptive Statistics Without Invented Significance

`residual_statistics()` computes only defensible descriptors: count, mean, population standard deviation, RMS, fractions beyond two and three uncertainty units, maximum absolute value, sign changes, and centered autocorrelation over up to 40 lags. The lag unit is recorded as **observation steps, not constant q spacing** — a caveat that matters for uneven SAXS grids. A constant series is flagged rather than producing NaNs.

Sources: [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L155-L176), [residuals.rst](/docs/residuals.rst#L102-L104)

What is *deliberately absent* is as informative as what is present: no normality-test p-values and no automatic pass/fail or model-switch rules. The rationale is documented in code and prose alike — fitted amplitudes, ensemble selection, and learned covariance all shape the null distribution, so a p-value computed on fitted residuals would be calibration theater. Comparisons requiring calibrated significance should simulate data and repeat the same fitting/selection procedure.

Sources: [residuals.rst](/docs/residuals.rst#L102-L106), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L286-L287)

The intended reading protocol is equally explicit. Trends may reflect structural/forward-model bias, background, or serial correlation; heavy tails suggest checking outliers and robust likelihoods; narrow or wide spread can reflect uncertainty calibration, fitting, or model mismatch. A normal histogram does not establish independence — GLS addresses covariance, not systematic structural bias — and increasing uncertainties or fitting δ until the residual plot looks quiet is circular, not independent validation. BIFT residuals are complementary diagnostics, not evidence that a particular ensemble or hydration model is correct.

Sources: [residuals.rst](/docs/residuals.rst#L108-L116), [saxs_residuals.py](/src/xeisd/components/saxs_residuals.py#L400-L402)

## Covariance-Mode Companion Diagnostics

For covariance scoring, [covariance_diagnostics.py](/src/xeisd/components/covariance_diagnostics.py#L1-L3) adds a second, frozen-candidate diagnostic family. `residual_figures()` renders a 2×3 panel combining marginally standardized and whitened residuals: sequence plot, overlaid histograms, whitened normal Q–Q, whitened autocorrelation, residual before/after posterior-mean δ correction, and — notably — a **Lomb–Scargle periodogram** of the standardized residuals when q is a strictly increasing physical coordinate, which handles the uneven spacing that ordinary autocorrelation lags ignore.

Sources: [covariance_diagnostics.py](/src/xeisd/components/covariance_diagnostics.py#L43-L85), [residuals.rst](/docs/residuals.rst#L102-L103)

Serial dependence is quantified with a Ljung–Box statistic computed from the whitened autocorrelation — but the returned record sets `p_value: None` with an explicit reason: candidate selection and model fitting are not independent of the residual, so no post-selection p-value is justified. The record instead reports descriptive skewness, excess kurtosis, and whitened RMS. A companion `covariance_figures()` renders the back-calculation covariance kernel and its correlation matrix, eigenvalue spectra in observable and experimental-whitened metrics (exported as CSV), and mean correlation versus |Δq| separation.

Sources: [covariance_diagnostics.py](/src/xeisd/components/covariance_diagnostics.py#L30-L40), [covariance_diagnostics.py](/src/xeisd/components/covariance_diagnostics.py#L46-L48), [covariance_diagnostics.py](/src/xeisd/components/covariance_diagnostics.py#L88-L118)

The `diagnose_dataset()` driver runs matched error-model grids (σ scaling, offset fractions, correlated vs. matched-diagonal kernels, Student-t ν values) without launching any ensemble search, ranking-stability analyses against the legacy baseline (Spearman correlation, top-20 overlap), and per-candidate residual figures for leading/middle/poor candidates — for chemical shifts, with the explicit note that observation order is residue/nucleus rows, **not** q.

Sources: [covariance_diagnostics.py](/src/xeisd/components/covariance_diagnostics.py#L128-L200), [residuals.rst](/docs/residuals.rst#L96-L98)

## Where This Fits in the Documentation

Residual reporting is the observational counterpart of the scoring machinery: the coordinates above are direct functions of the likelihood conventions described in [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring) and [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction) (γ, the σ_bc term, the 1e-10 offset), and of the frozen covariances in [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods). The amplitude α appearing in every residual traces to [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting). For interpretation boundaries — why "quiet residuals" cannot substitute for validation — continue to [Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation); for complementary ensemble-level checks, see [Ensemble Complementarity Analysis](21-ensemble-complementarity-analysis), and for how reports integrate with the covariance study workflow, see [JSON Study Configuration](14-json-study-configuration).
