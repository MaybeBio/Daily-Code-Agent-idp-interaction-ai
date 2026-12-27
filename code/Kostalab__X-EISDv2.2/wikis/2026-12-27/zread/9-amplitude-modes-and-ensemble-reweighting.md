

This page explains the two mechanisms that X-EISDv2.2 introduces on top of its native log-likelihood scoring: **SAXS amplitude modes**, which control whether back-calculated SAXS profiles are rescaled before scoring, and **ensemble reweighting**, which searches for a non-uniform probability vector over a fixed set of conformers. Both mechanisms operate *after* a conformer subset has been selected and *before* the Gaussian log-likelihood is evaluated, so understanding their exact placement in the scoring pipeline is essential for interpreting scores and reproducing results.

Sources: [scorers.py](src/xeisd/components/scorers.py#L169-L186), [optimizer.py](src/xeisd/components/optimizer.py#L20-L24)

## Concept Map: Where Amplitude Meets Weights

The two mechanisms form a strict pipeline. Reweighting acts on conformers (the ensemble dimension); amplitude acts on the merged profile (the q-point dimension). A weighted average profile is constructed first, then — optionally — one global amplitude is fitted to that merged profile, then the native nuisance correction and Gaussian log-likelihood follow. This ordering is not incidental: the amplitude fit is deliberately applied only after the ensemble profile has been constructed.

```mermaid
flowchart TB
    subgraph Pool["Conformer pool: N back-calculated SAXS profiles"]
        P1["profile 1"]
        P2["profile 2"]
        PN["profile N"]
    end
    W["weight vector w, sums to 1"] --> M
    P1 --> M["weighted merge<br/>I_ens = sum of w_i * I_i"]
    P2 --> M
    PN --> M
    M --> A{"amplitude mode"}
    A -- "fixed: scale = 1.0" --> C
    A -- "ls-aligned" --> F["fit_saxs_amplitude<br/>nonnegative inverse-variance scale"] --> C
    C{"pointwise correction"} -- "on: nuisance delta q" --> S["Gaussian log-likelihood<br/>with Shannon gamma"]
    C -- "off: experimental error only" --> S
    S --> O["rmse, total score,<br/>chi2_red, ls_scale, ls_chi2"]
```

Sources: [scorers.py](src/xeisd/components/scorers.py#L843-L930), [scorers.py](src/xeisd/components/scorers.py#L238-L256)

## SAXS Amplitude Modes: `fixed` versus `ls-aligned`

The function `saxs_profile_score` accepts an `amplitude_mode` argument with exactly two legal values, validated with a hard `ValueError` otherwise. In `fixed` mode — the default — the scale vector is filled with ones and the back-calculated profile enters the X-EISD equations unchanged, reproducing the native X-EISD behavior. In `ls-aligned` mode, `fit_saxs_amplitude` fits one nonnegative amplitude per already-merged profile by inverse-variance-weighted least squares: the scale is `Σ(I_exp·I_calc/σ²) / Σ(I_calc²/σ²)`, clamped at zero, computed over the q-points that have finite experimental values and positive uncertainties. This addresses the common practical mismatch where back-calculator output and experiment differ by a global intensity factor rather than by shape.

> [!TIP]
> The docstring of `fit_saxs_amplitude` states the invariant explicitly: the returned scale is applied **only after an ensemble profile has been constructed** and "must never be applied independently to the ensemble members." Fitting a scale to each conformer first, then averaging, would decouple the amplitude from the ensemble composition and bias the weighted average.

The two modes also differ in what they report. Both return a `ls_scale` value, but it is exactly `1.0` in fixed mode and the fitted amplitude in ls-aligned mode; both return a `ls_chi2` — the mean standardized squared residual — which downstream code uses directly as the reduced chi-squared (`chi2_red`). When `ls-aligned` is requested, `saxs_profile_score` additionally enforces stricter input hygiene: profiles, experimental intensities, and uncertainties must all be finite, and sigmas must be strictly positive, raising descriptive `ValueError`s otherwise.

Sources: [scorers.py](src/xeisd/components/scorers.py#L101-L166), [scorers.py](src/xeisd/components/scorers.py#L223-L256), [scorers.py](src/xeisd/components/scorers.py#L843-L930)

| Aspect | `fixed` (default) | `ls-aligned` |
|---|---|---|
| Scale applied | `1.0` per profile | Fitted nonnegative amplitude per merged profile |
| Fit formula | none | `Σ(I_exp·I_bc/σ²) / Σ(I_bc²/σ²)`, clamped ≥ 0 |
| `ls_scale` returned | always `1.0` | Fitted amplitude |
| `chi2_red` source | Standardized residuals of unscaled profile | Standardized residuals of scaled profile |
| Intent | Native X-EISD reproduction | Remove global amplitude mismatch |
| Input requirements | Native X-EISD tolerances | Finite profiles, finite positive sigmas enforced |

Sources: [scorers.py](src/xeisd/components/scorers.py#L223-L256), [scorers.py](src/xeisd/components/scorers.py#L238-L249)

### Orthogonal Knobs: Pointwise Correction and Static Scale Factor

Amplitude mode interacts with two independent settings. The `pointwise_correction` switch (`'on'`/`'off'`) controls the native X-EISD nuisance term: `'on'` computes optimized nuisance parameters per q-point (`calc_opt_params`) before the Gaussian log-likelihood, while `'off'` skips that step and evaluates only the experimental-error likelihood, deliberately avoiding a zero-width nuisance Gaussian. Separately, `--saxs-scale-factor` is a *static, user-supplied* multiplier applied to back-calculated intensities after interpolation onto the experimental q-grid — it is not fitted and is distinct from the amplitude mode. Finally, when the optional covariance command attaches a frozen error model, `saxs_profile_score` delegates amplitude handling to `covariance_model.score_batch(profile_batch, amplitude=amplitude_mode)`, so amplitude semantics survive into the covariance likelihood path (see [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods)).

Sources: [scorers.py](src/xeisd/components/scorers.py#L258-L289), [score_args.py](src/xeisd/clis/score_args.py#L95-L114), [scorers.py](src/xeisd/components/scorers.py#L206-L222)

## Reweighting Candidate Modes

Reweighting searches over probability vectors `w` of length N (the final ensemble size) that sum to one. The module defines four generation modes as string constants, each with a different candidate law. **Single** elevates one conformer to anchor weight `w_j` while the remaining N−1 share `(1−w_j)/(N−1)` — the test suite confirms `N × len(values)` candidates (e.g., 18 for N=6 with 3 values), including full collapse to `[1,0,…,0]` when the anchor `1.0` is supplied. **Combinatorial** assigns one anchor per position from the Cartesian product and then normalizes the full vector to sum to one, yielding `len(values)^N` candidates (729 for N=6 with 3 values). **Simplex** enumerates only vectors whose entries already sum exactly to one, using a recursive generator with feasibility pruning on the residual range. **Sampled simplex** replaces full enumeration with a deterministic, seeded sample (default budget 126, `DEFAULT_SAMPLED_SIMPLEX_COUNT`) of a *relative* grid, where each weight equals `value/final_size` for a relative multiplier such as 0.5–3.0, bounded by `[min/N, max/N]` and reproducible for a given seed.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L20-L24), [optimizer.py](src/xeisd/components/optimizer.py#L222-L271), [optimizer.py](src/xeisd/components/optimizer.py#L43-L71), [optimizer.py](src/xeisd/components/optimizer.py#L164-L219), [components/\_\_init\_\_.py](src/xeisd/components/__init__.py#L78-L87)

| Mode | Candidate law | Count (N conformers, k values) | Default values |
|---|---|---|---|
| `single` | One conformer at `w_j`, rest share `(1−w_j)/(N−1)` | `N × k` | `[0.33, 0.67]` |
| `combinatorial` | Anchor per position, vector normalized | `k^N` | `[0.33, 0.67, 1.0]` |
| `simplex` | Exact grid vectors already summing to 1 | Enumerated (deciles: 1, 9, 36, 84, 126 for N=1–5) | Deciles `0.1 … 1.0` |
| `sampled_simplex` | Seeded sample of relative grid `value/N` | `sample_count` (default 126) | Relative `[0.5 … 3.0]` |

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L222-L271), [tests/test_reweight.py](tests/test_reweight.py#L98-L135), [components/\_\_init\_\_.py](src/xeisd/components/__init__.py#L83-L87)

Two structural invariants hold across all modes. First, `build_unique_candidate_specs` always prepends the uniform baseline `[1/N, …, 1/N]` and deduplicates candidates by a 15-significant-digit identity string, so symmetric weight aliases are scored once and the uniform state is never lost — the test suite verifies the uniform baseline remains eligible even when it is off-grid (e.g., uniform `fc3`/`fc4` under decile values). Second, a one-member ensemble is hard-locked to the single candidate `[1.0]` in every mode, with an explicit code comment explaining that anchor values such as `[0.33]` would scale the SAXS profile rather than reweight an ensemble, creating spurious score gains.

> [!TIP]
> The one-conformer lock is the mechanism that keeps reweighting from degenerating into amplitude fitting: with N=1 there is no ensemble dimension left to redistribute, so emitting `[1.0]` guarantees the weight search can never emulate a scale factor.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L27-L39), [optimizer.py](src/xeisd/components/optimizer.py#L230-L235), [tests/test_reweight.py](tests/test_reweight.py#L112-L148), [tests/test_reweight.py](tests/test_reweight.py#L234-L265)

## Candidate Search Execution: Batching, Caching, and Joint Modules

The search itself lives in `XEISD._compute_best_reweight_state`, a method of the `XEISD` scoring engine. For a fixed tuple of conformer indices, it starts from a uniform-baseline state and evaluates every candidate weight vector through the weighted scorers, keeping the vector with the highest total score. Execution strategy is mode-aware: for `simplex` and `sampled_simplex` (and pre-supplied candidate specs), all trial vectors are packed into a weight matrix and scored in **one vectorized pass** through `saxs_weighted_ensemble_batch`; for other modes a scalar loop over `saxs_weighted_ensemble` runs per candidate, with an optional `batch_simple` fast path for `single` mode. Completed ensemble states are cached by `tuple(indices)`, so revisiting the same conformer subset during the outer exchange loop (see [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs)) costs a dictionary lookup rather than a re-score.

```mermaid
flowchart TB
    RV["reweight_values + reweight_mode"] --> G["generate_reweight_candidates"]
    G --> U["build_unique_candidate_specs<br/>uniform baseline first, deduped"]
    U --> Q{"mode class"}
    Q -- "simplex / sampled_simplex" --> B["saxs_weighted_ensemble_batch<br/>single vectorized pass"]
    Q -- "single / combinatorial" --> L["saxs_weighted_ensemble<br/>per candidate, optional batch path"]
    B --> C["cache keyed by tuple of indices"]
    L --> C
    C --> J{"joint cs module active?"}
    J -- "yes" --> SH["one shared weight vector<br/>scored on cs and saxs"]
    J -- "no" --> MX["keep argmax total score"]
    SH --> MX
    MX --> ST["best_state: weights, score,<br/>neff, chi2, ls_scale, ls_chi2, bc_saxs"]
```

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L409-L580), [optimizer.py](src/xeisd/components/optimizer.py#L522-L545)

The weighted scorers themselves enforce the probability simplex as a precondition: each weight vector must be one-dimensional, finite, nonnegative, and sum to one within absolute tolerance `1e-12`; violations raise `ValueError` before any scoring occurs. The merged profile is computed as a single matrix product `np.dot(w, bc_ensemble)`, and the Shannon oversampling gamma is recomputed from the experimental q-grid and the number of residues (or `saxs_dmax` if supplied), connecting this path to the correction documented in [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction). A verified equivalence anchors correctness: uniform weights reproduce the standard (non-reweighted) `saxs_optimization_ensemble` path exactly, and every batched score reproduces the scalar reference to numerical tolerance.

Sources: [scorers.py](src/xeisd/components/scorers.py#L889-L907), [scorers.py](src/xeisd/components/scorers.py#L947-L990), [tests/test_reweight.py](tests/test_reweight.py#L286-L367)

For combined SAXS-plus-chemical-shift studies, reweighting is **joint, not per-module**: when a CS module is active, `_compute_best_reweight_state` computes one shared weight vector and scores it on both modules, with the documented contract that `state['score'] == cs_score + saxs_score` and `sum(weights) == 1` — the selected joint total must be reproducible with a single vector on both scorers. The resulting best state is a rich dictionary containing the winning weights, total score, per-module scores and RMSEs, `neff`, `chi2`, `ls_scale`, `ls_chi2`, and the merged back-calculated profile. On the Monte Carlo side, candidate acceptance for optimization runs uses `monte_carlo`, a Metropolis criterion computed **in log space** (`β·Δscore` compared against `log(u)`), which the tests show remains stable even for total scores as large as 10⁶ where exponentiating would overflow (see [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance)).

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L423-L432), [optimizer.py](src/xeisd/components/optimizer.py#L396-L406), [tests/test_reweight.py](tests/test_reweight.py#L370-L399), [optimizer.py](src/xeisd/components/optimizer.py#L303-L310), [tests/test_reweight.py](tests/test_reweight.py#L267-L276)

## Diagnostics Returned with Every Weighted Score

Reweighting is scored, but also measured. Two diagnostics accompany every weighted result. `calc_neff` computes the **effective ensemble size** `N_eff = exp(−Σ wᵢ ln wᵢ)` — the Shannon entropy exponential — which ranges from 1 (one conformer carries all weight, a degenerate solution) to N (uniform); zero-weight entries are excluded before the logarithm. `calc_chi2_red` computes the reduced chi-squared `mean((I_exp − I_bc)²/σ²)` with an explicit interpretation guide in its docstring: near 1.0 means the fit is within experimental error on average, values above 1 indicate underfitting, and values below 1 may indicate overfitting or overestimated experimental errors. Together these two numbers let you judge whether a winning reweighted state is a genuine ensemble refinement or a collapse onto a few conformers.

Sources: [scorers.py](src/xeisd/components/scorers.py#L796-L840), [scorers.py](src/xeisd/components/scorers.py#L927-L930)

## CLI Surface Summary

Both `xeisd score` and `xeisd optimize` expose the amplitude and correction switches; the reweighting budget is configured on `optimize` through the required final-ensemble size and weight values parsed by `parse_reweight_values`, which deduplicates while preserving first-seen order and rejects empty, non-positive, or non-finite lists.

| Flag | Values | Default | Applies to |
|---|---|---|---|
| `--saxs-amplitude-mode` | `fixed`, `ls-aligned` | `fixed` | score, optimize |
| `--saxs-pointwise-correction` | `on`, `off` | `on` | score, optimize |
| `--saxs-scale-factor` | float | `1.0` | score, optimize (static, post-interpolation) |
| `-fc` / `--final-confs` | int | required | optimize (reweighting target size) |
| `-mct` / `--mc-beta` | float | `0.1` | optimize, `mc` mode |
| `-nex` / `--num-exchange` | int | `100` | optimize |
| `--saxs-dmax` | float | `None` | gamma calculation for weighted scorers |

Sources: [score_args.py](src/xeisd/clis/score_args.py#L95-L125), [optimize_args.py](src/xeisd/clis/optimize_args.py#L106-L158), [tests/test_reweight.py](tests/test_reweight.py#L11-L29)

## Where to Go Next

The reweighting search is embedded inside a larger ensemble optimization loop — to understand how conformer swaps and epochs interleave with the weight search described here, continue to [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs). For the acceptance criterion that governs which reweighted states survive, see [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance); for the exhaustive single/pair searches that precede reweighting, see [Exhaustive Single and Pair Grid Searches](12-exhaustive-single-and-pair-grid-searches). The likelihood terms consumed by both amplitude modes are derived in [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring) and [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction), and the covariance-aware extension of amplitude handling is covered in [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods).