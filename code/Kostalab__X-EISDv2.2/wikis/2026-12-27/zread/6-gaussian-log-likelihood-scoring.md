

This page explains the mathematical and implementation machinery behind X-EISD's default scoring function: a Gaussian log-likelihood evaluated pointwise over experimental observables, summed across data types into a single ensemble score. It covers the core kernel, the two-term (nuisance + measurement) decomposition, the SAXS-specific extensions (Shannon γ scaling, amplitude alignment, pointwise correction), the per-observable scoring wrappers, and the uncertainty sources that parameterize every Gaussian. All paths described here live in `src/xeisd/components/scorers.py`, with configuration surfaces in `src/xeisd/clis/score_args.py`.

## The Core Kernel: `normal_loglike`

Every data module in X-EISD reduces to one primitive: the log-density of a normal distribution, evaluated analytically in log space. The function `normal_loglike(x, mu, sig, gamma=1.0, eps=1e-10)` computes

```
ℓ(x; μ, σ) = −½·log(2π·(σ² + ε)) − γ·(x − μ)² / (2·(σ² + ε)),   ε = 10⁻¹⁰
```

for scalar or array inputs. The `ε` regularization in the variance prevents division by zero and stabilizes scores when calibrated uncertainties are tiny; the docstring explicitly notes that `min_val` is retained only for API compatibility, since computing the logarithm analytically avoids the underflow and clipping that a naive `log(pdf)` would suffer for small `σ` (algebraically identical wherever the PDF is representable) — a deliberate numerical-engineering decision inherited from the original X-EISD scorers.

Two defensive behaviors matter for downstream reasoning. First, invalid input (σ = 0 for scalars, or σ ≤ 0 in vectorized mode) yields `-inf` rather than `NaN`, so a degenerate uncertainty poisons the ensemble score deterministically instead of silently passing. Second, the kernel broadcasts `mu` and `sig` to the shape of `x` and applies a `valid_mask`, which lets one call score an entire profile or conformer batch in a single vectorized pass.

Sources: [scorers.py](/src/xeisd/components/scorers.py#L38-L78), [scorers.py](/src/xeisd/components/scorers.py#L1-L7)

## The Two-Term Decomposition: Nuisance Parameter + Measurement Error

Generic observables (CS, FRET, NOE, PRE, RDC) do not score the raw residual `y − b`. Instead, `calc_opt_params` first solves for an analytic, pointwise **nuisance correction** that absorbs disagreement between the back-calculator's error scale `t` and the experimental uncertainty `s`:

```
δ = t²/(t² + s²) · (y − b)
```

implemented as `ratio = (t/s)²` followed by `opt_params = ratio·(y − b)/(1 + ratio)`. Note the guard: if any experimental σ is zero, the correction collapses to zero rather than producing infinities.

The score itself, `calc_score`, is then the sum of two independent Gaussian terms evaluated by the kernel:

1. **Nuisance term**: `ℓ(δ; 0, t)` — how far the optimal correction deviates from zero, penalized by the back-calculation uncertainty.
2. **Measurement term**: `ℓ(y − δ − b; 0, s)` — the remaining residual after the correction, penalized by experimental uncertainty.

This decomposition is why X-EISD scores are additive across observables and why a single scalar can drive ensemble optimization: each data point contributes an independent log-likelihood, and `total_score` is their `nansum`. It also formalizes a separation of epistemic responsibility — the nuisance term charges the *forward model* for systematic disagreement, while the measurement term charges only what the experiment cannot explain.

Sources: [scorers.py](/src/xeisd/components/scorers.py#L29-L35), [scorers.py](/src/xeisd/components/scorers.py#L81-L88), [methods.rst](/docs/methods.rst#L22-L41)

## Concept Flow: From Stacks to Score

The following diagram shows how data structures and the kernel interact for the generic (non-SAXS, non-covariance) path:

```mermaid
flowchart TB
    EXP["Experimental Stack<br/>values y + uncertainties s"] --> AVG["Ensemble average b<br/>(linear or r^-6 inverse)"]
    BC["Back-calculated Stack<br/>per-conformer values + model sigma t"] --> AVG
    AVG --> NP["Nuisance correction<br/>delta = t^2/(t^2+s^2) * (y-b)"]
    NP --> K1["Kernel term 1<br/>normal_loglike(delta, 0, t)"]
    NP --> K2["Kernel term 2<br/>normal_loglike(y-delta-b, 0, s)"]
    K1 --> TOT["total_score = nansum(f)"]
    K2 --> TOT
    TOT --> OPT["Optimizer consumes scalar score"]
```

The `Stack` object is the uniform container both sides flow through: it holds a DataFrame plus optional `sigma` and `mu` attributes, so every module reads experimental values and per-module model uncertainties through the same interface.

Sources: [parser.py](/src/xeisd/components/parser.py#L100-L118), [scorers.py](/src/xeisd/components/scorers.py#L29-L88)

## SAXS Extensions: γ Scaling, Amplitude Alignment, Pointwise Correction

SAXS is the one module where the vanilla kernel is insufficient, and `saxs_profile_score` is the orchestration point that layers three orthogonal extensions onto it. Its contract returns a rich tuple — `(rmse, total_score, active_profiles, error, scales, ls_chi2, opt_params)` — because the optimizer reuses the unaligned ensemble average for exact incremental swap updates rather than re-averaging from scratch.

**Shannon oversampling γ.** For SAXS, every kernel call passes `gamma = γ = D·(q_max − q_min)/(π·N_q)`, computed by `calc_gamma` from either a supplied scattering `D_max` (via `--saxs-dmax`) or, when omitted, the legacy residue-count proxy. γ multiplies the squared-error term inside the kernel, effectively penalizing SAXS residuals in units of Shannon information content rather than raw intensity. The full derivation is the subject of [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction).

**Amplitude modes.** In the default `fixed` mode, scales are unity and the supplied profile amplitude is preserved verbatim — this reproduces native X-EISD. In `ls-aligned` mode, `fit_saxs_amplitude` fits one nonnegative amplitude per *already-merged* profile:

```
α̂ = max(0, Σⱼ bⱼ·yⱼ/sⱼ²  /  Σⱼ bⱼ²/sⱼ²)
```

an inverse-variance-weighted least-squares scale applied only after ensemble merging — the docstring warns it must never be applied to members independently. In fixed mode, the function still reports the unaligned reduced χ² for diagnostics.

**Pointwise correction.** With correction `on`, the same `calc_opt_params`/`calc_score` pair as other modules runs with the back-calculator uncertainty `t`. With correction `off`, only the measurement term is evaluated — the code deliberately does *not* construct a zero-width nuisance Gaussian, and in this branch (as well as in `ls-aligned` mode) the function hard-validates that all profiles, intensities, and sigmas are finite and positive, since the native path tolerated looser inputs.

Sources: [scorers.py](/src/xeisd/components/scorers.py#L169-L313), [scorers.py](/src/xeisd/components/scorers.py#L101-L166), [scorers.py](/src/xeisd/components/scorers.py#L91-L98), [methods.rst](/docs/methods.rst#L22-L45)

### Mode Matrix

The four combinations of the two SAXS switches produce distinct likelihood conventions:

| `amplitude_mode` | `pointwise_correction` | Amplitude treatment | Likelihood terms | Fidelity |
|---|---|---|---|---|
| `fixed` | `on` | Scale = 1 (native) | γ-scaled nuisance + measurement | Native X-EISD |
| `ls-aligned` | `on` | One nonnegative LS fit per merged profile | γ-scaled nuisance + measurement | Aligned, corrected |
| `fixed` | `off` | Scale = 1 | Measurement only (no δ term) | Degenerate nuisance omitted |
| `ls-aligned` | `off` | LS fit per merged profile | Measurement only | Shape-only comparison |

Sources: [scorers.py](/src/xeisd/components/scorers.py#L223-L289), [score_args.py](/src/xeisd/clis/score_args.py#L105-L125)

### Decision Flow of `saxs_profile_score`

```mermaid
flowchart TD
    IN["Profile batch + experiment + sigma t"] --> COV{"covariance_model attached?"}
    COV -- "yes" --> CM["Frozen covariance model<br/>score_batch, C = E + K"]
    COV -- "no" --> AM{"amplitude_mode"}
    AM -- "ls-aligned" --> FIT["fit_saxs_amplitude<br/>alpha per merged profile"]
    AM -- "fixed" --> UNIT["scale = 1"]
    FIT --> PC{"pointwise_correction"}
    UNIT --> PC
    PC -- "on" --> CORR["calc_opt_params + calc_score<br/>gamma-scaled two-term kernel"]
    PC -- "off" --> ONLY["normal_loglike on raw residual<br/>measurement term only"]
    CORR --> OUT["rmse, score, active profiles,<br/>scales, chi2, opt_params"]
    ONLY --> OUT
    CM --> OUTC["rmses, scores, active, errors,<br/>scales, chi2, deltas"]
```

Sources: [scorers.py](/src/xeisd/components/scorers.py#L206-L289)

> [!TIP]
> The covariance dispatch at the top of `saxs_profile_score` deliberately preserves the raw (unaligned) profile and the same tuple contract as the Gaussian path — this is what allows the optimizer's swap-update arithmetic to work identically across likelihood conventions. If you add a new likelihood family, mirror this contract or the incremental ensemble updates silently break.

## Per-Observable Scoring Wrappers

Each module follows the same skeleton — merge the ensemble, derive uncertainties, call the kernel pair — but differs in the ensemble-averaging rule and the σ sources:

| Module | Ensemble observable b | Experimental σ (s) | Model σ (t) | Scoring path |
|---|---|---|---|---|
| `saxs` | Linear mean of profiles | File `error` column | Module sigma or custom | `saxs_profile_score` with γ |
| `cs` | Linear mean per atom type | File `error` column | Per-atom UCBShift table | `cs_profile_score` → `calc_score` |
| `fret` | Linear mean | File `error` column | Default 0.0074 | `calc_opt_params` + `calc_score` |
| `jc` | Linear means of J and J² | File `error` column | Per-term A/B/C σ + fixed μ | 3×3 normal-equation solve |
| `noe` | ⟨r⁻⁶⟩⁻¹/⁶ inverse-sixth average | `(upper + lower)/2` or file error | Default 0.0001 | `calc_opt_params` + `calc_score` |
| `pre` | Linear mean (ratios) or ⟨r⁻⁶⟩⁻¹/⁶ (distances) | Same rule as NOE | Default 0.0001 | Same kernel, two branches |
| `rdc` | Linear mean | File `error` column | Default 0.88 | `calc_opt_params` + `calc_score` |
| `rh` | Single value | File `error` column | Default 0.812 | `rh_optimization_ensemble` |

Two wrappers deserve attention. For **NOE and PRE distances**, the ensemble average happens in inverse-sixth space (`⟨r⁻⁶⟩` then take the −1/6 power), matching the physical r⁻⁶ distance dependence of these observables; their experimental σ is derived from upper/lower bounds as `(upper + lower)/2` when bounds are present, falling back to an explicit error column otherwise. For **J-couplings**, the Karplus relation requires solving a 3×3 linear system per residue (`vect_calc_opt_params_jc`) for parameters A, B, C against fixed priors (`jc_bc_mu`), and the score sums four Gaussian terms — one per parameter plus the measurement residual.

Both ensemble wrappers also support O(1) incremental updates: when `indices is None`, the average is adjusted by removing the popped structure and adding the new one, divided by ensemble size — a performance-critical detail for the exchange optimizer, which is documented in [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs).

Sources: [scorers.py](/src/xeisd/components/scorers.py#L385-L502), [scorers.py](/src/xeisd/components/scorers.py#L521-L610), [scorers.py](/src/xeisd/components/scorers.py#L613-L758), [scorers.py](/src/xeisd/components/scorers.py#L316-L376)

## Where the Sigmas Come From

Every Gaussian in the score needs two widths: the experimental uncertainty `s` (always from the data file's `error` column, or derived from NOE/PRE bounds) and the back-calculation uncertainty `t`. The latter defaults to a curated per-module table, `default_bc_errors`, referenced to Lincoff et al. 2020 in the source comments:

| Module | Default `t` | Basis |
|---|---|---|
| `pre` / `noe` | 0.0001 | Distance-domain model error |
| `saxs` | 0.006 | Intensity-domain model error |
| `fret` | 0.0074 | Efficiency-domain model error |
| `rh` | 0.812 | Rotational correlation time |
| `rdc` | 0.88 | Coupling-domain model error |
| `cs` | Per atom: C 0.84, CA 0.81, CB 1.00, H 0.31, HA 0.19, N 1.81 (ppm) | UCBShift reported errors |
| `jc` | A √0.14, B √0.03, C √0.08 | Karplus parameter variances |

Users override these via `--custom-error`, which threads a single value into the relevant Stack's `sigma`. Because `t` sits in the denominator of both kernel terms, it directly controls how strongly forward-model disagreement is penalized — a critical calibration knob when switching back-calculators.

Sources: [components/\_\_init\_\_.py](/src/xeisd/components/__init__.py#L63-L76), [score_args.py](/src/xeisd/clis/score_args.py#L60-L72), [parser.py](/src/xeisd/components/parser.py#L49-L66)

## CLI Surface

The scoring configuration surfaces through `xeisd score`; the Gaussian-relevant flags are:

| Flag | Choices / type | Default | Effect on the score |
|---|---|---|---|
| `--saxs-amplitude-mode` | `fixed`, `ls-aligned` | `fixed` | Enables the LS amplitude fit (α̂) |
| `--saxs-pointwise-correction` | `on`, `off` | `on` | Toggles the δ nuisance term |
| `--saxs-dmax` | float | None | γ characteristic length (else residue-count proxy) |
| `--custom-error` | float | None | Overrides `default_bc_errors` for a module |
| `--pre-ratios` | flag | off | PRE averaging switches from ⟨r⁻⁶⟩⁻¹/⁶ to linear ratios |
| `--modules` | subset of the 8 modules | all found | Selects which likelihoods contribute |

Sources: [score_args.py](/src/xeisd/clis/score_args.py#L60-L125), [score_args.py](/src/xeisd/clis/score_args.py#L180-L190)

## Numerical Engineering Notes

Three implementation details reward attention when extending the scorer. First, the log-space analytic evaluation in `normal_loglike` means the kernel never materializes probability densities, so tiny calibrated σ values (like the 10⁻⁴ defaults for NOE/PRE) cannot underflow to `-inf` spuriously. Second, all module scorers aggregate with `np.nansum` rather than `sum`, so a single unmeasurable data point degrades gracefully instead of invalidating the ensemble. Third, `fit_saxs_amplitude` is batch-native: it accepts an `(N_profiles, N_q)` matrix, filters to finite/positive-σ experimental points, and returns per-profile scales and χ², which is what makes the pair grid searches tractable — the exhaustive evaluation patterns are covered in [Exhaustive Single and Pair Grid Searches](12-exhaustive-single-and-pair-grid-searches).

The weighted-ensemble variants extend the same machinery to explicit non-uniform weights: `saxs_weighted_ensemble` computes the weighted profile `b = wᵀ·B` before the standard pipeline, and reports the effective ensemble size `N_eff = exp(−Σᵢ wᵢ·ln wᵢ)` alongside the score — an entropy diagnostic that distinguishes a genuinely distributed ensemble from one dominated by a single conformer.

Sources: [scorers.py](/src/xeisd/components/scorers.py#L38-L78), [scorers.py](/src/xeisd/components/scorers.py#L291-L293), [scorers.py](/src/xeisd/components/scorers.py#L821-L930)

> [!TIP]
> When comparing scores across configurations, remember that γ, the amplitude mode, the pointwise correction, and the covariance family all change the *units* of the total score. The methods guide states this explicitly: treat scores across different datasets, uncertainty settings, or likelihoods as separate quantities that cannot be ranked against each other.

## Boundary with Covariance Likelihoods

When a frozen `covariance_model` is attached, `saxs_profile_score` and `cs_profile_score` bypass the Gaussian kernel entirely and delegate to the model's `score_batch`, which marginalizes residuals under `C = E + K` with the convention `log p(y|b) = −½(rᵀC⁻¹r + log det C + n·log 2π)`. The documentation is explicit that native and covariance scores use **different likelihood conventions** and are not comparable. That machinery — estimators for `E` and `K`, amplitude interactions, and artifact validation — is the domain of [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods); the amplitude-mode design space is elaborated in [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting).

Sources: [scorers.py](/src/xeisd/components/scorers.py#L206-L222), [scorers.py](/src/xeisd/components/scorers.py#L489-L502), [methods.rst](/docs/methods.rst#L46-L53)

## Where to Go Next

You now understand how a single scalar score is assembled from Gaussian log-likelihoods across eight observables. Natural continuations:

- [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction) — the information-theoretic derivation of γ and when `--saxs-dmax` matters.
- [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods) — the alternative likelihood family that replaces this page's kernel.
- [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting) — how fitted amplitudes and driven weights interact with the objective.
- [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs) — how the scalar score produced here drives ensemble search.
- [Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation) — what a good fit does and does not certify.