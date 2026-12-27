

This page explains how X-EISD corrects the SAXS log-likelihood for the oversampled nature of experimental SAXS curves. Experimental SAXS profiles typically sample q-space far more densely than the information-theoretic limit set by the particle's maximum dimension; the correction collapses that redundancy into a single scaling factor γ applied to every Gaussian term of the SAXS score. We trace the correction from its mathematical definition through `calc_gamma`, into the likelihood kernel, and out to the CLI and JSON configuration surfaces, with every claim anchored to verified code.

## The Sampling Problem in SAXS Scoring

A SAXS intensity profile of a particle with maximum dimension D carries only a finite number of independent modes: by Shannon sampling theory, the number of independent observations between q_min and q_max is N_s = D·(q_max − q_min)/π. Beamline curves almost always contain N_q points where N_q ≫ N_s, meaning adjacent intensity measurements are correlated rather than independent evidence. Treating all N_q points as independent would overstate the statistical information in the data and over-sharpen the ensemble likelihood. X-EISD resolves this by defining the native Shannon oversampling factor γ = D·(q_max − q_min)/(π·N_q), which scales the per-point evidence so that the summed likelihood behaves as if N_s = γ·N_q independent points had been observed.

```mermaid
flowchart LR
    A["Experimental SAXS curve<br/>N_q points on [q_min, q_max]"] --> B["Independent information content<br/>N_s = D·(q_max − q_min)/π"]
    B --> C["Oversampling factor<br/>γ = N_s / N_q &lt; 1"]
    C --> D["Per-point Gaussian term<br/>−½log(2πσ²) − γ·x²/2σ²"]
    D --> E["Sum over N_q points<br/>≈ likelihood of N_s independent points"]
```

The documentation states this contract directly: for SAXS, γ = D(q_max − q_min)/(π N_q) is the native Shannon oversampling factor, where D is the supplied scattering D_max in Å, or the legacy residue-count proxy when `--saxs-dmax` is omitted. Each likelihood term at error x and standard deviation σ takes the form −½log(2π(σ² + ε)) − γx²/(2(σ² + ε)) with ε = 10⁻¹⁰.

Sources: [methods.rst](docs/methods.rst#L32-L45), [scorers.py](src/xeisd/components/scorers.py#L91-L98)

## calc_gamma: The Single Point of Correction

The entire correction lives in one four-line function. `calc_gamma(len_saxs, num_res, qmax, qmin, dmax=None)` takes the number of experimental points as N_q, selects the characteristic length as `dmax` when supplied and `num_res` otherwise, and returns N_s/N_q = characteristic_length·(qmax − qmin)/(π·N_q). The two characteristic-length sources are mutually exclusive by construction — the selection is a single conditional expression, not a blend — and this semantics is locked by test: `test_calc_gamma_uses_dmax_when_supplied` asserts that with N_q = 100, num_res = 418, q ∈ [0, 0.8], the legacy value equals 418·0.8/(π·100) and the physical value with dmax = 221 equals 221·0.8/(π·100), i.e., "Dmax replaces, rather than combines with, the residue-count proxy".

| Aspect | `--saxs-dmax` supplied | `--saxs-dmax` omitted (legacy) |
|---|---|---|
| Characteristic length D | Physical maximum particle dimension (Å) | Residue count from `--nres` |
| Where D originates | `add_argument_saxs_dmax`, default `None` | `add_argument_number_residues`, auto-determined from PDBs if given |
| γ formula | dmax·(q_max − q_min)/(π·N_q) | num_res·(q_max − q_min)/(π·N_q) |
| Docstring rationale | "Experimental SAXS maximum particle dimension in Angstroms... replaces the legacy residue-count proxy" | Historical X-EISD behavior preserved for backward compatibility |

> [!TIP]
> The replacement semantics matter when migrating legacy studies: if an old workflow relied on the residue proxy and you add `--saxs-dmax`, every SAXS score shifts because γ changes linearly in D — the residue proxy is not used as a fallback or prior, it is discarded entirely (verified by the approx-equality assertions in the gamma unit test).

Sources: [scorers.py](src/xeisd/components/scorers.py#L91-L98), [test_saxs_options.py](tests/test_saxs_options.py#L149-L155), [libcli.py](src/xeisd/libs/libcli.py#L527-L538), [libcli.py](src/xeisd/libs/libcli.py#L541-L552)

## Where Gamma Enters the Likelihood

The likelihood kernel `normal_loglike(x, mu, sig, gamma=1.0, eps=1e-10)` computes −½log(2π(σ² + ε)) − γ·(x − μ)²/(2(σ² + ε)) in log space. Two properties are architecturally significant. First, γ multiplies **only** the quadratic (evidence) term — the log-normalization constant −½log(2πσ²) is unscaled, so γ does not change the maximum-likelihood location, only the sharpness of the evidence. Second, the analytic log-space computation replaces a former clipping against `min_val = 1e-300` (retained only for API compatibility); `test_normal_loglike_does_not_clip_small_sigma_tail` proves that even σ = 7×10⁻⁵ yields a finite, algebraically exact log-pdf instead of an underflowed −inf.

Native SAXS scoring decomposes each point into **two** Gaussian terms, and both carry γ. `calc_score` computes f = f_q + f_err where f_q is the nuisance-discrepancy term `normal_loglike(opt_params, 0, sig, gamma)` (σ = back-calculator uncertainty t) and f_err is the measurement term `normal_loglike(err, 0, exp_sig, gamma)` (σ = experimental uncertainty s). Inside `saxs_profile_score`, this structure survives both pointwise-correction modes:

| Branch | Nuisance term f_q | Measurement term f_err | γ applied |
|---|---|---|---|
| `pointwise_correction='on'` | `calc_score` with δ̂ = t²/(t²+s²)·r | residual y − δ̂b − β... via `calc_score` | Both terms |
| `pointwise_correction='off'` | Deliberately not constructed ("a zero-width nuisance Gaussian is deliberately not constructed") | `normal_loglike(residual, 0, sigma_values, gamma=gamma)` | Measurement term |

Sources: [scorers.py](src/xeisd/components/scorers.py#L38-L78), [scorers.py](src/xeisd/components/scorers.py#L81-L88), [scorers.py](src/xeisd/components/scorers.py#L169-L186), [scorers.py](src/xeisd/components/scorers.py#L258-L289), [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L25-L33)

## Data Flow: CLI Option to Scored Ensemble

The gamma plumbing is a straight pipeline with exactly one computation point per scoring path. The ensemble scorer `saxs_optimization_ensemble` derives every γ input from the **retained experimental frame**: N_q = `exp_data[saxs_name].data.shape[0]`, q_max = `np.max(...[exp_idx])`, q_min = `np.min(...[exp_idx])`, and D from the `saxs_dmax` parameter (falling back to `nres`). The resulting γ flows into `saxs_profile_score` alongside the amplitude and pointwise modes, and the test `test_fixed_profile_score_reproduces_native_equations` verifies with a hand-computed γ = 0.23 that the composite scorer exactly reproduces the `calc_opt_params` + `calc_score` decomposition.

```mermaid
flowchart TB
    subgraph CLI["CLI / JSON surface"]
        A1["--saxs-dmax"]
        A2["-nr / --nres"]
        A3["--saxs-qmax<br/>(q filter, pre-interpolation)"]
    end
    subgrid["filter_saxs_frame<br/>(qmax ∩ qRg intersection)"] --> FRAME
    A3 --> subgrid
    CLI --> MAIN["score/optimize main<br/>(nres, saxs_dmax, modes)"]
    MAIN --> ENS["saxs_optimization_ensemble<br/>ensemble-average profiles"]
    ENS --> GAMMA["calc_gamma(<br/>N_q = frame rows,<br/>qmax/qmin = retained exp_idx extremes,<br/>dmax=saxs_dmax else nres)"]
    GAMMA -->|"gamma=g"| SPS["saxs_profile_score(<br/>gamma, amplitude_mode,<br/>pointwise_correction)"]
    SPS -->|"pointwise on"| CS["calc_score → f_q + f_err<br/>(both γ-scaled)"]
    SPS -->|"pointwise off"| NL["normal_loglike(residual, γ)"]
    CS --> TOTAL["total_score = Σ loglikes"]
    NL --> TOTAL
```

Two secondary consumers keep γ consistent across the tool's outputs. The per-conformer and pair grid-search paths recompute γ through the identical `calc_gamma` call inside `_score_saxs_profile_batch` whenever amplitude mode is not `fixed` or pointwise correction is `off`, guaranteeing the diagnostic CSVs use the same equations as the ensemble search. The residual-diagnostics module receives `residual_gamma` from the same computation, and the provenance record persists the exact inputs (`dmax`, `qmax_filter`, `qrg_filter`) so that a reported γ is auditable after the run.

> [!TIP]
> `--saxs-qmax` and γ are coupled through the retained q-grid: because `calc_gamma` reads q_max/q_min from the experimental frame **after** filtering, cutting the curve at 0.796 Å⁻¹ also shrinks the (q_max − q_min) span in γ. Filtering and the Shannon correction are not independent knobs — document both together when comparing scores across preprocessing choices.

Sources: [scorers.py](src/xeisd/components/scorers.py#L385-L439), [scorers.py](src/xeisd/components/scorers.py#L410-L416), [cli_score.py](src/xeisd/clis/cli_score.py#L121-L137), [cli_score.py](src/xeisd/clis/cli_score.py#L184-L200), [cli_score.py](src/xeisd/clis/cli_score.py#L1855-L1868), [test_saxs_options.py](tests/test_saxs_options.py#L80-L95), [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L76-L113)

## Controlling the Correction

All correction inputs are exposed identically in the `score` and `optimize` subcommands — `test_cli_accepts_pepsi_and_saxs_controls` parametrizes over both parsers and asserts `--saxs-qmax 0.796 --saxs-dmax 221` round-trip. In the JSON workflow, branches pass these flags verbatim through the `score_args` list, e.g. `["--saxs-amplitude-mode", "ls-aligned"]`; `["--saxs-dmax", "221"]` uses the identical channel.

| Option | Effect on γ / score | Default |
|---|---|---|
| `--saxs-dmax` | Supplies physical D in Å; **replaces** residue proxy | `None` (legacy proxy active) |
| `-nr` / `--nres` | Legacy characteristic length when dmax omitted | Auto from PDBs |
| `--saxs-qmax` | Filters q before interpolation; shrinks (q_max − q_min) in γ | `None` (full curve) |
| `--saxs-pointwise-correction` | `off` drops the nuisance term; γ still scales the remaining term | `on` |
| `--saxs-amplitude-mode` | `ls-aligned` fits one nonnegative α̂ before scoring; γ unchanged | `fixed` |
| `--saxs-qrg-max` + `--rg` | qRg cutoff intersected with qmax; affects frame, hence γ inputs | `None` |

Sources: [score_args.py](src/xeisd/clis/score_args.py#L92-L125), [test_saxs_options.py](tests/test_saxs_options.py#L169-L192), [libcli.py](src/xeisd/libs/libcli.py#L513-L524), [examples/study.json](examples/study.json#L14-L30)

## Verification and Numerical Guarantees

The test suite pins every layer of the correction independently, which is what makes the implementation auditable: the pure function is tested against hand-derived constants, the composite scorer is tested against the decomposed equations, the CLI plumbing is tested through real parsers, and the numerics are tested at extreme small σ.

| Test | Layer | Verified invariant |
|---|---|---|
| `test_calc_gamma_uses_dmax_when_supplied` | `calc_gamma` | dmax substitutes for num_res; γ linear in D |
| `test_fixed_profile_score_reproduces_native_equations` | `saxs_profile_score` | Equals `calc_opt_params` + `calc_score(γ=0.23)` decomposition |
| `test_normal_loglike_does_not_clip_small_sigma_tail` | `normal_loglike` | Finite analytic log-pdf where the old clipping returned underflow |
| `test_cli_accepts_pepsi_and_saxs_controls` | score + optimize parsers | Both expose `--saxs-dmax` / `--saxs-qmax` identically |
| `test_saxs_q_filters_are_intersected` | `filter_saxs_frame` | qmax and qRg cutoffs intersect before scoring |
| `test_existing_single_score_caller_ignores_appended_optimizer_diagnostics` | tuple contract | `(nres, dmax)` job-tuple plumbing stays backward compatible |

The repository documentation classifies this suite as covering "likelihood calculations, input precision, ensemble averaging, weight and score consistency", and the scientific-validation guidance instructs users to record "q units and window" and report sensitivity to scoring settings — precisely the quantities γ consumes.

Sources: [test_saxs_options.py](tests/test_saxs_options.py#L149-L155), [test_saxs_options.py](tests/test_saxs_options.py#L169-L192), [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L25-L33), [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L76-L113), [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L106-L113), [validation.rst](docs/validation.rst#L13-L38)

## Interpretation Boundaries and Next Steps

Because γ scales only the quadratic term, total SAXS scores are comparable **only** within a fixed experimental frame: changing N_q, the q-window, or D changes γ and therefore rescales the evidence, so scores from differently preprocessed datasets are separate quantities that must not be ranked against each other. Note also that when a covariance model is attached, `saxs_profile_score` bypasses the native γ-scaled Gaussian entirely and delegates to `covariance_model.score_batch` — the Shannon correction is a property of the *native* likelihood convention only, and the covariance alternative uses C = E + K with its own log-det normalization.

For the surrounding context of this correction, continue with [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring) for the shared kernel and nuisance-parameter machinery, [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting) for how `ls-aligned` interacts with the corrected score, [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods) for the alternative that replaces γ, and [Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation) for why rescaled scores resist cross-dataset comparison. Input unit conventions for q and D_max are covered in [Input Data Formats and Units](4-input-data-formats-and-units).
