

An X-EISD score answers one question precisely: how probable are the observations under a specific error model, a specific candidate pool, and a specific search procedure. It does not certify a unique structure, an accurate population, or a physically meaningful energy. This page maps the boundary between what the numbers support and what they merely suggest — the conventions that shift score magnitudes, the selection effects baked into ensemble search, the stochasticity of the optimizer, and the checks required before any cross-condition or cross-protein comparison is legitimate. It consolidates the interpretive guarantees stated in the scoring, validation, residual, and workflow guides into one reference for advanced users.

Sources: [docs/methods.rst](docs/methods.rst#L1-L81), [docs/validation.rst](docs/validation.rst#L1-L39)

## What the Score Measures — and What It Is Not

The total X-EISD score is an **additive sum of per-observable Gaussian log-likelihoods**, not a physical energy. For linearly averaged observables the ensemble prediction is $b_j=\sum_i w_i b_{ij}$ with $w_i\geq 0$, $\sum_i w_i=1$, and the native SAXS contribution combines a measurement term (against the experimental uncertainty $s_j$) and a discrepancy term (against the back-calculation uncertainty $t$), each evaluated as $-\tfrac12\log(2\pi(\sigma^2+\epsilon))-\tfrac{\gamma x^2}{2(\sigma^2+\epsilon)}$ with $\epsilon=10^{-10}$ guarding against zero variance. Because the implementation returns $-\infty$ for any nonpositive $\sigma$, a single mis-specified uncertainty does not merely degrade the score — it invalidates the module entirely.

Sources: [docs/methods.rst](docs/methods.rst#L7-L11), [docs/methods.rst](docs/methods.rst#L32-L40), [src/xeisd/components/scorers.py](src/xeisd/components/scorers.py#L38-L88)

Critically, the score's *magnitude* is convention-dependent on four axes, and these conventions differ per module and per invocation:

| Convention axis | Options | Interpretive consequence |
|---|---|---|
| **Error model** | Native two-Gaussian vs. covariance $C=E+K$ | "The native and covariance scores use different likelihood conventions" — never compared directly |
| **Amplitude policy** | `fixed` (α=1) vs. `ls-aligned` (fitted $\widehat\alpha\geq 0$) | ls-aligned absorbs uniform intensity multipliers, discarding concentration-matched I(0) information |
| **Shannon γ** | $\gamma=D(q_{\max}-q_{\min})/(\pi N_q)$ for SAXS, γ=1 elsewhere | Rescales SAXS quadratic terms; score depends on q-window and D_max, not only on fit quality |
| **Pointwise correction** | δ nuisance on/off | Off drops the discrepancy term; the reported likelihood then ignores $\sigma_{bc}$ entirely |

Sources: [docs/methods.rst](docs/methods.rst#L16-L24), [docs/methods.rst](docs/methods.rst#L42-L46), [docs/methods.rst](docs/methods.rst#L54-L57)

The nuisance correction has one implementation-level subtlety worth internalizing: `calc_opt_params` computes $\widehat\delta$ only if *no* experimental uncertainty equals zero (`if not np.any(exp_sig == 0)`). One zero-error point switches the correction off for the whole profile, silently changing which likelihood model is in force.

Sources: [src/xeisd/components/scorers.py](src/xeisd/components/scorers.py#L29-L35)

```mermaid
flowchart TB
    subgraph INPUTS["Fixed inputs"]
        EXP["Experimental data y_j, sigma_exp"]
        BC["Back-calculated observables b_ij"]
    end
    subgraph CONV["Choice-dependent conventions"]
        ERR["Error model: native delta or covariance C = E + K"]
        AMP["Amplitude policy: fixed or ls-aligned"]
        GAM["Shannon gamma, SAXS only"]
    end
    SCORE["Total score = sum of module log-likelihoods"]
    SEARCH["Stochastic exchange search: epochs x exchanges, seed, beta"]
    ENS["Winning ensemble: members and weights"]
    COMP["Complementarity: winning total minus best monad total"]
    LIM["Interpretation limits: matched settings only, selection effects, no uniqueness"]
    EXP --> SCORE
    BC --> SCORE
    ERR --> SCORE
    AMP --> SCORE
    GAM --> SCORE
    SCORE --> SEARCH --> ENS --> COMP --> LIM
    ENS --> LIM
```

## The Matched-Comparison Principle

The single most important interpretive rule: **treat scores across different datasets, uncertainty settings, or likelihoods as separate quantities.** A score is comparable only to another score computed from the same experimental values, the same declared uncertainties, the same error model, and the same amplitude and γ conventions. The workflow enforces this structurally — its `_search_settings` guard rejects configurations where the monad reference and the ensemble search diverge on scoring controls (only `mode`, `mc_beta`, and residual-reporting options are exempted, since they shape the search rather than the likelihood).

Sources: [docs/methods.rst](docs/methods.rst#L77-L78), [src/xeisd/components/study.py](src/xeisd/components/study.py#L175-L190)

| Comparison | Valid? | Requirement |
|---|---|---|
| Ensemble vs. best monad, same branch | Yes | Workflow scores every single conformer "exactly under each branch's scoring settings" as the reference |
| Size *n* vs. size *m*, same branch | Yes | Same data, errors, amplitude policy; complementarity per size |
| Native vs. covariance score | No | Different likelihood conventions; use covariance as a sensitivity probe, not a ranking upgrade |
| `fixed` vs. `ls-aligned` branches | No | The fitted α absorbs intensity scale; the likelihoods are not commensurable |
| Two proteins, raw totals | No | Report q coverage, observable count, amplitude policy, residuals, and a defined normalized metric alongside raw scores |

Sources: [docs/workflow.rst](docs/workflow.rst#L74-L82), [docs/workflow.rst](docs/workflow.rst#L98-L103)

Within a matched branch, the workflow defines **ensemble complementarity** as the winning ensemble total minus the matched best single-conformer total — computed in `study._result` by summing non-reweighted module score columns and taking the argmax over evaluated final states. A positive gain indicates better fit *within that pool and condition*, nothing more.

Sources: [docs/methods.rst](docs/methods.rst#L73-L75), [docs/workflow.rst](docs/workflow.rst#L84-L89), [src/xeisd/components/study.py](src/xeisd/components/study.py#L80-L105)

> [!TIP]
> When cross-protein reporting is unavoidable, the maintainers' contract is explicit: raw likelihoods stay within matched input and error settings, and every cross-protein table must carry q coverage, observable count, amplitude policy, residual diagnostics, and a clearly defined normalized fit metric next to the raw scores — the raw score column alone is never the comparison.

## Selection Effects: Flexibility, Reweighting, and the Monad Reference

Every larger ensemble is a **more flexible fit**, and multiple ensembles can explain the same data equally well. This is a structural property of the objective, not a defect of the search: adding members strictly enlarges the feasible prediction space. Consequently, a positive complementarity gain measures marginal fit improvement available within the pool, not evidence that the protein *is* that many-state system.

Sources: [docs/methods.rst](docs/methods.rst#L75-L76)

Two implementation choices protect the size baseline from artificial inflation. First, the reweighting candidate generator returns `[1.0]` for size-1 ensembles because "returning anchor values such as [0.33] scales the SAXS profile rather than reweighting an ensemble and can create spurious fc=1 gains" — the monad reference cannot win by illegal amplitude tuning. Second, the reweight scan itself is a **best-of-candidates selection**: it reports the best active SAXS and/or CS likelihood over tested weight vectors, so reweighted scores embed an additional maximization that uniform scores do not. Compare reweighted against reweighted, uniform against uniform, or use the workflow's `rank_by` contract, where a weighted ranking requires weighted scores for every active observable.

Sources: [src/xeisd/components/optimizer.py](src/xeisd/components/optimizer.py#L230-L235), [src/xeisd/clis/optimize_args.py](src/xeisd/clis/optimize_args.py#L213-L220), [docs/workflow.rst](docs/workflow.rst#L78-L82)

Note also that the test suite's synthetic fixture is *designed* to produce a positive two-conformer complementarity value — the gain is the system's expected signal under a pool containing genuinely complementary members. That expectation holds only because candidate pool and scoring settings are held fixed; porting the conclusion to a different pool without re-verifying the gain is precisely the inference the method cannot support.

Sources: [docs/validation.rst](docs/validation.rst#L13-L20)

## Search Stochasticity and Convergence Budgets

Large-size exchange searches are **stochastic and can settle in local optima**. Monte Carlo mode accepts a score change $\Delta S$ with probability $\min(1,\exp(\beta\Delta S))$, computed in log space to avoid overflow, with `--mc-beta` defaulting to 0.1 and `--num-exchange` defaulting to 100 attempts per epoch. Max mode accepts only improving moves. Three knobs define the search budget — epochs, exchanges per epoch, and ensemble-size list — and the example study spends 10,000 of each deliberately.

Sources: [docs/methods.rst](docs/methods.rst#L62-L71), [src/xeisd/components/optimizer.py](src/xeisd/components/optimizer.py#L303-L310), [src/xeisd/clis/optimize_args.py](src/xeisd/clis/optimize_args.py#L95-L115), [docs/workflow.rst](docs/workflow.rst#L10-L15)

The maintainers state the epistemic limit in both guides: repeat searches with independent seeds or larger budgets **whenever the result depends on a small score gain**, and "a run ending after N attempts is not proof of a local optimum." Exhaustion of the budget is a computational fact, not a convergence guarantee. The actionable test is seed-sensitivity of the winner: if independent seeds reorder the winning members or shrink the complementarity gain into noise, the ensemble-level conclusion is not stable.

Sources: [docs/methods.rst](docs/methods.rst#L69-L71), [docs/residuals.rst](docs/residuals.rst#L18-L23)

```mermaid
flowchart TD
    A["Observe a score or a complementarity gain"] --> B{"Same data, uncertainties, likelihood convention, amplitude policy?"}
    B -- "No" --> C["Treat as separate quantities - do not compare"]
    B -- "Yes" --> D{"Positive gain over matched best monad?"}
    D -- "No" --> E["Report the monad reference; larger ensemble not supported"]
    D -- "Yes" --> F["Repeat with independent seeds and larger budgets"]
    F --> G{"Gain survives?"}
    G -- "No" --> H["Attribute to search noise or ensemble flexibility"]
    G -- "Yes" --> I["Inspect residual diagnostics under one fixed convention"]
    I --> J["Probe error-model sensitivity with cov diagnose on a fixed candidate set"]
    J --> K["Validate on independent or held-out observables"]
```

## Residual Diagnostics: What They Can and Cannot Certify

Residual reports provide four standardized views — `z_exp` against experimental error, `z_total` against combined $\sigma_{exp}^2+\sigma_{bc}^2$, `z_after` shrunk by the fitted δ correction, and `z_whitened` coordinates $L^{-1}r$ for Gaussian covariance models. The guide is explicit that these conventions "must not be mixed in comparisons": the native scorer's descriptive residuals use the declared uncertainties *without* γ and without the 1e-10 variance offset, while the likelihood-coordinate variants preserve both. A plot generated under one convention is not comparable to a threshold stated under another.

Sources: [docs/residuals.rst](docs/residuals.rst#L46-L62), [docs/residuals.rst](docs/residuals.rst#L64-L70)

Three interpretive limits are stated as design commitments rather than caveats:

1. **No calibrated significance.** Normality-test p-values and automatic pass/fail or model-switch rules are deliberately not provided, because fitted amplitudes, ensemble selection, and learned covariance shift the null distribution. If you need calibrated significance, simulate data and repeat the *entire* fitting and selection procedure.
2. **Quiet residuals are not validation.** Increasing experimental uncertainties or enlarging the δ correction until the residual plot looks quiet is circular — the correction was fitted to the same data being judged.
3. **Shape is not independence.** A normal histogram does not establish independence; GLS scoring addresses correlated errors, not systematic structural bias, and autocorrelation lags are observation steps that uneven q spacing distorts.

Sources: [docs/residuals.rst](docs/residuals.rst#L118-L144)

| Residual observation | Plausible causes (from the guide) | Legitimate follow-up |
|---|---|---|
| Systematic trends | Structural/forward-model bias, background, correlation | Check forward model and background before touching uncertainties |
| Heavy tails | Outliers; non-Gaussian errors | Inspect outliers; consider robust likelihoods as a separate, labeled comparison |
| Narrow or wide spread | Uncertainty calibration, fitting, model mismatch | Re-examine how uncertainties were obtained; never tune σ to quieten plots |
| Ensembles reorder under `cov` | Correlated observations the native model ignores | Fixed-candidate-set sensitivity check, then decide which scorer to select with |

Sources: [docs/residuals.rst](docs/residuals.rst#L118-L144)

## Error-Model Sensitivity: The Covariance Probe

The optional `cov` command family is framed as a **question, not a replacement scorer**: "ask whether the leading ensembles change when the error model accounts for correlated observations," run "on a fixed candidate set before using a different scorer to select ensembles." Covariance scoring changes how residuals are weighted across q points and chemical shifts; it does not estimate new population weights, and neither diagnosing nor scoring launches a new search. A rank change between native and covariance scoring on the same pool is therefore diagnostic information about error correlation — not a mandate to silently switch scoring conventions mid-study.

Sources: [docs/covariance.rst](docs/covariance.rst#L4-L19)

## What a Good Fit Cannot Establish

The scoring guide closes with the hardest boundary, stated as a single sentence: **"A single good fit cannot identify kinetic exchange, populations with known accuracy, or a unique structure."** Ensemble-averaged observables constrain population-weighted predictions; they do not observe dynamics, and the population weights that maximize the likelihood are selected jointly with the members, so their accuracy inherits every selection effect above. Structural inference therefore requires moving outside the fitting loop:

Sources: [docs/methods.rst](docs/methods.rst#L79-L80)

- **Predictive, not just descriptive fit.** Assess predictive fit with independent observables or held-out measurements — data that did not participate in member selection or weight fitting.
- **Restraint fit ≠ structural truth.** "A fit to the restraints used for selection measures agreement with those restraints." Software checks establish that calculations and I/O agree with tested expectations; structural claims additionally require experimentally characterized systems and sensitivity reporting across candidate library, scoring settings, and search depth.
- **Different measurements are not interchangeable.** The member table's maximum Cα separation and a scattering D_max "describe different measurements" — a P(r)-derived D_max (SASBDB, GNOM, BIFT) is recorded with method, units, and window, and never conflated with geometric distance.
- **Garbage in, confidently scored garbage out.** Inspect generated conformers for chain coverage, junction geometry, and clashes *before* interpreting scores; the likelihood will happily score a physically invalid pool.

Sources: [docs/methods.rst](docs/methods.rst#L78-L79), [docs/validation.rst](docs/validation.rst#L30-L38), [docs/workflow.rst](docs/workflow.rst#L105-L114), [docs/workflow.rst](docs/workflow.rst#L32-L33)

## Reporting Checklist for Defensible Inference

| Record | Why it matters |
|---|---|
| Construct, oligomeric state, buffer, acquisition method | Conditions define the ensemble being scored |
| q units, q window, intensity amplitude policy | γ and α conventions make scores convention-bound |
| How uncertainties were obtained | Uncertainty settings change both fit and model selection |
| Candidate pool (with SHA-256 provenance) and search budgets/seeds | Pool and depth bound the searchable hypothesis space |
| Matched complementarity per size + seed-sensitivity repeats | Distinguishes real gain from local-optimum noise |
| Residual diagnostics under one fixed convention | The only self-consistent way to compare fit quality claims |
| Independent or held-out observable results | The only supported route from fit to predictive claim |

Sources: [docs/validation.rst](docs/validation.rst#L30-L38), [docs/workflow.rst](docs/workflow.rst#L98-L114)

> [!TIP]
> The reproducibility layer is your audit trail for every claim above: the workflow copies experiments byte for byte with SHA-256 hashes, records the exact pool, and re-checks source hashes when residual reporting finishes — so an interpretation dispute can always be resolved against immutable inputs, not reconstructed ones.

## Where to Go Next

The scoring machinery behind these limits is developed across the Deep Dive track: the likelihood construction in [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring) and [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction), error-model alternatives in [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods), the selection mechanics in [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting) and [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs) with its acceptance-rule contrast in [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance). For the diagnostic tooling referenced here, see [Residual Diagnostics and Plots](20-residual-diagnostics-and-plots) and [Ensemble Complementarity Analysis](21-ensemble-complementarity-analysis]; for the guarantees that make matched comparisons traceable, see [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees) and [Testing and Validation Suite](22-testing-and-validation-suite).
