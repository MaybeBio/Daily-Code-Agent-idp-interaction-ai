

X-EISD's optional covariance subsystem (the `xeisd cov` command family) extends the classic independent-residual scorer with a full treatment of **correlated error models**: a Gaussian likelihood in which one forward-model discrepancy is marginalized under a covariance kernel K, combined with an independently validated experimental covariance E. This page explains the mathematical model, the kernel-construction contracts, the two likelihood families, and the numerical engine that makes a magnitude sweep over hundreds of covariance settings tractable — all verified against the code under `src/xeisd/components/` and the identity tests in `tests/test_covariance.py`. It covers only the covariance engine itself; the Shannon correction it deliberately omits belongs to [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction), and the optimizer it reuses belongs to [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs).

## Why an Optional Covariance Engine Exists

The design goal is stated in the module docstring and enforced throughout: experimental observations and back-calculated profiles are **never modified**; the discrepancy is marginalized exactly once, and its posterior is a diagnostic — not a second correction fed back into the likelihood [covariance.py](src/xeisd/components/covariance.py#L1-L6). The user-facing contract is explicit about scope: covariance controls how residuals across q points or chemical-shift observations are scored, it does **not** estimate new population weights, and diagnosing or scoring never launches a new ensemble search [covariance.rst](docs/covariance.rst#L1-L15). Two deliberate departures from the legacy scorer matter to theorists: normalized covariance likelihoods carry **no Shannon multiplier** (that historical SAXS correction is a separate, exact comparator only), and the numerical engine uses Cholesky solves without adding hidden jitter or truncating eigenvalues [covariance.rst](docs/covariance.rst#L70-L80), [covariance.py](src/xeisd/components/covariance.py#L105-L111).

## Architecture: A Frozen-Model Pipeline

The subsystem is a three-layer pipeline: a CLI layer dispatching `diagnose`/`score`/`optimize` actions, a dataset layer that loads and hash-locks every immutable input, and a likelihood layer holding **frozen uncertainty models** shared by scoring and optimization [cli_cov.py](src/xeisd/clis/cli_cov.py#L49-L111), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L68-L74). The `CovarianceDataset.models()` factory builds one `CovarianceLikelihood` per experimental module (SAXS, CS) by combining the dataset's experimental values/errors, a kernel K built by `covariance_kernel()` or `cs_reference_covariance()`, and an optional validated E [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L212-L232). Because the model is frozen at construction (Cholesky factor computed once in `__init__`), the same object serves candidate scoring, exchange optimization via an attached `covariance_model` on the optimizer's data stacks, and diagnostics — with a test asserting the optimizer's own result table reproduces direct scoring to identical values [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L376-L397), [test_covariance.py](tests/test_covariance.py#L152-L171).

```mermaid
flowchart LR
    subgraph CLI["xeisd cov (cli_cov.py)"]
        A["diagnose / score / optimize"]
    end
    subgraph Dataset["CovarianceDataset (covariance_workflow.py)"]
        B["immutable CSV/NPZ inputs<br/>sha256 + observation order locks"]
        C["models() factory"]
    end
    subgraph Engine["Likelihood engine (covariance.py)"]
        D["covariance_kernel / cs_reference_covariance<br/>→ K"]
        E["experimental_covariance<br/>→ E (validated)"]
        F["CovarianceLikelihood<br/>frozen: E+K Cholesky factor"]
    end
    subgraph Consumers
        G["score_candidates<br/>scores.csv + discrepancies.npz"]
        H["optimize_dataset<br/>existing XEISD exchange optimizer"]
        I["diagnose_dataset<br/>GaussianMagnitudeSweep grids"]
    end
    A --> B --> C --> D --> F
    C --> E --> F
    F --> G
    F --> H
    F --> I
```

Sources: [cli_cov.py](src/xeisd/clis/cli_cov.py#L24-L111), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L76-L172), [covariance.py](src/xeisd/components/covariance.py#L197-L234)

## The Statistical Model: One Marginalized Discrepancy

For each experimental module the generative picture is `y = α·b + δ + ε`, where `α·b` is the (optionally amplitude-scaled) merged ensemble prediction, `δ ~ N(0, K)` is a correlated forward-model discrepancy, and `ε ~ N(0, E)` is experimental error. Integrating out δ in one step gives the marginal likelihood `y - α·b ~ N(0, E + K)`, so the score is exactly a multivariate-normal log-density under the **total covariance** `total = kernel + experimental`, assembled once in the constructor [covariance.py](src/xeisd/components/covariance.py#L216-L223). Numerically, the score is evaluated as `-0.5(‖w‖² + logdet + n·ln 2π)` where `w = L⁻¹·residual` is obtained by a triangular solve against the one-time `cho_factor` of `E+K` — precision is applied by solving, never by materializing an inverse [covariance.py](src/xeisd/components/covariance.py#L232-L234), [covariance.py](src/xeisd/components/covariance.py#L270-L278). The tests pin the algebra exactly: `score` equals `scipy.stats.multivariate_normal.logpdf(y, b, E+K)`, the quadratic form decomposes as `(y−b−δ)ᵀE⁻¹(y−b−δ) + δᵀK⁻¹δ`, and the posterior-mean discrepancy satisfies the split identity `δ + E(E+K)⁻¹(y−b) = y−b` even when E and K do not commute [test_covariance.py](tests/test_covariance.py#L225-L243).

```mermaid
flowchart TB
    R["residual r = y − α·b"] --> M["marginalize δ once<br/>score = log N(r; 0, E+K)"]
    R --> P["conditional posterior<br/>δ = K(E+K)⁻¹ r"]
    P --> Q["posterior SD<br/>√diag((E⁻¹+K⁻¹)⁻¹)"]
    P --> C["corrected residual<br/>r − δ  (diagnostic only)"]
    M --> S["score (selection objective)"]
    Q --> D["discrepancies.npz diagnostics"]
    C --> D
    D -.->|"never re-entered<br/>into the likelihood"| M
```

The Gaussian path additionally reports the **discrepancy posterior** in `evaluate()`: `delta = K(E+K)⁻¹r`, `delta_sigma = √diag(K − K(E+K)⁻¹K)` (computed in precision form `(E⁻¹+K⁻¹)⁻¹` by the tests' identity check), and `corrected_residual` — all labeled as conditional quantities, never re-inserted into the likelihood [covariance.py](src/xeisd/components/covariance.py#L280-L305), [covariance.rst](docs/covariance.rst#L72-L80).

Sources: [covariance.py](src/xeisd/components/covariance.py#L216-L234), [covariance.py](src/xeisd/components/covariance.py#L270-L305), [test_covariance.py](tests/test_covariance.py#L14-L26), [test_covariance.py](tests/test_covariance.py#L225-L243)

## Kernels: How K Is Built

`covariance_kernel(sigma, shape, kind, rho)` converts an empirical *shape* matrix into a covariance, with `sigma` defined as the **RMS marginal discrepancy standard deviation** and `rho ∈ [0,1]` as a mixture weight [covariance.py](src/xeisd/components/covariance.py#L105-L143). The shape is first normalized by its trace-average (a positive trace is required), then four kinds are produced — the constructor validates finiteness and symmetry and rejects negative sigma or out-of-range rho before any linear algebra [covariance.py](src/xeisd/components/covariance.py#L112-L127). A missing empirical artifact restricts SAXS to `constant` (σ²I); requesting any other kind without the artifact raises immediately in the model factory [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L216-L219).

| Kind | Matrix form | Marginal variance | Correlation structure | Requires empirical K artifact |
|---|---|---|---|---|
| `constant` | σ²·I | constant | none | no |
| `diagonal` | σ²·diag(normalized) | q-dependent | none | yes |
| `correlation` | σ²·[(1−ρ)I + ρ·C] | constant (σ is RMS) | learned, full | yes |
| `correlated` | σ²·[(1−ρ)·diag + ρ·normalized] | q-dependent | learned, full | yes |

The empirical shape itself comes from **parameter-sensitivity covariance**: `estimate_perturbation_covariance()` operates on `(conformer, parameter-setting, observation)` arrays, centers deviations *within conformers*, and pools weighted second moments — population moments by design, not an iid unbiased estimator, and parameter weights are prior sensitivities rather than replicate counts [covariance.py](src/xeisd/components/covariance.py#L40-L69). Ensemble-level shape estimation has a subtle ordering rule verified by test: raw perturbation curves must be **merged before LS amplitude fitting** (`conditional_ensemble_covariance`), because averaging separately LS-aligned member discrepancies is not equivalent [covariance.py](src/xeisd/components/covariance.py#L83-L102), [test_covariance.py](tests/test_covariance.py#L104-L115). For chemical shifts, K is instead assembled from per-atom baseline σ (`bc_errors` spec or `default_bc_errors['cs']`) plus an explicit sensitivity hypothesis `cs_reference_covariance()`, which adds a shared offset τ = offset × median(σ) within each nucleus group (matched by the first character of the atom name, so CA and CB correlate while N does not); `cs_diagonal=True` strips the off-diagonal block [covariance.py](src/xeisd/components/covariance.py#L146-L161), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L221-L227).

> [!TIP]
> The docstring of `covariance_kernel` encodes a hard invariance policy: *no jitter or eigenvalue truncation is silently applied* [covariance.py](src/xeisd/components/covariance.py#L105-L111). If `E+K` is not positive definite, `cho_factor` fails loudly in `__init__` rather than the run producing silently shifted scores — treat any PS D-tolerance tolerance (10⁻⁹ relative) as a guard band, not a repair mechanism [covariance.py](src/xeisd/components/covariance.py#L216-L219).

Sources: [covariance.py](src/xeisd/components/covariance.py#L40-L161), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L212-L232), [test_covariance.py](tests/test_covariance.py#L64-L115)

## Experimental Covariance E: A Separate, Validated Artifact

E is handled by a dedicated validator, `experimental_covariance()`, that treats it as **replacing** the diagonal approximation `diag(errors²)` — never adding to it, so marginal variances are not counted twice [covariance.py](src/xeisd/components/covariance.py#L164-L187). The validation contract is strict and each clause is test-pinned: finiteness, symmetry (relative tolerance scaled by the matrix magnitude), exact agreement of the diagonal with the declared `error` column squared, and positive semidefiniteness (eigenvalue floor at −max|·|×10⁻⁹). A rank-deficient E is *permitted* as long as `E+K` remains positive definite, and correlated E still supports the independent baseline `K = 0` [test_covariance.py](tests/test_covariance.py#L246-L262). At the artifact level, the NPZ must declare `covariance_role='experimental'`, carry `observation_ids` matching the dataset's canonical order (SAXS: q strings; CS: `resnum:atomname:index`), and embed the SHA-256 of the exact experimental file — any mismatch in role, hash, or order is rejected at load time [covariance.py](src/xeisd/components/covariance_workflow.py#L143-L160), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L178-L185), [test_covariance.py](tests/test_covariance.py#L317-L326). Because provenance of calibration cannot be inferred from a matrix, output records carry an `experimental_covariance_status` string — a supplied matrix is described as *"supplied matrix; calibration provenance requires assessment"*, while absence keeps the historical *"unknown correlations; diagonal approximation"* [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L158-L160), [covariance.rst](docs/covariance.rst#L66-L69).

| Guard | Rule | Failure message |
|---|---|---|
| Diagonal consistency | diag(E) == declared errors² (rtol 10⁻¹⁰) | "diagonal differs from declared experimental errors" |
| Symmetry | allclose(E, Eᵀ) at 10⁻¹² relative | "must be symmetric" |
| PSD | λmin ≥ −max·10⁻⁹ | "not positive semidefinite" |
| Role tag | `covariance_role == 'experimental'` | "must declare covariance_role=experimental" |
| Source binding | `experimental_sha256` matches file | "stale or lacks an experimental source hash" |
| Observation order | `observation_ids` array equality | "observation order differs from input" |

Sources: [covariance.py](src/xeisd/components/covariance.py#L164-L194), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L129-L172), [test_covariance.py](tests/test_covariance.py#L246-L262), [test_covariance.py](tests/test_covariance.py#L300-L326)

## Likelihoods and Amplitude Treatments

Two marginal likelihood families share the frozen model. The **Gaussian** path is the full correlated model described above. The **Student-t** path is deliberately limited: it models variance-matched *marginal* residual distributions with scale² = diag(E+K)·(ν−2)/ν, requires both E and K to be strictly diagonal with ν > 2, and — by design — reports no discrepancy posterior (`delta = None`), since a robust marginal does not define one and mislabeling one would be a scientific error [covariance.py](src/xeisd/components/covariance.py#L224-L230), [covariance.py](src/xeisd/components/covariance.py#L261-L269), [covariance.py](src/xeisd/components/covariance.py#L301-L304). The scale-matching identity is verified against `scipy.stats.t.logpdf` exactly [test_covariance.py](tests/test_covariance.py#L47-L51). When correlated E is supplied, incompatible independent Student-t models are not silently dropped: `score` rejects them, and `diagnose` records each skipped comparison with a reason in `skipped_models.csv` [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L169-L176), [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L255-L260).

Amplitude treatment is a per-score-batch choice: `fixed` uses the profile as-is; `ls-aligned` fits one scale per candidate using only experimental errors (`α = bᵀ(y/σ_exp²)/bᵀ(b/σ_exp²)`); `gls` fits the analytic optimum under the *total* precision `α = bᵀ(E+K)⁻¹y / bᵀ(E+K)⁻¹b`, available only for Gaussian likelihoods [covariance.py](src/xeisd/components/covariance.py#L236-L259). GLS correctness is verified against a bounded numerical maximization of the score, and a deeper invariance holds throughout: scaling y, σ_exp, and both K and E by the same factor c² leaves the quadratic form — and hence ranking — invariant, a property checked in both the model and the sweep [test_covariance.py](tests/test_covariance.py#L54-L61), [test_covariance.py](tests/test_covariance.py#L265-L283). CS is never amplitude-scaled, and the CLI refuses mismatched amplitude modes between the covariance-calibration config and the run (with a single `ls-aligned ↔ gls` compatibility exception) [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L318-L319), [cli_cov.py](src/xeisd/clis/cli_cov.py#L57-L62).

| Likelihood | Correlated E | Correlated K | Discrepancy posterior | Amplitude options |
|---|---|---|---|---|
| Gaussian | yes (full E) | yes | δ, δ_σ, corrected residual | fixed, ls-aligned, gls |
| Student-t | diagonal only | diagonal only | none (by design) | fixed, ls-aligned |

Sources: [covariance.py](src/xeisd/components/covariance.py#L224-L278), [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L169-L176), [test_covariance.py](tests/test_covariance.py#L47-L83), [test_covariance.py](tests/test_covariance.py#L265-L283)

## Numerical Strategy: No Hidden Jitter, Verified Sweeps

Diagnostics must compare hundreds of (sigma, kind, rho) settings against full-precision references, and the cost center is the per-setting Cholesky of `E+K`. `GaussianMagnitudeSweep` exploits the structure: with fixed E and a fixed *shape*, changing σ rescales K = σ²·S, so the eigenvalues of the experimental-whitened shape `E⁻¹/²·S·E⁻ᵀ/²` are σ-independent and each score reduces to a cheap weighted sum `Σ wᵢ²/(1+σ²λᵢ) + logdet(E) + Σlog(1+σ²λᵢ) + n·ln 2π` — the docstring stresses this is *the same Gaussian likelihood*, not a spectral approximation in q [covariance.py](src/xeisd/components/covariance.py#L313-L356). With correlated E, whitening goes through a Cholesky of E with two chained triangular solves, preserving the exact diagonal path's numerical behavior as a special case [covariance.py](src/xeisd/components/covariance.py#L337-L347). Trust is earned, not assumed: every magnitude re-verifies four selected candidates (first, middle, last, and the analytic argmax) against a fresh Cholesky scoring at rtol 10⁻¹⁰, falling back to full Cholesky scoring for the whole setting if the eigensystem drifts — and the fallback count is written to `sweep_numerical_checks.json` [covariance.py](src/xeisd/components/covariance.py#L357-L370), [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L336-L339).

> [!TIP]
> The sweep's `uncertainty_grid()` is anchored, not uniform: it combines a geomspace decade around the median experimental error (0.1×–10×, 31 points), explicit ratio anchors (0.25/0.5/1/2/4×), any configured `historical_sigmas`, and the empirical scale from the K artifact's RMS — all de-duplicated and kept strictly positive [covariance.py](src/xeisd/components/covariance.py#L25-L37), [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L230-L240). The grid is also **scale-aware by construction**: passing errors in different units rescales the grid linearly (asserted as exact 100000× in tests), so σ values are always interpretable in the dataset's own intensity or ppm units [test_covariance.py](tests/test_covariance.py#L78-L87).

The default SAXS diagnostic matrix spans Gaussian variants `(constant`, `diagonal`, `correlation`/`correlated` × ρ ∈ {0.25, 0.5, 0.75, 1.0}) over the full grid, Student-t at ν ∈ {3, 5, 10, 30}, four labeled legacy comparators (`legacy_current`, `historical_clipped`, `legacy_unit_gamma`, `legacy_unit_gamma_no_epsilon`), a pointwise-off experimental-only control, and GLS amplitude refits at probe sigmas — each retained with its own model description row [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L241-L284). Artifacts embedded in the K NPZ extend coverage without code changes: any `alternative_covariance__*` array is swept under `diagonal`/`correlated` kernels, and `deviations` + `heldout_indices` keys drive held-out predictive checks comparing full-K versus matched-diagonal log densities, whitened quadratics, and marginal 95% coverage under simulated experimental noise [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L286-L324).

Sources: [covariance.py](src/xeisd/components/covariance.py#L25-L37), [covariance.py](src/xeisd/components/covariance.py#L313-L371), [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L230-L345), [test_covariance.py](tests/test_covariance.py#L78-L101)

## Outputs and the Provenance Contract

`score_candidates()` writes `scores.csv` with full-precision per-module and total scores plus fitted scales and RMSE, and `discrepancies.npz` storing per candidate: active profile, residual, and — critically — **E, K, and their sum as three separate arrays**, plus the Gaussian δ and δ_σ fields [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L305-L345). `provenance.json` freezes the policy strings (`covariance_frozen: true`, `discrepancy_policy: 'marginalized once'`, `student_t_posterior: 'not defined by this marginal model'`) alongside complete input hashes [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L343-L345). Every output path re-runs `verify_sources()` first, re-hashing the experimental CSV, the profile archive, and both covariance artifacts — a mid-run file change raises a "stale" error so dependent results can never look current [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L187-L197), [test_covariance.py](tests/test_covariance.py#L131-L151). At the CLI boundary, output directories must be new or empty, amplitude mode must match the calibration config, and any exception writes a `FAILED.json` marker flagged `usable_for_production: false` before re-raising [cli_cov.py](src/xeisd/clis/cli_cov.py#L52-L62), [cli_cov.py](src/xeisd/clis/cli_cov.py#L104-L107). The custom CSV reader is part of the same contract: every numeric token is parsed by three independent paths (`float`, `Decimal`, `np.fromstring`) that must agree, with exact first/last source rows recorded for provenance [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L24-L52), [test_covariance.py](tests/test_covariance.py#L131-L151).

Sources: [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L24-L52), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L187-L197), [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L305-L345), [cli_cov.py](src/xeisd/clis/cli_cov.py#L49-L111)

## Optimizer Integration Without a New Search Algorithm

`cov optimize` does not introduce a new search: it loads the **existing XEISD exchange optimizer**, attaches each frozen `CovarianceLikelihood` to the optimizer's back-calculation stack as `covariance_model`, runs per-epoch seeds, and emits equal-weight (1/size) ensembles to `ensembles.json` [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L367-L400). The integration is made trustworthy by a reproduction test: the optimizer's own `optimization.csv` component scores must match direct `score_candidates()` output, and re-scoring the emitted ensembles independently returns identical total scores [test_covariance.py](tests/test_covariance.py#L152-L171). The diagnostics run, by contrast, is architecturally incapable of searching — a monkeypatched test proves `diagnose_dataset` produces its grids without ever invoking the optimizer [test_covariance.py](tests/test_covariance.py#L205-L211).

Sources: [covariance_workflow.py](src/xeisd/components/covariance_workflow.py#L367-L405), [cli_cov.py](src/xeisd/clis/cli_cov.py#L84-L103), [test_covariance.py](tests/test_covariance.py#L152-L211)

## Verified Identities from the Test Suite

Every theoretical claim on this page is backed by an executable identity test, making the suite the authoritative specification of the likelihood algebra:

| Property | Identity | Test |
|---|---|---|
| Marginal likelihood | score ≡ logpdf(y; b, E+K) | [test_covariance.py](tests/test_covariance.py#L14-L26), [test_covariance.py](tests/test_covariance.py#L225-L231) |
| Diagonal limit | K = σ²I ⇒ exact legacy `calc_opt_params` + ε-free normal log-likelihood | [test_covariance.py](tests/test_covariance.py#L29-L36), [scorers.py](src/xeisd/components/scorers.py#L29-L35) |
| Posterior precision | δ_σ² = diag((E⁻¹+K⁻¹)⁻¹); residual split δ + E(E+K)⁻¹r = r | [test_covariance.py](tests/test_covariance.py#L232-L243) |
| Stationarity | ∇(score w.r.t. δ) = 0 at posterior mean | [test_covariance.py](tests/test_covariance.py#L18-L22), [test_covariance.py](tests/test_covariance.py#L232-L234) |
| Student-t matching | scale² = var·(ν−2)/ν; diagonal-only enforcement | [test_covariance.py](tests/test_covariance.py#L47-L51) |
| GLS optimality | analytic scale ≡ bounded-scalar optimum of the score | [test_covariance.py](tests/test_covariance.py#L54-L61), [test_covariance.py](tests/test_covariance.py#L277-L280) |
| Unit invariance | c²-scaled (y, σ_exp, K, E) preserves the quadratic form | [test_covariance.py](tests/test_covariance.py#L59-L61), [test_covariance.py](tests/test_covariance.py#L281-L283) |
| Merge-before-fit | ensemble covariance ≡ fit-after-merge pipeline exactly | [test_covariance.py](tests/test_covariance.py#L104-L115) |
| Sweep fidelity | eigenmode scores ≡ Cholesky scores at rtol 10⁻¹⁰ | [test_covariance.py](tests/test_covariance.py#L90-L101) |
| Legacy reproduction | `saxs_profile_score` ≡ `legacy_scores(gamma_mode='unit')`; cov model ≡ legacy scorer under constant K | [test_covariance.py](tests/test_covariance.py#L188-L198) |

Sources: [test_covariance.py](tests/test_covariance.py#L1-L367), [scorers.py](src/xeisd/components/scorers.py#L29-L59)

## Interpretation Boundaries

The subsystem is engineered to prevent a specific class of over-interpretation. Correlated residuals from an inadequate candidate do **not** establish correlated experimental noise; equal weights on deterministic settings are an exploratory prior; absolute scores across likelihood definitions are not a leaderboard; and conditional rankings in a frozen candidate library are not new global optima [covariance.rst](docs/covariance.rst#L100-L176), [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L357-L369). The diagnostic figures repeat this discipline structurally: whitened coordinates combine observations and are not individual q points, the Ljung–Box statistic is reported **without** a post-selection p-value ("candidate selection and model fitting are not independent of the residual"), and every plot footer carries the caveat [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L24-L34), [covariance_diagnostics.py](src/xeisd/components/covariance_diagnostics.py#L37-L78). Calibration of E is pushed back to the experimentalist — repeated, independently reduced curves of the same kind, centered per q, with explicit warnings about SEC concentration drift and shared buffer estimates [covariance.rst](docs/covariance.rst#L86-L99). These boundaries connect directly to the epistemology documented in [Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation).

For the operational workflow — building covariance artifacts, running the three `cov` actions, and interpreting grid outputs — start at [Overview](1-overview) and the configuration details in [JSON Study Configuration](14-json-study-config). To see how these normalized likelihoods differ from the legacy Shannon-corrected SAXS score, continue to [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction); for how amplitude alignment interacts with ensemble-level predictions, see [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting); and for the plot-level reading of whitened residuals, see [Residual Diagnostics and Plots](20-residual-diagnostics-and-plots).
