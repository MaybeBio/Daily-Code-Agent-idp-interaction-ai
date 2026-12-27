

X-EISD ships a verification stack that treats *scientific correctness* as a first-class testable property: every scoring formula is cross-checked against an independent closed-form solution, every output artifact is guarded against staleness and overwrite, and the entire public workflow is exercised end-to-end on synthetic data inside a single pytest run. This page maps the 12 modules under `tests/`, the integration suite under `integrations/`, and the developer tooling under `devtools/`, explaining what each layer proves and how to run it. For the scientific content these tests validate, see [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring) and [Covariance Error Models and Likelihoods](8-covariance-error-models-and-likelihoods).

## Validation Architecture: Four Layers of Evidence

The suite is organized as an evidence pyramid. At the base, **scientific identity tests** prove that the implemented likelihoods reproduce textbook mathematics computed through independent SciPy primitives. Above that, **behavioral parity tests** pin implementation-internal identities (vectorized vs. scalar paths, legacy vs. optional modes, plotted vs. silent runs). The third layer enforces **provenance guardrails** — immutability, staleness detection, and preflight overwrite protection. A single **end-to-end workflow test** sits at the apex, driving the real `python -m xeisd workflow` entry point as a subprocess and auditing every output artifact it produces.

```mermaid
flowchart TB
    subgraph APEX["Layer 4 — End-to-End"]
        WF["test_workflow.py<br/>subprocess run of 'workflow' command<br/>audits COMPLETE marker + artifacts"]
    end
    subgraph GUARD["Layer 3 — Provenance Guardrails"]
        RES["test_saxs_residuals.py<br/>stale detection · preflight · RNG sequence"]
        COVW["test_covariance.py (workflow half)<br/>sha256 sources · stale markers"]
    end
    subgraph PARITY["Layer 2 — Behavioral Parity"]
        GRID["test_score_saxs_cs_grid.py<br/>test_dual_saxs_score.py<br/>vectorized vs scalar · dual backends"]
        RW["test_reweight.py<br/>candidate invariants · seed reproducibility"]
        SUB["test_subset.py<br/>subset ranking"]
    end
    subgraph SCI["Layer 1 — Scientific Identity"]
        COV["test_covariance.py (likelihood half)<br/>SciPy closed-form cross-validation"]
        LS["test_saxs_ls_aligned.py<br/>scale invariance · native equations"]
    end
    SCI --> PARITY --> GUARD --> APEX
```

The companion modules `test_cli.py`, `test_saxs_options.py`, and `test_cs_options.py` form a horizontal **contract layer** spanning all layers: they verify argument parsing, lazy imports, and the exact subprocess commands sent to external calculators.

| Module | Layer | What it pins down |
|---|---|---|
| `test_covariance.py` | Science + Guardrails | Covariance likelihoods vs. closed forms; dataset immutability |
| `test_saxs_ls_aligned.py` | Science | LS-aligned amplitude math vs. native equations |
| `test_reweight.py` | Parity | All four reweighting modes' candidate invariants |
| `test_score_saxs_cs_grid.py` | Parity | Joint SAXS+CS grid scoring and synergy tables |
| `test_dual_saxs_score.py` | Parity | CRYSOL/Pepsi dual-backend metric separation |
| `test_saxs_residuals.py` | Guardrails | Residual reports, staleness, preflight, plot rendering |
| `test_subset.py` | Parity | Grid extraction and joint ranking |
| `test_cli.py` / `test_saxs_options.py` / `test_cs_options.py` | Contracts | Parsing, lazy imports, backend commands |
| `test_workflow.py` | End-to-End | Full orchestration run and artifact audit |

Sources: [test_covariance.py](tests/test_covariance.py#L1-L18), [test_saxs_residuals.py](tests/test_saxs_residuals.py#L1-L15), [test_workflow.py](tests/test_workflow.py#L1-L9), [test_reweight.py](tests/test_reweight.py#L1-L26)

## Layer 1: Scientific Identity Tests

The signature pattern of this suite is **cross-validation against independent references**. The covariance likelihood engine is never tested against itself: `CovarianceLikelihood.evaluate` results are compared directly to `scipy.stats.multivariate_normal.logpdf`, the returned posterior variance to the analytic `(D⁻¹ + K⁻¹)⁻¹` formula, and the gradient to machine zero (`atol=1e-12`) — proving the optimized discrepancy `delta` truly solves the stationarity condition.
Sources: [test_covariance.py](tests/test_covariance.py#L20-L34)

Further identity proofs anchor the model hierarchy. A diagonal kernel must reduce to the legacy optimum computed by `calc_opt_params` with the familiar `-0.5·Σ[(y-b)²/σ² + log(2πσ²)]` score; Student-t mode must reproduce `scipy.stats.t.logpdf` while refusing to *invent* a posterior discrepancy (`delta is None`); the GLS amplitude must equal a brute-force `scipy.optimize.minimize_scalar` optimum and satisfy a quadratic-form scale identity; and degenerate kernels must raise `ValueError: ...semidefinite`.
Sources: [test_covariance.py](tests/test_covariance.py#L37-L45), [test_covariance.py](tests/test_covariance.py#L48-L74)

> [!TIP]
> The most elaborate identity test is `test_magnitude_sweep_matches_cholesky`: for three σ magnitudes spanning six orders of magnitude (7×10⁻⁵ to 0.2), the optimized `GaussianMagnitudeSweep.score` must match the naive Cholesky-factorized `score_batch` to `rtol=1e-10`. This certifies the fast-sweep optimization without trusting it blindly.

On the SAXS side, `test_saxs_ls_aligned.py` verifies the fixed-amplitude score against a hand-derived `calc_score` invocation, proves the **LS-aligned mode is invariant to common input rescaling** (multiply the profile by 0.749 and the scale, score, and amplitude must transform exactly as predicted to `abs=1e-12`), and demonstrates the asymptotic property that `sigma_bc → 1e-8` with correction *on* converges to the correction-*off* score ordering.
Sources: [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L76-L103), [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L116-L141), [test_saxs_ls_aligned.py](tests/test_saxs_ls_aligned.py#L171-L200)

## Layer 2: Behavioral Parity and Invariant Tests

Parity tests encode the rule that **alternate code paths must not change answers**. The vectorized chemical-shift batch scorer must match the scalar `cs_optimization_ensemble` for every conformer index; the covariance optimizer must return the exact same `total_score` list when its saved `ensembles.json` candidates are re-scored directly; and enabling residual plots must leave `score_True.json`, `results.csv`, and `indices.csv` byte-identical to their plot-free baselines.
Sources: [test_score_saxs_cs_grid.py](tests/test_score_saxs_cs_grid.py#L96-L112), [test_covariance.py](tests/test_covariance.py#L168-L181), [test_saxs_residuals.py](tests/test_saxs_residuals.py#L202-L236)

The reweighting module is validated through **combinatorial invariants**: candidate counts must match closed-form expectations (18 for single-heavy, 729 for combinatorial at 6 conformers; decile simplex grids of 1, 9, 36, 84, 126), every candidate must sum to 1.0 with strictly positive lower bounds, a one-conformer ensemble can never be reweighted away from unit weight in any mode, and the sampled relative simplex must be *bit-for-bit reproducible* under a fixed seed while a changed seed alters only membership — never the invariants.
Sources: [test_reweight.py](tests/test_reweight.py#L47-L105), [test_reweight.py](tests/test_reweight.py#L108-L126), [test_reweight.py](tests/test_reweight.py#L164-L196)

Dual-backend scoring tests use monkeypatched metric functions with deterministic offsets (10.0 for CRYSOL, 20.0 for Pepsi) to prove the two backends produce **independent, prefixed metric columns** (`crysol_saxs_score` vs. `pepsi_saxs_score`), that pair grids average each backend separately while keeping pool PDB names, and that the SAXS-only pair schema remains untouched when CS columns are absent.
Sources: [test_dual_saxs_score.py](tests/test_dual_saxs_score.py#L34-L64), [test_dual_saxs_score.py](tests/test_dual_saxs_score.py#L67-L121), [test_score_saxs_cs_grid.py](tests/test_score_saxs_cs_grid.py#L193-L200)

## Layer 3: Provenance and Immutability Guardrails

This layer is what makes X-EISD results *auditable*. The test suite enforces five distinct guardrails, each with a failure mode you can reproduce:

| Guardrail | Mechanism | Test evidence |
|---|---|---|
| Source immutability | `sha256_file` of experimental files before/after scoring | Hashes must be unchanged after full candidate scoring |
| Exact-token fidelity | Experimental decimals round-trip to nearest float64 | `0.010000000000000001` survives parse; provenance stores exact source rows |
| Staleness detection | Appended/reordered source ⇒ `ValueError: stale` + `STALE.json` with `usable_for_production: false` | Both covariance datasets and legacy reports covered |
| Preflight overwrite lock | Existing `index.json`/scores ⇒ `FileExistsError`, existing bytes preserved | CLI score, covariance score, and optimize paths all guarded |
| Score-state consistency | Report rejects mismatched saved scores; RNG stream preserved | `score_with_indices` leaves `np.random` sequence intact |

Sources: [test_covariance.py](tests/test_covariance.py#L151-L165), [test_saxs_options.py](tests/test_saxs_options.py#L116-L130), [test_saxs_residuals.py](tests/test_saxs_residuals.py#L106-L136), [test_saxs_residuals.py](tests/test_saxs_residuals.py#L139-L151), [test_saxs_residuals.py](tests/test_saxs_residuals.py#L272-L292)

The residual-reporting tests additionally verify that reported residuals *preserve the scored state*: the reported `active_profile`, z-scores, and whitened quadratic form must equal what the scorer actually used — including exact posteriors (`delta = K·(Σ_total⁻¹·r)`), experimental covariance composition (`Σ_total = Σ_exp + Σ_kernel`), and refusal to fabricate whitening for Student-t models.
Sources: [test_saxs_residuals.py](tests/test_saxs_residuals.py#L41-L103)

> [!TIP]
> The preflight tests deliberately write sentinel bytes like `b'existing scientific result'` before triggering `FileExistsError`, then re-read to confirm the sentinel survived. This proves the guard fails *clean* — a partially overwritten scientific artifact would be worse than none.

## Layer 4: End-to-End Workflow Verification

`test_workflow.py` is the apex test: it builds a fully synthetic study inside `tmp_path` — three one-residue PDB models written as raw ATOM records, a 4-point experimental SAXS curve, matching back-calculated JSON profiles for both SAXS and chemical shifts — and runs `python -m xeisd workflow study.json` as a real subprocess.
Sources: [test_workflow.py](tests/test_workflow.py#L10-L43)

```mermaid
flowchart LR
    A["Synthesize pool<br/>3 PDBs"] --> B["Write exp + bc curves<br/>SAXS and CS"]
    B --> C["Write study.json<br/>sizes [1,2], 2 epochs, seed 0"]
    C --> D["subprocess:<br/>python -m xeisd workflow"]
    D --> E["Audit results/<br/>ensemble_sizes.csv<br/>es1+es2 results.csv<br/>winning_members.csv"]
    E --> F["Verify identity:<br/>total_score == max(monad saxs+cs,<br/>epoch rw_total)"]
    F --> G["Check provenance:<br/>copied exp data · guinier.json<br/>plot PNG · COMPLETE marker"]
```

The critical assertion is the **exact monad baseline identity**: the reported `total_score` for each ensemble size must equal, via `pytest.approx`, the maximum of the brute-force monad scores (`saxs_score + cs_score`) for size 1 and the maximum reweighted `rw_total_score` for size 2. This proves the stochastic search optimizer never underperforms exhaustive evaluation — the strongest single guarantee in the suite. The test also confirms `ensemble_complementarity` equals the score delta between consecutive sizes, that winning members are drawn from the pool, and that the `COMPLETE` sentinel marks a finished run.
Sources: [test_workflow.py](tests/test_workflow.py#L43-L58)

## Backend and CLI Contract Tests

External calculators are never invoked in unit tests. CRYSOL is exercised through a stubbed `subprocess.run` that asserts the *exact command line* — including forwarded custom flags like `--lm=12 --ns=55 --smax=0.36 --shell=directional` — verifies the PDB was copied into a scratch workdir, fabricates the `.abs`/`.int` outputs, and confirms the workdir is cleaned afterward. Pepsi-SAXS is validated at the command-builder level: it must **not inherit CRYSOL's hydration-contrast default** (`--dro` absent unless explicitly requested) and must map Pepsi-native parameters (`--bulkSLD`, `-n`, `--esmodel`) to the documented executable flags.
Sources: [test_saxs_options.py](tests/test_saxs_options.py#L18-L77)

The CLI contract layer covers three properties. First, **flag parity**: `score` and `optimize` parsers must accept identical SAXS controls (`--saxs-backend`, `--saxs-qmax`, `--saxs-dmax`, all four Pepsi options) and identical chemical-shift controls (`--cs-ph`, `--cs-chain-mode`). Second, **parser semantics**: q filters intersect (`qmax=0.25` ∩ `qRg≤1.5` at Rg=10 keeps only [0.05, 0.10]), padded CSV headers are stripped, and `calc_gamma` substitutes Dmax rather than combining it with the residue proxy. Third, chemical-shift alignment policy: the legacy default keeps the first matching chain, `mean-equivalent` averages equivalent chains and *requires at least two predictions* rather than silently degrading, and cached SPyCi-PDB JSON follows the same chain policy as live UCBShift output.
Sources: [test_saxs_options.py](tests/test_saxs_options.py#L80-L192), [test_cs_options.py](tests/test_cs_options.py#L19-L112), [test_cs_options.py](tests/test_cs_options.py#L115-L156)

> [!TIP]
> `test_help_and_version_skip_scientific_imports` spawns a *fresh interpreter* per help variant and asserts that after `maincli()` exits, none of `{numpy, pandas, scipy, spycipdb, idpconfgen, matplotlib, numba, llvmlite}` appear in `sys.modules`. This is the executable proof behind the lazy-loading architecture documented in [Command-Line Interface and Lazy Loading](23-command-line-interface-and-lazy-loading) — `--help` never pays the scientific-import cost.

Sources: [test_cli.py](tests/test_cli.py#L11-L34), [test_cli.py](tests/test_cli.py#L38-L46)

## Integration Suite: LDRS CSSS Sampling

The `integrations/` directory holds a separate pytest module targeting the patched IDPConformerGenerator (see [LDRS CSSS Integration](19-ldrs-csss-integration)). It validates custom secondary-structure sampling end to end: argument routing of `--csss`, per-chain vs. flat CSSS preparation (deep-copied per chain so mutations cannot alias), explicit FASTA-ID matching for distinct chains, sequence-alignment uniqueness (folded sequence must align *exactly once*), and a parametrized table of seven invalid CSSS documents that must all raise `ValueError` — covering wrong chain IDs, out-of-range residue indices, negative probabilities, all-zero distributions, and unknown secondary-structure codes.
Sources: [integrations/test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L25-L86)

The integration suite also includes a genuine **statistical test**: with a 0.7/0.3 helix/loop distribution, 5,000 fragment draws must yield a helix fraction within 0.03 of 0.7 — verifying the sampling weights actually steer conformer generation.
Sources: [integrations/test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L126-L136), [integrations/test_cli_ldrs_csss.py](integrations/test_cli_ldrs_csss.py#L89-L123)

## Running the Suite

The suite is standard pytest: run `pytest tests/` for the core suite (all fixtures are synthetic and self-contained in `tmp_path`, so no downloads or external calculators are needed), and `pytest integrations/test_cli_ldrs_csss.py` separately — it requires an IDPConformerGenerator environment with the CSSS patch applied. Plot-rendering tests produce real PNG/PDF output and assert each file exceeds a size threshold, so they double as smoke tests for the matplotlib backend.
Sources: [test_saxs_residuals.py](tests/test_saxs_residuals.py#L302-L314), [integrations/README.rst](integrations/README.rst#L1-L1)

Two developer tools complete the validation loop and mirror what CI checks on pull requests:

| Tool | Trigger | Purpose |
|---|---|---|
| `devtools/check_changelog.py` | PR check (`tox -e check` chain) | Fails if the unreleased section of `CHANGELOG.rst` lacks a `v`-prefixed entry — every contribution must be summarized |
| `devtools/clean_dist_check.py` | After `tox -e check` | Removes `dist/*.whl` and `dist/*.tar.gz` build artifacts |

Sources: [check_changelog.py](devtools/check_changelog.py#L1-L23), [clean_dist_check.py](devtools/clean_dist_check.py#L1-L15)

## What the Suite Guarantees — and Where to Go Next

Taken together, the suite establishes three guarantees you can rely on as a developer: (1) **mathematical fidelity** — every likelihood, amplitude mode, and reweighting strategy matches an independently computed reference; (2) **operational integrity** — scores, residuals, and provenance cannot drift from the experimental inputs that produced them, and finished results cannot be silently overwritten; (3) **pipeline honesty** — the stochastic optimizer must always match the exhaustive monad baseline, and plotting must never perturb science. When you modify a scorer, add a CLI flag, or touch a backend helper, find the identity or parity test that pins the old behavior and extend it — the suite is designed so regressions surface as *broken identities*, not vague failures. To interpret the diagnostic artifacts these tests validate in practice, continue to [Residual Diagnostics and Plots](20-residual-diagnostics-and-plots) and [Ensemble Complementarity Analysis](21-ensemble-complementarity-analysis); for the reproducibility model underlying the sha256 and seed invariants, see [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees); and for the epistemic limits these tests cannot remove, read [Limits of Inference and Score Interpretation](24-limits-of-inference-and-score-interpretation).
