

X-EISDv2.2 extends classic ensemble reweighting with two **simplex-space weight search modes** — `simplex` and `sampled_simplex` — that explore weight vectors directly on the probability simplex, i.e., the set of strictly positive vectors that already sum to one. This page explains how candidates are generated, how they are scored inside the exchange optimizer, and how the search is bounded, seeded, and reported. It covers the machinery in `src/xeisd/components/optimizer.py`, the constants in `src/xeisd/components/__init__.py`, and the CLI surface in `src/xeisd/clis/optimize_args.py`.

> [!TIP]
> Despite the name, this is **not** a Nelder–Mead simplex optimizer. No derivative-free continuous optimization is performed: the "simplex" is the geometric object (weights constrained to wᵢ > 0, Σwᵢ = 1), and the search is an exact enumeration or a seeded uniform sample over grid points of that simplex.

## Position in the Reweighting Stack

Simplex search is one of four candidate-generation strategies selected by flags on the `xeisd optimize` subcommand. The dispatch hub is `generate_reweight_candidates`, which routes the requested mode to a generator, and `count_reweight_candidates`, which mirrors it for cost accounting. Downstream, the `XEISD.optimize` epoch loop consumes these candidates during inter-swap reweight scans, scores each weight vector against the SAXS and/or CS likelihood, and reports the winner.

```mermaid
flowchart TD
    A["CLI flags<br/>--reweight-simplex / --reweight-simplex-sampled"] --> B["generate_reweight_candidates<br/>(optimizer.py)"]
    B -->|"simplex"| C["_generate_simplex_candidates<br/>exact grid enumeration"]
    B -->|"sampled_simplex"| D["_generate_sampled_relative_simplex_candidates<br/>seeded rank sampling"]
    C --> E["build_unique_candidate_specs<br/>uniform baseline + dedupe"]
    D --> E
    E --> F["XEISD.optimize inter-swap scans"]
    F --> G["saxs_weighted_ensemble_batch<br/>or cs_weighted_ensemble"]
    G --> H["argmax vs uniform baseline"]
    H --> I["results.csv: w_1..w_N, saxs_rw_*, neff"]
```

The mode constants live alongside the tolerance used for the sum-to-one check: `REWEIGHT_MODE_SIMPLEX = 'simplex'`, `REWEIGHT_MODE_SAMPLED_SIMPLEX = 'sampled_simplex'`, and `SIMPLEX_SUM_ATOL = 1e-12`.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L20-L24), [optimizer.py](src/xeisd/components/optimizer.py#L222-L271)

## The Discrete `simplex` Mode: Exact Grid Enumeration

In `simplex` mode, each weight component is chosen **directly** from the user-supplied grid — by default `DEFAULT_RW_SIMPLEX_WEIGHTS = [0.1, 0.2, ..., 1.0]` — and a vector is admitted only if its components already sum to 1 within `SIMPLEX_SUM_ATOL`. Three properties are guaranteed by construction: values are **not normalized after selection**, **zero-weight conformers are never generated** (the anchor-comment in `__init__.py` states simplex "retains only strictly positive vectors that already sum to 1"), and every candidate is a physically valid probability vector before scoring.

Generation is a depth-first recursion with branch-and-bound pruning. At each recursion level the algorithm subtracts the chosen grid value from the residual sum and skips the branch when the remaining residual falls outside the interval `[minimum × positions_left, maximum × positions_left]` (also widened by the 1e-12 tolerance). The final position accepts only a grid value that closes the residual exactly via `math.isclose`. This means the full set of admissible composition vectors is produced **exactly once each**, with no enumeration of invalid prefixes:

```mermaid
flowchart TD
    S["recurse(prefix, positions_left, residual=1.0)"] --> T{"positions_left == 1?"}
    T -->|yes| U["accept value v<br/>if isclose(v, residual, 1e-12)"]
    T -->|no| V["for each grid value v"]
    V --> W{"min ≤ residual−v ≤ max?"}
    W -->|no| X["prune branch"]
    W -->|yes| S
    U --> Y["yield completed vector"]
```

For example, with the default 10-value grid and a 2-member ensemble, the admissible vectors are the nine pairs `(0.1, 0.9) ... (0.9, 0.1)` — the grid point `(1.0, 0.0)` is excluded because zeros are never generated.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L43-L71), [__init__.py](src/xeisd/components/__init__.py#L78-L87), [optimize_args.py](src/xeisd/clis/optimize_args.py#L242-L253)

## The `sampled_simplex` Mode: Deterministic Sampling at Scale

Exhaustive enumeration on the grid grows combinatorially with ensemble size, so `sampled_simplex` reframes the grid as **relative multipliers of the uniform weight** 1/fc (default `DEFAULT_RW_SAMPLED_RELATIVE_WEIGHTS = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]`). Each multiplier converts to an exact integer unit, and a final weight takes the form mᵢ / (D · fc), where D is the least common multiple of the multiplier denominators and the units mᵢ must sum to D·fc. Working in exact rational arithmetic (`fractions.Fraction`, `math.gcd`) eliminates floating-point drift from the sum-to-one constraint.

The sampling pipeline has five stages:

1. **Integer grid conversion** — `_relative_simplex_integer_grid` converts decimal multipliers to sorted integer units over a common LCM denominator.
2. **Composition counting** — `_relative_simplex_counter` builds an `lru_cache`-memoized function counting how many unit vectors compose to `target = fc × D`; this count also serves as the unranking denominator.
3. **Rank ↔ vector bijection** — `_rank_relative_simplex_vector` and `_unrank_relative_simplex_vector` implement lexicographic ranking/unranking over the composition space, so any integer in `[0, total)` maps to exactly one valid weight vector.
4. **Seeded rank sampling** — `_sample_unique_integer_ranks` draws unique ranks with `random.Random(int(seed))` — for spaces of at most 100,000 compositions it samples from an explicit filtered population; for larger spaces it uses rejection sampling **without materializing the range**, keeping memory bounded.
5. **Exact weight recovery** — each sampled unit vector converts back through `Fraction(value, denominator * final_size)`.

Two budget invariants matter. The **uniform baseline is always yielded first** and its rank is excluded from sampling, so `--reweight-simplex-samples` (default `DEFAULT_SAMPLED_SIMPLEX_COUNT = 126`) is the *complete* per-scan candidate budget including uniform — only `sample_count − 1` vectors are actually drawn. Because ranks are sorted and the RNG is explicitly seeded (hooked to the global `--random-seed`), the candidate set is fully reproducible across runs and machines.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L74-L143), [optimizer.py](src/xeisd/components/optimizer.py#L146-L219), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L103), [optimize_args.py](src/xeisd/clis/optimize_args.py#L255-L291)

## Candidate Lifecycle Inside an Epoch

At the start of an `optimize` epoch, when the mode is `simplex` (and no specs were passed in), `XEISD.optimize` materializes the candidate set **once** via `build_unique_candidate_specs` and reuses those specs for every scan in the epoch. This builder prepends the uniform vector `(1.0/fc, ..., 1.0/fc)`, then deduplicates all generated candidates using an identity key of `format(value, '.15g')` strings — protecting the argmax from float-noise duplicates of the same vector. The uniform spec carries an `is_uniform` marker so later stages can overwrite its score with the already-computed uniform baseline rather than re-scoring it.

During each swap iteration the optimizer runs an **inter-swap reweighting loop** that executes every iteration *regardless of whether the conformer swap was accepted* (the in-source comment in `optimizer.py` documents this explicitly). For `--reweight-driven-swaps`, the best reweighted score is computed *before* the accept/reject test and substitutes for the raw uniform-ensemble score in the Metropolis/max acceptance decision; otherwise the reweight scan is output-only and the swap logic uses uniform scores. Progress is logged at a stride of `max(1, iters // 10)` with candidate and state counters.

```mermaid
sequenceDiagram
    participant E as Epoch loop (iters swaps)
    participant R as Reweight scan
    participant S as Scorers
    E->>R: ensemble indices changed
    R->>S: saxs_weighted_ensemble_batch(all trial specs)
    S-->>R: rmse, score, chi2, neff, scale per vector
    R->>R: argmax vs uniform baseline (cache by indices tuple)
    alt --reweight-driven-swaps
        R-->>E: best rw score drives accept/reject
    else output-only
        R-->>E: best rw state recorded for CSV only
    end
```

Best-state results are memoized per ensemble via a `cache` keyed on the tuple of conformer indices — repeated visits to the same ensemble return a defensive deep copy rather than recomputing.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L27-L39), [optimizer.py](src/xeisd/components/optimizer.py#L763-L812), [optimizer.py](src/xeisd/components/optimizer.py#L888-L907), [optimizer.py](src/xeisd/components/optimizer.py#L929-L965), [optimizer.py](src/xeisd/components/optimizer.py#L349-L356)

> [!TIP]
> The two running SAXS states are kept strictly separate (per the initialization comment at `optimizer.py` L763–766): the **uniform state remains the base result**, and the weighted state drives swaps *only* when `--reweight-driven-swaps` is active — otherwise it is output-only. This preserves X-EISDv2.1 acceptance semantics unless explicitly opted in.

## Scoring and Selection Paths

The SAXS-only path lives in `_compute_best_reweight_state`. When candidate specs exist and the mode is a simplex mode, all trial weight matrices are evaluated in **one batched call** to `saxs_weighted_ensemble_batch` (amplitude mode, D_max, and pointwise correction forwarded from the `XEISD` instance), then compared against the uniform baseline state in a single pass. Non-simplex modes fall back to the per-vector `saxs_weighted_ensemble` loop — so batching is a performance property specific to simplex modes, not a semantic one.

When chemical shifts participate (`include_cs`), `_compute_cs_reweight_state` evaluates all candidates through `cs_weighted_ensemble`, optionally adds a batched SAXS score for the joint SAXS + CS likelihood, asserts all totals are finite (raising `ValueError` otherwise), and selects `argmax(total)`. Uniform rows receive the precomputed uniform scores for both channels, guaranteeing the reported baseline and the scanned best are on identical numerical footing.

The winning state propagates to CSV output: `rw_total_score` and `rw_neff` for the CS/joint case, `saxs_rw_rmse`/`saxs_rw_score` plus `saxs_chi2` (or `saxs_rw_ls_scale`/`saxs_rw_ls_chi2` under `ls-aligned` amplitude mode), and finally the winning weight vector itself as columns `w_1..w_N`.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L409-L517), [optimizer.py](src/xeisd/components/optimizer.py#L373-L406), [optimizer.py](src/xeisd/components/optimizer.py#L1013-L1046)

## The Four Reweight Modes Compared

Simplex search is best understood against its siblings. All four modes feed the same scan/selection machinery; they differ in how the candidate set is constructed and how large it is:

| Property | `single` | `combinatorial` | `simplex` | `sampled_simplex` |
|---|---|---|---|---|
| Weight semantics | One conformer raised to anchor w; rest share (1−w)/(N−1) | One anchor per position, then normalize to sum 1 | Direct grid values; must already sum to 1 | Multipliers of uniform 1/fc; exact rational weights |
| Normalization applied | Residual split | Yes, after selection | Never | Never (exact composition) |
| Zero weights possible | Yes (w = 1.0 anchors) | Yes (after normalization) | Never | Never |
| Candidate count | N × \|V\| | \|V\|ᴺ | Exact composition count C | ≤ `--reweight-simplex-samples` (incl. uniform) |
| Determinism | Deterministic | Deterministic | Deterministic | Seeded via `--random-seed` |
| Default anchor values | 0.33, 0.67 | 0.33, 0.67, 1.0 | 0.1 … 1.0 | 0.5, 1.0 … 3.0 (relative) |
| Bounded by `--reweight-max-combos` | — | Yes | Yes | Yes |

The fail-fast guard `--reweight-max-combos` (default 5000) rejects requests exceeding this candidate count **before** optimization begins. Cost forecasting is explicit: the optimizer logs `reweight scans/epoch`, `candidate weights/scan`, and an upper bound `weighted ensemble states/epoch = candidates/scan × (iters + driven-swap/CS extra scan)` at epoch start.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L237-L271), [optimizer.py](src/xeisd/components/optimizer.py#L274-L300), [__init__.py](src/xeisd/components/__init__.py#L78-L87), [optimize_args.py](src/xeisd/clis/optimize_args.py#L293-L302), [optimizer.py](src/xeisd/components/optimizer.py#L808-L812)

## Configuration Reference

| Flag | Effect | Default |
|---|---|---|
| `--reweight` | Enables inter-swap reweighting (single-anchor mode by default); adds rw metrics and w₁..w_N to results.csv | off (v2.1 behavior) |
| `--reweight-simplex` | Exact positive discrete simplex scan from `--reweight-values` | off |
| `--reweight-simplex-sampled` | Scalable sampled simplex scan; values are multipliers of 1/fc | off |
| `--reweight-values` | Comma-separated anchor grid; mode-dependent meaning | mode default |
| `--reweight-simplex-samples` | Total sampled budget per scan **including** uniform | 126 |
| `--reweight-max-combos` | Fail-fast ceiling on combinatorial/simplex candidates per scan | 5000 |
| `--reweight-driven-swaps` | Reweighted score drives swap acceptance instead of uniform score | off |

Anchor lists pass through `parse_reweight_values`, which rejects non-finite or non-positive entries, deduplicates, and preserves order — so a duplicated grid point cannot silently inflate the candidate count.

Sources: [optimize_args.py](src/xeisd/clis/optimize_args.py#L213-L314), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L108-L132)

## Edge Cases and Guarantees

Three degenerate situations are handled explicitly. A **one-member ensemble** yields exactly one candidate `[1.0]` for every mode — the source comment notes that returning anchor-style values (e.g., `[0.33]`) would rescale the SAXS profile rather than reweight an ensemble and could fabricate spurious χ²/fc gains. **Nonfinite joint scores** abort the scan with a `ValueError` instead of propagating `nan` into the argmax. And the **uniform baseline is never re-scored**: its known score/rmse/χ²/scale values are patched into the batch results wherever the uniform row appears, keeping the comparison between scanned candidates and the baseline exact.

For advanced developers extending the search, the important invariants to preserve are: candidates must be strictly positive vectors summing to 1 (within 1e-12), the uniform vector must always be present as the first spec, the identity key must stay at 15 significant digits, and sampled ranks must remain seeded from the global random seed for reproducibility.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L230-L235), [optimizer.py](src/xeisd/components/optimizer.py#L397-L398), [optimizer.py](src/xeisd/components/optimizer.py#L382-L395)

## Where to Go Next

Simplex weight search operates *inside* the epoch loop described in [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs), and its score can either report alongside or actively drive the acceptance tests covered in [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance). For the fixed-size anchor alternatives, see [Exhaustive Single and Pair Grid Searches](12-exhaustive-single-and-pair-grid-searches); for the statistical interpretation of reweighted scores and N_eff, continue to [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting).