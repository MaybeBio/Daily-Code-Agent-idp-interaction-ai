

X-EISD explores ensemble space by repeatedly swapping one conformer in the current ensemble for a candidate from the pool. Whether a swap *sticks* is decided by a single acceptance rule, and X-EISD ships exactly two: **Max Acceptance** (`max`), a deterministic hill-climber, and **Metropolis Monte Carlo** (`mc`), a stochastic criterion that can accept slightly worse ensembles to escape local optima. This page dissects both rules at the code level, compares their behavior, and explains how `beta` shapes the Metropolis acceptance probability. The epoch/restart machinery that wraps these per-swap decisions is covered in [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs); here we focus on the decision itself.

## Two Acceptance Rules, One Decision Point

Both strategies are selected through the same CLI flag `-m/--mode` and flow into a single dispatch inside `XEISD.optimize()`. The module defines the constants `opt_max = 'max'` and `opt_mc = 'mc'`, with `max` as the library-level default. At the decision point, after a candidate ensemble has been proposed and re-scored, the optimizer compares the old and new **search scores** and either commits or reverts the swap. Any `opt_type` other than `max` or `mc` raises a `ValueError` — the dispatch is intentionally strict, even though the `eisd_optimization_types` tuple also lists `None` as a recognized module-level value.

```mermaid
flowchart TD
    A["Proposal: pop random conformer,<br/>insert candidate from pool"] --> B["Recompute per-module scores<br/>(new_scores)"]
    B --> C{"reweight_driven_swaps?"}
    C -->|yes| D["search score = best reweighted<br/>SAXS / CS objective"]
    C -->|no| E["search score = uniform-weight<br/>total log-likelihood"]
    D --> F{"opt_type"}
    E --> F
    F -->|max| G["Accept iff new strictly<br/>greater than old"]
    F -->|mc| H["Metropolis in log space:<br/>accept iff beta*delta >= 0<br/>or log u < beta*delta"]
    G --> I{"to_accept?"}
    H --> I
    I -->|yes| J["Commit new_scores,<br/>accepted += 1"]
    I -->|no| K["Restore previous ensemble,<br/>order preserved"]
    J --> L["Next swap attempt"]
    K --> L
```

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L909-L915), [__init__.py](src/xeisd/components/__init__.py#L28-L35), [__init__.py](src/xeisd/components/__init__.py#L102-L114)

## The Max Acceptance Rule (`max`)

The `max` branch is a one-line comparison: `to_accept = old_search_score < new_search_score`. This is pure greedy hill-climbing — a swap is committed **only** when the total log-likelihood strictly improves. Two consequences follow. First, the best ensemble seen within an epoch is monotonically non-decreasing in score, which makes `max` ideal when you want guaranteed progress per epoch and cheap reasoning about the trajectory. Second, **ties are rejected**: a swap that leaves the score exactly unchanged fails the strict `<` test, so the optimizer cannot drift laterally across score plateaus. Because `max` cannot recover from a local optimum, X-EISD compensates architecturally: epochs run as independent restarts from fresh random ensembles, and the best epoch's result is selected downstream — this interplay is detailed in [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs).

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L909-L911), [optimizer.py](src/xeisd/components/optimizer.py#L684-L711)

## The Metropolis Rule in Log Space (`mc`)

The `mc` branch delegates to `monte_carlo(beta, old_total_score, new_total_score)`, which implements the classic Metropolis criterion entirely in log space. Given the score delta `Δ = new − old`, it computes `log_probability_ratio = β·Δ`, draws `u ~ Uniform[0, 1)`, and accepts when `β·Δ ≥ 0` **or** `log(u) < β·Δ`. This is exactly the accept-with-probability `min(1, e^{βΔ})` rule, but exponentiation is never performed — the docstring notes this avoids overflow when score deltas grow large, which matters because X-EISD total scores are sums of per-module log-likelihoods spanning tens to hundreds of units. One subtle behavioral asymmetry with `max`: when `Δ = 0`, the short-circuit `β·Δ ≥ 0` evaluates true, so **the Metropolis rule always accepts ties**, allowing the chain to wander across plateaus where `max` would stay pinned.

```python
def monte_carlo(beta, old_total_score, new_total_score):
    """Apply the Metropolis criterion in log space to avoid overflow."""
    log_probability_ratio = beta * (new_total_score - old_total_score)
    random_draw = np.random.random_sample()
    return (
        log_probability_ratio >= 0
        or np.log(random_draw) < log_probability_ratio
        )
```

> [!TIP]
> The tie asymmetry is real and observable: under identical proposal sequences, `max` and `mc` diverge on plateau moves because `mc` accepts Δ = 0 unconditionally while `max` rejects it. If you are comparing acceptance statistics between the two modes, expect `mc` to show strictly higher acceptance counts on flat landscapes.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L303-L310)

## Behavioral Comparison

The two rules trade exploration against guarantees. The table below summarizes every dimension that differs, all verifiable in the dispatch and the `monte_carlo` implementation.

| Dimension | `max` (Max Acceptance) | `mc` (Metropolis) |
|---|---|---|
| Acceptance condition | `old < new` (strict) | `β·Δ ≥ 0` or `log u < β·Δ` |
| Deteriorating moves | Never accepted | Accepted with probability `e^{βΔ}` |
| Score ties (Δ = 0) | Rejected | Always accepted |
| Stochastic component | None | One uniform draw per swap |
| Best-so-far per epoch | Monotonically non-decreasing | Can temporarily decrease |
| Local optima | Traps the epoch's chain | Escapable via downhill moves |
| Extra parameters | None | `beta` (default 0.1) |
| Default selection | Yes (`default_type = opt_max`) | Opt-in via `-m mc` |
| Reproducibility | Seeded proposals only | Seeded proposals + seeded draws |

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L303-L310), [optimizer.py](src/xeisd/components/optimizer.py#L909-L915), [__init__.py](src/xeisd/components/__init__.py#L28-L35)

## Tuning `beta`: Temperature Without Annealing

The `beta` parameter enters only through the Metropolis path and is exposed as `-mct/--mc-beta` on the CLI (default `0.1`), mirroring the API-level default in `optimize()`. Mathematically β multiplies the log-probability ratio, so it behaves as an **inverse temperature**: small β flattens the acceptance landscape toward a random walk; large β sharpens it toward greedy `max` behavior. There is no annealing schedule in the code — β is fixed for the lifetime of a run, so you tune exploration by re-running with different values rather than cooling within a run. Since X-EISD maximizes score, downhill moves have negative Δ, and the acceptance probability is simply `e^{βΔ}`:

| Δ (new − old) | β = 0.01 | β = 0.1 | β = 1.0 | β = 10 |
|---|---|---|---|---|
| +5 (improvement) | 1.0 | 1.0 | 1.0 | 1.0 |
| −1 | 0.99 | 0.90 | 0.37 | 4.5×10⁻⁵ |
| −10 | 0.90 | 0.37 | 4.5×10⁻⁵ | ≈ 0 |
| −50 | 0.61 | 0.0067 | ≈ 0 | ≈ 0 |

Reading the table: with the default `β = 0.1`, a one-unit regression is accepted about 90% of the time — permissive exploration — while a ten-unit collapse drops to roughly 37%. If your runs accept nearly everything (verify via the `accepts` counter below), β is too low for meaningful selection; if `mc` behaves identically to `max`, β is high enough to have frozen the chain.

> [!TIP]
> Despite the help text calling it a "Temperature parameter", larger `--mc-beta` values make the sampler *colder* (greedier), because β multiplies the score delta inside the acceptance exponent. To increase exploration, *decrease* β toward 0; to converge aggressively, push β upward — at the limit it degenerates into `max` behavior.

Sources: [optimize_args.py](src/xeisd/clis/optimize_args.py#L95-L115), [optimizer.py](src/xeisd/components/optimizer.py#L669-L683), [optimizer.py](src/xeisd/components/optimizer.py#L705-L707)

## Proposal Context: What Gets Accepted or Reverted

Both rules judge the same proposal primitive. Each of the `iters` swap attempts per epoch pops a conformer at a random ensemble position, then repeatedly draws from the pool until a candidate differs from the popped structure and is not already present. Only then are the enabled experimental modules re-scored and the old/new total scores aggregated over flagged modules. On rejection the swap is rolled back by popping the appended index and re-inserting the popped structure **at its original position** — the code comment explicitly preserves ensemble order so that reweighting weights `w_1..w_N` stay attached to the same conformers. On acceptance, all module score slots are overwritten with the new values and the per-epoch `accepted` counter increments.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L816-L825), [optimizer.py](src/xeisd/components/optimizer.py#L881-L886), [optimizer.py](src/xeisd/components/optimizer.py#L917-L927)

## Acceptance Under Reweighting

X-EISDv2.2 adds a twist: with `--reweight-driven-swaps`, the scalar fed into the acceptance rule is no longer the uniform-weight total but the **best reweighted score** — the optimal weight vector found by the inter-swap reweighting scan for SAXS, CS, or their joint likelihood. Crucially, this swaps only the *objective*: the `max`/`mc` dispatch itself is untouched, so everything on this page applies verbatim to the reweighted quantity. The old and new reweighted search scores are extracted from cached reweight states (`current_rw_state['score']` versus `candidate_rw_state['score']`), and on acceptance the reweight state propagates forward alongside the ensemble indices. Configuration of the reweight modes themselves belongs to [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting).

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L888-L907), [optimizer.py](src/xeisd/components/optimizer.py#L922-L927)

## Observability and Reproducibility

The acceptance outcome is not a black box. The `accepted` counter is logged at progress strides during each epoch (`accepts=N` in the log line) and exported as the second column of the results CSV under the header `['index', 'accepts']`, keyed by epoch — giving you a direct per-epoch acceptance-rate diagnostic to tune `beta` against. Reproducibility holds for both modes because `optimize()` seeds NumPy's RNG with the per-epoch seed before any draw: the same seed reproduces the identical proposal sequence, and under `mc` also the identical sequence of Metropolis uniforms. Switching `-m max` ↔ `-m mc` under a fixed seed therefore yields a **paired** comparison where the only difference is the acceptance rule, not the sampled moves.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L722-L725), [optimizer.py](src/xeisd/components/optimizer.py#L960-L967), [optimizer.py](src/xeisd/components/optimizer.py#L1007-L1011)

## Choosing Between the Two: Practical Guidance

Select the rule to match your landscape knowledge and validation needs rather than by default alone.

| Situation | Recommended mode | Rationale |
|---|---|---|
| Small pool, smooth landscape, quick answer | `max` (default) | Strict monotone progress; no wasted downhill excursions |
| Rugged score landscape, suspected local optima | `mc` with low β | Downhill acceptance escapes traps within a single epoch |
| Paired A/B benchmarking of scoring changes | Either, same seed | Identical proposal sequences enable controlled comparison |
| Reproducible output CSVs for publication | Both are fine | Seeded per-epoch RNG reproduces either trajectory exactly |
| Plateau-heavy objectives (few score changes) | `mc` | Tie acceptance lets the chain migrate; `max` pins in place |

Command-line usage follows the documented `xeisd optimize` interface — `max` needs no flags, while Metropolis requires the mode switch and optionally a tuned β:

```
$ xeisd optimize --data-files ./data --pdb-structures ./pool \
    --nconfs 200 --nres 74 --final-confs 10 \
    --epochs 5 --num-exchange 100 -m max

$ xeisd optimize --data-files ./data --pdb-structures ./pool \
    --nconfs 200 --nres 74 --final-confs 10 \
    --epochs 5 --num-exchange 100 -m mc -mct 0.1
```

Sources: [optimize_args.py](src/xeisd/clis/optimize_args.py#L25-L45), [optimize_args.py](src/xeisd/clis/optimize_args.py#L95-L115)

## Where to Go Next

The acceptance rule is one gear inside a larger machine. To understand how epochs multiply these per-swap decisions into independent restarts and how the best epoch is chosen, continue to [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs). For the exhaustive alternatives — deterministic grid searches over single/pair ensembles and simplex weight optimization — see [Exhaustive Single and Pair Grid Searches](12-exhaustive-single-and-pair-grid-searches) and [Simplex Weight Search](13-simplex-weight-search). How `mode` and `mc-beta` are declared in a `study.json` for orchestrated runs is covered in [JSON Study Configuration](14-json-study-configuration), and the reproducibility guarantees implied by per-epoch seeding are expanded in [Provenance and Reproducibility Guarantees](16-provenance-and-reproducibility-guarantees).
