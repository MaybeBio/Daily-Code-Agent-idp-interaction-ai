

X-EISD's ensemble search is organized around two nested concepts: the **exchange move**, a single trial that swaps one conformer in the current ensemble for another from the candidate pool, and the **epoch**, an independent optimization run consisting of many exchange attempts. This page explains how `xeisd optimize` structures these two loops, how each swap is scored incrementally, how the `max` and `mc` acceptance gates decide a swap's fate, and how epochs are parallelized, seeded, and reduced to a winning result. Details of the acceptance mathematics are deliberately deferred to the dedicated acceptance page, as are reweighting internals.

## The Search Problem the Optimizer Solves

Selecting `final_confs` members out of a pool of `nconfs` candidate structures is a combinatorial problem — the optimizer never enumerates it. Instead, `XEISD.optimize` treats the ensemble as a state and exchange moves as state transitions, hill-climbing (or sampling, in `mc` mode) on the summed log-likelihood across all active experimental modules. The module descends directly from the original X-EISD implementation, as the file header credits both the THGLab and Oufan75 X-EISD repositories.

The scale of the search is user-controlled through two budgets: `--epochs` (how many independent restarts) and `-nex/--num-exchange` (how many exchange attempts per epoch). The workflow documentation recommends "at least the size of your ensemble" epochs, and its example study configures 10,000 candidates, 10,000 epochs, and 10,000 exchange attempts per epoch — figures meant to be reduced for a first exploratory pass.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L1-L5), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L494-L496), [workflow.rst](docs/workflow.rst#L10-L15)

## Architecture: One Scorer, Many Independent Epochs

The execution model is a classic scatter/gather pattern. The CLI parses and aligns experimental and back-calculated data once, constructs a single `XEISD` scoring object bound to the whole candidate pool, then dispatches per-epoch seed packets through `pool_function(..., method='imap', ncores=ncores)`. Each worker runs one complete epoch (`XEISD.optimize`) and returns a result row plus the winning ensemble indices; the driver accumulates rows in arrival order and writes `results.csv` and `indices.csv`. A helper, `_best_result_position`, then resolves the winning epoch deterministically: it takes the maximum of the requested score column and breaks ties by the smallest `(index, index-tuple)` key, so identical scores never produce nondeterministic winners.

```mermaid
flowchart TB
    subgraph CLI["xeisd optimize driver (cli_optimize.py)"]
        A["parse exp_/bc_ data,<br/>interpolate SAXS, align CS"] --> B["XEISD object<br/>(exp_data, bc_data, nres, pool_size)"]
        B --> C["pool_function(execute, RANDOMSEEDS,<br/>method='imap', ncores)"]
    end
    subgraph EPOCH["one worker = one epoch = XEISD.optimize"]
        D["np.random.seed(epoch seed)"] --> E["random initial ensemble"]
        E --> F["swap loop × num_exchange"]
        F --> G["acceptance gate<br/>max or mc"]
        G --> F
        F --> H["result row + indices"]
    end
    C --> D
    H --> I["results.csv / indices.csv<br/>→ deterministic best epoch"]
```

Because epochs share read-only data and never mutate the `XEISD` object's pool, they are embarrassingly parallel: scaling `--ncores` multiplies epoch throughput without changing any epoch's outcome.

Sources: [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L966-L999), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L138-L155), [optimizer.py](src/xeisd/components/optimizer.py#L329-L346)

## Anatomy of a Single Epoch

One call to `XEISD.optimize(eps_rnd, final_size, ...)` is exactly one epoch. The method unpacks `eps_rnd` into an epoch number and a random seed and immediately seeds NumPy's RNG with that seed — this is what makes each epoch reproducible in isolation, independent of execution order or worker count. The epoch then draws a starting ensemble of `final_size` members uniformly at random from the pool without replacement, guarded by an assertion that the ensemble size is strictly smaller than the pool, and records baseline scores for every active experimental module (SAXS, CS, FRET, J-coupling, NOE, PRE, RDC, RH).

The swap loop then runs `iters` times (the `--num-exchange` budget). After the loop, any module that was *not* part of the search objective is still scored on the final ensemble so that every active observable appears in the output. The returned row begins with `[epoch, accepted]` — the epoch identifier and the count of accepted swaps — followed by per-module RMSE/score pairs, optional `ls-aligned` SAXS columns, and, when reweighting is active, the `w_1..w_N` weight columns. This `accepts` column doubles as a convergence diagnostic: epochs that accept many swaps explored aggressively; epochs with near-zero accepts either started near a local optimum or are sampling a flat landscape.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L669-L741), [optimizer.py](src/xeisd/components/optimizer.py#L967-L1050)

## Inside the Exchange Move

Each iteration of the swap loop performs one candidate exchange in three mechanical steps, followed by scoring and a decision:

```mermaid
flowchart TD
    A["pop random slot: pop_index = randint(0, final_size)"] --> B["remove that member from the ensemble"]
    B --> C["draw replacement new_index:<br/>≠ popped, not already a member"]
    C --> D["incremental rescoring of each active module<br/>old ensemble-average profile + (popped, new) pair"]
    D --> E["new_total = sum of active module scores"]
    E --> F{"acceptance gate"}
    F -->|"max: new > old"| G["accept"]
    F -->|"mc"| H{"Metropolis(beta,<br/>old, new) in log space"}
    H -->|true| G
    H -->|false| I["reject"]
    G --> J["commit new scores,<br/>accepted += 1"]
    I --> K["restore prior ensemble,<br/>same slot order"]
    J --> L["next swap attempt"]
    K --> L
```

The performance-critical trick is the incremental scoring step. Instead of rebuilding ensemble averages over all `final_size` members, each `*_optimization_ensemble` function receives the stored ensemble-average from the previous accepted state plus only the popped and newly inserted indices — visible in the SAXS branch, where `saxs_optimization_ensemble` is handed `old_scores[saxs_name][2]` (the old averaged profile), `popped_structure`, and `new_index` in place of a full index list. Per-swap cost therefore scales with the observables (SAXS q-points, shift entries, distance restraints), not with a full re-merge of the ensemble, which is what makes budgets like 10,000 × 10,000 swaps tractable.

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L816-L886)

> [!TIP]
> On rejection, the code removes the appended candidate and re-inserts the popped structure *at its original slot* (`indices.insert(pop_index, popped_structure)`). This preserves member ordering so that reweighting columns `w_1..w_N` always stay attached to the same conformers — a subtle invariant that matters if you join `indices.csv` against weight columns.

## Acceptance Gates: max versus mc

The gate at the end of every swap attempt dispatches on `opt_type`, which comes from the `-m/--mode` CLI choice. The two modes differ only in the accept predicate applied to the total score delta:

| Aspect | `max` (default) | `mc` |
|---|---|---|
| Accept rule | strict improvement: `old < new` | Metropolis: always if Δ ≥ 0, else probability `exp(β·Δ)` |
| Implementation | direct comparison of totals | `monte_carlo(beta, old, new)` — computed in log space to avoid overflow |
| Search character | greedy hill-climbing per epoch | stochastic; can accept score-degrading swaps to escape local optima |
| Extra parameter | none | `-mct/--mc-beta` (default 0.1) |
| Invalid mode | — | any other string raises `ValueError` |

The log-space formulation matters at ensemble scale: score deltas between ensembles can be large, and exponentiating them naively would overflow, so the criterion compares `log(u) < β·(new − old)` with a single uniform draw. The full statistical behavior of these two gates — including how `mc-beta` temperature shapes exploration — is covered on the next page, [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance).

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L303-L310), [optimizer.py](src/xeisd/components/optimizer.py#L909-L927), [components/__init__.py](src/xeisd/components/__init__.py#L28-L35)

## Epochs as Parallel Restarts: Determinism and Winner Selection

Conceptually, an epoch is a **random restart**: each one begins from a freshly drawn ensemble, so the collection of epochs samples many basins rather than refining a single trajectory. The CLI requires `--epochs` explicitly, documents it as "the number of times to run main optimization," and holds one seed packet per epoch in the `RANDOMSEEDS` list; `pool_function` streams these packets to workers via `imap`, preserving results in submission order regardless of completion order.

Reproducibility is layered: the global `--random-seed` anchors the run, each epoch receives its own derived seed, and `optimize` re-seeds NumPy at epoch start. The winner is then chosen by score column over all epoch rows with the deterministic tie-breaking described above — in the workflow this is the `rank_by: search` policy, which ranks by the weighted total when reweight-driven swaps were used and by the uniform (unweighted) objective for ordinary searches.

Sources: [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L966-L984), [optimizer.py](src/xeisd/components/optimizer.py#L722-L725), [workflow.rst](docs/workflow.rst#L64-L72)

## Configuration Surface

All search-budget knobs live on the `xeisd optimize` CLI; the workflow's `search_args` block forwards to these same flags per branch and per ensemble size.

| Flag | Default | Role in the search |
|---|---|---|
| `--epochs` | required | Number of independent restarts; recommended ≥ ensemble size |
| `-nex`, `--num-exchange` | 100 | Exchange attempts per epoch (`iters`) |
| `-m`, `--mode` | `max` | `max` (score maximization) or `mc` (Metropolis) |
| `-mct`, `--mc-beta` | 0.1 | Temperature for the `mc` gate |
| `-fc`, `--final-confs` | required | Target ensemble size; must be < pool size `nconfs` |
| `--monads-only` | off | Score every pool candidate individually, no exchanges — the bridge to exhaustive ranking |
| `--ncores` | 1 | Worker processes for epoch parallelism |
| `--random-seed` | 0 | Base seed for per-epoch seeding and reproducibility |

Sources: [optimize_args.py](src/xeisd/clis/optimize_args.py#L95-L126), [optimize_args.py](src/xeisd/clis/optimize_args.py#L83-L89), [components/__init__.py](src/xeisd/components/__init__.py#L103-L115)

## Budgeting a Run and Workflow Integration

The total stochastic workload is `epochs × num_exchange` swap attempts, each costing one incremental pass over the active observables — SAXS amplitude modes (`fixed` vs `ls-aligned`) and pointwise correction settings flow through to every swap's scoring unchanged. In the workflow, `xeisd optimize` is invoked once per searched ensemble size, always against the pre-scored best single conformer as reference; the winning epoch's total minus that matched single-conformer total defines the ensemble complementarity reported in `ensemble_sizes.csv`. For cheaper exhaustive alternatives to the stochastic search — scoring all singletons or pairs directly rather than sampling — see [Exhaustive Single and Pair Grid Searches](12-exhaustive-single-and-pair-grid-searches), and for the inter-swap reweighting scans that can optionally drive the swap objective, see [Simplex Weight Search](13-simplex-weight-search) and [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting).

Sources: [optimizer.py](src/xeisd/components/optimizer.py#L829-L842), [workflow.rst](docs/workflow.rst#L64-L76), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L912-L930)

> [!TIP]
> When tuning budget: the workflow authors recommend reducing *both* per-epoch swaps and epoch count together with the ensemble-size list for a first check. Since epochs are independent and deterministic given seeds, a small pilot run's per-epoch behavior transfers directly when you scale up — only winner selection among more restarts changes.

## Where to Go Next

Continue the Ensemble Search Algorithms track with the acceptance-function deep dive in [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance), explore the deterministic alternative in [Exhaustive Single and Pair Grid Searches](12-exhaustive-single-and-pair-grid-searches), or see how these budgets are wired into a multi-branch study in [JSON Study Configuration](14-json-study-configuration).