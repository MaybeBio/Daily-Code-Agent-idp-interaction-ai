

When you need *certainty* rather than a stochastic optimum, X-EISD v2.2 exposes two brute-force modes inside `xeisd score`: **Grid Search 1** exhaustively scores every single conformer in the pool, and **Grid Search 2** exhaustively scores every unordered conformer pair at equal 50:50 weights. Both modes reuse the exact scoring equations of the main ensemble scorer, so their rankings are directly comparable to the primary score output — and Grid Search 2 additionally quantifies whether the best diad genuinely outperforms the best monad via a likelihood-ratio statistic. This page documents the execution architecture, output contracts, memory-bounding strategy, and scaling limits of both scans.

Sources: [score_args.py](/src/xeisd/clis/score_args.py#L192-L213), [cli_score.py](/src/xeisd/clis/cli_score.py#L677-L694)

## Position in the Search Toolbox

X-EISD's ensemble-search family divides into two strategies. The **exchange/Metropolis optimizers** (pages [10](10-exchange-optimizer-and-epochs) and [11](11-metropolis-versus-max-acceptance)) and the **simplex weight search** (page [13](13-simplex-weight-search)) sample a combinatorial space heuristically. The grid searches, by contrast, enumerate exhaustively: Grid Search 1 covers the monad space in O(n) evaluations, Grid Search 2 covers the diad space in O(n²) evaluations, guaranteeing the global best at each ensemble size. The trade-off is deliberate — grid searches are restricted to small ensemble sizes (1 and 2 members) and equal member weights, exactly where exhaustive enumeration remains tractable; weight optimization beyond 50:50 belongs to page [13](13-simplex-weight-search).

```mermaid
flowchart LR
    subgraph GS1["Grid Search 1 — singles"]
        S1["_score_single_conformer<br/>parallel jobs, one per TES index"] --> S2["per_conformer_scores.csv<br/>SAXS + optional CS columns"]
    end
    subgraph GS2["Grid Search 2 — pairs"]
        P1["_iter_pair_index_chunks<br/>unordered i less than j, 100k per chunk"] --> P2["50:50 profile merge<br/>bc_i + bc_j over 2"]
        P2 --> P3["vectorized batch scoring<br/>SAXS + optional CS"]
        P3 --> P4["streaming CSV rows"]
        P3 --> P5["heap top-N trackers"]
        P5 --> P6["top_score / top_rmse /<br/>top_ls / top_total CSVs"]
    end
    S2 -->|"best-single reference"| P7["comparison CSVs<br/>delta log-score to exp delta"]
    P6 --> P7
```

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L102-L104), [cli_score.py](/src/xeisd/clis/cli_score.py#L651-L674), [score_args.py](/src/xeisd/clis/score_args.py#L226-L228)

## Invoking the Grid Searches

Both modes are flags on the `xeisd score` subcommand, whose lazy-loaded entry point parses help before importing the heavy implementation (page [23](23-command-line-interface-and-lazy-loading)). The modern spellings are `--grid-search-1` and `--grid-search-2`; the older `--per-conformer*` spellings remain accepted as hidden aliases so existing job scripts keep working without change. Because the scorer consumes `exp_`-prefixed experimental files and `bc_`-prefixed back-calculated profiles (or re-calculates them from PDBs via SPyCi-PDB), a typical invocation for a 500-conformer pool with SAXS and chemical shifts looks like:

```
xeisd score \
    --data-files exp_data/ \
    --pdb-structures pool/ \
    --nconfs 500 --nres 418 \
    --modules saxs cs \
    --grid-search-1 \
    --grid-search-2 \
    --grid-search-2-top-n 200 \
    --output scores.json
```

| Flag | Default | Effect |
|---|---|---|
| `--grid-search-1` | off | Score every single conformer (alias: `--per-conformer`) |
| `--grid-search-1-output` | `per_conformer_scores.csv` | Singles CSV destination |
| `--grid-search-2` | off | Score every unordered pair at equal weights (alias: `--per-conformer-pairs`) |
| `--grid-search-2-output` | `per_conformer_pairs.csv.gz` | Full pair table; gzip enabled by `.gz` suffix (alias: `--per-conformer-pairs-output`) |
| `--grid-search-2-top-n` | `100` | Rows kept in each ranking summary; must be ≥ 1 |
| `--saxs-amplitude-mode` | `fixed` | Propagated into every grid evaluation (`fixed` or `ls-aligned`) |
| `--saxs-pointwise-correction` | `on` | Propagated into every grid evaluation (`on` or `off`) |

Sources: [score_args.py](/src/xeisd/clis/score_args.py#L192-L224), [score_args.py](/src/xeisd/clis/score_args.py#L105-L125), [score_args.py](/src/xeisd/clis/score_args.py#L231-L235), [cli_score.py](/src/xeisd/clis/cli_score.py#L1-L37)

## Grid Search 1: The Monad Landscape

Grid Search 1 builds one scoring job per TES pool index and dispatches them through the repository's multiprocessing pool when `--ncores > 1`, falling back to serial execution otherwise. Each job runs `_score_single_conformer`, which calls the production SAXS ensemble scorer with a single-element index list, appends a diagnostic **least-squares amplitude fit** (`saxs_ls_scale`, `saxs_ls_chi2`) computed from experimental uncertainties only, and — when the chemical-shift module is selected — adds `cs_rmse`, `cs_score`, and `total_score = saxs_score + cs_score`. The result is a tidy DataFrame sorted by `tes_index` and written to the singles CSV, with `pdb_name` columns attached when PDB structures were supplied. Two behavioral guards apply: SAXS data must be among the selected modules (the scan exits with a warning otherwise), and every candidate is later registered as a residual-report entry when `--residual-plots` is active (page [20](20-residual-diagnostics-and-plots)).

The singles table is not merely a side artifact: when both grid flags are given, this DataFrame is handed directly into the pair engine, where it becomes the baseline for the synergy comparison described below.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L121-L168), [cli_score.py](/src/xeisd/clis/cli_score.py#L1877-L1923), [cli_score.py](/src/xeisd/clis/cli_score.py#L538-L553)

## Grid Search 2: The Diad Landscape

The pair engine opens with a combinatorial reality check: `total_pairs = n·(n−1)/2`, computed from the candidate indices before any scoring begins. Enumeration itself is delegated to `_iter_pair_index_chunks`, a generator that walks all unordered index pairs `i < j` and buffers them into chunks of `PAIR_SCAN_CHUNK_SIZE = 100,000` pairs. For each chunk, the engine performs the key algorithmic move — **merging before scoring**: the two conformers' back-calculated profiles are averaged as `(bc_i + bc_j)/2` *first*, and the merged profile is then scored as one unit by `_score_saxs_profile_batch`, which the docstring guarantees uses "the same equations as SAXS scoring" as the main path (pages [6](6-gaussian-log-likelihood-scoring) and [7](7-saxs-shannon-oversampling-correction)). When chemical shifts are selected, merged CS profiles `(cs_i + cs_j)/2` are scored identically through a vectorized batch that a dedicated test proves numerically equivalent to scalar per-conformer scoring.

Results stream out in three simultaneous directions: each row is appended immediately to the full pair CSV (gzip-compressed automatically when the filename ends in `.gz`), fed into the heap top-N trackers, and compared against a running `best_score_seen` that is logged every `PAIR_SCAN_PROGRESS_INTERVAL = 1,000,000` pairs so you can monitor a long scan without waiting for completion.

> [!TIP]
> Because profiles are merged **before** scoring — and before any optional `ls-aligned` amplitude fit — pair scores are not the average of the two singles scores. SAXS scoring is nonlinear in the profile, so a diad whose members are individually mediocre can outrank the best monad. This is precisely the complementarity signal the comparison CSVs quantify, and it cannot be recovered by post-hoc averaging of the singles table.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L651-L674), [cli_score.py](/src/xeisd/clis/cli_score.py#L725-L744), [cli_score.py](/src/xeisd/clis/cli_score.py#L171-L180), [cli_score.py](/src/xeisd/clis/cli_score.py#L238-L249), [cli_score.py](/src/xeisd/clis/cli_score.py#L798-L809), [test_score_saxs_cs_grid.py](/tests/test_score_saxs_cs_grid.py#L96-L112)

## Memory-Bounded Ranking: Heap Top-N Trackers

A naive pair scan holding all rows in memory would defeat its own purpose at scale. Instead, the engine maintains fixed-capacity binary heaps that retain only the best `top_n` rows per objective while the full table streams to disk. Min-heaps invert their objective's direction so that the heap root is always the *worst* retained row; a new row replaces the root only when it beats it, making the update O(log top_n) per pair regardless of pool size.

| Heap | Objective | Direction | Summary artifact |
|---|---|---|---|
| `score_heap` | maximize `saxs_score` | descending | `{stem}_top_score.csv` |
| `rmse_heap` | minimize `saxs_rmse` | ascending | `{stem}_top_rmse.csv` |
| `ls_heap` | minimize `saxs_ls_chi2` | ascending | `{stem}_top_ls.csv` |
| `total_heap` | maximize `total_score` | descending | `{stem}_top_total.csv` (CS mode only) |

Determinism is engineered into the tie-breaking: every heap key and every final sort appends `(tes_index_1, tes_index_2)` (negated inside heap keys so lower index pairs win ties), meaning repeated runs on identical inputs produce byte-identical summaries — a property the provenance guarantees of page [16](16-provenance-and-reproducibility-guarantees) rely upon. After the scan, heaps are drained into sorted summary CSVs via `_write_pair_summary_csv`, which always appends both index columns as secondary sort keys.

> [!TIP]
> The gzip decision is purely extension-based: `_open_pair_output` checks `str(output_path).endswith('.gz')`. The default name `per_conformer_pairs.csv.gz` activates compression automatically, but if you rename the output without the `.gz` suffix the full pair table is written uncompressed — at n = 10,000 conformers that is roughly 50 million rows of plain CSV.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L387-L398), [cli_score.py](/src/xeisd/clis/cli_score.py#L488-L535), [cli_score.py](/src/xeisd/clis/cli_score.py#L811-L878), [cli_score.py](/src/xeisd/clis/cli_score.py#L428-L432)

## Output Artifact Inventory

Grid scans produce a small family of derived files, all named from the pair-output stem via `grid_output_stem`. Knowing this contract lets you chain downstream analysis scripts directly onto the summaries instead of re-parsing the full table.

| Artifact | Produced when | Content |
|---|---|---|
| `per_conformer_scores.csv` | `--grid-search-1` | One row per conformer: `tes_index`, `saxs_rmse`, `saxs_score`, `saxs_chi2`, `saxs_ls_scale`, `saxs_ls_chi2`, optional `cs_rmse`/`cs_score`/`total_score`, optional `pdb_name` |
| `per_conformer_pairs.csv.gz` | `--grid-search-2` | Full streaming pair table with `tes_index_1`/`tes_index_2` plus the same SAXS metric set (CS columns appended in combined mode) |
| `{stem}_top_score.csv` | `--grid-search-2` | Top-N pairs by highest SAXS score |
| `{stem}_top_rmse.csv` | `--grid-search-2` | Top-N pairs by lowest SAXS RMSE |
| `{stem}_top_ls.csv` | `--grid-search-2` | Top-N pairs by lowest least-squares χ² |
| `{stem}_top_total.csv` | `--grid-search-2` + CS | Top-N pairs by highest combined SAXS+CS score |
| `{stem}_comparison_to_per_conformer.csv` | `--grid-search-2` + singles | Best-pair vs best-single SAXS synergy row |
| `{stem}_combined_comparison_to_per_conformer.csv` | `--grid-search-2` + CS + singles | Best-pair vs best-single combined-score synergy row |

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L706-L720), [cli_score.py](/src/xeisd/clis/cli_score.py#L435-L453), [cli_score.py](/src/xeisd/clis/cli_score.py#L150-L168), [cli_score.py](/src/xeisd/clis/cli_score.py#L83-L85)

## Pair-versus-Single Synergy Statistics

The comparison CSVs answer the scientifically decisive question: *does the best diad actually beat the best monad?* The engine sorts the singles table by its score column, extracts the reference row via `_best_single_reference`, and computes `log_score_delta = best_pair_score − best_single_score`, `likelihood_ratio = exp(delta)` (with an overflow-safe exponential), and `likelihood_percent = (ratio − 1) × 100`. Interpreted through the Gaussian log-likelihood formalism of page [6](6-gaussian-log-likelihood-scoring), the ratio states how many times more likely the diad's fit is than the monad's under the experimental data — a number that feeds naturally into the inference-limit caveats of page [24](24-limits-of-inference-and-score-interpretation) and the complementarity analysis of page [21](21-ensemble-complementarity-analysis).

The pass/fail flag differs subtly between modes: SAXS-only comparisons mark success at `delta > 0.0`, while the combined SAXS+CS comparison requires `delta > 1e-12` — a floating-point guard that prevents an arithmetically identical total from being reported as an improvement. The test suite pins the exact semantics end-to-end: for a three-conformer toy system with singles scores {5.0, 6.0, 4.0}, the scan must select pair (0, 2) with total 8.15, report delta 2.15, ratio `exp(2.15)`, and flag `pair_exceeds_best_single = True` against the best single of 6.0.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L556-L597), [cli_score.py](/src/xeisd/clis/cli_score.py#L600-L648), [test_score_saxs_cs_grid.py](/tests/test_score_saxs_cs_grid.py#L115-L190)

## Dual-Backend Grid Searches

When `--saxs-backend both` selects CRYSOL and Pepsi-SAXS simultaneously (page [17](17-saxs-backends-crysol-and-pepsi-saxs)), both grid searches upgrade to backend-explicit variants. Grid Search 1 routes through `_score_dual_single_conformers`, which scores every conformer against each backend's profile stack and prefixes every metric column (`crysol_saxs_score`, `pepsi_saxs_score`, …). Grid Search 2 routes through `_score_conformer_pairs_dual`, which maintains an independent heap triplet per backend per metric — six heaps in total — and emits `{stem}_top_{backend}_{score|rmse|ls}.csv` plus a per-backend comparison CSV, so the two back-calculators can be ranked side by side without ever mixing their profiles.

The dual path adds one visualization hook: with `--plot-saxs-ls-extremes`, `_select_dual_ls_extremes` deterministically extracts the lowest and highest amplitude-fitted χ² rows per backend and `write_ls_extreme_figures` renders the corresponding profiles and residuals, including those used by the selected X-EISD scorer. In dual mode the singles table carries backend metrics only — chemical shifts are not combined into the dual singles table, matching the backend-isolation philosophy of the design.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L287-L364), [cli_score.py](/src/xeisd/clis/cli_score.py#L961-L1117), [cli_score.py](/src/xeisd/clis/cli_score.py#L1200-L1249), [score_args.py](/src/xeisd/clis/score_args.py#L159-L168)

## Scaling and Practical Guidance

The pair scan's O(n²) cost is the binding constraint on pool size. The table below, computed from the exact `n·(n−1)/2` formula the engine itself uses, helps you budget before launching:

| Conformers (n) | Pairs scored | Chunks at 100k |
|---|---|---|
| 100 | 4,950 | 1 |
| 500 | 124,750 | 2 |
| 1,000 | 499,500 | 5 |
| 5,000 | 12,497,500 | 125 |
| 10,000 | 49,995,000 | 500 |

Three practices keep large scans healthy. First, always run Grid Search 1 alongside Grid Search 2 — it costs O(n), and its output is what makes the synergy comparison possible. Second, size `--grid-search-2-top-n` to your analysis appetite rather than leaving the default; it bounds every summary file, and the engine rejects values below 1 with an explicit `ValueError`. Third, keep the default `.gz` suffix so the full table stays compressed; the top-N summaries are separate plain-CSV files and remain directly readable regardless. For pools where even n²/2 is prohibitive, switch to the stochastic optimizers of pages [10](10-exchange-optimizer-and-epochs) and [11](11-metropolis-versus-max-acceptance), accepting heuristic coverage in exchange for tractability.

Sources: [cli_score.py](/src/xeisd/clis/cli_score.py#L725-L732), [cli_score.py](/src/xeisd/clis/cli_score.py#L694-L696), [cli_score.py](/src/xeisd/clis/cli_score.py#L1900-L1903)

## Behavior Verified by the Test Suite

The grid machinery carries dedicated coverage in `tests/test_score_saxs_cs_grid.py`, which doubles as executable documentation of the output contract (page [22](22-testing-and-validation-suite)):

| Test | Verified behavior |
|---|---|
| `test_score_parser_accepts_combined_grid_controls` | `--grid-search-1`/`--grid-search-2` combine with `--modules saxs cs` and amplitude/correction flags |
| `test_single_combined_score_is_sum_of_saxs_and_cs` | Singles row reports `total_score = saxs_score + cs_score` with options forwarded |
| `test_vectorized_cs_batch_matches_scalar_cs_scores` | Batch CS scoring is numerically identical to scalar per-conformer scoring |
| `test_pair_grid_writes_top_total_and_matched_synergy` | 50:50 merge values, gzip output, `top_total` ranking (pair 0,2), and full synergy-statistic semantics |
| `test_saxs_only_pair_schema_remains_unchanged` | SAXS-only pair schema omits CS/total columns (backward compatibility) |

Sources: [test_score_saxs_cs_grid.py](/tests/test_score_saxs_cs_grid.py#L48-L60), [test_score_saxs_cs_grid.py](/tests/test_score_saxs_cs_grid.py#L63-L93), [test_score_saxs_cs_grid.py](/tests/test_score_saxs_cs_grid.py#L193-L200)

## Where to Go Next

Grid searches give you the exact monad and diad optima under equal weights; the natural continuation depends on your question. To understand the log-likelihood numbers inside those CSVs, read [Gaussian Log-Likelihood Scoring](6-gaussian-log-likelihood-scoring) and [SAXS Shannon Oversampling Correction](7-saxs-shannon-oversampling-correction). To move beyond 50:50 pair weights or two-member ensembles, continue to [Amplitude Modes and Ensemble Reweighting](9-amplitude-modes-and-ensemble-reweighting), [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs), and [Simplex Weight Search](13-simplex-weight-search). To reproduce the figures generated alongside dual-backend scans, see [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs) and [Residual Diagnostics and Plots](20-residual-diagnostics-and-plots).