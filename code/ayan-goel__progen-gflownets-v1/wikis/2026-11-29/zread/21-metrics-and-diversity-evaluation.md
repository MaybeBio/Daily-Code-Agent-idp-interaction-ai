

This page documents how `progen-gflownets-v1` measures what its models actually produce: diversity and novelty of generated sequences, quality under prediction and (when available) measurement, exact distributional agreement between the learned policy and the reward-tilted target, and predictor-quality panels across multiple proteins. The design philosophy is stated in the module docstring — *"Explicit distribution, diversity and stability metrics without hidden selection"* — and it is enforced structurally: every metric describes exactly the batch it is given, with multiplicities, and returns explicit `None` rather than a fabricated number when a quantity is undefined.

## Metric Architecture: One Definition Layer, Multiple Consumers

The metric system follows a strict definition/consumption split. All metric formulas live in a single 127-line module, `metrics.py`, which exports two functions: `sample_metrics` (batch-level diversity, novelty, quality and coverage) and `distribution_metrics` (exact divergences on finite, enumerable supports). Consumers never re-implement formulas; they pass data in and receive plain dictionaries. This is what the architecture's module table records as the contract: *"Explicit distribution, diversity, novelty, coverage and stability metrics"*.

```mermaid
flowchart TB
    HAM["environment.hamming<br/>strict equal-length substitution count"]
    subgraph CORE["metrics.py — single definition layer"]
        SM["sample_metrics<br/>diversity · novelty · quality · coverage"]
        DM["distribution_metrics<br/>exact TV · KL · log Z · entropy"]
    end
    HAM --> SM
    subgraph FIN["Finite-task evaluation"]
        EV["evaluation.py · evaluate_run<br/>raw / selected / unranked batches"] --> SM
        EV --> DM
        DG["diagnostics.py · privileged fit<br/>stepwise TV/KL monitoring"] --> DM
    end
    subgraph PANEL["Predictor benchmark (no GFN)"]
        RM["scorer.regression_metrics<br/>MAE · RMSE · Spearman"] --> PM["multiprotein.panel_metrics<br/>pooled · macro-parent · reference-only"]
        SEL["multiprotein.selection_metrics<br/>top-fraction lift vs uniform"] --> PM
    end
```

The distance primitive underneath all diversity and novelty numbers is `hamming` in `environment.py`, which counts substitutions and *raises* on unequal lengths rather than silently comparing misaligned sequences — a deliberate guard against a classic protein-benchmark bug. Because the toy/IDR-adjacent tasks are fixed-length substitution neighborhoods over an explicit alphabet (`ACDEFGHIKLMNPQRSTVWY`), Hamming distance is the natural, exact metric; no embeddings or fuzzy similarities are involved.

Sources: [metrics.py](/src/stability_gfn/metrics.py#L1-L127), [environment.py](/src/stability_gfn/environment.py#L12-L16), [docs/architecture.md](/docs/architecture.md#L73-L88)

## Diversity and Novelty: What `sample_metrics` Measures

`sample_metrics(sequences, reference, training_sequences, predictions, ...)` first refuses to evaluate an empty batch, then computes three families of quantities over the batch **as given** — duplicates included. *Diversity* is captured by `unique_fraction`, its complement `duplicate_fraction`, and the mean pairwise Hamming distance among all ordered-once pairs (with a sequence-length-normalized variant), plus the mutation profile relative to the reference (`mean_mutations` and a `mutation_counts` histogram keyed by substitution count). *Novelty* compares each sequence against the training set: `mean_distance_to_training` is the minimum Hamming distance to any training sequence, and `fraction_absent_from_training` reports how much of the batch (counting multiplicities) escapes the training set entirely.

| Field | Family | Definition |
|---|---|---|
| `count` | Volume | Batch size, multiplicities preserved |
| `unique_fraction` / `duplicate_fraction` | Diversity | Distinct sequences ÷ batch size (and complement) |
| `mean_pairwise_hamming` | Diversity | Mean substitution distance over all pairs; `0.0` if fewer than two sequences |
| `mean_pairwise_normalized_hamming` | Diversity | Pairwise Hamming ÷ reference length |
| `mean_mutations` / `mutation_counts` | Locality | Distance to reference; histogram, e.g. `{"0": 1, "1": 2}` |
| `mean_distance_to_training` | Novelty | Per-sequence min Hamming to training set; `None` if training set empty |
| `fraction_absent_from_training` | Novelty | Share of samples not present in training sequences; `None` if no training set |

The *no-hidden-selection* rule is restated at the call site: evaluation sampling keeps "multiplicities and ties deterministic; no post-hoc deduplication", so a collapsed policy that emits the same winner ten times will show `duplicate_fraction ≈ 0.9` rather than being silently curated into a flattering sample.

Sources: [metrics.py](/src/stability_gfn/metrics.py#L35-L76), [evaluation.py](/src/stability_gfn/evaluation.py#L76-L81)

## Quality Under Prediction and Measurement

The second half of `sample_metrics` bridges predictions, measurements and the reference. Against the *predictor*, the batch reports `mean_predicted_stability`, `mean_predicted_improvement` over the reference prediction, and `fraction_predicted_stabilized` (samples predicted above the reference). Against *measurements* — the sealed held-out labels, opened only after training finishes — it reports `measurement_coverage` (fraction of the batch that has measured labels), `mean_measured_stability`, `predictor_mae_on_covered` (direct prediction-vs-measurement error on the covered subset), `mean_measured_improvement`, and `fraction_measured_stabilized`. Crucially, every measurement-derived field degrades to explicit `None` when the covered subset is empty or no reference label exists; and measurement metrics are documented as describing *covered candidates only*.

> [!TIP]
> `measurement_coverage` counts multiplicities: if a batch is `["AA","AG","AG"]` and only `"AG"` has a label, coverage is 2/3, not 1/3. Coverage is a property of the emitted distribution, not of the set of distinct molecules — a collapsed policy "covers" less even if its unique winner is measured.

The repository verifies these semantics with an independent, hand-calculated test rather than golden numbers copied from the implementation. With batch `["AA","AG","AG"]`, reference `"AA"`, predictions `{AA: 1.0, AG: 3.0}` and a single measured value `{AG: 2.0}`, it asserts the full derived dictionary — for example, three pairwise distances `(1, 1, 0)` give `mean_pairwise_hamming = 2/3`; mean predicted stability `7/3` gives improvement `4/3`; both `"AG"` copies stabilize over the reference label `1.5`, giving `fraction_measured_stabilized = 1` and per-covered MAE of exactly `1`.

| Hand-calculated expectation | Value | Why |
|---|---:|---|
| `unique_fraction` | 2/3 | Two distinct sequences among three samples |
| `mean_pairwise_hamming` | 2/3 | Pair distances 1, 1, 0 averaged |
| `measurement_coverage` | 2/3 | `"AG"` measured, counted twice |
| `mean_predicted_improvement` | 4/3 | Mean prediction 7/3 minus reference prediction 1 |
| `predictor_mae_on_covered` | 1 | \|3 − 2\| on each covered copy |
| `mutation_counts` | `{"0": 1, "1": 2}` | One reference copy, two single-mutants |

Sources: [metrics.py](/src/stability_gfn/metrics.py#L77-L126), [tests/test_metrics.py](/tests/test_metrics.py#L9-L26), [evaluation.py](/src/stability_gfn/evaluation.py#L140-L145)

## Exact Distribution Metrics: Agreement Before Selection

`distribution_metrics(log_q, log_p0, scores, beta, log_z=None)` answers a different question: not "what did we sample?" but "how close is the policy distribution to the reward-tilted target?" For the finite, enumerable task support, the target is computed *exactly*: weights `log_p0 + β·scores` are normalized with `logsumexp` in float64 on CPU, yielding `exact_log_z`. The function then reports total variation (`0.5·Σ|q−p|`), KL in **both** directions, the policy's normalization quality (`probability_sum`), policy and target expected scaled scores, and the policy entropy in nats. If a training-time `log_z` is supplied, it also reports `absolute_log_z_error` — a direct audit of the trajectory-balance partition function against the exact value (see [Trajectory Balance Training Objective](7-trajectory-balance-training-objective)).

| Field | Meaning |
|---|---|
| `total_variation` | Half the L1 distance between policy and exact target |
| `kl_q_to_target` / `kl_target_to_q` | Both KL directions — asymmetric gap made visible |
| `probability_sum` | Policy normalization error (should be 1) |
| `exact_log_z` | Ground-truth partition function, float64 |
| `absolute_log_z_error` | \|checkpoint log_z − exact\| when provided |
| `expected_scaled_score` / `target_expected_scaled_score` | ⟨score⟩ under policy vs under target |
| `entropy_nats` | Policy entropy over the full support |

Because these are properties of the *whole distribution*, they are recorded under `distribution_before_selection` in each per-seed/per-method JSON artifact — explicitly separated from the batch statistics that describe post-selection behavior. The same function is reused by the privileged exact-conditional diagnostic, which logs TV/KL every 100 optimization steps and tracks its best checkpoint by lowest `total_variation` (this monitoring role is covered in [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies)).

Sources: [metrics.py](/src/stability_gfn/metrics.py#L9-L32), [evaluation.py](/src/stability_gfn/evaluation.py#L114-L135), [diagnostics.py](/src/stability_gfn/diagnostics.py#L185-L209)

## The Evaluation Batch Protocol in `evaluate_run`

`evaluation.py` is where metrics meet sampling discipline. The run directory already contains frozen numerical inputs (`task.pt`: prefix-tree sequences, cached features, base logits, scores, training sequences, predictions) and sealed `evaluation_labels.json` whose SHA-256 must match the hash recorded at experiment setup — so evaluation reloads on CPU with no ProGen weights and cannot silently see changed labels. For every seed and method (`gfn`, `supervised`, and a ProGen baseline), samples are drawn with a deterministic generator (`seed_offset + seed`), and three *declared* batches are scored: `raw` (the policy's actual output), `selected` (top-`selected_count` by prediction, ties broken deterministically by index), and — for the generate-select baseline only — `unranked` (the first `selected_count` proposals, i.e., no selection at all). Each batch additionally counts `constraint_violations`, sequences exceeding the mutation budget.

```mermaid
flowchart LR
    A["task.pt + heads<br/>+ hash-checked labels"] --> B["sample count leaves<br/>seeded generator"]
    B --> C["raw sequences<br/>multiplicities kept"]
    C --> D["selection ranking<br/>−prediction, tie → lower index"]
    D --> E["batches:<br/>raw · selected · unranked*"]
    E --> F["sample_metrics per batch<br/>+ constraint_violations"]
    F --> G["summary.json + report.md"]
    C -. full-support policy .-> H["distribution_metrics"]
    H --> I["seed-N-method.json<br/>distribution_before_selection"]
```

The summary explicitly warns readers about the epistemic status of each number: *"Post-selection batches do not follow the raw policy distribution"*, generate-select pools a larger `filter_pool_count` before filtering, and *"Measurement metrics describe covered candidates only; toy scores are not stability"*. This is the reproducibility payoff of the architecture — the metrics dictionaries are consumed verbatim into `summary.json`, a per-row Markdown table (predicted score, measured stability, unique fraction, pairwise Hamming, coverage), and per-method JSONs that retain every raw proposal and selection index for later replay.

> [!TIP]
> The `unranked` batch is what makes the generate-select comparison honest: it is the same filter-pool distribution as `selected`, minus the selection step, so the delta between the two isolates the effect of *selection* alone rather than conflating it with the sampling policy.

Sources: [evaluation.py](/src/stability_gfn/evaluation.py#L34-L113), [evaluation.py](/src/stability_gfn/evaluation.py#L136-L174)

## Panel Metrics: Scoring Predictors Across Proteins

A separate metric stack serves the multi-protein predictor benchmark, where the question is not generation quality but *predictor quality against measured stability*. The base layer, `regression_metrics` in `scorer.py`, returns MAE, RMSE, count, and Spearman correlation in **kcal/mol** units — with Spearman computed from stable average ranks that handle tied predictions, and returned as `None` (not 0) whenever it is genuinely undefined (fewer than two labels, or zero rank variance). On top of it, `selection_metrics` measures *decision utility*: the mean measured stability of the predicted top-`fraction` of candidates versus uniform selection, with a documented subtlety — ties at the selection cutoff are averaged in proportionally "instead of letting row ordering favor one parent".

`panel_metrics` then aggregates along three orthogonal axes, all reported simultaneously: `pooled` (all rows, plus signed `prediction_bias`), `macro_parent` (unweighted mean over validation parents of RMSE, Spearman and selection lift, with `defined_spearman_parents` making missing correlations auditable), `reference_only` (regression restricted to reference/parent sequences), and full `per_parent` rows. The consumer, `evaluate_multiprotein`, replays saved predictions against sealed labels on CPU and writes `results.json` plus a report whose footnotes police interpretation: lift compares *predicted top 10% vs uniform candidates*, not ProGen vs GFN; ten evaluation parents are "a small feasibility panel, not ten thousand independent sequences"; and no model is auto-selected from the report.

| Axis | Fields | Guard against misreading |
|---|---|---|
| `pooled` | MAE, RMSE, Spearman, selection lift, `prediction_bias` | Pooling hides parent imbalance — see `macro_parent` |
| `macro_parent` | Mean RMSE, mean Spearman, mean lift, `defined_spearman_parents` | Undefined correlations counted, not silently dropped |
| `reference_only` | Regression + selection on reference rows | Reference-tracked proteins scored separately |
| `per_parent` | Full dict per parent | Every parent inspectable in `results.json` |

Sources: [scorer.py](/src/stability_gfn/scorer.py#L11-L34), [multiprotein.py](/src/stability_gfn/multiprotein.py#L67-L129), [multiprotein.py](/src/stability_gfn/multiprotein.py#L132-L180)

## Boundaries: What This Metric Layer Does *Not* Cover

The IDR experimental line deliberately maintains its own endpoint metric families rather than importing `metrics.py`: raw-sample summaries report `unique_tail_fraction`, `joint_success_rate` (charge + V3 disorder criteria) and `v3_disorder_success_rate`, wrapped in a `progression_decision` screen with explicit gain thresholds and a supervised non-inferiority arm. Budget/confirmation comparisons compose these into paired-control decisions (`joint_gain`, `unique_fraction_change`, `disorder_success_change`) with documented interpretation strings stating they are development screens, not significance tests. This separation is intentional: `metrics.py` serves the *stability, finite-support* stack whose support is enumerable, while IDR endpoints are defined on fresh generation against disorder/charge criteria. The reward-contract and protocol dimensions of those endpoints are documented in [IDR Reward Contract Evolution](13-idr-reward-contract-evolution) and [Experiment Protocol Discipline](16-experiment-protocol-discipline).

Sources: [idr/lastblock_evaluation.py](/src/stability_gfn/idr/lastblock_evaluation.py#L1-L88), [idr/budget_evaluation.py](/src/stability_gfn/idr/budget_evaluation.py#L32-L75)

## Metric Guarantees and Verification

Three guarantees recur across the whole layer. **Exactness where possible**: distribution metrics are computed on the explicit support in float64 after detaching, so TV/KL/log-Z values are ground truth, not estimates. **Faithfulness always**: batch metrics preserve multiplicities, count constraint violations, and return `None` for undefined quantities instead of zero-valued placeholders. **Independent verification**: the diversity dictionary is pinned by a hand-calculated unittest whose expected values are derived on paper, not read off the implementation — consistent with the repository's broader testing posture.

To see these metrics produced end-to-end from saved artifacts without retraining or a GPU, follow the recovery workflow in [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery); for how the hand-calculated checks fit into the wider suite, see [Testing Strategy](22-testing-strategy); and for the exact-target fitting machinery that reuses `distribution_metrics` as its convergence signal, continue to [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies).
