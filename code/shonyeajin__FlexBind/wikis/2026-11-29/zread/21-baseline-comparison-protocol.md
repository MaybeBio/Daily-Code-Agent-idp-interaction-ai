

The Baseline Comparison Protocol defines how FlexBind is measured against competing predictors for disordered and binding residues in a way that is **statistically defensible and apples-to-apples**. It rests on three pillars: (1) every method is scored on the *identical* test sets (DP81, DP93, DP94) with identical proteins, labels, and metric code; (2) every baseline's output is converted into FlexBind's own pickle interchange format so one code path computes all numbers; and (3) headline claims are backed by a protein-level paired bootstrap test against the second-best method rather than point estimates alone. This page explains the protocol end-to-end; for deeper treatment of the metrics themselves see [Micro-Averaged Metrics](19-micro-averaged-metrics) and of the statistics see [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test).

## The Fairness Contract

The protocol's core invariant is stated up front in the protocol document: all baselines are evaluated on the same DP81, DP93 and DP94 test sets as FlexBind, with identical test proteins, label definitions, and metric computation routed through `scripts/evaluate.py`. This removes an entire class of confounds — no method gets a friendlier test subset, a different label thresholding convention, or a bespoke metric implementation. In practice this means the protocol does not treat a baseline as a number quoted from its original paper; it treats a baseline as *data* that must pass through the same evaluation functions as FlexBind itself.

```mermaid
flowchart TB
    subgraph ext["External baseline predictors"]
        T1["Tier 1: methods with public<br/>training code<br/>(re-trained, 10 seeds)"]
        T2["Tier 2: web-server / released<br/>predictors (single run)"]
    end
    FMT["Format conversion into the<br/>FlexBind prediction schema"]
    subgraph shared["Shared evaluation stack"]
        EVAL["scripts/evaluate.py<br/>micro-averaged AUPR / F1max / AUROC / P / R / MCC"]
        BOOT["scripts/bootstrap_test.py<br/>protein-level paired bootstrap"]
    end
    FB["FlexBind<br/>test_predictions.pkl"]
    T1 --> FMT
    T2 --> FMT
    FB --> BOOT
    FMT --> EVAL
    FMT --> BOOT
    EVAL --> RPT["mean ± SD tables"]
    BOOT --> SIG["one-sided p-values<br/>vs. second-best method"]
```

The design principle here is that comparability is achieved at the *data-format* level rather than at the results-table level: because every method lands in the same schema, metric computation and significance testing are structurally incapable of diverging between methods.

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L3-L5), [evaluate.py](scripts/evaluate.py#L3-L7), [run_baselines.sh](baseline/run_baselines.sh#L1-L2)

## The Compared Methods

The protocol distinguishes two method families by prediction target. The first covers **residue-level binding prediction** (protein-, RNA-, and DNA-binding residues): DeepDISOBind, DisoRDPbind, MTDsite, ProNA2020, DisoFLAG, and flDPnn. The second covers **IDR identification**: DisoFLAG, flDPnn, SPOT-Disorder2, SPOT-Disorder-Single, ESpritz, AUCpreD, IUPred3, DisoMine, and MobiDB-lite. DisoFLAG and flDPnn appear in both families because they jointly predict disorder and binding, which makes them natural candidates for the "second-best method" role that the significance test targets.

| Purpose | Methods | Coverage note |
|---|---|---|
| Protein/RNA/DNA-binding residues | DeepDISOBind, DisoRDPbind, MTDsite, ProNA2020, DisoFLAG, flDPnn | Task-specific predictors; methods covering only a subset are scored per task via the NaN convention (below) |
| IDR identification | DisoFLAG, flDPnn, SPOT-Disorder2, SPOT-Disorder-Single, ESpritz, AUCpreD, IUPred3, DisoMine, MobiDB-lite | Disorder-only methods populate the `disorder` column and leave binding tasks as NaN |

Because the interchange schema is multi-task (a `(L, 4)` probability matrix per protein, see below), a disorder-only tool can still participate in the protocol: it simply produces `NaN` probabilities for the three binding tasks, and those tasks are skipped during significance testing rather than silently scored as zero.

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L9-L12), [bootstrap_test.py](scripts/bootstrap_test.py#L11-L12)

## Two Compliance Tiers: Retrained vs. Web-Server Baselines

The protocol assigns each baseline to one of two tiers based on whether its *training* code is public. This distinction matters because training-data access determines which experimental controls are possible. The rule: methods with public training code are **re-trained from scratch on the same training sets and splits as FlexBind** and evaluated over the same 10 random seeds defined in `configs/default_config.yaml → random_seeds`, with results reported as mean ± SD. Methods without public training code are run through their **official web servers or released predictors** and reported as single-run results. This mirrors FlexBind's own reporting — the same ten-seed list `[42, 1234, 2023, 2024, 777, 888, 999, 1111, 2222, 3333]` governs both sides of the comparison, which is what makes a "mean ± SD" column for FlexBind and a retrained baseline directly comparable.

| Dimension | Tier 1 (public training code) | Tier 2 (no public training code) |
|---|---|---|
| Training data | Re-trained from scratch on FlexBind's training sets, identical splits | Not applicable — the authors' released model is used as-is |
| Variance control | 10 seeds, reported as mean ± SD | Single run (no seed variance observable) |
| Threshold derivation | F1-maximising threshold on the validation set | The method's default operating point |
| Example candidates | Methods with released training pipelines | Web-server-only tools (e.g., several IDR predictors) |
| Fairness trade-off | Maximal: same data, same splits, same seed protocol | Practical necessity; optimisation state not under comparison control |

> [!TIP]
> The tier-1 threshold rule ("F1-maximising on the *validation* set") is the same rule FlexBind follows internally — thresholds are tuned on validation data and applied unchanged to the test set. This keeps the operating-point selection equally honest for both sides and prevents test-set leakage through threshold tuning.

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L16-L20), [baseline_instructions.md](baseline/baseline_instructions.md#L33-L34), [default_config.yaml](configs/default_config.yaml#L1)

## The Interchange Format: One Schema for Every Predictor

Step 3 of the protocol is the pivot on which everything else turns: every baseline's residue-level scores must be converted into the FlexBind prediction format, so that the *same metric and significance code* is used for all methods. The schema is a Python dictionary pickled to disk. For re-trained methods the per-task thresholds are the F1-maximising thresholds on the validation set; for web-server baselines with no validation predictions available, the method's default operating point is used instead.

```python
{
  "tasks": ["disorder", "protein", "rna", "dna"],
  "proteins": {"<id>": {"prob": np.ndarray (L, 4),     # NaN for tasks the method does not predict
                        "label": np.ndarray (L, 4)}},  # same labels as the test set
  "thresholds": {"disorder": t1, "protein": t2, "rna": t3, "dna": t4},
  "method": "<name>"
}
```

| Field | Type / shape | Semantics |
|---|---|---|
| `tasks` | list of str | Task order that indexes the last axis of `prob` and `label`; canonical order is `["disorder", "protein", "rna", "dna"]` |
| `proteins[id]["prob"]` | `(L, 4)` float | Per-residue probabilities; `NaN` for tasks the method does not predict |
| `proteins[id]["label"]` | `(L, 4)` int | Ground-truth labels — must be *identical* to the test set labels used for FlexBind |
| `thresholds` | dict task → float | Pre-specified operating points (validation F1-max, or the method's default) |
| `method` | str | Human-readable method name for provenance |

This schema is not an ad-hoc convention invented for baselines — it is exactly the format FlexBind's own pipeline emits. `collect_predictions` in `scripts/evaluate.py` builds `{"tasks": [...], "proteins": {id: {"prob": (L, T) float32, "label": (L, T) int8}}}` for every test run, and `save_predictions` attaches the checkpoint's stored thresholds plus a `method` tag before pickling. A converter therefore only needs to imitate what `scripts/train.py` and `scripts/evaluate.py` already produce for FlexBind.

```mermaid
flowchart LR
    TRAIN["scripts/train.py<br/>(checkpoint eval)"] -->|writes| PKL["test_predictions.pkl<br/>{tasks, proteins, thresholds, method}"]
    EVALCLI["scripts/evaluate.py<br/>save_predictions()"] -->|writes| PKL
    CONV["Baseline converter<br/>(scores → schema,<br/>NaN for uncovered tasks)"] -->|writes| BP["baseline/predictions/&lt;dataset&gt;/&lt;method&gt;.pkl"]
    PKL --> BOOT["scripts/bootstrap_test.py"]
    BP --> BOOT
    BOOT --> OUT["results/&lt;method&gt;_bootstrap.json"]
```

> [!TIP]
> The `NaN` convention is load-bearing: `paired_bootstrap` returns `None` for any task where *either* method has NaN probabilities, and `main()` then prints `[task] skipped (missing predictions)`. So a disorder-only tool is neither penalised nor fabricated into a binding predictor — its per-task significance rows simply do not exist, and downstream consumers must treat absent tasks as "not compared," not "lost."

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L21-L34), [evaluate.py](scripts/evaluate.py#L86), [evaluate.py](scripts/evaluate.py#L109-L111), [evaluate.py](scripts/evaluate.py#L148-L151), [dataset.py](scripts/dataset.py#L17), [bootstrap_test.py](scripts/bootstrap_test.py#L9-L12)

## Shared Metric Computation

Once a baseline is in the schema, its scores flow through the same `pooled` function FlexBind uses: for a given task, residues from all test proteins are concatenated into one flat label/probability pair — micro-averaging over the entire test set, not per-protein averaging. Two details of `pooled` are protocol-relevant. First, the ID set defaults to *all* proteins present in the file, and any caller may restrict it to a subset (the bootstrap test exploits this with per-bootstrap-sample ID lists). Second, the filter `keep = y >= 0` drops residues whose labels are negative sentinels, which is how per-task label sparsity (a method covering fewer tasks or annotations) is handled uniformly.

The metric suite is deliberately split into two families, and which family applies where is governed by the thresholds stored in the pickle:

| Metric family | Metrics | Threshold role |
|---|---|---|
| Threshold-free (sweeps the full PR/ROC curve) | AUPR, F1max, AUROC | None — `F1max` is computed by sweeping all thresholds via `best_f1_threshold` |
| Threshold-dependent (operating point) | Precision, Recall, MCC | Applied at each method's *own* pre-specified threshold from the pickle |

For `F1max`, `best_f1_threshold` performs a full threshold sweep from scikit-learn's `precision_recall_curve` and picks the maximum, carefully excluding the last curve point (precision 1, recall 0) which has no associated threshold. `binary_metrics` then computes the confusion-count-based quantities (Precision, Recall, MCC) at the given threshold, returning TP/FP/FN/TN alongside so they can be inspected. `compute_metrics` composes both families and additionally records `n_residues`, `n_positive`, and the threshold used — the audit trail that lets any number in a comparison table be traced back to raw counts.

Sources: [evaluate.py](scripts/evaluate.py#L114-L127), [evaluate.py](scripts/evaluate.py#L37-L43), [evaluate.py](scripts/evaluate.py#L45-L56), [evaluate.py](scripts/evaluate.py#L58-L76), [bootstrap_test.py](scripts/bootstrap_test.py#L7)

## Significance Testing Against the Runner-Up

The protocol's final step closes the loop: significance against the second-best method is assessed with `scripts/bootstrap_test.py`, invoked with FlexBind's predictions as `--pred_a` and the converted baseline pickle as `--pred_b`, at `--n_iter 1000`. The repository ships a thin wrapper, `baseline/run_baselines.sh`, that pre-fills sensible defaults — FlexBind's `checkpoints/DP81/seed42/test_predictions.pkl` versus `baseline/predictions/DP81/DisoFLAG.pkl` — and routes the JSON report into `results/` keyed by the baseline's file name. Because the script uses `set -euo pipefail` and resolves paths relative to the repository root, it is safe to call from any working directory.

The mechanics of `paired_bootstrap` are what make the comparison *paired* rather than merely two independent evaluations, and three guard clauses execute before any resampling occurs:

| Guard | Behaviour | Protocol rationale |
|---|---|---|
| ID intersection (`sorted(set(A) & set(B))`) | Comparison restricted to proteins present in both files | Prevents silently pooling different test universes |
| NaN scan (`any(np.isnan(x).any() ...)`) | Task returns `None` if either method has NaN probabilities for this task | Task-level comparison only between methods that actually predict the task |
| Label equality check (`np.array_equal(a, b)`) | Raises `ValueError` on label mismatch | Enforces the fairness contract at runtime — mis-converted baselines fail loudly |

The resampling loop itself is deliberately paired: in each of `n_iter` iterations, one single sample of protein indices (drawn with replacement) is used to build the pooled residue set for **both** methods, so each bootstrap replicate compares the methods on the *same* proteins. Threshold-dependent metrics are computed with each method's own threshold (`ta` vs `tb` from the pickles), so neither side is advantaged by the other's operating point. The one-sided p-value for metric *m* is `worse[m] / valid[m]` — the fraction of valid iterations in which FlexBind does *not* outperform the baseline (`metric_A - metric_B <= 0`), reported alongside the observed values, their difference, and `n_valid_iter`. `main()` then iterates over tasks, printing each metric with a `*` when `p < alpha` (default 0.05, settable via `--alpha`), and optionally serialises the full report to JSON.

```mermaid
flowchart TD
    A["Load pred_a (FlexBind) + pred_b (baseline)"] --> B["ids = sorted intersection<br/>of protein IDs"]
    B --> C{"NaN probabilities<br/>in this task?"}
    C -->|yes| S["Skip task:<br/>[task] skipped (missing predictions)"]
    C -->|no| D{"Labels identical<br/>across files?"}
    D -->|no| E["raise ValueError"]
    D -->|yes| F["Observed pooled metrics for A and B<br/>(each with its own threshold)"]
    F --> G["repeat n_iter times:<br/>sample len(ids) proteins with replacement<br/>(same sample for both methods)"]
    G --> H["Pool residues per method,<br/>compute all metrics"]
    H --> I{"metric_A - metric_B <= 0 ?"}
    I -->|yes| J["worse[m] += 1"]
    I -->|no| K["next iteration"]
    J --> K
    K --> L["p_value = worse / valid"]
    L --> M{"p < alpha (0.05) ?"}
    M -->|yes| N["report with *"]
    M -->|no| O["report p-value only"]
```

| Parameter | Default | Meaning |
|---|---|---|
| `--pred_a` | required | FlexBind predictions pickle |
| `--pred_b` | required | Second-best method / baseline pickle (converted to schema) |
| `--n_iter` | 1000 | Bootstrap replicates (also fixed at 1000 in `configs/default_config.yaml → bootstrap.n_iter`) |
| `--alpha` | 0.05 | Significance level for the `*` marker |
| `--seed` | 0 | RNG seed for `np.random.RandomState` — makes the p-value reproducible |
| `--out` | none | Optional JSON path for the full per-task, per-metric report |

Note that the paired design and the one-sided p-value definition are treated in depth on [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test); this page treats them only as protocol steps. The significance harness also doubles as the tool for comparing FlexBind configurations against each other — `--pred_b` is documented as "second-best method / configuration" — so ablation-style self-comparisons reuse the identical code path as external baselines.

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L35-L39), [run_baselines.sh](baseline/run_baselines.sh#L5-L12), [bootstrap_test.py](scripts/bootstrap_test.py#L1-L7), [bootstrap_test.py](scripts/bootstrap_test.py#L55-L85), [bootstrap_test.py](scripts/bootstrap_test.py#L88-L118), [default_config.yaml](configs/default_config.yaml#L34-L36)

## Protocol Checklist and Reading Path

Assembled end-to-end, executing the protocol means: pick the baseline's tier (re-train on identical splits over the ten configured seeds, or run the official predictor); convert its residue scores into the schema pickle with `prob`/`label`/`thresholds`/`method`, using `NaN` for uncovered tasks and validation-F1-max or default thresholds as appropriate; compute headline metrics through the shared `scripts/evaluate.py` stack; and run `baseline/run_baselines.sh` (or `scripts/bootstrap_test.py` directly) to obtain one-sided p-values against the runner-up, with `*` marking `p < 0.05`. Any comparison table produced this way inherits three guarantees by construction: identical test proteins and labels, identical metric implementations, and runtime-verified label agreement before any statistic is computed.

This page sits at the end of the "Evaluation & Significance" track. For the foundation underneath it, read the metrics first in [Micro-Averaged Metrics](19-micro-averaged-metrics), the statistical machinery in [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test), the dataset definitions behind DP81/DP93/DP94 in [Benchmark Datasets & Clustering](18-benchmark-datasets-and-clustering), and the seed protocol that tier-1 retraining inherits in [Multi-Seed Reproducibility Protocol](17-multi-seed-reproducibility-protocol).
