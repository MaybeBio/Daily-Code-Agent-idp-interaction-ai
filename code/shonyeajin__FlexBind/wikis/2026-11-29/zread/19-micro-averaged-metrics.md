

This page explains how FlexBind measures predictive quality. Every reported number — AUPR, F1max, AUROC, Precision, Recall, MCC — is **micro-averaged**: residues from all test proteins are pooled into one flat array per task before any metric is computed. We cover the pooling rule, the six metric definitions as implemented, the validation-fixed threshold protocol that keeps the test set untouched during tuning, and the consumers of these metrics across the codebase. The statistical machinery built on top of them (resampling and p-values) is covered in [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test).

Sources: [evaluate.py](/scripts/evaluate.py#L1-L13), [README.md](/README.md#L127)

## From Per-Protein Arrays to One Flat Pool

The model produces, for every protein, a `(L, T)` probability matrix and a `(L, T)` label matrix, where `T = 4` for the tasks `disorder, protein, rna, dna`. The function `pooled()` performs the micro-averaging step: for one task, it selects the task's column from each protein, drops residues whose label is negative, and **concatenates the surviving residues across all proteins** into two one-dimensional arrays `(y_true, y_prob)`. Every metric then operates on this single pool — there is no per-protein averaging step anywhere in the pipeline.

The label filter `keep = y >= 0` is a sentinel guard. Valid labels are always `0` or `1`; padded positions are filled with `-100` during batch collation, and `-1` marks residues without ground-truth annotation (the same threshold used elsewhere to mask losses, `Y > -50`). This matters when consuming prediction pickles produced outside the training pipeline — e.g., baselines converted to FlexBind's format may carry sentinels for unannotated positions. Note the related but distinct convention in the bootstrap harness: probabilities that are literally `NaN` cause the whole task comparison to be skipped rather than silently scored.

Sources: [evaluate.py](/scripts/evaluate.py#L114-L127), [dataset.py](/scripts/dataset.py#L114-L128), [evaluate.py](/scripts/evaluate.py#L97-L101), [bootstrap_test.py](/scripts/bootstrap_test.py#L9-L12)

```mermaid
flowchart LR
    subgraph perProtein["per-protein records (predictions.pkl)"]
        Y["label (L, T) int8"]
        P["prob (L, T) float32"]
    end
    subgraph pooling["pooled(preds, task) — one task at a time"]
        F{"keep y ≥ 0<br/>(filters −100 padding / −1 unlabelled)"}
        C["concatenate over all proteins<br/>y_true int64ⁿ · y_prob float64ⁿ"]
    end
    subgraph metrics["compute_metrics"]
        TF["threshold-free:<br/>AUPR · AUROC · F1max"]
        OP["at stored τ_task:<br/>Precision · Recall · MCC<br/>(+ TP/FP/FN/TN counts)"]
    end
    T["τ_task from checkpoint<br/>(validation-selected)"] --> OP
    Y --> F --> C
    P --> C
    C --> TF
    C --> OP
```

The diagram shows the core concept: pooling is *per task*, so the four tasks are scored fully independently, and the operating-point metrics additionally consume a threshold `τ_task` selected earlier on the validation set (protocol detailed below). `compute_metrics` also records the pool diagnostics `n_residues`, `n_positive`, and the `threshold` used — useful for sanity-checking pool sizes when evaluating on a new dataset.

Sources: [evaluate.py](/scripts/evaluate.py#L67-L76), [dataset.py](/scripts/dataset.py#L17)

## The Six Metrics, As Implemented

All six names are declared once in `METRIC_NAMES` and reused by every producer and consumer, including the seed-summary tables and the bootstrap report. The metrics split into two families with different degenerate-case behavior:

| Metric | Family | Implementation | Threshold | Single-class pool |
|---|---|---|---|---|
| AUPR | threshold-free | `sklearn.metrics.average_precision_score` | none | `NaN` |
| AUROC | threshold-free | `sklearn.metrics.roc_auc_score` | none | `NaN` |
| F1max | threshold-free | full sweep of `precision_recall_curve`, max of `2PR/(P+R)` | internal argmax | `NaN` |
| Precision | operating point | `TP/(TP+FP)` | stored `τ_task` | `0.0` if no predicted positives |
| Recall | operating point | `TP/(TP+FN)` | stored `τ_task` | `0.0` if no actual positives |
| MCC | operating point | `(TP·TN − FP·FN)/√((TP+FP)(TP+FN)(TN+FP)(TN+FN))` | stored `τ_task` | `0.0` if denominator is 0 |

Sources: [evaluate.py](/scripts/evaluate.py#L32), [evaluate.py](/scripts/evaluate.py#L52-L76)

### Threshold-free family: AUPR, AUROC, F1max

These three score the *ranking quality* of the probability vector without committing to a decision boundary. AUPR and AUROC are delegated to scikit-learn on the pooled arrays. F1max is computed by `best_f1_threshold()`, which sweeps the entire precision-recall curve and reports the peak F1 (`2PR/(P+R)`, with a `1e-12` epsilon in the denominator) together with the threshold that achieves it. Two details matter for faithful reimplementation: the sweep uses `np.nanargmax`, and the curve's final point `(P=1, R=0)` is deliberately excluded because it corresponds to no real threshold — sklearn returns it appended to `P`/`R` but absent from `TH`, hence the `[:-1]` slicing.

A pool containing only one class makes ranking metrics undefined; the code returns `NaN` rather than `0.0` so that downstream aggregation (mean over seeds, mean over tasks) can ignore the degenerate case instead of counting it as a zero score. This NaN discipline is what makes `np.nanmean`/`np.nanstd` in the multi-seed summary statistically honest.

Sources: [evaluate.py](/scripts/evaluate.py#L38-L49), [train.py](/scripts/train.py#L152-L167)

### Operating-point family: Precision, Recall, MCC at a fixed threshold

`binary_metrics()` binarizes the pooled probabilities with `pred = (y_prob >= τ)` — note the comparison is **inclusive** — then accumulates the confusion counts TP/FP/FN/TN explicitly and derives the three metrics from them. MCC is computed from its raw-definition formula with a zero-denominator guard returning `0.0`; precision and recall similarly return `0.0` when their denominators vanish. Unlike the threshold-free family, these metrics stay finite even on single-class pools, because at a fixed threshold they remain well-defined degenerate values (e.g., recall 0 when no positives exist). The confusion counts themselves are also returned, which is why they flow into `results.json` alongside the headline metrics.

Sources: [evaluate.py](/scripts/evaluate.py#L52-L64), [predict.py](/scripts/predict.py#L71)

> [!TIP]
> The metric functions are shared, not duplicated: `bootstrap_test.py` imports `best_f1_threshold` and `binary_metrics` directly from `scripts/evaluate.py`. The observed test-pool metrics and every bootstrap-resampled metric are therefore produced by identical code paths — a single definition of each metric exists in the entire codebase, which removes a whole class of "the numbers don't match" bugs when comparing the main table against significance results.

## The Validation-Fixed Threshold Protocol

The threshold used for Precision/Recall/MCC is **never tuned on test data**. Its lifecycle is strictly one-directional: after early stopping selects the best checkpoint, `train.py` reloads that checkpoint, collects predictions on the *validation* split, and calls `select_thresholds()` — which runs the same F1-maximizing sweep per task — then writes the resulting `thresholds` dict into the checkpoint file. The test evaluation, the standalone evaluation CLI, and FASTA inference all read that stored dict and apply it unchanged. If a checkpoint predates this convention and carries no thresholds, both entry points fall back to `0.5` (with a logged warning in the evaluation CLI).

Sources: [train.py](/scripts/train.py#L130-L140), [evaluate.py](/scripts/evaluate.py#L130-L132), [evaluate.py](/scripts/evaluate.py#L218-L222), [predict.py](/scripts/predict.py#L52-L53), [README.md](/README.md#L110-L113)

```mermaid
sequenceDiagram
    participant TR as train.py · run_seed
    participant EV as scripts/evaluate.py
    participant CK as checkpoints/<name>/seed<k>/best.pt
    participant C as evaluate.py CLI / predict.py
    TR->>EV: collect_predictions(model, val_loader)
    TR->>EV: select_thresholds(val_preds)
    Note over EV: per task: τ = argmax F1 over full sweep
    TR->>CK: torch.save({model_state, thresholds, ...})
    TR->>EV: evaluate_predictions(test_preds, thresholds)
    Note over EV: test residues pooled; Precision/Recall/MCC at τ
    C->>CK: load_flexbind() → (model, thresholds)
    C->>C: pred = (prob ≥ τ) per residue, per task
```

> [!TIP]
> Because `save_predictions()` embeds the raw probabilities, the labels, *and* the thresholds into `predictions.pkl`, every published number on this page can be recomputed offline from that single pickle — no GPU, no model weights, no re-inference required. This file is also exactly the input format the paired bootstrap test consumes, which is why the significance machinery needs no access to the trained model either.

Sources: [evaluate.py](/scripts/evaluate.py#L148-L151), [bootstrap_test.py](/scripts/bootstrap_test.py#L9-L10)

## Metric Consumers Across the Codebase

`scripts/evaluate.py` functions as the metrics library for the whole project, and the same six numbers surface in four artifacts. During training, `mean_aupr()` — the mean of per-task pooled AUPR over the tasks that have both classes — is the checkpoint-selection and early-stopping signal (patience 10), so micro-averaged AUPR is not just a reporting metric but the quantity that decides *which* model survives. At the end of a seed, `evaluate_predictions()` scores the test pool per task; `summarize()` then aggregates the six metrics across all seeds into mean ± SD using NaN-aware reductions. The evaluation CLI writes `metrics.json` and prints a fixed-width table; the bootstrap harness recomputes the same metrics on resampled pools for significance testing (mechanics in [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test)).

Sources: [evaluate.py](/scripts/evaluate.py#L139-L145), [train.py](/scripts/train.py#L112-L123), [train.py](/scripts/train.py#L152-L167), [evaluate.py](/scripts/evaluate.py#L231-L235)

```mermaid
flowchart TB
    subgraph SOT["single source of truth"]
        EV["scripts/evaluate.py<br/>pooled · best_f1_threshold · binary_metrics<br/>compute_metrics · mean_aupr · select_thresholds"]
    end
    TR["scripts/train.py<br/>early stop on val mean AUPR<br/>select + store τ · test eval<br/>seed summary (mean ± SD)"]
    BT["scripts/bootstrap_test.py<br/>_metrics() reuses best_f1_threshold<br/>+ binary_metrics on resampled pools"]
    PR["scripts/predict.py<br/>applies stored τ per residue<br/>for TSV binary predictions"]
    TR -->|"imports 6 functions"| EV
    BT -->|"imports METRIC_NAMES,<br/>best_f1_threshold, binary_metrics"| EV
    PR -->|"imports load_flexbind, TASKS"| EV
```

| Artifact | Producer | Metric contents |
|---|---|---|
| `results.json` | `train.py · run_seed` | per-seed `thresholds` + all six metrics + TP/FP/FN/TN per task |
| `summary.json` | `train.py · summarize` | mean ± SD of each metric over seeds (`nanmean`/`nanstd`) |
| `metrics.json` | `evaluate.py` CLI | six micro-averaged metrics per task on any test set |
| `test_predictions.pkl` | `save_predictions` | probs + labels + `thresholds` — sufficient to reproduce all of the above |

Sources: [train.py](/scripts/train.py#L144-L147), [train.py](/scripts/train.py#L158-L162), [evaluate.py](/scripts/evaluate.py#L229-L232), [evaluate.py](/scripts/evaluate.py#L148-L151)

## Why Micro-Averaging: Pooling vs. Per-Protein Averaging

IDR prediction datasets contain proteins whose lengths differ by an order of magnitude or more, so the choice of averaging unit materially changes what a metric "means". Micro-averaging (the pool-everything rule used here) treats each **residue** as one unit of evidence: a 1000-residue protein contributes 1000 rows to the pool, a 50-residue protein contributes 50. A hypothetical macro (per-protein) scheme would instead score each protein separately and average those scores, giving every protein equal voice regardless of length. FlexBind's evaluation — and the bootstrap re-scoring built on it — consistently uses the residue-pooled definition, stated explicitly in the module docstring ("residues pooled over all test proteins") and in the README.

| Dimension | Micro (FlexBind convention) | Macro / per-protein (not used here) |
|---|---|---|
| Unit of evidence | residue | protein |
| Effective sample size `n` | Σ of valid residue counts | number of proteins |
| Sensitivity to protein length | long proteins dominate the pool | length-independent weighting |
| Interaction with bootstrap | residues of *sampled* proteins re-pooled | would average over sampled proteins |
| Where implemented | `pooled()` in `scripts/evaluate.py` | — |

The practical consequence: the micro-averaged Precision/Recall/MCC reported at the stored threshold describe performance *per residue across the entire benchmark*, which is the quantity downstream users of per-residue annotations actually experience — and it is the same quantity held fixed across bootstrap resamples, so observed-vs-resampled comparisons stay apples-to-apples.

Sources: [evaluate.py](/scripts/evaluate.py#L1-L6), [evaluate.py](/scripts/evaluate.py#L114-L127), [README.md](/README.md#L127), [README.md](/README.md#L135-L136)

## Reproducing the Reported Numbers

Three behaviors are easy to get wrong in a reimplementation, and each is pinned down in code. First, the threshold comparison is `>=`, so predictions exactly at `τ` count as positive — an exclusive comparison silently shifts Precision/Recall/MCC. Second, thresholds are per task (four independent values stored as a dict keyed by task name), not a single global cutoff. Third, degenerate pools produce `NaN` for the ranking metrics and `0.0` for the operating-point metrics; aggregates use NaN-skipping reductions, so a NaN in your reproduction means a single-class pool — check `n_residues`/`n_positive` in `compute_metrics` output — not a numerical failure. For cross-dataset evaluation (e.g., scoring the DP94 test set with a DP93-trained checkpoint), the CLI loads the checkpoint's stored validation thresholds and applies them unchanged to the new pool.

Sources: [evaluate.py](/scripts/evaluate.py#L53-L62), [evaluate.py](/scripts/evaluate.py#L130-L136), [train.py](/scripts/train.py#L158-L159), [evaluate.py](/scripts/evaluate.py#L8-L12), [evaluate.py](/scripts/evaluate.py#L218-L228)

## Where to Go Next

The natural continuation is [Paired Bootstrap Significance Test](20-paired-bootstrap-significance-test), which shows how these exact metric functions are recomputed on protein-level resamples to produce p-values, and then [Baseline Comparison Protocol](21-baseline-conversion) for how external methods are converted into the pickle format this page described (see [Baseline Comparison Protocol](21-baseline-comparison-protocol)). For context on where the scored probabilities come from, see [Task Branch Design](13-task-branch-design); for how the multi-seed mean ± SD aggregation relates to the metric summary, see [Multi-Seed Reproducibility Protocol](17-multi-seed-reproducibility-protocol); and for how the validation/test splits underlying each pool are constructed, see [Benchmark Datasets & Clustering](18-benchmark-datasets-and-clustering).
