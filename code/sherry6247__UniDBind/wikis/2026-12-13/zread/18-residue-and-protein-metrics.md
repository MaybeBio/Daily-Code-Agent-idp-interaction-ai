

UniDBind predicts DNA-binding at two correlated granularities: whether a **protein** binds DNA, and which **residues** constitute the binding interface. This page documents the evaluation framework that quantifies both — a metric-primitive layer (`metrics.py`) that computes nine standard binary-classification scores, and an orchestration layer (`evaluate_hybrid.py`) that collects predictions, aggregates them globally and per track, tunes decision thresholds, and emits tabular/JSON/per-protein artifacts. Understanding this pipeline is prerequisite to interpreting any benchmark number produced by the repository.

Sources: [metrics.py](mv_dbrpred/metrics.py#L1-L4), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L1-L5)

## The Dual-Granularity Evaluation Model

The framework treats protein-level and residue-level prediction as two independent binary-classification streams that share one metric engine. Both heads of the model emit **logits**, which are converted to probabilities via `sigmoid` before entering the metric pipeline. Residue-level probabilities are additionally filtered through a **padding mask** so that only real (non-padded) amino acids contribute to scores.

```mermaid
flowchart LR
    M[MultiViewMoEModel] -->|"prot_logits"| S1[sigmoid]
    M -->|"res_logits"| S2[sigmoid]
    S1 --> A[Accumulator]
    S2 -->|"y_res + mask"| A
    A --> P["protein_metrics() pooled"]
    A --> R["residue_metrics() pooled over masked residues"]
    A --> ST["stratified_metrics() structure vs disorder"]
    P --> B["_bin_metrics 9-score engine"]
    R --> B
    ST --> B
    B --> O[Overall + stratified report]
    B --> J[metrics_{split}.json]
```

To read this diagram: `Accumulator` is the single ingestion point during both training validation and standalone evaluation; `_bin_metrics` is the stateless scoring function invoked with three aggregation scopes (overall protein, overall residue, stratified). The same engine powers all three, guaranteeing that training-time validation numbers and standalone test numbers are computed identically.

Sources: [metrics.py](mv_dbrpred/metrics.py#L75-L114), [train.py](mv_dbrpred/train.py#L22-L57), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L36-L90)

## Core Metric Primitives: `_bin_metrics`

The function `_bin_metrics(y_true, y_prob, threshold=0.5)` is the atomic scoring unit. It binarizes predictions with `y_pred = (y_prob >= threshold)` (L44) and produces a nine-entry dictionary. Critically, the nine metrics split into two families by threshold dependence — this distinction governs how the later threshold-tuning stage operates.

| Metric | Key | Threshold-Free? | Definition & Edge Handling |
|---|---|---|---|
| AUROC | `auroc` | Yes | `roc_auc_score`; returns `None` on undefined input via `_safe_auroc` |
| AUPRC | `auprc` | Yes | `average_precision_score`; returns `None` via `_safe_auprc` |
| Accuracy | `acc` | No | `accuracy_score` |
| Balanced Accuracy | `bacc` | No | `balanced_accuracy_score` — mean of Sn and Sp, robust to imbalance |
| MCC | `mcc` | No | `matthews_corrcoef` — the target metric for threshold tuning |
| Precision | `precision` | No | `zero_division=0` avoids divide-by-zero on empty positives |
| F1 | `f1` | No | `zero_division=0` same safeguard |
| Sensitivity | `sn` | No | Recall/TPR, computed manually from confusion counts (L56–61) |
| Specificity | `sp` | No | TNR, computed manually with `0.0` fallback when denominator is zero |

The two "safe" wrappers exist because ranking metrics crash on degenerate inputs — a batch or subset containing only one class label raises `ValueError` inside scikit-learn. Returning `None` (rendered as `N/A` in reports) instead of crashing is deliberate: hybrid datasets stratified into structure/disorder tracks can easily produce single-class slices.

> [!TIP]
> The threshold parameter affects only the seven discrete metrics. AUROC and AUPRC consume raw probabilities, so they are invariant to `threshold` changes — when you see threshold sweeps in reports, ranking scores stay constant while Sn/Sp/MCC move.

Sources: [metrics.py](mv_dbrpred/metrics.py#L40-L73), [metrics.py](mv_dbrpred/metrics.py#L22-L37)

## Batch Aggregation with `Accumulator`

Because metrics must reflect the entire split rather than per-batch averages, the `Accumulator` class buffers raw labels and probabilities across batches, then computes scores in one pooled pass. It maintains two parallel stores — scalar protein values and variable-length residue arrays — plus a subset tag list for stratification.

| Method | Signature / Behavior | Notes |
|---|---|---|
| `add_protein` | Appends `y_true`, `y_prob` scalars; optionally extends `subsets` (L85–90) | Subset tags enable structure/disorder splits |
| `add_residue` | Per-sample loop: `y_true[i][valid]` where `valid = mask[i].astype(bool)` (L92–98) | **Padding positions are dropped at ingestion**, never counted |
| `protein_metrics` | Pools all buffered protein values → `_bin_metrics` (L100–107) | Returns `{}` if nothing buffered |
| `residue_metrics` | Concatenates masked per-sample arrays → `_bin_metrics` (L109–114) | Residue scores are over evaluated positions only |
| `stratified_metrics` | Splits buffer by subset tag, emits `{subset}_protein` and `{subset}_residue` entries (L116–138) | Skips subsets with no samples |

The masking design is the load-bearing detail: variable-length proteins are collated into padded tensors, but `add_residue` slices each sample down to its true length *before* storing, so downstream concatenation in `residue_metrics` never sees padding. This is also why `train.py`'s validation function (L38–45) applies `sigmoid` and the mask before calling `acc.add_residue` — the Accumulator expects probabilities and labels already aligned to valid positions.

Sources: [metrics.py](mv_dbrpred/metrics.py#L75-L114), [train.py](mv_dbrpred/train.py#L38-L50)

## Threshold Strategy: Fixed and Auto-Tuned

The framework supports two threshold regimes. By default both heads use `0.5` (`--thr_prot` / `--thr_res`, L222–223). The `--auto_thr_on_val` flag activates a two-stage regime: thresholds are grid-searched on the **validation** split, then frozen and applied to the **test** split — preventing test-set leakage into threshold selection.

```mermaid
flowchart TD
    A[Start: load checkpoint] --> B{"--auto_thr_on_val?"}
    B -->|No| F[thr_prot = 0.5, thr_res = 0.5]
    B -->|Yes| C[Run _collect_predictions on val split]
    C --> D[_best_threshold grid: 99 candidates in 0.01..0.99]
    D --> E[Select t maximizing MCC for protein head]
    E --> G[Select t maximizing MCC for residue head]
    G --> H[Freeze both thresholds]
    F --> I[Run _collect_predictions on test split]
    H --> I
    I --> J["_evaluate_from_collected → overall + stratified"]
    J --> K[Markdown table + metrics_test.json]
```

The tuner `_best_threshold` (L168–180) sweeps `np.linspace(0.01, 0.99, 99)` — 99 candidates — recomputing the full `_bin_metrics` suite at each threshold and selecting the value maximizing the requested `metric` (MCC by default). Since MCC is symmetric and robust to class imbalance, it serves as a single scalar target for both granularities; the protein and residue heads are tuned **independently**, so final JSON output records two distinct thresholds.

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L168-L180), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L281-L296), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L222-L223)

## Prediction Collection and Report Generation

Standalone evaluation runs `_collect_predictions` (L36–90): the model is set to eval mode, batches stream through with `torch.no_grad()`, and logits are converted via `torch.sigmoid` for both heads (L53, L58). Beyond feeding the `Accumulator`, this pass also retains **per-sample** residue arrays keyed by protein ID and subset — the raw material for stratified residue metrics and per-protein exports. Ordering is deterministic (`shuffle=False` in the DataLoader, L255), so per-sample indices align with the pooled protein arrays.

`_evaluate_from_collected` (L183–210) then produces the final result structure with three tiers: a `thresholds` dict recording both decision values, `overall_protein` / `overall_residue` dicts from `_bin_metrics`, and a `stratified` dict containing `{structure,disorder} × {protein,residue}` entries. The report is printed as an 11-column Markdown table (L303–311) — Subset, Level, AUROC, AUPRC, BACC, MCC, ACC, Precision, F1, Sn, Sp — with `None` values rendered as `N/A` by `_fmt4`, and saved verbatim to `metrics_{split}.json` (L315–316).

| Report Tier | Content | Threshold Applied |
|---|---|---|
| `thresholds` | `{"protein": float, "residue": float}` | — (records them) |
| `overall_protein` | 9-metric dict over all test proteins | `thr_prot` |
| `overall_residue` | 9-metric dict over all masked test residues | `thr_res` |
| `stratified` | Per-track protein and residue dicts | Both, per level |

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L36-L90), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L183-L210), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L303-L316)

## Per-Protein Prediction Export

Beyond aggregate scores, the evaluator archives every prediction for post-hoc analysis via `_save_predictions_by_subset` (L93–165). Files are organized under `out_dir/predictions/{structure|disorder}/{split}/`, following the hybrid dataset's track naming. Length validation (L119–134) guards against misaligned collection arrays before any file is written — a failed check aborts the export with a diagnostic `reason` rather than writing corrupt data.

| Artifact | Format | Contents |
|---|---|---|
| `{pid}_residue_prob.npy` | 1D `float32` | Per-residue binding probabilities (masked positions only) |
| `{pid}_residue_true.npy` | 1D `int64` | Ground-truth residue labels, aligned to the probability array |
| `protein_probs.csv` | `pid,true,prob` | One row per protein in the track |
| `residue_probs.csv` | `pid,res_index,true,prob` | One row per valid residue across the track |
| `predictions_{split}_export.json` | JSON | Written paths and per-track sample counts |

Proteins with empty IDs fall back to `sample_{i:06d}` (L144–146), keeping the export exhaustive even for anonymized entries. The export directory is a complete re-scoring substrate: any ranking metric, per-protein precision curve, or track-level analysis can be recomputed offline without rerunning the model.

Sources: [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L93-L165), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L318-L327)

## Runtime Pitfall: Silent PSSM Root Mismatch

The most dangerous failure mode in this pipeline produces no error at all. The evaluation script's own header comment states it plainly: if `--pssm_root` does not match the location used during training (recorded in `train_summary.json` / checkpoint args), `evaluate_hybrid` defaults to `data_root`, PSSM files are not found, and features degrade to **zeros** — the model still runs, metrics are computed, and results are simply wrong (L11–12 of the shell script). Always verify `pssm_root` against the checkpoint's training record before trusting any reported number.

> [!TIP]
> Ranking metrics (AUROC/AUPRC) will often *appear* only mildly degraded under this failure while thresholded metrics (MCC, F1, Sn) collapse — if you observe that asymmetry pattern in results, check feature paths first.

Sources: [run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L11-L20), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L242-L243)

## Usage Surface Summary

The metrics module has exactly two consumers, and they share identical conventions. During training, `train.py`'s `_evaluate` (L22–57) runs the `Accumulator` over the validation loader each epoch, returning `{"losses", "protein", "residue", "stratified"}` — this feeds early-stopping decisions. Standalone evaluation (`evaluate_hybrid.py`) extends the same primitives with threshold tuning and artifact export. The command-line contract for standalone runs is fixed by `run_evalute_hybrid.sh`: checkpoint, data root, PSSM root, split, output directory, and matching expert count (`--num_experts 14` in the shipped script).

| Parameter | Default | Role in Metrics |
|---|---|---|
| `--thr_prot` / `--thr_res` | `0.5` | Fixed decision thresholds per level |
| `--auto_thr_on_val` | off | MCC-optimal thresholds tuned on validation split |
| `--split` | `test` | Which dataset partition to score |
| `--batch_size` | `8` (script uses `4`) | Inference batching; does not affect pooled scores |
| `--num_experts` | `4` (script uses `14`) | Must match checkpoint architecture |

Sources: [train.py](mv_dbrpred/train.py#L22-L57), [evaluate_hybrid.py](mv_dbrpred/evaluate_hybrid.py#L212-L233), [run_evalute_hybrid.sh](scripts/run_evalute_hybrid.sh#L13-L20)

## Where To Go Next

The stratification mechanism documented here (`stratified_metrics` and the `structure`/`disorder` subsets) is the foundation for cross-track benchmark analysis — see [Stratified Cross-Track Evaluation](19-stratified-cross-track-evaluation) for how track-level comparisons are constructed and interpreted. For how these metrics feed model selection during training, continue to [Training Loop And Optimization](17-training-loop-and-optimization). The dataset partition and mask semantics consumed by `add_residue` are detailed in [Dataset Loader Internals](20-dataset-loader-internals), and the full CLI surface for evaluation runs is catalogued in [Configuration And Scripts Reference](21-configuration-and-scripts-reference).