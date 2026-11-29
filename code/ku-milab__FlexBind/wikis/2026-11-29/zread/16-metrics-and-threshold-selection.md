

FlexBind evaluates four residue-level tasks — disorder and protein-, RNA-, and DNA-binding — under a deliberately two-tier scoring policy. **Threshold-free** metrics (AUPR, F1max, AUROC) summarize ranking quality across every possible cutoff, while **operating-point** metrics (Precision, Recall, MCC) are anchored to a single cutoff that is frozen on the validation set before any test residue is inspected. This page dissects the metric implementations in `scripts/evaluate.py`, the leakage-free threshold protocol embedded in `scripts/train.py`, and how checkpoints carry thresholds into inference via `scripts/predict.py`. Statistical significance testing over these outputs is covered separately in [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing).

Sources: [evaluate.py](scripts/evaluate.py#L1-L13)

## The Two-Tier Metric Taxonomy

All six reported metrics are **micro-averaged**: residues from every protein in the evaluated set are pooled into one flat vector per task, so metrics reflect residue-level performance rather than per-protein averages. The module policy is explicit — Precision, Recall, and MCC are computed "at a pre-specified operating point: the threshold that maximised F1 on the *validation* set (no test data used for threshold tuning)" [evaluate.py](scripts/evaluate.py#L3-L6). This yields two tiers with different data dependencies:

```mermaid
flowchart LR
    subgraph TF["Tier 1 - threshold-free"]
        AUPR["AUPR"] --- F1M["F1max"] --- AUC["AUROC"]
    end
    subgraph OP["Tier 2 - operating point"]
        P["Precision"] --- R["Recall"] --- MCC["MCC"]
    end
    VAL[("validation residues")] -->|"F1 sweep freezes threshold"| OP
    TEST[("test residues")] --> TF
    TEST -->|"threshold frozen from val"| OP
```

The tier design resolves a subtle tension: F1max on the test set is *not* the F1 you would get by applying any fixed threshold — it is a sweep optimum computed on test data, which is legitimate because it is a threshold-free summary. Operating-point metrics, by contrast, never touch test data during tuning.

| Metric | Tier | Threshold dependency | Computation | Guarded degenerate case |
|---|---|---|---|---|
| AUPR | Threshold-free | None | `average_precision_score` on pooled residues | `NaN` if one class only |
| AUROC | Threshold-free | None | `roc_auc_score` on pooled residues | `NaN` if one class only |
| F1max | Threshold-free | Max over full sweep | `best_f1_threshold` (argmax F1 on PR curve) | `NaN`, sweep returns threshold 0.5 |
| Precision | Operating point | Validation-selected | Confusion counts in `binary_metrics` | `0.0` if TP+FP = 0 |
| Recall | Operating point | Validation-selected | Confusion counts in `binary_metrics` | `0.0` if TP+FN = 0 |
| MCC | Operating point | Validation-selected | Matthews formula in `binary_metrics` | `0.0` if denominator is 0 |

Sources: [evaluate.py](scripts/evaluate.py#L31-L32), [evaluate.py](scripts/evaluate.py#L42-L49), [evaluate.py](scripts/evaluate.py#L52-L64), [evaluate.py](scripts/evaluate.py#L67-L76)

## Micro-Averaging: Pooling Residues Across Proteins

The `pooled()` function is the substrate for every metric. It iterates over protein records — each holding a `(L, T)` probability matrix and label matrix from `collect_predictions` — selects the column for the requested task, and concatenates all residues across proteins into single `(N,)` label and probability vectors. Residues whose label is negative (padded or unlabelled positions) are filtered out by `keep = y >= 0` before pooling, and an empty selection returns empty arrays so downstream guards can fire cleanly.

Sources: [evaluate.py](scripts/evaluate.py#L82-L111), [evaluate.py](scripts/evaluate.py#L114-L127)

`compute_metrics()` wraps pooling with three defenses. First, `_has_both_classes` checks that the pooled labels contain both positive and negative examples; a single-class set would make ranking metrics undefined, so AUPR, AUROC, and F1max are set to `NaN` rather than crashing. Second, the returned dictionary always records context (`n_residues`, `n_positive`, and the threshold used), which makes every `metrics.json` self-describing. Third, `evaluate_predictions()` applies `thresholds.get(t, 0.5)`, so a missing per-task threshold degrades to a 0.5 default rather than a `KeyError`.

Sources: [evaluate.py](scripts/evaluate.py#L38-L39), [evaluate.py](scripts/evaluate.py#L67-L76), [evaluate.py](scripts/evaluate.py#L135-L136)

## Sweep Mechanics and Confusion-Matrix Metrics

`best_f1_threshold()` implements the threshold sweep via scikit-learn's `precision_recall_curve`. The F1 at each candidate cutoff is `2·P·R / (P + R + 1e-12)` — the epsilon prevents division by zero at degenerate curve points. One detail matters for correctness: sklearn's returned arrays pair `TH[i]` with `(P[i], R[i])` for all but the last point, and the final curve point (P = 1, R = 0) has **no associated threshold**, so the sweep slices `P[:-1]` and `R[:-1]` before taking `np.nanargmax`. The function returns both the sweep maximum (F1max) and the cutoff that achieved it.

Sources: [evaluate.py](scripts/evaluate.py#L42-L49)

`binary_metrics()` converts a frozen cutoff into a confusion matrix with the inclusive rule `pred = (y_prob >= threshold)`, then derives Precision, Recall, and MCC. The MCC uses the standard Matthews formula `(TP·TN − FP·FN) / √((TP+FP)(TP+FN)(TN+FP)(TN+FN))`, which is robust to the heavy class imbalance typical of binding-residue data; each denominator is guarded so empty prediction or label sets yield `0.0` instead of `inf`/`NaN`. The raw counts (TP/FP/FN/TN) are also returned, which downstream consumers can re-aggregate without re-running the model.

Sources: [evaluate.py](scripts/evaluate.py#L52-L64)

> [!TIP]
> **F1max ≠ F1 at the operating threshold.** F1max reported on a test set comes from a sweep performed on that test set (valid because it is threshold-free). The Precision/Recall pair in the same table comes from the *validation-frozen* cutoff. Never reconstruct "F1" by recombining the reported Precision and Recall — you would get a third, undocumented operating point.

## The Validation-Selected Threshold Protocol

`select_thresholds()` is the single source of operating cutoffs: for each task it pools validation residues and extracts the F1-argmax threshold from `best_f1_threshold()`. The docstring enforces the protocol — thresholds are "to be computed on the validation set". Because thresholds are selected per task independently, each of the four tasks gets its own cutoff reflecting its own calibration.

Sources: [evaluate.py](scripts/evaluate.py#L130-L132)

The lifecycle in `train.py` is strictly ordered. After early stopping selects the best epoch by **validation mean AUPR** (the same metric doubles as the model-selection criterion), the best checkpoint is reloaded, validation predictions are re-collected, thresholds are frozen via `select_thresholds`, and — critically — `ckpt["thresholds"]` is written back into `best.pt` on disk. Only then is the test loader evaluated through `evaluate_predictions()` at those frozen thresholds, with the threshold dict persisted into `results.json` alongside the test metrics. Test data never participates in cutoff selection.

Sources: [train.py](scripts/train.py#L106-L128), [train.py](scripts/train.py#L130-L149), [train.py](scripts/train.py#L1-L15)

```mermaid
flowchart TD
    A["Training loop"] -->|"early stop on val mean AUPR"| B["Best checkpoint saved"]
    B --> C["Reload best weights"]
    C --> D["collect_predictions on validation set"]
    D --> E["select_thresholds - per-task F1 sweep"]
    E --> F["Thresholds embedded into best.pt"]
    F --> G["evaluate.py - test Precision, Recall, MCC at frozen thresholds"]
    F --> H["predict.py - pred = p >= threshold per residue"]
    F --> I["predictions.pkl - probabilities plus thresholds persisted"]
    G --> J["metrics.json and console table"]
    I --> K["bootstrap_test.py - each method keeps its own thresholds"]
```

Sources: [evaluate.py](scripts/evaluate.py#L82-L111), [train.py](scripts/train.py#L112-L114)

Because the protocol runs inside `run_seed`, **each seed run re-selects its own thresholds** from its own validation predictions, and `summarize()` later aggregates the resulting per-seed test metrics into mean ± SD. Threshold variance across seeds is therefore part of the reported uncertainty rather than a hidden constant. The full repeated-seed design is detailed in [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol).

Sources: [train.py](scripts/train.py#L144-L149), [train.py](scripts/train.py#L152-L167)

## Threshold Persistence and Inference

The checkpoint is the medium that transports thresholds from training to every consumer. `load_flexbind()` detects the checkpoint dict format written by `train.py`, extracts `thresholds` alongside `model_state`, and returns `(model, thresholds)` — or `None` for bare state dicts. Both consumers degrade gracefully when thresholds are absent: the `evaluate.py` CLI logs "Checkpoint has no validation thresholds; falling back to 0.5" and substitutes `{task: 0.5}`, while `predict.py` applies the same fallback via `thresholds or {t: 0.5 for t in TASKS}`.

Sources: [evaluate.py](scripts/evaluate.py#L190-L201), [evaluate.py](scripts/evaluate.py#L218-L222), [predict.py](scripts/predict.py#L52-L53)

Inference applies the same inclusive rule as evaluation: for each residue, `pred_<task> = int(p_<task> >= thresholds[task])`. The output TSV carries both evidence and decision per position — the four probabilities (`p_<task>` ×4) plus the four binarized predictions (`pred_<task>` ×4) — so users can re-threshold without re-running the model. Module interactions tie together as follows:

```mermaid
flowchart LR
    subgraph LIB["scripts/evaluate.py - shared evaluation library"]
        BT["best_f1_threshold"]
        BM["binary_metrics"]
        ST["select_thresholds"]
        EP["evaluate_predictions"]
        LF["load_flexbind"]
    end
    TR["train.py"] -->|"validation predictions"| ST
    ST -->|"per-task thresholds"| CK[("best.pt")]
    CK --> LF
    EV["evaluate.py CLI"] --> LF
    LF --> EP --> MJ["metrics.json"]
    PR["predict.py"] --> LF
    PR --> TSV["TSV - pred = p >= threshold"]
    BS["bootstrap_test.py"] -->|"pred thresholds"| CK
    BS --> BT
    BS --> BM
```

Sources: [predict.py](scripts/predict.py#L1-L10), [predict.py](scripts/predict.py#L66-L74)

> [!TIP]
> **Thresholds are per-task and per-seed, and the comparison rule is inclusive (`>=`).** Every `best.pt` embeds its own cutoff dictionary; replicating binary predictions outside the pipeline must match the exact `prob >= threshold` boundary condition and the correct seed's checkpoint, or reported Precision/Recall/MCC will silently diverge.

## Evaluation Artifacts and Reproducibility

Each evaluation stage writes self-contained artifacts. The richest is `predictions.pkl` (written by `save_predictions` for both the training pipeline's `test_predictions.pkl` and the standalone CLI's `predictions.pkl`): it merges the per-protein probability/label records with the `thresholds` dict and a `method` tag, making the file a complete, re-analyzable record of a run. Numeric reporting flows through `metrics.json` (per-task metric dicts including confusion counts) and the aligned console table from `format_table()`, while `--plot` optionally renders per-task PR curves — matplotlib is an optional dependency, and absence triggers a skip with a log message rather than failure.

| Artifact | Producer | Contents | Consumer |
|---|---|---|---|
| `best.pt` | `train.py` | `model_state`, `model_config`, `thresholds` | `load_flexbind` → `evaluate.py`, `predict.py` |
| `results.json` (per seed) | `train.py` | thresholds, test metrics, training history | `summarize` → `summary.json` |
| `summary.json` | `train.py` | per-task mean ± SD for all six metrics over seeds | cross-seed reporting |
| `test_predictions.pkl` / `predictions.pkl` | `train.py` / `evaluate.py` | per-protein `prob` (L,T), `label` (L,T), `thresholds`, `method` | `bootstrap_test.py` |
| `metrics.json` | `evaluate.py` CLI | per-task metrics + `n_residues`, `n_positive`, threshold | user inspection |
| `pr_<task>.png` | `evaluate.py --plot` | PR curves with AUPR annotation | user inspection |
| `predictions.tsv` | `predict.py` | id, 1-based position, residue, `p_<task>` ×4, `pred_<task>` ×4 | downstream users |

Sources: [evaluate.py](scripts/evaluate.py#L148-L151), [evaluate.py](scripts/evaluate.py#L154-L158), [evaluate.py](scripts/evaluate.py#L161-L184), [evaluate.py](scripts/evaluate.py#L228-L235), [train.py](scripts/train.py#L138-L147), [predict.py](scripts/predict.py#L55-L74)

## Boundary with Significance Testing

The predictions pickle is also the handshake point with the statistics layer. `bootstrap_test.py` reads each method's pickle and — deliberately — uses **each method's own embedded threshold** (`pred_a["thresholds"][task]` vs `pred_b["thresholds"][task]`) when computing threshold-dependent metrics per bootstrap resample, as documented in its module header. This design means significance testing evaluates each method at its own honest operating point rather than forcing a shared cutoff; the resampling protocol itself is the subject of the next page.

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L1-L12), [bootstrap_test.py](scripts/bootstrap_test.py#L64-L69)

## Where to Go Next

To understand how per-seed variance from threshold selection feeds the reported mean ± SD, continue with [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol). For how `predictions.pkl` files are compared across methods and the one-sided p-value construction, see [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing). To inspect exactly what else lives inside a checkpoint beyond `thresholds`, read [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation); the knobs governing early stopping patience that determine *which* epoch's model gets its thresholds frozen are documented in [Configuration Reference](15-configuration-reference).