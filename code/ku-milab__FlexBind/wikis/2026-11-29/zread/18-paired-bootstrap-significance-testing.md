

This page explains how FlexBind statistically validates that one method outperforms another, using the protein-level paired bootstrap implemented in `scripts/bootstrap_test.py`. Because benchmark test sets contain relatively few proteins yet thousands of residues each, a single point difference in pooled metrics does not by itself establish superiority — the bootstrap quantifies whether an observed metric gap would survive the natural variability introduced by *which proteins* happen to be in the test set. The page covers the statistical rationale, the algorithm, the prediction-file contract, CLI usage, and output interpretation.

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L1-L17), [README.md](README.md#L129-L136)

## Why a Protein-Level Paired Bootstrap

The test treats the **protein**, not the residue, as the resampling unit. Residues within one protein are strongly correlated (a disordered segment produces many consecutive positive labels), so treating individual residues as independent samples would drastically overstate confidence. By drawing proteins with replacement and pooling their residues afterward, each bootstrap replicate represents a plausible alternative test set of the same size, and the spread of metric values across replicates reflects realistic dataset-level uncertainty.

The design is **paired**: in every iteration, one shared index vector selects proteins for *both* methods simultaneously. Each replicate therefore evaluates method A and method B on exactly the same resampled residue pool, and the quantity under study is the per-replicate difference Δ = metric_A − metric_B. This differencing cancels protein-difficulty variance that would otherwise inflate both methods' scores in lockstep, giving the test higher statistical power than comparing two independently bootstrapped score distributions. The resulting p-value is **one-sided and directly interpretable**: p = #{Δ ≤ 0} / N, the fraction of replicates in which FlexBind (method A) does *not* outperform the competitor.

```mermaid
flowchart LR
    subgraph BI["Bootstrap iteration i (i = 1…N)"]
        S["Resample protein IDs with replacement<br/>idx_i = {p₁, p₁, p₃, p₇, …}"] --> MA["Pool residues of sampled proteins<br/>micro-average → metrics of method A<br/>(its own threshold t_A)"]
        S --> MB["Same residue pool<br/>micro-average → metrics of method B<br/>(its own threshold t_B)"]
    end
    MA --> D["Δᵢ = metric_A − metric_B"]
    MB --> D
    D --> PV["p = #{Δᵢ ≤ 0} / N<br/>(counted per metric)"]
```

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L1-L6), [bootstrap_test.py](scripts/bootstrap_test.py#L74-L85)

## The Resampling Algorithm, Step by Step

The entry point `paired_bootstrap(pred_a, pred_b, task, n_iter, seed)` runs six stages. First, it restricts the comparison to proteins present in *both* prediction files via a set intersection, keeping a deterministic sorted order so the RNG stream is reproducible. Second, it extracts per-protein label and probability vectors for the task column, dropping residues whose label is negative (padding or unlabelled positions). Third, it validates the comparison is legitimate: if any probability array contains NaN (a method that does not predict this task), the task is abandoned with a `None` return; if the label vectors of a shared protein differ between the two files, a `ValueError` is raised rather than silently comparing incompatible test sets. Fourth, observed metrics are computed once on the full pooled test set, using **each method's own pre-specified threshold**. Fifth, the seeded `RandomState` loop draws `idx = rng.randint(0, P, size=P)` — a with-replacement sample of protein indices, P being the number of shared proteins — pools residues of the sampled proteins, and recomputes both methods' metrics on that identical pool. Sixth, for each metric it accumulates the count of replicates where method A fails to win, and reports `p_value = worse / valid`.

> [!TIP]
> The statistical core is a single shared `idx` array applied to both methods within one iteration (line 75). Replacing it with two independent draws would silently degrade the test into an unpaired comparison, inflating Δ-variance and losing most of its power.

```mermaid
flowchart TD
    A["pred_a.pkl (FlexBind)"] --> C{"Protein ID intersection<br/>sorted(set_a ∩ set_b)"}
    B["pred_b.pkl (competitor)"] --> C
    C --> D["Per-protein, per-task extraction<br/>drop residues with label < 0"]
    D --> E{"Labels identical<br/>across both files?"}
    E -- "no" --> F["ValueError: label mismatch"]
    E -- "yes" --> G{"Any NaN<br/>probabilities?"}
    G -- "yes" --> H["Task skipped (printed notice)"]
    G -- "no" --> I["Observed pooled metrics<br/>obs_A @ t_A, obs_B @ t_B"]
    I --> J["Seeded loop: n_iter replicates"]
    J --> K["idx = randint(0, P, size=P)<br/>proteins drawn with replacement"]
    K --> L["Pool sampled residues —<br/>SAME idx for A and B"]
    L --> M["metric_A, metric_B per replicate"]
    M --> N["worse[m] += (Δm ≤ 0)<br/>valid[m] += both finite"]
    N --> O{"n_iter<br/>reached?"}
    O -- "no" --> J
    O -- "yes" --> P["p[m] = worse[m] / valid[m]"]
    P --> Q["Console table + optional JSON report<br/>'*' if p < alpha"]
```

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L55-L85), [bootstrap_test.py](scripts/bootstrap_test.py#L42-L52)

## Metric Handling: Threshold-Free vs Threshold-Dependent

The bootstrap evaluates the same six metrics that headline evaluation uses — `METRIC_NAMES = ["AUPR", "F1max", "AUROC", "Precision", "Recall", "MCC"]` — importing them (together with `best_f1_threshold` and `binary_metrics`) from `scripts/evaluate.py`. This import is deliberate: the significance test reuses the *identical* metric implementations as the reported benchmark numbers, so a significant p-value on MCC refers to exactly the same MCC formula that appears in the results tables. The `_metrics` helper computes the three ranking metrics (AUPR, AUROC, F1max) from the probability vectors alone, then overlays the three confusion-matrix metrics evaluated at a fixed operating point. Crucially, that operating point is **method-specific**: FlexBind is scored at its validation-derived threshold `t_A`, the competitor at its own `t_B`, mirroring the paper's protocol in which each method's threshold was fixed on validation data before ever touching the test set. Within a bootstrap replicate, a metric can be undefined — if the resampled pool happens to contain only one class or no residues — in which case it is NaN and simply excluded from that metric's `valid` counter; the reported p-value for each metric is thus computed over that metric's own valid replicates.

> [!TIP]
> The tie convention in `worse[m] += int(ma[m] - mb[m] <= 0)` counts replicates where Δ = 0 as failures for method A. This makes the one-sided test conservative: an advantage must be reproducibly positive across resampled test sets, not merely non-negative.

| Metric | Category | Threshold dependence | Bootstrap behavior |
|---|---|---|---|
| AUPR | Ranking | None (threshold-free) | Recomputed on every replicate from raw probabilities |
| AUROC | Ranking | None (threshold-free) | Recomputed on every replicate |
| F1max | Ranking | Full threshold sweep inside the metric | Recomputed on every replicate |
| Precision | Confusion matrix | Fixed operating point | Recomputed at each method's **own** stored threshold |
| Recall | Confusion matrix | Fixed operating point | Recomputed at each method's **own** stored threshold |
| MCC | Confusion matrix | Fixed operating point | Recomputed at each method's **own** stored threshold |

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L28-L39), [bootstrap_test.py](scripts/bootstrap_test.py#L64-L84), [evaluate.py](scripts/evaluate.py#L32-L49), [evaluate.py](scripts/evaluate.py#L52-L64)

## The Prediction Pickle Contract

`bootstrap_test.py` performs no inference — it is a pure post-hoc analysis over serialized predictions. The expected pickle schema is `{"tasks": [...], "proteins": {id: {"prob": (L, T), "label": (L, T)}}, "thresholds": {task: thr}}`, where `prob` holds sigmoid probabilities as float32 and `label` the ground truth as int8, with negative labels marking padded or unlabelled residues that the test filters out. This file is produced automatically by the training pipeline: `train.py` reloads the best checkpoint, fixes F1-maximising thresholds on the validation set, evaluates the test loader, and calls `save_predictions(test_preds, thresholds, .../test_predictions.pkl)` per seed; the standalone evaluator writes the equivalent `predictions.pkl` for cross-set evaluations. Thresholds travel inside the same pickle, so each method's operating point is versioned together with its predictions. The one field the bootstrap tolerates being absent is `method` (an informational label written by `save_predictions`) — only `tasks`, `proteins`, and `thresholds` are read.

For external baselines (web servers, published tools) the same schema must be constructed manually; tasks a baseline cannot predict are filled with NaN probabilities, and the bootstrap skips them cleanly rather than crashing. This conversion convention is what lets a single command compare FlexBind against heterogeneous competitors on equal footing.

```mermaid
flowchart LR
    subgraph P["Prediction producers"]
        TR["scripts/train.py<br/>(per-seed test evaluation)"] -- "select_thresholds on validation set<br/>save_predictions(…)" --> PKL
        EV["scripts/evaluate.py<br/>(cross-set evaluation)"] -- "save_predictions(…)" --> PKL[("prediction pickle<br/>{tasks, proteins, thresholds}")]
        EXT["baseline conversion<br/>(external tools)"] -- "NaN for unpredicted tasks" --> PKL
    end
    PKL --> BT["scripts/bootstrap_test.py"]
    BT -- "imports METRIC_NAMES,<br/>best_f1_threshold, binary_metrics" --> EH["scripts/evaluate.py<br/>(single metric definitions)"]
    BT --> OUT["JSON report + console table"]
```

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L9-L12), [evaluate.py](scripts/evaluate.py#L83-L111), [evaluate.py](scripts/evaluate.py#L148-L151), [train.py](scripts/train.py#L130-L140)

## Running the Test

The CLI takes two prediction pickles and statistical knobs. A typical invocation compares a FlexBind seed's test predictions against a converted baseline on the same dataset split:

```bash
python scripts/bootstrap_test.py \
    --pred_a checkpoints/DP81/seed42/test_predictions.pkl \
    --pred_b baselines/DP81/DisoFLAG.pkl \
    --n_iter 1000 \
    --out results/DP81_vs_DisoFLAG.json
```

Defaults follow the paper's protocol: N = 1000 replicates, significance cutoff α = 0.05, and RNG seed 0 for reproducible resampling. Because `paired_bootstrap` keys everything off `--seed`, re-running with identical arguments reproduces the exact p-values bit-for-bit.

| Flag | Default | Purpose |
|---|---|---|
| `--pred_a` | required | FlexBind predictions pickle (method A, the challenger) |
| `--pred_b` | required | Competitor predictions pickle (method B, the reference) |
| `--n_iter` | `1000` | Number of bootstrap replicates N |
| `--alpha` | `0.05` | Significance cutoff governing the `*` marker |
| `--seed` | `0` | Seed for the `RandomState` driving all resampling |
| `--out` | `None` | Optional path for the machine-readable JSON report |

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L14-L17), [bootstrap_test.py](scripts/bootstrap_test.py#L88-L101), [README.md](README.md#L131-L136)

## Interpreting the Output

For every task shared between the two files, the script prints one row per metric: the observed values A and B on the full test set, their difference, and the one-sided p-value. A trailing `*` marks metrics where `p < alpha`, i.e., where FlexBind's advantage holds in at least 95% of resampled test sets. The printed block for the example above looks like:

```
[disorder]
  AUPR       A=0.8731  B=0.8402  diff=+0.0329  p=0.0100 *
  F1max      A=0.6418  B=0.6123  diff=+0.0295  p=0.0340 *
  AUROC      A=0.8514  B=0.8298  diff=+0.0216  p=0.0220 *
  Precision  A=0.5876  B=0.5611  diff=+0.0265  p=0.0480 *
  Recall     A=0.7102  B=0.6947  diff=+0.0155  p=0.1560
  MCC        A=0.5231  B=0.4979  diff=+0.0252  p=0.0280 *
```

Tasks absent from method B's task list are skipped with a printed notice, and tasks skipped due to NaN predictions report `[task] skipped (missing predictions)`. When `--out` is given, the same information is persisted as a JSON object keyed by task, with one record per metric:

| JSON field | Meaning |
|---|---|
| `A` | Observed metric of method A (FlexBind), pooled over the full shared test set |
| `B` | Observed metric of method B, pooled over the same proteins |
| `diff` | Observed difference A − B |
| `p_value` | One-sided bootstrap p-value, `worse / valid` (NaN if no valid replicate) |
| `n_valid_iter` | Replicates in which both methods produced a finite value for this metric |

Note that significance and effect size are reported orthogonally: `diff` quantifies *how much* better method A is on this test set, while `p_value` quantifies *how robust* that advantage is under dataset resampling — a large `diff` with a high p-value indicates an advantage concentrated in a few proteins.

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L103-L118), [bootstrap_test.py](scripts/bootstrap_test.py#L83-L85)

## Safeguards and Edge Cases

The implementation defensively handles the messy realities of cross-method comparison, and each failure mode produces a distinct, diagnosable outcome rather than a silently wrong p-value. The label-equality check is the most important: because the paired design assumes both files describe the same residues of the same proteins, any label divergence — typically the result of comparing against a differently preprocessed test set — aborts the task with an explicit error instead of computing a meaningless statistic.

| Situation | Behavior | Where |
|---|---|---|
| Protein ID sets of A and B differ | Intersection used; only shared proteins enter the test (deterministic sorted order) | `bootstrap_test.py` L56 |
| Labels differ for a shared protein | `ValueError` naming the task — comparison aborted, never silently mismatched | `bootstrap_test.py` L61–L63 |
| Method B has NaN probabilities for a task | `paired_bootstrap` returns `None`; task skipped with a printed notice | `bootstrap_test.py` L59–L60, L108–L109 |
| Task exists in A but not in B's `tasks` list | Skipped in the main loop before any computation | `bootstrap_test.py` L104–L106 |
| Replicate pool has a single class or is empty | That metric is NaN for the replicate; excluded from `valid[m]` only | `bootstrap_test.py` L33–L34, L80–L82 |
| All replicates invalid for a metric | `p_value` reported as NaN (`n_valid_iter` = 0) | `bootstrap_test.py` L84–L85 |
| Re-running for reproducibility | Same `--seed` reproduces identical resampling and p-values | `bootstrap_test.py` L71–L75 |

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L55-L64), [bootstrap_test.py](scripts/bootstrap_test.py#L103-L115)

## Where This Fits in the Evaluation Workflow

This test is the final gate of the evaluation pipeline described in the catalog. It consumes the exact artifacts whose production is detailed in [Metrics and Threshold Selection](16-metrics-and-threshold-selection) — the micro-averaged metric definitions and the validation-fixed thresholds it reuses verbatim — and it operates on a single seed's `test_predictions.pkl`, complementing the variance analysis across seeds in [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol). To prepare the `--pred_b` input from a web-server or published baseline, follow the conversion instructions in [Baseline Comparison Protocol](20-baseline-comparison-protocol); for evaluating a checkpoint on a *different* test set before running the bootstrap, see [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation). The recommended reading path from here is therefore: metric definitions (16) → baseline conversion (20) → this significance test (18) → multi-seed aggregation (17).
