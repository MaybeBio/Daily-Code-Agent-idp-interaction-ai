

This page documents the statistical machinery in `scripts/bootstrap_test.py`: a protein-level, paired, one-sided bootstrap procedure that answers a single question — *does FlexBind beat method B on the same test set, significantly, per task?* The test resamples **proteins** (not residues), pools residues of each replicate, recomputes the same micro-averaged metrics used everywhere else in the repo, and derives a p-value per metric per task. It is the statistical endpoint of the evaluation stack described in [Micro-Averaged Metrics](19-micro-averaged-metrics) and consumes the prediction pickles produced during [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping).

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L1-L6), [README.md](/README.md#L128-L135)

## What the Test Answers: Hypothesis and Design Rationale

The null hypothesis is "method A (FlexBind) does not outperform method B". The p-value is defined operationally, not via an asymptotic statistic: in each of N (=1000) iterations, test proteins are sampled **with replacement**, the *same* protein sample feeds *both* methods (hence "paired"), residues of the sampled proteins are pooled, and micro-averaged metrics are computed for both methods. The one-sided p-value is the fraction of iterations in which A fails to win: `p = #{metric_A − metric_B ≤ 0} / N`. Note the `≤`: ties count toward the null.

> [!TIP]
> Counting exact ties (`diff ≤ 0`) in the numerator makes the test conservative — any replicate where both methods score identically is treated as evidence *for* the null. On heavily imbalanced residue-level tasks, exact metric ties across resamples are plausible, so this choice systematically favors non-significance over false claims of superiority.

The unit of resampling is the **protein**, and this is deliberate. Residues within a protein are strongly correlated (a disordered stretch produces many consecutive positives), so residue-level resampling would shrink the effective variance and overstate significance. By sampling whole proteins and pooling their residues only *after* resampling, each protein enters a replicate as an atomic, independent unit — while the metric itself remains micro-averaged over residues, exactly matching the headline numbers reported elsewhere.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L3-L7), [evaluate.py](/scripts/evaluate.py#L3-L6)

The following diagram shows the conceptual position of the test relative to the metric definitions. The prerequisite: everything to the left of the test is *deterministic evaluation* on fixed data; the bootstrap injects a controlled resampling distribution over the **same** test proteins to ask whether the observed superiority could plausibly arise from which proteins happened to be in the test set.

```mermaid
flowchart LR
    subgraph Fixed["Deterministic evaluation (no randomness)"]
        P1["pred_a.pkl (FlexBind)\npred_b.pkl (baseline)"] --> M["Micro-averaged metrics\nAUPR · F1max · AUROC · P · R · MCC"]
        M --> O["Observed diff = A − B"]
    end
    O --> BS["Paired bootstrap\N over proteins × 1000"]
    BS --> PV["Per-metric p-value\nfraction of replicates with diff ≤ 0"]
    PV --> DEC{"p < alpha (0.05)?"}
    DEC -- "yes" --> SIG["console marker *"]
    DEC -- "no" --> NS["no marker"]
```

Two design alternatives were rejected implicitly by this codebase, and the trade-offs are worth making explicit for advanced readers:

| Design choice | What it controls for | Trade-off accepted here |
|---|---|---|
| **Paired** (same proteins for both methods) | Protein difficulty — hard sequences penalize both methods equally | Cannot reuse arbitrary independent test sets; requires ID overlap between prediction files |
| **Protein-level resampling** | Within-protein residue correlation; keeps independence assumption valid | Fewer independent units than residues → coarser, more conservative p-values |
| **One-sided (A > B)** | The exact claim made in benchmark reporting | No symmetric "A differs from B" inference; a large negative diff never yields significance |
| **Ties → null (`≤ 0`)** | Conservative significance | Understates significance when replicates produce exact metric ties |

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L1-L6), [evaluate.py](/scripts/evaluate.py#L3-L6)

## Data Contract: The Prediction Pickle Format

The test is deliberately decoupled from model inference: it consumes **pickles**, not checkpoints or FASTA files. The canonical format, written by `save_predictions()` during training/evaluation, is:

```python
{
  "tasks": [...],                                        # task name → column index
  "proteins": {id: {"prob": (L, T) float32,               # per-residue probabilities
                    "label": (L, T) int8}},               # per-residue ground truth
  "thresholds": {task: threshold},                       # F1-max threshold on the validation set
  "method": "FlexBind"                                   # optional metadata
}
```

`collect_predictions()` produces the `tasks`/`proteins` payload from a trained model, and `save_predictions()` adds the `thresholds` map before pickling. This contract is exactly what makes the significance test method-agnostic: any predictor — a web server, another tool, an ablated configuration — can participate by converting its residue-level scores into this shape, as prescribed in the baseline protocol.

Sources: [evaluate.py](/scripts/evaluate.py#L82-L111), [evaluate.py](/scripts/evaluate.py#L148-L151), [baseline_instructions.md](/baseline/baseline_instructions.md#L9-L12)

Three contract rules enforced inside the test deserve attention. First, **partial coverage is legal**: a task a baseline does not predict is filled with NaN probabilities, and the test detects any NaN in either method's probabilities for a task and returns `None`, causing the task to be skipped (the runner prints `skipped (missing predictions)`). Second, **labels must agree**: for every shared protein, the label vectors of both files must be array-equal, otherwise the run aborts with a `ValueError` — this catches test-set mismatches between the two sources rather than silently computing garbage. Third, **unlabelled residues are filtered identically to pooled evaluation**: residues with negative labels are dropped via `keep = y >= 0`, mirroring the masking convention in the pooled metric path. Protein IDs present in only one file are silently intersected out (`set(A) ∩ set(B)`), so a baseline that failed on a handful of sequences still yields a valid (slightly smaller) paired test.

> [!TIP]
> The NaN-for-missing-task convention is what lets one significance pipeline serve a heterogeneous baseline zoo — a method predicting only 2 of 4 tasks still contributes its tasks without wrapper code per method. When auditing a report, check `n_valid_iter` per metric: it also surfaces how many of the 1000 replicates were degenerate (single-class), a proxy for how thin the task's test pool is.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L56-L63), [bootstrap_test.py](/scripts/bootstrap_test.py#L42-L52), [bootstrap_test.py](/scripts/bootstrap_test.py#L107-L110), [evaluate.py](/scripts/evaluate.py#L114-L127), [baseline_instructions.md](/baseline/baseline_instructions.md#L11-L12)

The module interaction graph below shows how data and code reach the test. The prerequisite: the significance module imports its metric primitives from `evaluate.py` rather than reimplementing them, guaranteeing that a p-value is computed over *exactly* the same metric functions that produced the headline benchmark numbers.

```mermaid
flowchart LR
    subgraph Producers["Prediction producers"]
        TR["scripts/train.py\nper-seed run"] --> SP["save_predictions()"]
        EV["scripts/evaluate.py CLI\ncross-set evaluation"] --> SP
        BC["Baseline conversion\nbaseline_instructions.md §3"] --> BP["baseline .pkl\n(NaN for uncovered tasks)"]
    end
    SP --> PA["checkpoints/&lt;name&gt;/seed&lt;k&gt;/\ntest_predictions.pkl"]
    PA --> BT["scripts/bootstrap_test.py\npaired_bootstrap()"]
    BP --> BT
    MEV["scripts/evaluate.py"] -- "METRIC_NAMES\nbest_f1_threshold\nbinary_metrics" --> BT
    BT --> OUT["console table + JSON report"]
```

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L25-L28), [evaluate.py](/scripts/evaluate.py#L148-L151), [baseline_instructions.md](/baseline/baseline_instructions.md#L23-L30), [run_baselines.sh](/baseline/run_baselines.sh#L1-L15)

## Algorithm Walkthrough: `paired_bootstrap`

Per task, the function executes the following pipeline. The flowchart is the map; the numbered walkthrough gives implementation-level detail. Prerequisite for reading it: the metric names and their computation live in `evaluate.py` (`METRIC_NAMES = ["AUPR", "F1max", "AUROC", "Precision", "Recall", "MCC"]`), and the resampling is driven by a seeded `np.random.RandomState`, making every run bit-for-bit reproducible.

```mermaid
flowchart TD
    A["Load pickles A and B"] --> B["ids = sorted intersection of protein keys"]
    B --> C{"NaN in probs of either method\nfor this task?"}
    C -- "yes" --> X["return None → task skipped"]
    C -- "no" --> D["Per-protein label equality check\nnp.array_equal → ValueError on mismatch"]
    D --> E["_per_protein: extract (y, p) pairs\nkeep = y >= 0, cast prob to float64"]
    E --> F["Observed metrics on all pooled residues\nobs_a with ta, obs_b with tb"]
    F --> G["n_iter = 1000 loop:\nidx = rng.randint(0, n, size=n)\ncat residues of idx → identical y for both methods"]
    G --> H["_metrics on A and B\nwith their own thresholds"]
    H --> I{"ma − mb ≤ 0 ?"}
    I -- "yes (ties included)" --> J["worse[m] += 1"]
    I -- "no" --> K["not counted"]
    J --> L["p = worse[m] / valid[m]\nvalid[m] = replicates with finite m"]
```

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L31-L32), [bootstrap_test.py](/scripts/bootstrap_test.py#L55-L85)

**1 — Shared ID space.** `ids = sorted(set(pred_a["proteins"]) & set(pred_b["proteins"]))` establishes the paired universe. Sorting is not cosmetic: it fixes the order fed into the RNG, so `--seed 0` yields identical replicates across runs and machines.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L55-L58)

**2 — Per-protein extraction with label masking.** `_per_protein` walks the shared IDs, indexes the task column `j`, casts probabilities to `float64` (sklearn metric stability), and drops residues with negative labels. Crucially it returns **lists of per-protein arrays**, not one concatenated array — this structure is what allows a replicate to re-concatenate an arbitrary multiset of proteins in O(residues) without re-slicing the pickles.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L42-L52)

**3 — Observed point estimates.** Before any resampling, the full-test-set metrics for both methods are computed on the concatenated residues (`all_idx = np.arange(len(ids))`). These become the `A`, `B`, and `diff` fields of the report. Note the asymmetry: the *displayed* difference is the observed one, while the *p-value* is derived purely from replicate counts.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L66-L69), [bootstrap_test.py](/scripts/bootstrap_test.py#L83-L85)

**4 — The resampling loop.** Each iteration draws `len(ids)` protein indices uniformly with replacement, concatenates the label/probability lists of those proteins, and computes both methods' metrics **on the identical replicate**. There is no metric-specific bookkeeping here beyond two counters: `worse[m]` increments when `ma[m] − mb[m] ≤ 0` and `valid[m]` increments when both methods produced a finite value for metric `m`. After the loop, `p_value = worse[m] / valid[m]`, or NaN if no replicate was valid.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L71-L85)

**5 — Degenerate replicate handling.** `_metrics` returns an all-NaN dict when the replicate's pooled label vector is empty or single-class (`y.min() == y.max()`) — a real possibility when resampling small test sets with class-skewed proteins. Because both methods are evaluated on the *same* replicate label vector, degeneracy hits them symmetrically; consequently `n_valid_iter` is uniform across metrics within a task, and the p-value denominator is an honest count rather than a fixed 1000.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L31-L39), [bootstrap_test.py](/scripts/bootstrap_test.py#L74-L85)

## Metric–Threshold Coupling

The test scores six metrics, but they split into two mechanically distinct families. **Threshold-free** metrics (AUPR, AUROC, F1max) depend only on the ranking of probabilities, so a resample recomputes them from scratch (F1max via a full threshold sweep). **Threshold-dependent** metrics (Precision, Recall, MCC) are evaluated at each method's *own* pre-specified operating point, `pred["thresholds"][task]` — for FlexBind runs this is the F1-maximizing threshold selected on the **validation** set, never on test data. This per-method threshold policy is a deliberate fairness choice: forcing a common threshold would confound model quality with operating-point selection, which is precisely the confound a significance claim must avoid.

| Metric | Family | Depends on `thresholds[task]`? | Computed by | Behavior on single-class replicate |
|---|---|---|---|---|
| AUPR | Threshold-free | No | `average_precision_score` | All-NaN dict (early return) |
| AUROC | Threshold-free | No | `roc_auc_score` | All-NaN dict (early return) |
| F1max | Threshold-free (sweep) | No | `best_f1_threshold(y, p)[0]` | All-NaN dict (early return) |
| Precision | Threshold-dependent | Yes — method's own | `binary_metrics` | All-NaN dict (early return) |
| Recall | Threshold-dependent | Yes — method's own | `binary_metrics` | All-NaN dict (early return) |
| MCC | Threshold-dependent | Yes — method's own | `binary_metrics` | All-NaN dict (early return) |

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L7), [bootstrap_test.py](/scripts/bootstrap_test.py#L31-L39), [bootstrap_test.py](/scripts/bootstrap_test.py#L64), [evaluate.py](/scripts/evaluate.py#L31-L32), [evaluate.py](/scripts/evaluate.py#L42-L64), [evaluate.py](/scripts/evaluate.py#L130-L132)

Because the thresholds are carried inside each pickle, the significance test inherits the no-test-leakage guarantee of the training pipeline automatically — it never recomputes or optimizes thresholds. For baselines without validation predictions, the protocol specifies the method's default operating point instead. The deeper definition of each metric (micro-averaging semantics, the F1-sweep edge case) is covered in [Micro-Averaged Metrics](19-micro-averaged-metrics); the threshold provenance during training is covered in [Training Pipeline & Early Stopping](16-training-pipeline-and-early-stopping).

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L64), [baseline_instructions.md](/baseline/baseline_instructions.md#L27-L30)

## Running the Test: CLI, Output, and Report Schema

The CLI exposes five knobs beyond the two required pickles:

| Argument | Type | Default | Meaning |
|---|---|---|---|
| `--pred_a` | path (required) | — | FlexBind predictions pickle |
| `--pred_b` | path (required) | — | Second-best method / ablated configuration pickle |
| `--n_iter` | int | `1000` | Number of bootstrap replicates |
| `--alpha` | float | `0.05` | Significance cutoff for the console `*` marker |
| `--seed` | int | `0` | Seed for the `RandomState` driving resampling |
| `--out` | path | `None` | Optional JSON report path |

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L88-L123)

The canonical invocation, from the module docstring and the baseline wrapper:

```bash
# direct
python scripts/bootstrap_test.py --pred_a checkpoints/DP81/seed42/test_predictions.pkl \
    --pred_b baselines/DP81/DisoFLAG.pkl --out results/DP81_vs_DisoFLAG.json

# via the baseline wrapper (identical semantics, fixed defaults)
bash baseline/run_baselines.sh checkpoints/DP81/seed42/test_predictions.pkl \
    baseline/predictions/DP81/DisoFLAG.pkl
```

The wrapper simply fixes `--n_iter 1000` and derives the output path from the baseline filename (`results/<baseline>_bootstrap.json`), so the two forms produce equivalent results. Note that the test operates on **one prediction file per method** — to test a mean-over-seeds FlexBind configuration, run the test per seed and aggregate, consistent with the reporting style described in [Multi-Seed Reproducibility Protocol](17-multi-seed-reproducibility-protocol). Which test sets these pickles correspond to (DP81/DP93/DP94 and their construction) is covered in [Benchmark Datasets & Clustering](18-benchmark-datasets-and-clustering).

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L14-L16), [run_baselines.sh](/baseline/run_baselines.sh#L9-L15), [baseline_instructions.md](/baseline/baseline_instructions.md#L32-L34)

Console output is one block per task, with one line per metric; `*` marks `p < alpha`:

```
[disorder]
  AUPR       A=0.6134  B=0.5812  diff=+0.0322  p=0.0100 *
  ...
```

The JSON report mirrors the console content in a machine-readable, task → metric → statistics hierarchy:

```json
{
  "disorder": {
    "AUPR": {"A": 0.6134, "B": 0.5812, "diff": 0.0322, "p_value": 0.01, "n_valid_iter": 1000},
    "F1max": {"A": ..., "B": ..., "diff": ..., "p_value": ..., "n_valid_iter": ...},
    ...
  },
  "protein": { ... }
}
```

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L111-L118), [bootstrap_test.py](/scripts/bootstrap_test.py#L83-L85)

Two reporting subtleties matter for correct interpretation. First, significance is evaluated **per metric per task** — the code applies `alpha` independently to each of the six metrics in each of the four tasks with no family-wise correction, so a multi-metric headline claim should account for multiplicity explicitly. Second, a skipped task (NaN probabilities) is reported as `[task] skipped (missing predictions)` and is absent from the JSON, so consumers should verify task coverage rather than assume four tasks are always present.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L104-L115), [bootstrap_test.py](/scripts/bootstrap_test.py#L107-L110)

## Guardrails: Edge-Case Behavior

The implementation trades flexibility for explicit failure modes. The table consolidates every non-happy path that is visible in the code:

| Situation | Detection point | Behavior | Consequence |
|---|---|---|---|
| Task absent from method B | `main()` loop, `task not in B["tasks"]` | Task silently skipped | Task missing from report |
| NaN probabilities in either method's task column | `paired_bootstrap`, after extraction | `return None` → printed skip | No p-value emitted for that task |
| Label vectors disagree per protein | `np.array_equal` loop | `ValueError` aborts the run | Hard failure — intentional test-set mismatch guard |
| Replicate pools a single class or no residues | `_metrics` early return (all-NaN) | Iteration not counted in `valid[m]` | Denominator shrinks; `n_valid_iter` documents it |
| All replicates degenerate (`valid[m] == 0`) | Return-expression guard | `p_value = NaN` | Metric unusable, surface in JSON |
| No protein ID overlap between files | `ids` empty → `np.concatenate([])` raises | Uncaught `ValueError` from NumPy | Fails fast at the observed-metrics step |

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L104-L110), [bootstrap_test.py](/scripts/bootstrap_test.py#L59-L63), [bootstrap_test.py](/scripts/bootstrap_test.py#L31-L39), [bootstrap_test.py](/scripts/bootstrap_test.py#L83-L85)

The last row is worth flagging: the empty-overlap case is not explicitly guarded, so feeding files with disjoint protein sets surfaces a NumPy error rather than a clean message. For advanced users building automated pipelines over this script, a pre-check of `set(pred_a["proteins"]) & set(pred_b["proteins"])` before invocation is cheap insurance — and the same intersection logic doubles as documentation of how much paired data a given comparison actually rests on.

Sources: [bootstrap_test.py](/scripts/bootstrap_test.py#L56), [bootstrap_test.py](/scripts/bootstrap_test.py#L66-L69)

## Where This Fits and What to Read Next

Within the evaluation stack, this page's test is the final arbiter: pooled metrics ([Micro-Averaged Metrics](19-micro-averaged-metrics)) establish *what* was achieved, and the paired bootstrap establishes *whether the margin is real* under protein-level resampling. It is invoked as step 4 of the procedure documented in [Baseline Comparison Protocol](21-baseline-comparison-protocol), which covers the upstream work — retraining comparators with public code over the same 10 seeds, running web-server baselines, and converting every output into the pickle contract described above. A natural next step after a significant result is to inspect the ablation axis via [Configuration Reference](7-configuration-reference) — the same test harness (`--pred_b` pointing at a variant run) doubles as the significance instrument for configuration ablations, since it only ever sees two prediction pickles.
