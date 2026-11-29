
This page documents how FlexBind is compared against published baselines under strictly equal conditions: which methods are compared, the two-track training regimen, the unified prediction format every method must adopt, and the paired significance harness that turns raw score files into statistically defensible claims. The protocol's defining property is that **a single evaluation code path** — `scripts/evaluate.py` and `scripts/bootstrap_test.py` — processes FlexBind and every baseline identically, eliminating tooling differences as a confound.

## Design Principle: One Evaluation Path for Every Method
All baselines are evaluated on the same DP81, DP93, and DP94 test sets as FlexBind, with identical test proteins, identical label definitions, and identical metric computation delegated to `scripts/evaluate.py`. Nothing about the test material or scoring changes when the method being scored changes — only the source of the per-residue probabilities does. This is the foundational invariant of the comparison: any observed performance delta is attributable to the method, not to evaluation drift.

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L1-L4), [evaluate.py](scripts/evaluate.py#L1-L13)

## The Compared Baselines
The comparison covers two task families that mirror FlexBind's multi-task head. The binding-residue baselines predict protein-, RNA-, and DNA-binding positions directly, while the IDR-identification baselines address the disorder task that FlexBind jointly predicts. Note that DisoFLAG and flDPnn appear in both rows — they are the only baselines spanning all four tasks, which makes them natural candidates for the "second-best method" in significance testing.

| Purpose | Methods |
|---|---|
| Protein/RNA/DNA-binding residues | DeepDISOBind, DisoRDPbind, MTDsite, ProNA2020, DisoFLAG, flDPnn |
| IDR identification | DisoFLAG, flDPnn, SPOT-Disorder2, SPOT-Disorder-Single, ESpritz, AUCpreD, IUPred3, DisoMine, MobiDB-lite |

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L6-L11)

## Two-Track Training Regimen
The protocol distinguishes baselines by what can be honestly measured about them, and this distinction drives how their results are reported. **Track A (public training code)**: methods whose training pipeline is reproducible are re-trained from scratch on FlexBind's own training splits and evaluated over the same 10 random seeds configured at `configs/default_config.yaml → random_seeds`, with results reported as mean ± SD — putting them on exactly the same variance footing as FlexBind. **Track B (web servers only)**: methods available solely as released predictors or web services are run once through their official interfaces and reported as single-run results, since repeated sampling of their internal randomness is not possible.

| Dimension | Track A: Re-trained | Track B: Web server |
|---|---|---|
| Training data | FlexBind training splits (identical) | Method's original training data |
| Random seeds | Same 10 seeds as FlexBind → mean ± SD | Single run |
| Threshold policy | F1-max on the shared validation set | Method's default operating point |
| Variance statement | Yes (± SD) | No |

```mermaid
flowchart TD
    A["Baseline method"] --> B{"Public training<br/>code available?"}
    B -- "Yes" --> C["Re-train from scratch on<br/>FlexBind training splits"]
    C --> D["Evaluate over the same<br/>10 seeds → mean ± SD"]
    B -- "No" --> E["Run through official<br/>web server / predictor"]
    D --> F["Convert to FlexBind<br/>prediction format (.pkl)"]
    E --> F
    F --> G["scripts/evaluate.py<br/>shared per-task metrics"]
    F --> H["scripts/bootstrap_test.py<br/>paired significance vs FlexBind"]
```

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L13-L19), [default_config.yaml](configs/default_config.yaml#L1-L4)

## The Unified Prediction Format
Before any scoring or significance testing, every baseline's residue-level scores must be converted to the FlexBind prediction format so the same metric and significance code can consume them unchanged. This is a pickle containing the task list, per-protein probability and label matrices, thresholds, and a method name — the exact structure `scripts/save_predictions` writes for FlexBind itself.

```python
{
  "tasks": ["disorder", "protein", "rna", "dna"],
  "proteins": {"<id>": {"prob": np.ndarray (L, 4),     # NaN for tasks the method does not predict
                        "label": np.ndarray (L, 4)}},  # same labels as the test set
  "thresholds": {"disorder": t1, "protein": t2, "rna": t3, "dna": t4},
  "method": "<name>"
}
```

Two conversion rules deserve attention. **Partial-task coverage is legal**: probabilities for tasks a baseline does not predict are filled with NaN and are silently skipped downstream, so single-purpose baselines (e.g., a disorder-only predictor) participate only in the tasks they can actually score. **Thresholds follow the track**: re-trained methods use the F1-maximising threshold computed on the validation set (via `select_thresholds`, which is explicitly documented as validation-only), while web-server methods use their own default operating point — no test data is ever consulted for threshold tuning, for FlexBind or for any baseline.

| Field | Type / Shape | Conversion rule |
|---|---|---|
| `tasks` | `list[str]` | FlexBind's 4-task ordering |
| `proteins[id]["prob"]` | `(L, 4)` float | NaN where the method has no predictor |
| `proteins[id]["label"]` | `(L, 4)` int | Copied verbatim from the test set |
| `thresholds` | `dict[task → float]` | Validation F1-max (Track A) or method default (Track B) |
| `method` | `str` | Baseline name, stored for provenance |

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L20-L33), [evaluate.py](scripts/evaluate.py#L130-L136), [evaluate.py](scripts/evaluate.py#L148-L151)

## Shared Evaluation Code: Module Interaction
The protocol's fairness guarantee is enforced structurally, not procedurally: `bootstrap_test.py` imports `METRIC_NAMES`, `best_f1_threshold`, and `binary_metrics` directly from `scripts/evaluate.py` — the same functions that score FlexBind. There is no second implementation of a metric anywhere in the baseline path, so metric definitions (micro-averaged AUPR, F1max, AUROC, plus Precision/Recall/MCC at the pre-specified operating point) are identical by construction. The metric taxonomy itself is detailed on [Metrics and Threshold Selection](16-metrics-and-threshold-selection).

```mermaid
flowchart LR
    subgraph baseline ["Baseline conversion (one-off)"]
        RAW["Raw baseline scores<br/>(web server output / re-trained model)"] --> CVT["Converter → FlexBind pickle"]
    end
    CVT --> EV["scripts/evaluate.py<br/>best_f1_threshold · binary_metrics · METRIC_NAMES"]
    EV --> BS["scripts/bootstrap_test.py<br/>paired_bootstrap()"]
    FB["FlexBind test_predictions.pkl"] --> BS
    BS --> OUT["JSON report<br/>diff + p-value per task × metric"]
```

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L25-L28), [evaluate.py](scripts/evaluate.py#L32-L32), [evaluate.py](scripts/evaluate.py#L3-L6)

## Significance Testing Against the Second-Best Method
Once a baseline is converted to the pickle format, significance is established with a single command — the canonical invocation appears both in the protocol document and as a ready-to-run wrapper, `baseline/run_baselines.sh`, which takes the FlexBind prediction file and a baseline pickle and writes a JSON report under `results/`. The mechanics are a **protein-level paired bootstrap**: in each of N iterations, test proteins are sampled with replacement (the same sample for both methods, hence *paired*), residues of the sampled proteins are pooled, and micro-averaged metrics are computed for both methods. The one-sided p-value is the fraction of iterations in which method A does **not** outperform method B: `p = #{metric_A − metric_B ≤ 0} / N`. Crucially, threshold-dependent metrics (Precision, Recall, MCC) use each method's own pre-specified threshold, so neither side can shift its operating point to game the resampled test.

```mermaid
flowchart TD
    S0["Observed metrics<br/>all proteins, both methods"] --> L1["Iteration i: sample proteins<br/>with replacement (paired)"]
    L1 --> L2["Pool residues of sampled proteins"]
    L2 --> L3["Micro-avg metrics for A and B<br/>each with its own threshold"]
    L3 --> L4{"metric_A − metric_B ≤ 0?"}
    L4 -- "Yes" --> C["worse[m] += 1"]
    L4 -- "No" --> N["worse[m] unchanged"]
    C --> L5{"i < n_iter (1000)?"}
    N --> L5
    L5 -- "Yes" --> L1
    L5 -- "No" --> P["p = worse / valid per metric<br/>star if p < alpha (0.05)"]
```

| CLI parameter | Default | Role |
|---|---|---|
| `--pred_a` | required | FlexBind predictions pickle |
| `--pred_b` | required | Baseline / second-best pickle (same format) |
| `--n_iter` | 1000 | Resampling iterations |
| `--alpha` | 0.05 | Significance star cutoff in the printed report |
| `--seed` | 0 | RNG seed for reproducible resampling |
| `--out` | None | Optional JSON output path |

> [!TIP]
> Two runtime guards protect the pairing. First, `bootstrap_test.py` intersects the protein IDs of both files and then raises `ValueError` if any label array differs — so your converter must copy the test-set labels verbatim, not regenerate them. Second, if any NaN probability is found in a method's predictions for a task, that task is skipped with a printed notice, which is precisely how web-server baselines covering only some tasks are handled gracefully.

Sources: [bootstrap_test.py](scripts/bootstrap_test.py#L1-L17), [bootstrap_test.py](scripts/bootstrap_test.py#L55-L85), [bootstrap_test.py](scripts/bootstrap_test.py#L59-L63), [run_baselines.sh](baseline/run_baselines.sh#L1-L15), [baseline_instructions.md](baseline/baseline_instructions.md#L34-L38), [default_config.yaml](configs/default_config.yaml#L34-L36)

## Practical Checklist for Adding a New Baseline
The full protocol reduces to a repeatable five-step recipe. Steps 1–3 differ per track; steps 4–5 are identical for every method by design.

1. **Classify the method**: does it expose public training code? This selects the track and, with it, the reporting style (mean ± SD over 10 seeds vs. single run).
2. **Produce scores**: Track A — re-train from scratch on FlexBind's training splits across the 10 configured seeds; Track B — run the official web server / released predictor on the DP81/DP93/DP94 test proteins.
3. **Convert**: write the residues' scores into the pickle schema above, with NaN probabilities for unpredicted tasks and thresholds chosen per the track's policy.
4. **Score**: feed the converted pickle through `scripts/evaluate.py`'s shared metric functions — no custom scoring code is permitted.
5. **Test**: run `bootstrap_test.py` (or `run_baselines.sh`) against FlexBind's prediction file with `--n_iter 1000` and read the per-task, per-metric p-values; a `*` marks significance at `alpha = 0.05`.

Sources: [baseline_instructions.md](baseline/baseline_instructions.md#L13-L38), [run_baselines.sh](baseline/run_baselines.sh#L6-L15)

## Where to Go Next
The baseline protocol sits at the end of the evaluation chain, so several neighboring pages supply the machinery it assumes. [Metrics and Threshold Selection](16-metrics-and-threshold-selection) explains the AUPR/F1max/AUROC vs. Precision/Recall/MCC split and the validation-set threshold discipline referenced above. [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol) details the 10-seed regime that Track A baselines are deliberately placed under. [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing) expands the resampling statistics beyond the baseline-facing summary given here, and [Benchmark Datasets and Preprocessing](19-benchmark-datasets-and-preprocessing) covers how the shared DP81/DP93/DP94 test material is constructed. To inspect the exact pickle a trained FlexBind run emits before comparing it, continue to [Checkpoint Anatomy and Cross-Set Evaluation](21-checkpoint-anatomy-and-cross-set-evaluation).
