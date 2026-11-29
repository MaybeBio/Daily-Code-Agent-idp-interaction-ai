

The stability scorer pipeline is the reward-production stage of the stability-guided GFlowNet system. It converts a published protein-folding-stability dataset into a small, validated, fully frozen regression model that assigns every candidate sequence a deterministic stability score. Everything downstream — trajectory balance training, evaluation, and CPU replay — consumes these fixed scores; the predictor itself never trains during guidance. This page explains the data contract, the `StabilityScorer` architecture, the validation gate that protects downstream experiments, the reference-relative reward transform, and the diagnostic tooling that audits predictor quality across protein panels.

## Position in the Architecture

The scorer sits between data preparation and GFlowNet guidance. The repository's own data-flow diagram makes the pipeline stages explicit: audited measurements and immutable splits feed frozen ProGen feature extraction, which feeds the validated ridge/MLP scorer, which emits fixed rewards for all downstream training and evaluation. The module-responsibility contract assigns `scorer.py` exactly three duties: "Train-only normalization, ridge/MLP validation and frozen reward transform."

```mermaid
flowchart TD
    A["Published Mega-scale CSV<br/>(Zenodo 7992926, pinned SHA-256)"] --> B["data.py<br/>filter, dedupe, immutable splits"]
    B --> C["train.json / validation.json /<br/>candidates.json / test_labels.json"]
    C --> D["Frozen ProGen2 backbone<br/>complete-sequence features"]
    D --> E["fit_scorer()<br/>ridge + MLP candidates"]
    E --> F{"Validation gate<br/>MAE beat baseline AND<br/>Spearman >= minimum"}
    F -- "pass" --> G["Frozen scorer<br/>scorer.pt + scorer_validation.json"]
    G --> H["stability_scores()<br/>reference-relative dimensionless scores"]
    H --> I["TB / supervised guidance training<br/>log prior + beta * fixed score"]
    F -- "fail" --> J["status: scorer_gate_failed<br/>no guidance, no test labels opened"]
```

Two invariants govern how the scorer interacts with the guidance head: the scorer sees pooled final-layer residue states from the complete sequence (excluding the direction marker), and scorer features never become future candidate inputs to the head. This keeps the reward function and the policy strictly separated.

Sources: [architecture.md](docs/architecture.md#L57-L71), [architecture.md](docs/architecture.md#L73-L89), [architecture.md](docs/architecture.md#L101-L108), [scorer.py](src/stability_gfn/scorer.py#L1)

## Data Contract: From Mega-scale Measurements to Splits

The scorer's training data come from Tsuboyama et al.'s Mega-scale stability dataset (Zenodo release 7992926), downloaded via a range-request downloader that verifies the pinned ZIP central directory, member name, uncompressed length, and CRC32 — about 210 MB fetched instead of the full 1 GB archive. The absolute-stability label `dG_ML` (kcal/mol, higher = more stable) is the regression target; ΔΔG values are preserved separately and never silently substituted, and missing/censored/non-finite labels are treated as absent rather than zero. The audited funnel retains 653,829 canonical rows from 776,298 inputs, yielding 413 eligible parents, with the pilot reference 1O6X.pdb (72 residues) contributing 1,357 valid single substitutions and a measured reference stability of 4.17963218 kcal/mol.

Splits are deliberately mechanical to be reproducible: unique variants are sorted, shuffled with NumPy's default generator seed 42, and allocated 70%/85%-remainder/remainder after replicate labels are averaged within parents **before** splitting. The pilot task produces four partitions with strict usage rules:

| Split | Sequences | Usage |
|---|---:|---|
| Training | 950 | Scorer fitting, scaling, known reference |
| Validation | 204 | Scorer selection and validation gate |
| Test candidate identities | 204 | Legal generation support |
| Test labels | 204 | Evaluation only after model fitting/selection |

The pipeline hashes `test_labels.json` for input identity but does not parse its values until post-training evaluation — a structural guarantee that scorer fitting and candidate selection can never leak held-out labels.

Sources: [data.md](docs/data.md#L10-L22), [data.md](docs/data.md#L24-L37), [data.md](docs/data.md#L42-L63), [data.md](docs/data.md#L65-L86)

## The StabilityScorer Architecture

`StabilityScorer` is a deliberately tiny module: either a single linear layer (ridge, when `hidden_size=0`) or a two-layer MLP with one SiLU activation. Its defining design choice is that **normalization is baked into the model as registered buffers** — `feature_mean`/`feature_scale` and `label_mean`/`label_scale` — computed once from training-set moments in `initialize_scorer` with explicit `clamp_min(1e-6)` floors for constant dimensions. The forward pass standardizes inputs and de-standardizes the output, so the model always emits predictions directly in kcal/mol even though it internally fits standardized residuals. This makes checkpoints self-contained: replay and evaluation recover identical predictions without access to the original training tensors.

```mermaid
flowchart LR
    F["raw features<br/>(kcal/mol domain)"] -->|"subtract feature_mean<br/>divide feature_scale"| N["standardized features"]
    N --> NET["network:<br/>Linear(→SiLU→)Linear or plain Linear"]
    NET --> D["raw output"]
    D -->|"multiply label_scale<br/>add label_mean"| P["prediction in kcal/mol"]
```

| Property | Ridge candidate | MLP candidate |
|---|---|---|
| Normalization | Training-moment buffers (identical) | Training-moment buffers (identical) |
| Fitting | Closed-form linear solve in float64 | Adam, standardized MSE loss, gradient clipping |
| Linear algebra | Dual kernel form when rows ≤ features; primal Gram form otherwise | Mini-batch SGD on sampled indices |
| Validation | Once per penalty value | Every `validate_every` steps and at the final step |
| Selection criterion | Validation RMSE | Validation RMSE |

Sources: [scorer.py](src/stability_gfn/scorer.py#L37-L70), [scorer.py](src/stability_gfn/scorer.py#L109-L133), [scorer.py](src/stability_gfn/scorer.py#L135-L167)

## Candidate Selection and the Validation Gate

`fit_scorer` treats model selection as a controlled comparison, not a training loop with early stopping by faith. It instantiates both families (unless restricted via `family`), evaluates every candidate on the validation split through the `consider` closure, and deep-copies whichever achieves the lowest validation RMSE. Two robustness details matter for reproducibility: the ridge solve picks between mathematically equivalent formulations based on aspect ratio — "local pilots use the dual; multi-protein panels can have more rows than frozen feature dimensions" — and the MLP raises `FloatingPointError` immediately on any non-finite loss and uses `error_if_nonfinite=True` in gradient clipping, so numeric corruption fails loudly instead of silently producing a bad predictor.

The function concludes with an explicit **acceptance gate** against a train-mean baseline:

| Gate condition | Rationale |
|---|---|
| Validation MAE < training-mean baseline MAE | The predictor must beat "always predict the training mean" on held-out error |
| Spearman correlation is defined (non-constant ranks) | The reward must induce an ordering, not just low error |
| Spearman ≥ `minimum_spearman` | Rank quality floor configured per experiment |

Only when all three pass does `gate_passed` become true in the returned report, which also records every candidate's metrics, the selected validation metrics, the baseline comparison, the `reward_scale` (the label standard deviation reused by the reward transform), and wall-clock training time.

> [!TIP]
> The gate compares against the *training-mean baseline*, not zero error — a predictor can pass with modest absolute accuracy as long as it ranks variants meaningfully better than a constant. This matches the GFlowNet use case, where the score enters trajectory balance as a relative weighting over candidates rather than a calibrated physical estimate.

Sources: [scorer.py](src/stability_gfn/scorer.py#L73-L107), [scorer.py](src/stability_gfn/scorer.py#L158-L164), [scorer.py](src/stability_gfn/scorer.py#L168-L192)

## Pipeline Integration: Fitting, Gate Failure, and Fixed Rewards

In `pipeline.py`, the scorer stage executes only in the biological experiment branch, and only after the prepared task manifest passes SHA-256 verification and partition leakage checks (train/validation/candidate sequence sets must be disjoint). The pipeline extracts frozen features for training and validation sequences in equal-length batches, calls `fit_scorer` with the configured `config["scorer"]` hyperparameters and `config["scorer_seed"]`, saves `scorer.pt` (state dict plus `hidden_size` and `feature_size`), and writes the full report to `scorer_validation.json`.

Gate failure is a hard stop with deliberate artifact semantics: the run records `status: scorer_gate_failed` with a message pointing at the validation report, persists setup costs, and returns without starting guidance training or opening test-label values. On success, the pipeline extracts candidate features, locates the reference sequence's row within the training features, and computes the fixed rewards once — recording `candidate_reward_evaluations` and scoring seconds in the costs manifest. Costs deliberately distinguish frozen-model feature work, scorer computation, and terminal-score lookups, since this speedup is specific to enumerable supports and must not be presented as unrestricted-generation deployment speed.

```mermaid
flowchart TD
    M["manifest.json verified<br/>(file_sha256 checks)"] --> L["leakage check across<br/>train / validation / candidates"]
    L --> FX["extract frozen features<br/>(equal-length batches)"]
    FX --> FIT["fit_scorer(...)"]
    FIT --> SAVE["save scorer.pt +<br/>scorer_validation.json"]
    SAVE --> GATE{"gate_passed?"}
    GATE -- "no" --> FAIL["status: scorer_gate_failed<br/>costs kept, guidance never starts,<br/>test labels stay unopened"]
    GATE -- "yes" --> REW["stability_scores for all candidates<br/>+ reference from training rows"]
    REW --> TREE["prefix tree + frozen cache<br/>→ guidance training"]
```

Sources: [pipeline.py](src/stability_gfn/pipeline.py#L295-L326), [pipeline.py](src/stability_gfn/pipeline.py#L327-L354), [pipeline.py](src/stability_gfn/pipeline.py#L355-L392), [architecture.md](docs/architecture.md#L119-L122)

## From Predictor to Reward: The Reference-Relative Transform

`stability_scores` performs the final "frozen reward transform": for each candidate it computes `(prediction − reference_prediction) / label_scale`, entirely under `torch.no_grad()`. The result is a **dimensionless predicted improvement relative to the wild-type reference** — a candidate equal to the reference scores zero, and the divisor normalizes by the training-label spread so the score's scale is stable across datasets. The first pilot explicitly applies no clipping. This is where the kcal/mol predictor becomes a GFlowNet reward: the guidance trainer consumes it in log space ("TB uses log prior plus beta times the fixed score, never raw positive rewards subject to underflow"), so the bounded dimensionless quantity is numerically safe for trajectory balance while the raw kcal/mol predictions are retained alongside for reporting.

The reference prediction itself is read twice — once vectorized inside `stability_scores` and once as a scalar via `scorer(reference_features).item()` — and the measured `reference_stability` from the manifest is carried forward as the anchor label for evaluation reporting. Because the scorer is frozen (`eval()` mode with all gradients disabled in `fit_scorer`), every re-execution of this stage on the same features and checkpoint reproduces identical rewards bit-for-bit, which is what enables the CPU replay infrastructure.

Sources: [scorer.py](src/stability_gfn/scorer.py#L170-L201), [pipeline.py](src/stability_gfn/pipeline.py#L369-L392), [architecture.md](docs/architecture.md#L106-L108)

## Multi-Protein Panel Scoring

The scorer pipeline was later extended from a single reference to grouped protein panels — without any GFlowNet fitting. `multiprotein.py` declares its scope in the module docstring: "Frozen-feature stability regression across protein groups, without GFN fitting." Before any computation, `check_multiprotein` verifies frozen data and model identities (manifest hash, per-file SHA-256, checkpoint and tokenizer hashes) *without opening evaluation measurements*, and enforces that protein groups and sequences never cross the train/validation/test partitions. Feature extraction buckets proteins by exact length so no padding ever enters ProGen's forward pass, preserving row order in the output feature matrix.

Panel quality is reported through `panel_metrics`, which aggregates three views: pooled metrics with prediction bias, a macro-parent average (mean per-parent RMSE, Spearman, and selection lift), and reference-only metrics. The selection metric deserves attention for intermediate developers: it measures top-fraction selection lift against uniform sampling with **ties at the cutoff averaged** rather than resolved by row ordering, so the reported lift cannot be an artifact of input ordering.

| Panel metric view | Contents |
|---|---|
| `pooled` | MAE/RMSE/Spearman, selection lift over uniform, prediction bias |
| `macro_parent` | Mean per-parent RMSE, mean defined-Spearman, mean selection lift |
| `reference_only` | Metrics restricted to reference rows |
| `per_parent` | Full regression + selection metrics for each protein group |

Sources: [multiprotein.py](src/stability_gfn/multiprotein.py#L1-L48), [multiprotein.py](src/stability_gfn/multiprotein.py#L51-L64), [multiprotein.py](src/stability_gfn/multiprotein.py#L67-L129), [stability_spec_2026-11-10.md](docs/stability_spec_2026-11-10.md#L18-L24)

## Post-Hoc Diagnostics: Error Decomposition

`predictor_diagnostics.py` provides a CPU-only audit of *saved* predictors — no fitting, no backbone execution, and explicitly scoped to train/validation data so the test panel stays untouched. Its core routine, `decompose_errors`, splits each predictor's validation MSE into an exact sum: the **parent-mean error** (how much of the error is a per-protein level bias) plus the **centered variant error** (ranking quality within proteins), with the identity `mse == mean_error_mse + centered_mse` asserted to 1e-10 tolerance. This distinction is scientifically important for the multi-protein setting: a predictor can look good pooled while merely memorizing per-parent stability levels, and the decomposition exposes that instantly.

The diagnostic also computes per-parent bias, excess-MSE contributions, and leave-parent-out excess MSE, then verifies reproducibility of every saved checkpoint: each saved model's validation RMSE must reproduce the recorded `selected_validation` value from the original fitting report within 1e-5, otherwise the audit fails. This closes the loop between the scoring pipeline's artifacts and its claims.

> [!TIP]
> Parent-mean centering is a *diagnostic* lens, not a correction — the code comments explicitly warn it "is not an available correction for unseen proteins, and must not be reported as a model." Never subtract measured parent means at deployment time; that information does not exist for a new protein.

Sources: [predictor_diagnostics.py](src/stability_gfn/predictor_diagnostics.py#L1-L16), [predictor_diagnostics.py](src/stability_gfn/predictor_diagnostics.py#L16-L75), [predictor_diagnostics.py](src/stability_gfn/predictor_diagnostics.py#L78-L144)

## How This Pipeline Shaped the Research Narrative

The scorer pipeline is not static infrastructure — it was the object of a controlled study sequence recorded in the historical specification. The predictor/reward study identified full-data ridge as a provisional baseline; a controlled ridge-reward GFN rerun then realized that target's modest local gain; reward-noise sensitivity experiments showed accurate fitting persists but some corrupted targets lose biological utility; the three-split study found ridge is not consistently better across partitions; and the position-held-out study found useful targets for both families across three different supports. The stability predictor's contract — "Estimate stability of completed sequences — No; fit and validate beforehand" — remained invariant throughout, which is what made these reward-quality comparisons interpretable.

For intermediate developers, the takeaway is architectural: the pipeline's value comes from *fixed, validated rewards* whose provenance (hashes, splits, gate report, checkpoint) is fully recorded per run. When the project pivoted to IDR property guidance, the stability pipeline was preserved as completed groundwork with unchanged definitions, and the new reward contracts evolved separately.

| Downstream consumer | What it takes from the scorer pipeline |
|---|---|
| TB / supervised guidance training | Fixed dimensionless scores via log prior + beta·score |
| Held-out evaluation | Raw kcal/mol predictions + `reference_stability` anchor |
| CPU replay | Frozen `scorer.pt` state dict; no ProGen or fitting needed |
| Panel studies & diagnostics | Checkpoint + fitting report for decomposition audits |

## Where to Go Next

This page covered how stability rewards are manufactured and frozen. To continue through the reward-and-data design arc:

- Understand how these fixed scores combine with the constrained prior in training: [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation)
- See how the reward contract evolved after the project's pivot to IDR generation: [IDR Reward Contract Evolution](13-idr-reward-contract-evolution)
- Deep-dive the split and filtering mechanics feeding the scorer: [Data Preparation and Splitting](14-data-preparation-and-splitting)
- Review how quality-audit studies were designed around this pipeline: [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies) and [Reward Noise and Split Robustness Studies](18-reward-noise-and-split-robustness-studies)
- Trace where the frozen scores are consumed downstream: [Metrics and Diversity Evaluation](21-metrics-and-diversity-evaluation)
