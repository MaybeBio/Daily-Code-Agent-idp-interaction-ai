

This page dissects how LLPS_Predict evaluates trained models: the **shared inference loop** that produces probability scores, the **threshold-parameterized metrics suite** that quantifies classification quality, and the five **test script variants** that evaluate every model family — single-modality baselines, sequence-structure ensembles, force-field CNNs, and triple-modality fusion models. All evaluation paths converge on two small, highly reusable modules: `src/utils/predictor.py` and `src/utils/metrics.py`.

## Evaluation Architecture at a Glance

Every test script in `src/scripts/` follows an identical five-stage template: parse configuration, build the dataset/dataloader, instantiate the model and load its checkpoint, run the shared `predict` loop, then persist raw scores and compute metrics. The only differences between variants are the dataset class, model class, and input transforms. This is a deliberate template-method design at the script level: one inference loop and one metrics function serve all model families.

```mermaid
flowchart TD
    A["YAML config + CLI args"] --> B["Dataset construction<br/>(LLPSDataset / Pair / Triplet)"]
    B --> C["DataLoader<br/>(shuffle=False)"]
    D["Checkpoint load<br/>strict=False"] --> E["Model instantiation"]
    E --> F["predict() shared loop<br/>eval mode · no_grad · sigmoid"]
    C --> F
    F --> G["Score CSV<br/>Sequence · Label · Prediction"]
    F --> H["BCEWithLogitsLoss<br/>test loss"]
    G --> I["classification_metrics()"]
    I --> J["AUROC · PRAUC · MCC · F1<br/>report · confusion matrix"]
```

The predict loop is model-agnostic because of a batch-structure convention: `x = batch[:-1]` collects all feature tensors while `labels = batch[-1]` isolates the target, so a 1-input, 2-input, or 3-input model works with the same code.

Sources: [test.py](src/scripts/test.py#L33-L49), [predictor.py](src/utils/predictor.py#L7-L13), [test_ensemble_intermap2.py](src/scripts/test_ensemble_intermap2.py#L77-L85)

## The Shared Inference Loop: `predict`

The function `predict(model, dataloader, criterion, device, verbose=True)` in `src/utils/predictor.py` is the single point of test-time inference for the entire repository. It performs four responsibilities: switching the model to evaluation mode, iterating batches under `torch.no_grad()`, converting logits to probabilities via `sigmoid`, and accumulating BCE loss for a mean test-loss readout.

A subtle but critical mechanism is the **type-based device dispatch** on lines 15–17: each feature is checked with `isinstance(x[i][0], str)` — if it holds raw sequence strings, it stays on CPU for on-the-fly tokenization inside the embedding model; otherwise it is moved to the compute device as `float`. This is what lets the same loop serve ESM2-embedding inputs, raw sequence strings, and FINCHES force-field maps simultaneously. The function returns a concatenated NumPy array of per-sample probabilities, ordered exactly as the dataloader emitted them (hence `shuffle=False` in every test DataLoader — this order alignment is what makes the score CSV trustworthy).

> [!TIP]
> The `batch[:-1]` / `batch[-1]` unpacking convention is the load-bearing contract of this codebase: dataset classes must emit `(feature1, [...featureN,], label)` tuples in that exact order, and model `forward()` signatures must accept features in the same order. Adding a new modality requires no changes to `predict` at all — only to the dataset and model pair.

Sources: [predictor.py](src/utils/predictor.py#L7-L29), [test.py](src/scripts/test.py#L74-L109)

## The Metrics Suite: `classification_metrics`

All evaluation reporting flows through a single function: `classification_metrics(target, pred, threshold=0.5)` in `src/utils/metrics.py`. It computes six outputs in one pass — AUROC, PRAUC (average precision), MCC, F1, a full sklearn `classification_report`, and a confusion matrix — printing each and returning them as a tuple for programmatic reuse.

The metrics split into two fundamentally different categories. **Threshold-free metrics** (AUROC, PRAUC) consume raw probabilities and evaluate ranking quality across all possible cutoffs. **Threshold-dependent metrics** (MCC, F1, the report, and the confusion matrix) first binarize predictions with `pred_cls = np.where(pred < threshold, 0, 1)` at line 21, so their values change with the `threshold` argument. This distinction matters because the threshold is a config knob (default `0.5`), not a fitted value.

| Metric | sklearn Function | Threshold-Dependent | Interpretation |
|---|---|---|---|
| AUROC | `roc_auc_score` | No | Probability that a random positive ranks above a random negative |
| PRAUC | `average_precision_score` | No | Precision–recall trade-off summary; sensitive under class imbalance |
| MCC | `matthews_corrcoef` | Yes | Single balanced correlation coefficient robust to imbalanced test sets |
| F1 | `f1_score` | Yes | Harmonic mean of precision and recall at the chosen cutoff |
| Report | `classification_report` | Yes | Per-class precision/recall/support table |
| Confusion | `confusion_matrix` | Yes | Raw TP/FP/FN/TN counts at the chosen cutoff |

> [!TIP]
> Every test script persists raw probabilities to CSV **before** calling the metrics function. Because AUROC/PRAUC are threshold-free and the probabilities are saved, you can re-tune the classification cutoff offline — rerun `classification_metrics` on the saved `Prediction` column — without paying the cost of re-running frozen-backbone inference again.

Sources: [metrics.py](src/utils/metrics.py#L13-L38), [test.py](src/scripts/test.py#L110-L119)

## Test Script Variants: One Template, Five Model Families

The repository ships five test entry points, all sharing the same config-parsing → prediction → scoring → metrics flow. They differ only in dataset class, model class, and optional input transforms:

| Script | Modalities | Dataset Class | Model Class | Extra Transform |
|---|---|---|---|---|
| `test.py` | 1 (sequence) | `LLPSDataset` | `TransformerClassifier` | — |
| `test_ensemble.py` | 2 (seq + 3Di seq) | `LLPSDatasetPair` | `EnsembleClassifier` | — |
| `test_intermap.py` | 1 (force-field map) | `LLPSDataset` | `IntermapClassifier` | `force_field_transform_factory(img_size)` |
| `test_ensemble_intermap.py` | 3 (seq + 3Di + map) | `LLPSDatasetTriplet` | `EnsembleIntermapClassifier` | `force_field_transform_factory(img_size)` |
| `test_ensemble_intermap2.py` | 3 (seq + 3Di + map) | `LLPSDatasetTriplet` | `EnsembleIntermapClassifier2` | `force_field_transform_factory(img_size)` |

Configuration follows a uniform **YAML + CLI override** pattern (identical in every script, lines 33–49): required `--config` loads the YAML, then any provided `--data_path`, `--score_path`, `--batch_size`, `--dropout`, or `--threshold` is merged over it via `config.update(args_dict)`. Note two record-keeping nuances: single-modality scripts write `dataset_test.sequences` to the score CSV, while ensemble scripts write `dataset_test.sequences2` (the second sequence column) — consistent with how the pair/triplet datasets expose their columns.

Sources: [test.py](src/scripts/test.py#L33-L49), [test_ensemble.py](src/scripts/test_ensemble.py#L73-L116), [test_intermap.py](src/scripts/test_intermap.py#L71-L111), [test_ensemble_intermap2.py](src/scripts/test_ensemble_intermap2.py#L50-L126)

## Checkpoint Loading and Frozen Backbones

Every test script loads weights with `torch.load(CHECKPOINT_PATH, weights_only=False)` followed by `load_state_dict(checkpoint['model'], strict=False)`. The `strict=False` is not defensive coding — it is structurally required. During training, `get_partial_state_dict` in `src/utils/trainer.py` strips all keys starting with `embed_model.model`, `embed_model1.model`, or `embed_model2.model` before saving, because the frozen foundation-model backbones never receive gradient updates and are excluded from checkpoints entirely. At test time, the re-instantiated model therefore re-initializes its backbone from the HuggingFace/ESM model hub (controlled by `sqn_embed_load_local` in the config), and only the trained classification head, cross-attention, and downstream transformer layers are restored from the `.pth` file.

This design keeps checkpoints small but creates an implicit coupling: a test config's `sqn_embed_model*` and `sqn_embed_dim` fields must match the training config that produced the checkpoint, or the loaded head weights will be silently incompatible with the freshly initialized backbone.

Sources: [trainer.py](src/utils/trainer.py#L5-L17), [trainer.py](src/utils/trainer.py#L48-L54), [test.py](src/scripts/test.py#L84-L97), [test_config.yml](src/experiments/ensemble/test_config.yml#L25-L31)

## Running Evaluations: Configs and Shell Pipelines

Each experiment directory under `src/experiments/` pairs a `test_config.yml` with a `test.sh`. The config pins the test data path, model identifiers, runtime settings, and output locations; the shell script handles environment setup and logging.

Key test-time config keys (from `src/experiments/ensemble/test_config.yml` and `src/experiments/esm2/test_config.yml`):

| Config Key | Role | Example Value |
|---|---|---|
| `data_path` | Held-out test CSV | `data/test/llps_vs_non_llps_test.csv` |
| `sqn_column*` / `label_column` | CSV column mapping | `Sequence`, `SaProtSeq`, `Label` |
| `sqn_embed_model*` | Backbone identity (frozen, re-initialized) | `esm2_650m`, `saprot_650m` |
| `sqn_embed_load_local` | Local vs online backbone weights | `True` |
| `sqn_embed_dim` / `n_layer` / `n_head` / `feedforward_dim` | Head architecture (must match training) | `1280`, `1`, `4`, `1280` |
| `dropout` | Attention-layer dropout at init | `0.6` |
| `threshold` | Metrics binarization cutoff | `0.5` |
| `checkpoint_path` | Trained `.pth` artifact | `checkpoints/trained_models/ensemble_baseline_h4_l1.pth` |
| `score_path` | Output probability CSV | `.../output/..._test_score.csv` |

The shell pipeline (`test.sh`) resolves the project root by walking four directories up from its own path, creates `logging/` and `output/` subdirectories if absent, then invokes the module with explicit `--config`, `--data_path`, and `--score_path` overrides, redirecting stdout (including the printed metrics and confusion matrix) into a timestamped-free log file. Batch sizes differ meaningfully across families — 16 for single-modality and intermap CNN configs, 4 for the dual-encoder ensemble — reflecting the memory cost of holding two 650M-parameter language models in memory during inference.

Sources: [test_config.yml](src/experiments/ensemble/test_config.yml#L36-L51), [test_config.yml](src/experiments/esm2/test_config.yml#L36-L48), [test.sh](src/experiments/ensemble/test.sh#L10-L36)

## Where to Go Next

The evaluation machinery documented here sits at the end of the training pipeline but at the beginning of the applied analyses: the persisted score CSVs (`Sequence · Label · Prediction`) are the same artifact format consumed by downstream residue-level and variant-level scripts. To understand how the datasets feeding these test loops are constructed, read [Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs); for how checkpoints are produced by the partial state-dict mechanism, see [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy); for the full config/shell invocation conventions, see [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines). To see how these classification models are used beyond binary scoring, continue to [Sliding Window Critical Region Profiling](13-sliding-window-critical-region-profiling) and [ClinVar Variant Impact Analysis](19-clinvar-variant-impact-analysis).
