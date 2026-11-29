

This page documents the data-ingestion layer of LLPS_Predict: the three PyTorch `Dataset` classes in `src/loaders/`, the transform hooks that convert raw sequence columns into multimodal inputs, and the contract that lets a single training loop consume all of them. "Pair inputs" here refers to **dual-modality views of the same protein** — e.g., an amino-acid sequence paired with its SaProt sequence or its FINCHES force-field interaction map — not protein–protein pairs. Everything is configuration-driven: YAML experiment configs bind CSV columns to loader slots, and the training/test loops are written to be arity-agnostic.

Sources: [dataset.py](src/loaders/dataset.py#L1-L35), [dataset_pair.py](src/loaders/dataset_pair.py#L1-L45), [dataset_triplet.py](src/loaders/dataset_triplet.py#L1-L51)

## The Three Dataset Abstractions

All three classes follow one canonical pattern: read a CSV with pandas in `__init__`, store each input column as a `pd.Series` plus a label column, and expose per-slot optional transform callables. `__getitem__` then assembles a tuple where **the label is always the last element**. The only structural difference between the classes is tuple arity:

| Class | Module | `__getitem__` returns | Transform hooks | Primary consumers |
|---|---|---|---|---|
| `LLPSDataset` | `src/loaders/dataset.py` | `(seq, label)` | `seq_transform` | `train.py`, `test.py` → `TransformerClassifier` |
| `LLPSDatasetPair` | `src/loaders/dataset_pair.py` | `(seq1, seq2, label)` | `seq1_transform`, `seq2_transform` | `train_ensemble.py`, `train_ensemble_intermap.py` |
| `LLPSDatasetTriplet` | `src/loaders/dataset_triplet.py` | `(seq1, seq2, seq3, label)` | `seq1/2/3_transform` | `train_ensemble_intermap2.py` |

The design is deliberately minimal: no padding, no tokenization, no label preprocessing happens in the loaders. Raw strings and raw labels flow straight through, and any representation conversion is deferred to the injected transform functions or to the embedding models downstream. Because `__len__` delegates to the first sequence column, all three classes require columns of equal length — the CSV itself is the alignment guarantee.

Sources: [dataset.py](src/loaders/dataset.py#L11-L35), [dataset_pair.py](src/loaders/dataset_pair.py#L27-L45), [dataset_triplet.py](src/loaders/dataset_triplet.py#L28-L51)

## What a "Pair Input" Actually Is

The pair loader binds **two named columns from the same CSV row** into one sample. Depending on the experiment config, the second slot carries a different modality view, and the two canonical pairings are:

1. **Sequence + SaProt sequence** (`sqn_column1: Sequence`, `sqn_column2: SaProtSeq`) — both stay as strings; they are tokenized separately by ESM2 and SaProt inside the model. This feeds the ESM2+SaProt fusion ensemble.
2. **Sequence + sequence-derived interaction map** (`sqn_column1: Sequence`, `sqn_column2: Sequence` with a `seq2_transform`) — the second string never reaches the model directly; the transform converts it into a fixed-size floating-point tensor (the FINCHES force-field map) before batching.

This dual-use of `LLPSDatasetPair` is why the class accepts independent transforms per slot: the same loader object can emit string pairs for language-model ensembles or string+tensor pairs for sequence+intermap ensembles, controlled purely by configuration.

Sources: [dataset_pair.py](src/loaders/dataset_pair.py#L6-L45), [train_ensemble.py](src/scripts/train_ensemble.py#L83-L88), [train_ensemble_intermap.py](src/scripts/train_ensemble_intermap.py#L85-L89), [esm2intermapcnn/train_config.yml](src/experiments/esm2intermapcnn/train_config.yml#L7-L10)

```mermaid
flowchart LR
    CSV["data/*.csv<br/>(Sequence, SaProtSeq, Label, ...)"]
    subgraph Loaders["src/loaders"]
        D1["LLPSDataset<br/>(seq, label)"]
        D2["LLPSDatasetPair<br/>(seq1, seq2, label)"]
        D3["LLPSDatasetTriplet<br/>(seq1, seq2, seq3, label)"]
    end
    FF["force_field_transform_factory<br/>string -> intermap tensor"]
    CSV --> D1
    CSV --> D2
    CSV --> D3
    FF -->|seq2_transform| D2
    FF -->|seq3_transform| D3
    S1["train.py / test.py"] --> D1
    S2["train_ensemble.py"] --> D2
    S3["train_ensemble_intermap.py"] --> D2
    S4["train_ensemble_intermap2.py"] --> D3
    D1 --> M1["TransformerClassifier<br/>(single modality)"]
    D2 --> M2["EnsembleClassifier<br/>(ESM2 + SaProt)"]
    D2 --> M3["EnsembleIntermapClassifier<br/>(ESM2 + FINCHES)"]
    D3 --> M4["EnsembleIntermapClassifier2<br/>(ESM2 + SaProt + FINCHES)"]
```

Sources: [train.py](src/scripts/train.py#L18-L19), [train_ensemble.py](src/scripts/train_ensemble.py#L16-L17), [train_ensemble_intermap.py](src/scripts/train_ensemble_intermap.py#L17-L20), [train_ensemble_intermap2.py](src/scripts/train_ensemble_intermap2.py#L16-L19)

## Transform Hooks and the Force-Field Intermap

Transforms are plain Python callables `Callable[str, Any]` applied inside `__getitem__` — sequence first, then return. The repository ships exactly one transform factory, `force_field_transform_factory(img_size)` in `src/utils/force_field.py`, which returns a closure that:

1. Replaces ambiguous residues: `X` → `G` (a chemically tame dummy amino acid) before FINCHES sees the sequence.
2. Computes the intermolecular IDR interaction matrix via `Mpipi_frontend().intermolecular_idr_matrix(seq, seq, window_size=1)`.
3. Resizes the matrix to `img_size` (`Compose([ToTensor(), Resize(img_size)])`) and returns a `float` tensor.

Experiment configs set `img_size: 320`, so each intermap sample is a 320×320 tensor produced **on the fly at every access** — the loaders perform no caching, which trades epoch-over-epoch compute for zero disk footprint and trivially correct augmentation semantics.

> [!TIP]
> The transform runs inside `__getitem__`, so FINCHES force-field maps are recomputed for every epoch and every worker under a multiprocess `DataLoader`. When profiling training runs, expect the intermap branch — not the frozen language models — to dominate CPU-side time.

Sources: [force_field.py](src/utils/force_field.py#L9-L20), [esm2intermapcnn/train_config.yml](src/experiments/esm2intermapcnn/train_config.yml#L15-L16)

## Arity-Agnostic Batch Consumption

The loader contract is completed by the shared training and prediction loops in `src/utils/trainer.py` and `src/utils/predictor.py`. Both unpack every batch identically:

```python
x = batch[:-1]          # all inputs, any arity
labels = batch[-1]      # label is always last
for x0 in x:
    if not isinstance(x0[0], str):
        x0 = x0.to(device).float()   # only tensors move to GPU
logits = model(*x)
```

Two things make this work across all three dataset classes. First, the **label-last tuple convention** established by every loader means `batch[:-1]` is always the input tuple and `batch[-1]` always the ground truth, regardless of whether the batch has 2, 3, or 4 elements. Second, the string-vs-tensor dispatch (`isinstance(x0[0], str)`) sends only numeric inputs — i.e., force-field intermaps — to the device, leaving string sequences for the embedding models to tokenize internally. This is why one `train()` function serves `TransformerClassifier`, `EnsembleClassifier`, `EnsembleIntermapClassifier`, and `EnsembleIntermapClassifier2` without branching.

> [!TIP]
> This contract means you can plug a new dataset arity (e.g., a fourth modality) into the existing training loop by only writing a loader that ends its tuple with the label — no trainer changes required, as long as the model's forward signature matches the tuple order.

Sources: [trainer.py](src/utils/trainer.py#L29-L37), [predictor.py](src/utils/predictor.py#L12-L19)

The end-to-end lifecycle of one pair sample:

```mermaid
sequenceDiagram
    participant DL as DataLoader (collate)
    participant DS as LLPSDatasetPair
    participant TF as seq2_transform
    participant TR as train()/predict() loop
    participant M as model(*x)
    DL->>DS: __getitem__(index)
    DS->>DS: seq1 = sequences1[index], seq2 = sequences2[index], label = labels[index]
    DS->>TF: transform(seq2)
    TF-->>DS: float tensor (320x320 intermap)
    DS-->>DL: (seq1, seq2, label)
    DL->>TR: collated batch
    TR->>TR: x = batch[:-1], labels = batch[-1]
    TR->>TR: move tensor slot to device (strings stay)
    TR->>M: model(seq1_batch, seq2_tensor_batch)
    M-->>TR: logits -> BCEWithLogitsLoss
```

Sources: [dataset_pair.py](src/loaders/dataset_pair.py#L37-L45), [trainer.py](src/utils/trainer.py#L29-L41)

## Configuration-Driven Column Binding

Loader instantiation is entirely delegated to YAML configs under `src/experiments/*/`. The dataset section of each config names the CSV path, the input columns (`sqn_column`, or `sqn_column1/2/3`), and the `label_column` — so retargeting a model to a different task is a config edit, not a code change:

| Experiment config | `data_path` | Input columns | `label_column` | Loader (transform) | Script → Model |
|---|---|---|---|---|---|
| `esm2/`, `saprot/` | `llps_vs_non_llps_train.csv` | `Sequence` | `Label` | `LLPSDataset` | `train.py` → `TransformerClassifier` |
| `ensemble/` | `llps_vs_non_llps_train.csv` | `Sequence`, `SaProtSeq` | `Label` | `LLPSDatasetPair` | `train_ensemble.py` → `EnsembleClassifier` |
| `esm2intermapcnn/` | `llps_vs_non_llps_train.csv` | `Sequence`, `Sequence` | `Label` | `LLPSDatasetPair` (`seq2_transform`) | `train_ensemble_intermap.py` → `EnsembleIntermapClassifier` |
| `esm2saprotintermapcnn/` | `llps_vs_non_llps_train.csv` | `Sequence`, `SaProtSeq`, `Sequence` | `Label` | `LLPSDatasetTriplet` (`seq3_transform`) | `train_ensemble_intermap2.py` → `EnsembleIntermapClassifier2` |
| `ensemble_driver/` | `driver_vs_partner_train.csv` | `Sequence`, `SaProtSeq` | `PS_Self` | `LLPSDatasetPair` | `train_ensemble.py` → `EnsembleClassifier` |

Note how the driver task demonstrates the loaders' flexibility: the same `LLPSDatasetPair` and `train_ensemble.py` pipeline trains on `driver_vs_partner_train.csv` simply by pointing `label_column` at `PS_Self` instead of `Label`. The interleaved triplet config confirms the third slot is the raw `Sequence` column transformed into an intermap, with the first two slots staying as language-model-readable strings.

Sources: [ensemble/train_config.yml](src/experiments/ensemble/train_config.yml#L7-L10), [esm2intermapcnn/train_config.yml](src/experiments/esm2intermapcnn/train_config.yml#L7-L15), [esm2saprotintermapcnn/train_config.yml](src/experiments/esm2saprotintermapcnn/train_config.yml#L7-L16), [ensemble_driver/train_config.yml](src/experiments/ensemble_driver/train_config.yml#L7-L10)

## Data Splits and CSV Schema

The `data/` tree mirrors the train/validation/test convention with two task families, so every loader config can be swapped across splits by path alone:

| Directory | Files | Role |
|---|---|---|
| `data/training/` | `llps_vs_non_llps_train.csv`, `driver_vs_partner_train.csv` | Training inputs for all loader classes |
| `data/validation/` | `llps_vs_non_llps_val.csv`, `driver_vs_partner_val.csv` | Model selection during experiments |
| `data/test/` | `llps_vs_non_llps_test.csv`, `driver_vs_partner_test.csv` | Held-out evaluation |

Sources: [train.py](src/scripts/train.py#L44-L48), [test.py](src/scripts/test.py#L75-L80)

The `driver_vs_partner_*` CSVs expose the richest schema, and it doubles as documentation of the repository's full column vocabulary:

| Column group | Columns | Consumed by loaders as |
|---|---|---|
| Metadata | `Source`, `UniProtID`, `Length` | Not consumed (available for traceability) |
| Sequence views | `Sequence`, `3DiSeq`, `SaProtSeq` | `sqn_column1/2/3` bindings |
| Ground truth | `Label`, `PS_Self`, `PS_Part` | `label_column` (e.g., `PS_Self` for the driver task) |
| Precomputed scores | `ESM2`, `SaProt`, `Ensemble`, `Ensemble_PS_Self`, `Ensemble_PS_Part` | Not consumed by loaders (baseline score columns) |

Sources: [driver_vs_partner_train.csv](data/training/driver_vs_partner_train.csv#L1-L3), [ensemble_driver/train_config.yml](src/experiments/ensemble_driver/train_config.yml#L7-L10)

`DataLoader` wrapping is uniform across scripts: training uses `shuffle=True, drop_last=True` so every batch is full-sized and stochastically ordered, while testing uses `shuffle=False` to keep predictions row-aligned with the source CSV — which matters because `test.py` writes `Sequence`, `Label`, and `Prediction` back out to a score CSV using the dataset's raw column attributes.

Sources: [train.py](src/scripts/train.py#L85-L87), [test.py](src/scripts/test.py#L78-L80), [test.py](src/scripts/test.py#L110-L115)

## Verifying Loaders in Isolation

Each loader module ships a self-test in its `__main__` block, runnable without any model code — a quick smoke check that your CSV paths and column names are correct before launching a training run:

```bash
cd LLPS_Predict
python -m src.loaders.dataset          # single: prints len, sample seq, label
python -m src.loaders.dataset_pair     # pair: prints seq, SaProt seq, label
python -m src.loaders.dataset_triplet  # triplet: builds intermap transform, prints tensor shape
```

The triplet self-test additionally demonstrates the canonical transform wiring — it instantiates `force_field_transform_factory(img_size=320)` and passes it as `seq1_transform`, printing the resulting tensor shape, which is the fastest way to confirm your FINCHES environment is operational.

Sources: [dataset.py](src/loaders/dataset.py#L38-L53), [dataset_pair.py](src/loaders/dataset_pair.py#L48-L70), [dataset_triplet.py](src/loaders/dataset_triplet.py#L54-L87)

## Where to Go Next

- For what happens to these tuples inside the models — tokenization, frozen encoders, and cross-attention fusion — see [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion) and [FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps).
- For how the frozen backbone interacts with these datasets during optimization, see [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy).
- For the full YAML + shell experiment harness that produces the configs referenced above, see [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines).
- For the evaluation side of the predict loop shown here, see [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops).