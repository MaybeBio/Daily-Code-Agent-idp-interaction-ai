

This page dissects the two artifacts that make FlexBind results reproducible and portable: the `best.pt` checkpoint written by `scripts/train.py` and the evaluation entry points that consume it. You will learn exactly what the checkpoint contains, why it is self-describing (no config file needed at load time), how validation thresholds are frozen into it after training, and how to run the same trained model on a *different* benchmark test set with a single command. Throughout, we trace the artifact lifecycle from training loop to released pretrained weights.

Sources: [train.py](scripts/train.py#L1-L15), [evaluate.py](scripts/evaluate.py#L1-L13)

## Training-Run Artifact Layout

Every seed produces a fully isolated result directory, and every run wraps those directories in a shared experiment folder. `run_seed` builds the path `checkpoints/<run_name>/seed<seed>/` (the `--out_dir` CLI default is `./checkpoints`), while `main` writes one run-level snapshot `config_used.yaml` that records the *resolved* configuration plus all CLI arguments (`yaml.safe_dump({**cfg, "random_seeds": seeds, "args": vars(args)})`) so any seed's results can be traced back to its exact hyperparameters. At the run level, `summarize` additionally aggregates per-seed test metrics into `summary.json` with `mean`/`sd`/raw `values` per task and metric.

```mermaid
graph TD
    A["checkpoints/&lt;name&gt;/"] --> C0["config_used.yaml<br/>(resolved config + CLI args)"]
    A --> C1["summary.json<br/>(multi-seed mean ± SD)"]
    A --> S1["seed42/"]
    A --> S2["seed1234/"]
    A --> S3["…one per seed"]
    S1 --> B["best.pt<br/>(checkpoint, see next section)"]
    S1 --> R["results.json<br/>(per-seed history + test metrics)"]
    S1 --> P["test_predictions.pkl<br/>(probabilities + thresholds)"]
    S1 --> O["pr_&lt;task&gt;_test.png<br/>(only with --plot)"]
```

Sources: [train.py](scripts/train.py#L88-L92), [train.py](scripts/train.py#L169-L198), [train.py](scripts/train.py#L209-L211), [train.py](scripts/train.py#L239-L240)

Within a seed directory, `run_seed` persists four things after training concludes: the test metrics and per-epoch `history` (train loss, validation mean AUPR, per-task losses, learned sigmas) in `results.json`; the full per-protein test predictions in `test_predictions.pkl`; optional PR-curve plots behind the `--plot` flag; and the checkpoint itself, `best.pt`, which is the subject of the next section. Note that `test_predictions.pkl` embeds the thresholds via `save_predictions`, making the pickle a self-contained record for any downstream analysis such as significance testing.

Sources: [train.py](scripts/train.py#L106-L107), [train.py](scripts/train.py#L138-L147), [evaluate.py](scripts/evaluate.py#L148-L151)

## Anatomy of `best.pt`

The checkpoint is a plain PyTorch dict with six keys written *during* training and one key appended *after* training. Whenever validation mean AUPR improves, `torch.save` snapshots `model_state` (all weights of the shared trunk and the four task branches), `loss_state` (the state of `UncertaintyWeightedLoss`), `model_config` (the model's own config dict), plus the provenance fields `epoch`, `seed`, and `val_mean_aupr`. Only the best epoch is ever kept — early stopping then triggers a final reload of this file.

| Key | Type | Written when | Contents |
|---|---|---|---|
| `model_state` | dict of Tensors | each validation-AUPR improvement | shared multi-scale trunk + 4 task branches |
| `loss_state` | dict of Tensors | same | `log_sigma` — a single learnable parameter vector of shape `[4]` |
| `model_config` | dict | same | every `FlexBind` constructor argument (`d_plm`, `d2`, `scales`, `n_mamba`, …) |
| `epoch` | int | same | best epoch index |
| `seed` | int | same | seed provenance |
| `val_mean_aupr` | float | same | value of the selection criterion |
| `thresholds` | dict task → float | **after** training | per-task F1-maximising validation thresholds |

Sources: [train.py](scripts/train.py#L119-L123), [flexbind.py](models/flexbind.py#L38-L43), [losses.py](models/losses.py#L38-L38)

Two details of this anatomy deserve attention. First, `model_config` is not a copy of the YAML — it is `FlexBind.config`, a dict the model builds from its own constructor arguments at instantiation time, so the checkpoint captures the *exact* architecture that produced the weights, including the task list and `use_fused_kernel` flag. Second, `loss_state` contains the learned `log_sigma` vector of the uncertainty weighting scheme; exponentiating it recovers the four learned task weights σ_t, which lets you inspect how the training objective rebalanced the tasks without retraining anything.

> [!TIP]
> After the training loop ends, `run_seed` re-loads `best.pt`, re-computes F1-optimal thresholds on the validation loader via `select_thresholds`, writes them under the `thresholds` key, and re-saves the file. The checkpoint on disk after a completed run is therefore always the *final* artifact with operating points frozen in — never one saved mid-loop.

```mermaid
sequenceDiagram
    participant T as train.py — training loop
    participant C as best.pt
    participant E as evaluate.py / predict.py
    T->>C: torch.save(model_state, loss_state,<br/>model_config, epoch, seed, val_mean_aupr)
    Note over C: overwritten only on val-AUPR improvement
    T->>T: load model_state → sweep validation set
    T->>C: append thresholds (per-task F1-optimal) and re-save
    E->>C: torch.load() → FlexBind(**model_config) ← model_state
    C-->>E: (model in eval mode, stored thresholds)
```

Sources: [train.py](scripts/train.py#L130-L136), [flexbind.py](models/flexbind.py#L44-L51), [losses.py](models/losses.py#L28-L48)

## Self-Describing Loading via `load_flexbind`

The single loader used by every downstream tool is `scripts/evaluate.load_flexbind`, and it deliberately accepts two input formats. If the loaded object is a dict containing `model_config` (a full training checkpoint), the model is rebuilt from the embedded config and the stored thresholds are returned alongside; if it is a bare `state_dict`, the loader falls back to a `model_cfg` argument you must supply and returns `None` for thresholds. In both cases the returned model is already placed in `eval()` mode.

| Input format | Detection | Architecture source | Thresholds returned |
|---|---|---|---|
| Full training checkpoint (`best.pt`) | `"model_state" in ckpt` | `ckpt["model_config"]` | stored per-task values, or `None` |
| Bare `state_dict` (`.pt` weights only) | any other dict | the `model_cfg` parameter | `None` |

Sources: [evaluate.py](scripts/evaluate.py#L190-L201)

The CLIs add a safety net on top: `evaluate.py` logs a warning and falls back to a uniform `0.5` threshold per task when the checkpoint carries none, and `predict.py` applies the same `thresholds or {t: 0.5}` default. This means a checkpoint is fully functional for cross-set evaluation even if it predates the threshold-augmentation step — you simply lose the validation-calibrated operating points. As a portability bonus, the module exposes `IDRModel = FlexBind` as a backward-compatible alias, so state dicts saved by the previous version of the repository still load cleanly into the current class.

Sources: [evaluate.py](scripts/evaluate.py#L220-L222), [predict.py](scripts/predict.py#L53-L54), [flexbind.py](models/flexbind.py#L69-L70)

> [!TIP]
> You never need a YAML file at inference time: the `model_config` embedded in the checkpoint reconstructs the architecture exactly. Passing an explicit `model_cfg` dict is only necessary when loading bare `state_dict` files that lack the config key.

## Cross-Set Evaluation Protocol

The `evaluate.py` CLI is built precisely for scoring a trained checkpoint against a test set it was not trained on — the module docstring uses the canonical example of scoring the DP93 model on the DP94 test set. The only inputs required are the checkpoint path, a precomputed ProtT5 embedding `.npz` for the target set, and the four per-task label files (`--disorder_txt`, `--protein_txt`, `--rna_txt`, `--dna_txt`); residues are pooled micro-averaged across all proteins, and results land in `--out_dir` as `predictions.pkl` and `metrics.json`, with optional PR curves under `--plot`.

```bash
python scripts/evaluate.py --checkpoint checkpoints/DP93/seed42/best.pt \
    --npz_path data/processed/DP94/test.npz \
    --disorder_txt ... --protein_txt ... --rna_txt ... --dna_txt ... \
    --out_dir results/DP94_seed42
```

Sources: [evaluate.py](scripts/evaluate.py#L8-L14), [evaluate.py](scripts/evaluate.py#L204-L235)

What makes this protocol methodologically sound is the data flow around thresholds: the operating points used on the new test set are read from the checkpoint — where they were fixed on the *validation* split before the model ever touched any test data. Cross-set evaluation therefore introduces no threshold leakage, and every seed directory can be scored on every benchmark independently, yielding one `results/` folder per (source-model, target-set, seed) combination.

```mermaid
flowchart LR
    subgraph inputs["Prepared inputs"]
        NPZ["test.npz<br/>(ProtT5 embeddings)"]
        LBL["4 label .txt files"]
    end
    CKPT["checkpoints/DP93/seed42/best.pt"] -- "load_flexbind" --> M["FlexBind in eval mode<br/>+ frozen validation thresholds"]
    NPZ --> DL["build_loader<br/>(shuffle=False)"]
    LBL --> DL
    DL --> CP["collect_predictions<br/>(per-protein prob + label)"]
    M --> CP
    CP --> EV["evaluate_predictions<br/>(stored thresholds, no tuning)"]
    EV --> O1["predictions.pkl"]
    EV --> O2["metrics.json"]
    EV --> O3["PR curves (--plot)"]
```

Sources: [evaluate.py](scripts/evaluate.py#L114-L136), [evaluate.py](scripts/evaluate.py#L224-L232)

When comparing across sets, keep in mind that each reported task gets both threshold-free metrics (AUPR, F1max, AUROC — computed from the score sweep on the target set) and operating-point metrics (Precision, Recall, MCC — computed at the stored validation thresholds). The threshold-free family is the distribution-robust basis for cross-set comparison, while the operating-point numbers tell you how the frozen decision rule transfers; the mechanics of threshold selection are covered in [Metrics and Threshold Selection](16-metrics-and-threshold-selection).

Sources: [evaluate.py](scripts/evaluate.py#L130-L136)

## Sequence-Only Inference from a Checkpoint

Beyond benchmark scoring, `scripts/predict.py` turns a checkpoint into a general-purpose annotator: given a FASTA file (or a precomputed embedding `.npz`), it emits one TSV row per residue with probabilities and binarised predictions for all four tasks. No structure input and no pre-annotated IDRs are needed. When the input is FASTA, the script embeds sequences on the fly with frozen ProtT5-XL-U50 (fp16), and you can point it at a locally downloaded encoder via `--prott5_state_dict` instead of pulling from Hugging Face.

| TSV column group | Content |
|---|---|
| `id`, `position`, `residue` | protein identifier, 1-based position, residue letter (`X` if sequence unavailable) |
| `p_disorder … p_dna` | sigmoid probability per task, 4 decimals |
| `pred_disorder … pred_dna` | binary call: `prob ≥ threshold[t]`, thresholds read from the checkpoint |

Sources: [predict.py](scripts/predict.py#L1-L10), [predict.py](scripts/predict.py#L25-L42)

The inference loop mirrors the training-time data handling: proteins are chunked by `--batch_size`, zero-padded to the batch maximum with a boolean mask, and passed through `model.predict_proba` — the `@torch.no_grad()` sigmoid wrapper around `forward`. Binary columns apply the checkpoint's validation thresholds with the same `0.5` fallback as the evaluator, so predictions produced this way are consistent with the operating points reported by `evaluate.py`.

Sources: [predict.py](scripts/predict.py#L43-L54), [predict.py](scripts/predict.py#L55-L75), [flexbind.py](models/flexbind.py#L64-L66)

## Released Pretrained Weights as Checkpoints

The `weights/` directory ships the two artifacts you need to run everything above without training. The ProtT5-XL-U50 encoder weights are fetched directly from the official Hugging Face repository (`Rostlab/prot_t5_xl_uniref50/pytorch_model.bin`), while the trained FlexBind models — the final `.pt` files — are downloaded from the project's Google Drive folder into `weights/`; `download_weights.sh` also notes that in the shipped repository layout these trained models are already present in the directory.

| Artifact | Source | Role | Consumed by |
|---|---|---|---|
| `prott5_weights.bin` | Hugging Face (`wget`) | frozen PLM encoder for residue embeddings | embedding extraction; `predict.py --prott5_state_dict` |
| FlexBind `.pt` files | Google Drive (`gdown --folder`) | trained model weights, expected in `weights/` | `evaluate.py --checkpoint`, `predict.py --checkpoint` |

Sources: [weights/README.md](weights/README.md#L1-L16), [weights/download_weights.sh](weights/download_weights.sh#L1-L9)

Because `load_flexbind` handles both full training checkpoints and bare `state_dict` files, the released `.pt` weights plug into the same cross-set workflow regardless of whether they carry the complete `model_config`/`thresholds` envelope: drop them into `weights/`, pass the path to `--checkpoint`, and the loader picks the right strategy automatically. For the data-side prerequisites of these commands (the `.npz` format and label `.txt` conventions), see [Data Formats and Embedding Extraction](4-data-formats-and-embedding-extraction).

Sources: [evaluate.py](scripts/evaluate.py#L190-L201)

## Verification Checklist for Cross-Set Runs

Before trusting a cross-set number, three checks align with the artifact design: confirm `config_used.yaml` matches the checkpoint's `seed` field for provenance; inspect the checkpoint's `thresholds` key (a `torch.load` one-liner) to know which operating points will be applied rather than silently falling back to `0.5`; and remember that per-seed checkpoints are independent — for publication-grade claims, repeat the cross-set evaluation over the seed ensemble and aggregate with the protocol described in [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol). Differences between two models on the same target set should be assessed with the paired procedure in [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing), which consumes exactly the per-protein `predictions.pkl` files this page described.

Sources: [train.py](scripts/train.py#L121-L123), [train.py](scripts/train.py#L209-L211), [evaluate.py](scripts/evaluate.py#L148-L151)

## Where to Go Next

- **Threshold mechanics** — how the stored operating points are chosen and what F1max means: [Metrics and Threshold Selection](16-metrics-and-threshold-selection)
- **Seed aggregation** — turning `summary.json` into reported mean ± SD: [Multi-Seed Experiment Protocol](17-multi-seed-experiment-protocol)
- **Statistical significance** — paired testing on the `predictions.pkl` artifacts: [Paired Bootstrap Significance Testing](18-paired-bootstrap-significance-testing)
- **All checkpoint-affecting hyperparameters** — the `model` and `optim` blocks that end up in `model_config` and `config_used.yaml`: [Configuration Reference](15-configuration-reference)
- **Comparing against published methods** — the baseline workflow that produces the competing numbers: [Baseline Comparison Protocol](20-baseline-comparison-protocol)