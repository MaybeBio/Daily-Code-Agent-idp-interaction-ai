

This page explains how LLPS_Predict trains lightweight task-specific heads on top of large pretrained protein encoders without ever updating the encoders themselves. The strategy is not implemented in the training loop — it is engineered into the model `forward()` methods, coordinated with a checkpoint-exclusion scheme in the trainer. We cover the design rationale, the three coordinated safeguards that constitute the freeze, the trainable parameter inventory for each model class, how the ensemble variants implement *graduated* freeze levels, and the checkpoint/resume semantics that the strategy imposes.

## Design Rationale: Training Heads, Not Backbones

The prediction models wrap foundation models of widely varying scale — from ESM2-8M (320-dim embeddings) up to ESM3-SM (1536-dim), including the SaProt structure-aware variants at 650M parameters — all selectable via the `sqn_embed_model` config key [model.py](src/models/model.py#L162-L171). Fine-tuning a 650M-parameter encoder on an LLPS classification dataset would demand activation memory proportional to the full backbone depth for every backward pass. By freezing the encoder, the backward graph is confined to the small downstream modules (a `SequenceTransformer` encoder, a linear/MLP classifier head, and optionally a cross-attention block), which keeps both memory and compute bounded regardless of which foundation model is selected.

There is also a statistical rationale. The downstream training data (`llps_vs_non_llps_train.csv` and the driver/partner splits) is small relative to pretraining corpora, so full fine-tuning risks overwriting the general protein representations the encoder already learned. Freezing preserves those representations as a *fixed feature extractor*, and all adaptation is concentrated in the task heads. This is the classic "frozen feature extractor" pattern from transfer learning, applied per-modality: sequence embeddings ([Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers)) and interaction-map embeddings ([Interaction Map CNN Encoder](10-interaction-map-cnn-encoder)).

Sources: [model.py](src/models/model.py#L162-L171), [train.py](src/scripts/train.py#L53-L59)

## The Freezing Mechanism: Three Coordinated Safeguards

The freeze is enforced at four points that must all hold for the backbone to stay frozen. First, `self.embed_model.eval()` is called inside `forward()` before every embedding pass, disabling dropout and (for the InterMap CNN variant) freezing normalization statistics behaviorally. Second, embeddings are computed under `with torch.no_grad():`, so no activation graph is ever built for the backbone — this is the memory-saving step. Third, the resulting tensors are `.detach()`ed, cutting the autograd edge so that even a downstream `loss.backward()` cannot propagate gradients into the encoder. Fourth, the checkpoint serializer filters backbone weights out of saved state dicts (covered in a later section). The canonical implementation is in `TransformerClassifier.forward` [model.py](src/models/model.py#L72-L77); the identical pattern repeats in `DenseClassifier` [model.py](src/models/model.py#L101-L106) and `MaxPoolClassifier` [model.py](src/models/model.py#L137-L142).

```mermaid
flowchart LR
    A["Raw sequence strings"] --> B["Frozen PLM<br/>eval() + no_grad()"]
    B -->|"embeddings.detach()"| C["Gradient boundary ✂️"]
    C --> D["SequenceTransformer<br/>trainable"]
    D --> E["CLS pooling → Linear head<br/>trainable"]
    E --> F["BCEWithLogitsLoss"]
    F -->|"backward"| E
    F -.->|"❌ blocked at boundary"| B
    E --> G["Adam step<br/>only params with .grad"]
    G --> H["Partial checkpoint<br/>PLM keys excluded"]
```

Conceptually, the **gradient boundary** is the `detach()` call: everything upstream (the backbone) is excluded from the computational graph, everything downstream (transformer encoder, pooling, classifier) accumulates gradients normally. Note that the optimizer is instantiated over *all* model parameters, including the frozen backbone [train.py](src/scripts/train.py#L107-L108) — this is safe because parameters that never receive a gradient (`.grad is None` under `no_grad`) are skipped by the Adam step, so the extra bookkeeping is negligible.

Sources: [model.py](src/models/model.py#L60-L84), [train.py](src/scripts/train.py#L107-L108)

## Trainable Parameter Inventory by Model Class

Because the freeze lives inside `forward()`, every model class defines its own split between frozen and trainable components. The trainable set is always exactly what appears in `__init__` *minus* the `embed_model*` wrappers: the `SequenceTransformer` contributes a learnable `cls_token` parameter, positional embeddings, and the `nn.TransformerEncoder` stack [attention.py](src/models/attention.py#L31-L47), while the classifier heads are plain `nn.Linear`/`nn.Sequential` modules [model.py](src/models/model.py#L40-L41). `DenseClassifier` trains only its two-layer MLP on top of the frozen `[CLS]` embedding [model.py](src/models/model.py#L92-L98).

| Model class | Frozen components | Trainable components |
|---|---|---|
| `TransformerClassifier` | PLM embedder | `SequenceTransformer` + `Linear` head |
| `DenseClassifier` | PLM embedder | Dropout–Linear–Tanh–Linear MLP only |
| `MaxPoolClassifier` | PLM embedder | `SequenceTransformer` + max-pool + MLP head |
| `EnsembleClassifier` | Both PLM embedders | `encoder1`, `encoder2`, `cross_attention`, head |
| `EnsembleIntermapClassifier` | PLM embedder (`embed_model1`) | `IntermapEmbed` CNN, `encoder1`, head |
| `EnsembleIntermapClassifier2` | Both PLM embedders | `IntermapEmbed` CNN + `classifier2` only (see below) |

Sources: [model.py](src/models/model.py#L8-L41), [model.py](src/models/model.py#L87-L98), [attention.py](src/models/attention.py#L29-L47), [model_ensemble.py](src/models/model_ensemble.py#L42-L64)

## Ensemble Variants: Graduated Freeze Levels

The ensemble models demonstrate that the strategy supports *partial* freezing, not just all-or-nothing. In `EnsembleIntermapClassifier`, the pretrained PLM (`embed_model1`) receives the full three-safeguard treatment (`eval()`, `no_grad()`, `detach()`), while the `IntermapEmbed` CNN (`embed_model2`) is explicitly kept in **train mode** and its `detach()` line is commented out — meaning the force-field CNN is *trainable end-to-end*, including BatchNorm running-statistic updates [model_ensemble.py](src/models/model_ensemble.py#L145-L153). Its gradient path runs from the loss through the summed CLS representation into `encoder1`, the classifier, and the CNN itself [model_ensemble.py](src/models/model_ensemble.py#L156-L162). This makes sense architecturally: `IntermapEmbed` is a small from-scratch CNN (three conv blocks + MLP, roughly a few hundred thousand parameters) [embed_intermap.py](src/models/embed_intermap.py#L20-L42), not a pretrained foundation model, so there is nothing to protect.

`EnsembleIntermapClassifier2` implements a *deeper* freeze. Both PLMs are computed under `no_grad` and detached, and the third encoder — the trainable `IntermapEmbed` — flows gradients as before; however, the fused CLS output is detached a second time via `torch.cat((cls_output.detach(), embeddings3), dim=-1)` before the final classifier [model_ensemble.py](src/models/model_ensemble.py#L225-L247). That extra `detach()` severs the gradient path to `encoder1`, `encoder2`, and `cross_attention`, leaving only `embed_model3` and `classifier2` as effective learners in this variant. A curious detail: `embed_model2` (a pretrained PLM) is set to `.train()` mode [model_ensemble.py](src/models/model_ensemble.py#L227-L228), yet its output is computed under `no_grad` and detached, so this only changes stochastic forward behavior (dropout remains active in the backbone's forward pass), not learning.

| Variant | PLM embedders | InterMap CNN | Transformer encoders | Cross-attention |
|---|---|---|---|---|
| `EnsembleClassifier` | ❄️ frozen | — | ✅ trained | ✅ trained |
| `EnsembleIntermapClassifier` | ❄️ frozen | 🔥 trained | ✅ trained | — |
| `EnsembleIntermapClassifier2` | ❄️ frozen | 🔥 trained | ⛔ cut off by `detach()` | ⛔ cut off by `detach()` |

Sources: [model_ensemble.py](src/models/model_ensemble.py#L74-L95), [model_ensemble.py](src/models/model_ensemble.py#L145-L163), [model_ensemble.py](src/models/model_ensemble.py#L225-L250), [embed_intermap.py](src/models/embed_intermap.py#L20-L56)

## Checkpoint Exclusion and Resume Semantics

The checkpoint strategy mirrors the gradient strategy: weights that never train are never saved. The trainer defines `SQN_EMBED_MODEL_PARTS = ('embed_model.model', 'embed_model1.model', 'embed_model2.model')` and `get_partial_state_dict()` filters out every key with those prefixes before `torch.save` [trainer.py](src/utils/trainer.py#L5-L17). The prefix pattern is precise: it matches the *inner* `.model` attribute of the foundation-model wrapper classes (e.g., `ESM2_Embed.model`), not the wrapper itself — which is exactly why trainable `IntermapEmbed` parameters (keyed as `embed_model2.conv_block.*`, `embed_model3.fc.*`) pass through the filter and are saved [embed_intermap.py](src/models/embed_intermap.py#L20-L42). The training loop serializes this partial dict at the end of training [trainer.py](src/utils/trainer.py#L48-L54), and `save_partial_model()` exposes the same filtering for arbitrary checkpointing.

The resume path is coupled to this exclusion: `train.py` loads with `classifier.load_state_dict(checkpoint['model'], strict=False)` [train.py](src/scripts/train.py#L103-L105), and `train_ensemble.py` does the same [train_ensemble.py](src/scripts/train.py#L105-L107). Because the checkpoint deliberately omits all foundation-model keys, strict loading would fail with missing-key errors; `strict=False` reuses whatever backbone instance was constructed from config and restores only the trainable heads.

> [!TIP]
> The `strict=False` in resume loading is load-bearing, not defensive coding. Removing it breaks resume entirely, because partial checkpoints intentionally lack every `embed_model*.model.*` key. Conversely, this scheme means a resumed checkpoint on disk stays tiny (a few MB of head weights) even for the 650M-parameter backbones — the backbone is always rebuilt from `checkpoints/foundation_models/` ([Checkpoints and Dataset Download Guide](3-checkpoints-and-dataset-download-guide)).

Sources: [trainer.py](src/utils/trainer.py#L5-L17), [trainer.py](src/utils/trainer.py#L48-L54), [train.py](src/scripts/train.py#L103-L105), [train_ensemble.py](src/scripts/train_ensemble.py#L105-L107), [embed_intermap.py](src/models/embed_intermap.py#L20-L42)

## Interaction With the Generic Training Loop

The trainer itself contains zero freezing logic — a single generic `train()` function serves all model classes [trainer.py](src/utils/trainer.py#L21-L55). This works because the freeze is self-enforcing inside each model's `forward()`. There is one subtle interaction worth understanding: the loop calls `model.train()` at the start of every epoch, which flips *all* submodules — including the frozen PLMs — into train mode [trainer.py](src/utils/trainer.py#L27). The models counteract this by re-invoking `self.embed_model.eval()` inside `forward()` (and inside `tokenize()`), so the backbone's behavioral freeze is re-established on every single call. Gradients never reach the backbone regardless (the `no_grad` context guarantees that), but the defensive `eval()` prevents backbone dropout from injecting noise into the frozen features.

The loop's device handling follows the same "backbone-centric" philosophy: the entire `classifier` module — frozen PLMs included — is moved to GPU once at construction [train.py](src/scripts/train.py#L100), while batch elements that are raw sequence strings are detected via `isinstance(x0[0], str)` and left untouched by the device-move guard [trainer.py](src/utils/trainer.py#L30-L35). For triplet datasets ([Dataset Loaders and Pair Inputs](15-dataset-loaders-and-pair-inputs)), the first element is a force-field intermap tensor produced by `force_field_transform` [dataset_triplet.py](src/loaders/dataset_triplet.py#L40-L51) — note that the loop's `x0 = x0.to(device)` rebinding mutates the loop variable only, not the container, so those tensors rely on collation/device placement rather than this loop for their device. `model.zero_grad()` clears all parameter gradients (frozen ones simply never have any), and `BCEWithLogitsLoss` + backward + step close out the step.

```mermaid
flowchart TD
    S["model.train()"] --> B["Batch: strings + optional intermap tensor"]
    B --> C["Forward: embed_model.eval() re-forced<br/>no_grad + detach → frozen features"]
    C --> D["Trainable heads forward"]
    D --> E["BCEWithLogitsLoss"]
    E --> F["loss.backward()<br/>grads stop at detach boundary"]
    F --> G["optimizer.step()<br/>Adam skips grad-less backbone params"]
    G --> H{"Last epoch?"}
    H -->|"No"| S
    H -->|"Yes"| I["torch.save: partial state dict<br/>+ optimizer + epoch"]
```

Sources: [trainer.py](src/utils/trainer.py#L21-L55), [train.py](src/scripts/train.py#L100-L108), [model.py](src/models/model.py#L43-L58), [dataset_triplet.py](src/loaders/dataset_triplet.py#L40-L51)

## Practical Implications and Trade-offs

Two consequences follow directly from the code. First, frozen embeddings are **recomputed on every forward pass** — there is no embedding cache — so a single epoch costs one full PLM inference per sequence despite the backbone never learning; this is the price of keeping the pipeline simple and generic across all model classes. Second, the frozen PLM still occupies GPU memory as weights (up to 650M parameters), but no optimizer state and no activation graph are ever allocated for it, since Adam statistics materialize only for parameters that receive gradients and `no_grad` suppresses activation storage.

For a broader view of where these training scripts sit in the experiment pipeline, continue to [Experiment Configs and Shell Pipelines](17-experiment-configs-and-shell-pipelines); for how the trained checkpoints are consumed at test time, see [Evaluation Metrics and Test Loops](18-evaluation-metrics-and-test-loops); for the mechanics of the frozen encoders themselves, see [Protein Language Model Embedding Wrappers](6-protein-language-model-embedding-wrappers) and [Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion).
