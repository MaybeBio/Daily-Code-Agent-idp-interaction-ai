

This page documents the protein language model (PLM) embedding layer of LLPS_Predict — the PyTorch wrapper classes in `src/models/embed_seq.py` that convert raw amino acid sequences into fixed-dimensional, per-residue embeddings produced by frozen foundation models. These wrappers are the *only* entry point through which ESMC, ESM3, ESM2, and SaProt checkpoints enter the prediction pipeline. We cover the uniform embedding contract shared by all wrappers, the three concrete classes and their distinct SDK backends, checkpoint acquisition and caching behavior, the model factory that routes nine supported checkpoints, and the variable-length batching machinery. The learned CNN projection for interaction maps (`src/models/embed_intermap.py`) is a separate encoder family and is covered in [Interaction Map CNN Encoder](10-interaction-map-cnn-encoder).

Sources: [embed_seq.py](/src/models/embed_seq.py#L1-L15), [embed_intermap.py](/src/models/embed_intermap.py#L5-L8)

## Architectural Role: The Frozen Encoder Layer

The wrappers occupy a well-defined position in the pipeline: they sit between the dataset loaders (which emit lists of raw strings) and the downstream prediction heads (which consume padded embedding tensors). Every classifier in `src/models/model.py` obtains its backbone exclusively through the factory function `get_sqn_embed_model()` — there is no code path that instantiates a foundation model directly. This makes the wrapper layer the single seam where swapping backbone scale (e.g., `esm2_8m` → `esm2_650m`) or family (ESM2 → SaProt) changes exactly one configuration string and nothing else.

```mermaid
flowchart LR
    subgraph Inputs
        S["Protein sequences<br/>List&#91;str&#93;"]
    end
    subgraph Wrappers["src/models/embed_seq.py"]
        F["get_sqn_embed_model()<br/>factory"]
        ESMC["ESMC_Embed"]
        ESM3["ESM3_Embed"]
        ESM2["ESM2_Embed<br/>(also hosts SaProt)"]
    end
    subgraph Backends["Foundation model SDKs"]
        ESM_SDK["esm SDK<br/>ESMProtein / LogitsConfig<br/>SamplingConfig"]
        HF["HuggingFace transformers<br/>AutoTokenizer / AutoModel"]
    end
    subgraph Consumers["src/models/model.py"]
        TC["TransformerClassifier"]
        DC["DenseClassifier"]
        MPC["MaxPoolClassifier"]
    end
    S --> F
    F -- "esmc_*" --> ESMC
    F -- "esm3_*" --> ESM3
    F -- "esm2_* / saprot_*" --> ESM2
    ESMC --> ESM_SDK
    ESM3 --> ESM_SDK
    ESM2 --> HF
    ESMC & ESM3 & ESM2 -- "(B, L, D) embeddings + (B, L) masks" --> TC & DC & MPC
```

Because the wrappers are `nn.Module` subclasses, they integrate naturally with `.to(device)` moves and PyTorch module conventions — yet none of them carry trainable parameters of their own; they are pure inference adapters around pretrained backbones.

Sources: [embed_seq.py](/src/models/embed_seq.py#L18-L22), [model.py](/src/models/model.py#L4-L32)

## A Uniform Embedding Contract

All three wrapper classes implement the same three-method interface, which is the design decision that lets downstream code be backbone-agnostic. The contract is:

| Method | Input | Output | Purpose |
|---|---|---|---|
| `tokenize(sequence_list)` | `List[str]`, batch B | token ids `(B, L)` + attention mask `(B, L)` | Token-only pass for length/mask inspection without running the backbone |
| `embed_sequence(sequence)` | single `str` | `(L, D)` tensor | Per-sequence embedding, no padding |
| `forward(sequence_list)` | `List[str]`, batch B | `(B, L_max, D)` embeddings + `(B, L_max)` masks | The main entry point: embed then pad |

The `forward` pass follows an identical internal sequence in every wrapper: embed each sequence individually, pad the resulting variable-length tensors with `pad_sequence`, then synthesize binary attention masks (1 for real residue tokens, 0 for padding) from the true lengths.

```mermaid
sequenceDiagram
    participant D as Dataset / downstream model
    participant W as PLM wrapper .forward()
    participant M as Foundation model
    D->>W: sequence_list (B strings, variable lengths)
    loop per sequence i
        W->>M: tokenize + embed single sequence
        M-->>W: (Lᵢ, D) last-layer hidden states
    end
    W->>W: pad_sequence → (B, L_max, D), zero-padded
    W->>W: build masks → (B, L_max), 1=real, 0=pad
    W-->>D: (padded_embeddings, attention_masks)
```

This per-sequence loop followed by explicit padding — rather than batched tokenization with the backbone's native batching — is deliberate: it yields attention masks derived from *actual* token counts, keeping downstream cross-attention and pooling layers honest about padding positions regardless of which tokenizer produced the tokens.

Sources: [embed_seq.py](/src/models/embed_seq.py#L38-L63), [embed_seq.py](/src/models/embed_seq.py#L83-L105), [embed_seq.py](/src/models/embed_seq.py#L245-L269)

## The Three Wrapper Classes

The file implements one wrapper per foundation-model SDK family. Each class wraps a different loading mechanism and inference API but exposes the identical contract above.

| Aspect | `ESMC_Embed` | `ESM3_Embed` | `ESM2_Embed` |
|---|---|---|---|
| Underlying SDK | `esm.models.esmc.ESMC` (EvolutionaryScale) | `esm.models.esm3.ESM3` (EvolutionaryScale) | `transformers` `AutoTokenizer` + `AutoModel` |
| Online load | `ESMC.from_pretrained(model)` | `ESM3.from_pretrained(model)` | `from_pretrained(..., add_pooling_layer=False)` |
| Local load | `torch.load(model, weights_only=False)` | `torch.load(model, weights_only=False)` | HF hub cache via `local_files_only=True` |
| Tokenizer | `model.encode(ESMProtein(sequence=...))` | same as ESMC | HF tokenizer with `padding=True` |
| Embedding API | `model.logits(tensor, LogitsConfig(...))` | `model.forward_and_sample(tensor, SamplingConfig(...))` | `model(**tensors).last_hidden_state` |
| Managed checkpoints | `esmc_300m`, `esmc_600m` | `esm3_sm` | `esm2_8m/35m/150m/650m`, `saprot_35m/650m` |

The two adapter families differ meaningfully in ergonomics. The EvolutionaryScale SDK (ESMC/ESM3) routes everything through `ESMProtein` objects and configuration dataclasses — `LogitsConfig(sequence=True, return_embeddings=True, return_hidden_states=True)` for ESMC, `SamplingConfig(return_per_residue_embeddings=True)` for ESM3. The HuggingFace path is more conventional: a single tokenizer call returns `input_ids` and `attention_mask` together, and the embedding is simply `last_hidden_state[0]`. Notably, `ESM2_Embed` disables the HF pooling layer (`add_pooling_layer=False`) so that the full per-residue `(L, D)` hidden state survives intact for downstream residue-level attention.

Sources: [embed_seq.py](/src/models/embed_seq.py#L18-L36), [embed_seq.py](/src/models/embed_seq.py#L108-L126), [embed_seq.py](/src/models/embed_seq.py#L155-L169), [embed_seq.py](/src/models/embed_seq.py#L200-L210), [embed_seq.py](/src/models/embed_seq.py#L229-L243), [embed_seq.py](/src/models/embed_seq.py#L75-L81)

## Checkpoint Acquisition and Local Caching

Checkpoint loading is governed by a single `local_files_only: bool` flag on every wrapper constructor and a module-level constant `CHECKPOINT_DIR = 'checkpoints/foundation_models/'`. The behavior differs subtly between the two SDK families, and this asymmetry matters for offline workflows:

> [!TIP]
> **Caching asymmetry**: `ESMC_Embed` and `ESM3_Embed` write an explicit `torch.save(self.model, ...)` snapshot into `checkpoints/foundation_models/<name>.pth` on first online load, and their *local* registry paths point at those `.pth` files. `ESM2_Embed` never writes a snapshot — its local paths remain HuggingFace hub identifiers (e.g., `facebook/esm2_t33_650M_UR50D`), which resolve from the standard HF cache directory when `local_files_only=True`. Consequently, the repository's `checkpoints/download_ckpts.sh` only fetches *trained* ensemble weights; foundation model weights materialize lazily on first wrapper use, either as `.pth` snapshots (ESMC/ESM3) or HF cache entries (ESM2/SaProt).

In practice this means: run once with an internet connection (any config with `sqn_embed_load_local: False`), after which training and evaluation can run fully offline by flipping the flag to `True`. The factory enforces this with the `model_paths['local' if local_files_only else 'online'][model_name]` lookup, raising `NotImplementedError` with the full list of supported names if an unknown model string is supplied.

Sources: [embed_seq.py](/src/models/embed_seq.py#L14-L15), [embed_seq.py](/src/models/embed_seq.py#L31-L36), [embed_seq.py](/src/models/embed_seq.py#L286-L316), [download_ckpts.sh](/checkpoints/download_ckpts.sh#L35-L48), [train_config.yml](/src/experiments/esm2/train_config.yml#L25-L28)

## The Model Factory: `get_sqn_embed_model`

The factory function is the dispatch heart of this layer. It maintains a two-column registry — `local` and `online` path variants — for nine checkpoint names, then routes each name to a wrapper class by *prefix matching* rather than an explicit lookup table:

| Model name | Family | Wrapper class | Checkpoint source (local registry) |
|---|---|---|---|
| `esmc_300m` | ESM Cambrian | `ESMC_Embed` | `foundation_models/esmc_300m.pth` |
| `esmc_600m` | ESM Cambrian | `ESMC_Embed` | `foundation_models/esmc_600m.pth` |
| `esm3_sm` | ESM3 | `ESM3_Embed` | `foundation_models/esm3_sm_open_v1.pth` |
| `esm2_8m` | ESM2 (6-layer) | `ESM2_Embed` | `facebook/esm2_t6_8M_UR50D` |
| `esm2_35m` | ESM2 (12-layer) | `ESM2_Embed` | `facebook/esm2_t12_35M_UR50D` |
| `esm2_150m` | ESM2 (30-layer) | `ESM2_Embed` | `facebook/esm2_t30_150M_UR50D` |
| `esm2_650m` | ESM2 (33-layer) | `ESM2_Embed` | `facebook/esm2_t33_650M_UR50D` |
| `saprot_35m` | SaProt (35M) | `ESM2_Embed` | `westlake-repl/SaProt_35M_AF2` |
| `saprot_650m` | SaProt (650M) | `ESM2_Embed` | `westlake-repl/SaProt_650M_AF2` |

> [!TIP]
> **SaProt rides the ESM2 wrapper**: the prefix map sends both `saprot_*` names to `ESM2_Embed` (`'saprot': ESM2_Embed` in the class map). This is architecturally sound — SaProt checkpoints are ESM2-architecture transformers with an extended vocabulary that interleaves structural 3Di tokens with amino acid tokens, so the HF `AutoTokenizer`/`AutoModel` loading path handles them natively. The wrapper therefore also serves as the delivery mechanism for structure-aware embeddings; the token-vocabulary details are covered in [SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences). The module's own usage example illustrates the contrast: ESM inputs are plain amino acid strings, while SaProt inputs look like `'M#EvVpQpL#VyQdYaKv'` with `#` placeholders for low-confidence structure positions.

Sources: [embed_seq.py](/src/models/embed_seq.py#L272-L331), [embed_seq.py](/src/models/embed_seq.py#L318-L324), [embed_seq.py](/src/models/embed_seq.py#L358-L369)

## Variable-Length Batching Internals

Since protein sequences in a batch rarely share a length, every wrapper's `forward` performs a three-step normalization. First, embeddings are collected as a Python list of `(Lᵢ, D)` tensors — the tokenizers themselves add special tokens (BOS/EOS), which is why the module's dimension annotations use `(sqn_length + 2, D)`. Second, `pad_sequence(embeddings, batch_first=True)` left-aligns them into a dense `(B, L_max, D)` tensor, filling with zeros. Third, masks are built with pure list arithmetic — `[1]*Lᵢ + [0]*(L_max - Lᵢ)` — and moved to the embeddings' device, producing a `(B, L_max)` binary tensor.

```mermaid
flowchart TD
    A["List of (Lᵢ, D) tensors<br/>from per-sequence embedding"] --> B["pad_sequence(..., batch_first=True)<br/>→ (B, L_max, D), zero-filled"]
    A --> C["Length bookkeeping<br/>1s for real tokens, 0s for pad"]
    B --> D["(B, L_max, D) padded embeddings"]
    C --> E["(B, L_max) attention masks"]
    D --> F["Downstream encoder<br/>masked attention / pooling"]
    E --> F
```

The same machinery is reused in `tokenize()`, so callers who only need token ids and masks — without paying for a forward pass through a billion-parameter model — get an identical `(B, L)` pair. The mask construction is duplicated verbatim across all three classes rather than factored into a helper; this keeps each wrapper self-contained and readable at the cost of ~20 lines of repetition.

Sources: [embed_seq.py](/src/models/embed_seq.py#L96-L105), [embed_seq.py](/src/models/embed_seq.py#L259-L269), [embed_seq.py](/src/models/embed_seq.py#L38-L63), [embed_seq.py](/src/models/embed_seq.py#L340-L349)

## Embedding Dimension Reference

The downstream heads must be sized to match the backbone's hidden dimension, so the wrapper module embeds a reference table in its `__main__` block (mirrored in the experiment YAML comments). Note that tokenizers add two special tokens, hence `sqn_length + 2`:

| Model name | Architecture | Embedding dim D | Reported shape |
|---|---|---|---|
| `esmc_300m` | ESMC 300M | 960 | `(sqn_length+2, 960)` |
| `esmc_600m` | ESMC 600M | 1152 | `(sqn_length+2, 1152)` |
| `esm3_sm` | ESM3 small open | 1536 | `(sqn_length+2, 1536)` |
| `esm2_8m` | ESM2, 6 layers | 320 | `(sqn_length+2, 320)` |
| `esm2_35m` | ESM2, 12 layers | 480 | `(sqn_length+2, 480)` |
| `esm2_150m` | ESM2, 30 layers | 640 | `(sqn_length+2, 640)` |
| `esm2_650m` | ESM2, 33 layers | 1280 | `(sqn_length+2, 1280)` |
| `saprot_35m` | SaProt 35M | 480 | `(sqn_length+2, 480)` |
| `saprot_650m` | SaProt 650M | 1280 | `(sqn_length+2, 1280)` |

The YAML configuration surface exposes exactly the two factory arguments plus the dimension: `sqn_embed_model` (one of the nine names above), `sqn_embed_load_local` (the `local_files_only` flag), and `sqn_embed_dim` (must equal the table's D for the chosen model — e.g., `1280` for `esm2_650m`). This triple is what propagates into every training, validation, and test script under `src/experiments/`.

Sources: [embed_seq.py](/src/models/embed_seq.py#L340-L349), [train_config.yml](/src/experiments/esm2/train_config.yml#L12-L32)

## Consuming the Wrappers Downstream

The classifiers in `src/models/model.py` establish the frozen-backbone consumption pattern at the call site. In both `tokenize()` and `forward()`, they set `self.embed_model.eval()`, wrap the call in `torch.no_grad()`, and `.detach()` the resulting tensors before handing them to the trainable encoder. This guarantees no gradients flow into the foundation model regardless of the training loop's autograd settings — the wrappers are structurally frozen, not just optimizer-frozen.

```mermaid
classDiagram
    class get_sqn_embed_model {
        +__call__(model_name, local_files_only) PLM wrapper
    }
    class ESMC_Embed {
        +model ESMC
        +tokenize(list)
        +embed_sequence(str)
        +forward(list)
    }
    class ESM3_Embed {
        +model ESM3
        +tokenize(list)
        +embed_sequence(str)
        +forward(list)
    }
    class ESM2_Embed {
        +tokenizer AutoTokenizer
        +model AutoModel
        +tokenize(list)
        +embed_sequence(str)
        +forward(list)
    }
    class TransformerClassifier {
        +embed_model PLM wrapper
        +encoder SequenceTransformer
        +classifier Linear
        +forward(list) logits
    }
    class DenseClassifier {
        +embed_model PLM wrapper
        +classifier MLP
        +forward(list) logits
    }
    class MaxPoolClassifier {
        +embed_model PLM wrapper
        +encoder SequenceTransformer
    }
    get_sqn_embed_model ..> ESMC_Embed : prefix "esmc"
    get_sqn_embed_model ..> ESM3_Embed : prefix "esm3"
    get_sqn_embed_model ..> ESM2_Embed : prefix "esm2"/"saprot"
    TransformerClassifier --> get_sqn_embed_model : __init__
    DenseClassifier --> get_sqn_embed_model : __init__
    MaxPoolClassifier --> get_sqn_embed_model : __init__
```

The `[CLS]`-token convention is also visible here: consumers index `embeddings[:, 0, :]` — the first position of the padded tensor — as the protein-level summary vector feeding the binary classifier. The full training implications of this frozen strategy (zero backbone gradients, fast epochs, small trainable footprint) are analyzed in [Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy), and the encoder architectures receiving the embeddings are covered in [Downstream Transformer Encoder Design](11-downstream-transformer-encoder-design) and [Single-Modality Baseline Classifiers](12-single-modality-baseline-classifiers).

Sources: [model.py](/src/models/model.py#L56-L58), [model.py](/src/models/model.py#L72-L84), [model.py](/src/models/model.py#L87-L111), [model.py](/src/models/model.py#L114-L120)

## Hands-On Verification

The module doubles as a standalone smoke test. Running `python -m src.models.embed_seq` from the repository root executes the `__main__` block, which: selects a model via the `SQN_EMBED_MODEL` string (default `esm2_650m`), toggles offline loading via `SQN_EMBED_LOAD_LOCAL`, builds three real LLPS-related protein sequences (including low-complexity rich repeats typical of phase-separating regions), instantiates the wrapper through the factory, and runs a no-grad forward pass. It then prints the batch embedding shape `(3, L_max, 1280)`, the mask shape `(3, L_max)`, and each sequence's true token count recovered by summing its mask row — a direct demonstration that the `(embeddings, masks)` contract round-trips correctly.

This is the quickest sanity check that your checkpoint acquisition path works: if the model was never cached locally, set `SQN_EMBED_LOAD_LOCAL = False` for the first run; subsequent runs flip it back to `True`.

Sources: [embed_seq.py](/src/models/embed_seq.py#L334-L355), [embed_seq.py](/src/models/embed_seq.py#L371-L388)

## Where to Go Next

The wrapper layer is the foundation for everything downstream. A natural reading progression from here:

1. **[SaProt Structure-Aware 3Di Sequences](7-saprot-structure-aware-3di-sequences)** — how the `saprot_*` inputs (amino acid + 3Di interleaved tokens) are constructed before reaching `ESM2_Embed`.
2. **[FINCHES Force-Field Interaction Maps](8-finches-force-field-interaction-maps)** — the second modality: residue interaction maps that complement sequence embeddings.
3. **[Interaction Map CNN Encoder](10-interaction-map-cnn-encoder)** — the learned `IntermapEmbed` CNN that projects those maps into the same 1280-dim space as `esm2_650m`, enabling late fusion.
4. **[Cross-Attention Sequence-Structure Fusion](9-cross-attention-sequence-structure-fusion)** — how sequence embeddings from this page meet intermap embeddings in attention.
5. **[Frozen Backbone Training Strategy](16-frozen-backbone-training-strategy)** — the training-loop consequences of the eval/no-grad/detach pattern shown above.
6. **[Checkpoints and Dataset Download Guide](3-checkpoints-and-dataset-download-guide)** — practical setup of `checkpoints/foundation_models/` referenced throughout this page.
