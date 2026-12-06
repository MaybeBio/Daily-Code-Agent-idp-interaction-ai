# Protein Language Models (ESM2 / ESM-C)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/README.md](converters/README.md)
- [converters/esm_lm.py](converters/esm_lm.py)
- [converters/esm_lm_layout_test.py](converters/esm_lm_layout_test.py)
- [converters/pdb.py](converters/pdb.py)
- [dev/oracles/af3_native_parity.py](dev/oracles/af3_native_parity.py)
- [dev/oracles/esm2_tower_parity.py](dev/oracles/esm2_tower_parity.py)
- [dev/oracles/intellifold2_upstream_runner.py](dev/oracles/intellifold2_upstream_runner.py)
- [dev/oracles/opendde_upstream_runner.py](dev/oracles/opendde_upstream_runner.py)
- [dev/oracles/openfold3_upstream_runner.py](dev/oracles/openfold3_upstream_runner.py)
- [dev/oracles/protenix_upstream_runner.py](dev/oracles/protenix_upstream_runner.py)
- [dev/oracles/rosettafold3_upstream_runner.py](dev/oracles/rosettafold3_upstream_runner.py)
- [docs/ported_models.md](docs/ported_models.md)
- [src/alphafold3/model/esm.py](src/alphafold3/model/esm.py)

</details>



### Purpose and Scope
This page documents the integration of Protein Language Models (PLMs) within `colabfold-jax`, covering JAX-native inference for **ESM2** and **ESM-C**, weight conversion pipelines, int8 quantisation schemes, rotary attention mechanics, tokenisation, and the language-model (LM) shims that bridge PLM representations into AlphaFold 3 feature streams. 

The inference towers run natively in JAX without depending on PyTorch at runtime, while the offline weight mapping infrastructure translates upstream TorchScript/Safetensors checkpoints into compact, storable parameter blobs.

Sources: `[src/alphafold3/model/esm.py:1-37]()`, `[converters/esm_lm.py:1-16]()`

---

## 1. Architectural Divergences: ESM2 vs ESM-C

Both models share a pre-LayerNorm transformer backbone with rotary attention and a uniform head dimension of 64, allowing a shared execution scan [src/alphafold3/model/esm.py:16-18](). However, they diverge across five precise architectural dimensions:

| Feature | ESM2 (Chai-1 Integration) | ESM-C (ESMFold2 Integration) |
| :--- | :--- | :--- |
| **QKV Projections** | Three separate `Linear` layers, with biases | One fused `Linear` layer, no biases |
| **Q/K Normalization** | None | `LayerNorm` over the full `d_model` |
| **Feed-Forward Network (FFN)** | `GELU`, with biases | `SwiGLU`, no biases |
| **Residual Scaling** | $x + f(x)$ | $x + \frac{f(x)}{\sqrt{n_{\text{layers}} / 36}}$ |
| **Embedding Scaling** | Scaled by $1 - 0.15 \times 0.8$ | Used as-is |
| **Readout States** | The **last** hidden state only | **All** $n+1$ hidden states |

Sources: `[src/alphafold3/model/esm.py:17-27]`, `[converters/esm_lm.py:82-104]()`

```mermaid
graph TD
    subgraph NaturalLanguageSpace["Natural Language Space"]
        A1["ESM2 3B Model (Chai-1)"]
        A2["ESM-C 6B Model (ESMFold2)"]
    end

    subgraph CodeEntitySpace["Code Entity Space"]
        B1["src/alphafold3/model/esm.py"]
        B2["converters/esm_lm.py"]
        B3["_esm2_block / _esmc_block"]
        B4["_rope / _layer_norm"]
    end

    A1 -->|Inference| B1
    A2 -->|Inference| B1
    A1 -->|Weight Mapping| B2
    A2 -->|Weight Mapping| B2
    B2 --> B3
    B1 --> B4

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
    linkStyle default stroke:#000,stroke-width:1px;
```
*Diagram 1: Mapping high-level PLM families to their implementation modules.*

Sources: `[src/alphafold3/model/esm.py:1-37]`, `[converters/esm_lm.py:1-16]()`

---

## 2. Vocabularies and Tokenisation

The tokenisation logic relies on NumPy and operates independently of JAX, allowing execution in PyTorch-only or offline conversion environments [src/alphafold3/model/esm.py:31-36](). 

The alphabet contains 33 tokens sharing identical ordering, except for index 31:
* **ESM2**: `<null_1>` [src/alphafold3/model/esm.py:59]()
* **ESM-C**: Chain separator `|` [src/alphafold3/model/esm.py:59]()

```python
# Vocabulary definition snippet
_COMMON = '<cls> <pad> <eos> <unk> L A G V S E R T I D P K Q N F Y M H W C X B U Z O . -'
ESM2_VOCAB = (_COMMON + ' <null_1> <mask>').split()
ESMC_VOCAB = (_COMMON + ' | <mask>').split()
```

### Key Tokenisation Functions
* `sequence_ids(seq, family='esmc', mask_x=False)`: Maps one-letter amino acid sequences to residue token IDs without `BOS`/`EOS` [src/alphafold3/model/esm.py:72-87](). Setting `mask_x=True` maps unknown residues (`X`) to the `<mask_1>` token, leveraging the language model's prior over unassigned or binder-variable positions [src/alphafold3/model/esm.py:75-81]().
* `lm_input_ids(token_ids)`: Wraps single or multi-chain inputs with `[BOS, ids..., EOS]`, inserting `[EOS, BOS]` boundaries between concatenated chains [src/alphafold3/model/esm.py:90-98]().

Sources: `[src/alphafold3/model/esm.py:54-98]()`

---

## 3. JAX Inference Engine and Rotary Attention

Inference executes via a shared `jax.lax.scan` over transformer blocks, handling weight-bound memory streams efficiently [src/alphafold3/model/esm.py:101-151]().

### Numerical Stability and Normalisation
* **Layer Normalization**: Reductions are strictly computed in `float32` precision regardless of activation dtype to prevent underflow:
  ```python
  x = x.astype(jnp.float32)
  m = x.mean(-1, keepdims=True)
  v = x.var(-1, keepdims=True)
  out = (x - m) * jax.lax.rsqrt(v + eps) * scale + offset
  ```
  Sources: `[src/alphafold3/model/esm.py:111-118]()`

### Rotary Embeddings (`_rope`)
Rotary Position Embedding (RoPE) applies frequency rotations partitioned across query/key head dimensions using the split-halves convention [src/alphafold3/model/esm.py:120-145](). It supports an optional `half_inv_freq` flag to match PyTorch/TorchScript checkpoint rounding artifacts (e.g., in Chai-1's traced ESM2 checkpoint) [src/alphafold3/model/esm.py:128-136]().

```mermaid
graph TD
    subgraph DataFlow["PLM Inference Data Flow"]
        N1["RawSequenceString"] -->|sequence_ids| N2["TokenIDArray"]
        N2 -->|lm_input_ids| N3["BOS/EOS Wrapped IDs"]
        N3 -->|Embedding Lookup| N4["ResidualStream"]
        N4 -->|lax.scan Blocks| N5["TransformerLayers"]
        N5 -->|_rope & _layer_norm| N6["RotaryAttentionOutputs"]
        N6 -->|Readout: Last or All Layers| N7["EmbeddingOutputMatrix"]
    end

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
    linkStyle default stroke:#000,stroke-width:1px;
```
*Diagram 2: Execution pipeline from input sequence to final hidden state outputs.*

Sources: `[src/alphafold3/model/esm.py:72-151]()`

---

## 4. Weight Conversion and Layout Normalisation

Converted weights are serialised into zstd-compressed Haiku parameter blobs (`<model>.bin.zst`) via `converters/esm_lm.py` [converters/README.md:3-4]().

### Layout Normalisation (`normalise_esmc_layout`)
HuggingFace-transformers and native ESM-C checkpoints employ different tensor naming and fusion conventions. The normalisation routine dynamically converts HuggingFace layouts into native structures:
* Fused QKV tensors (`attn.layernorm_qkv.weight`) are concatenated from separate `q_proj`, `k_proj`, and `v_proj` weights [converters/esm_lm.py:65-68]().
* SwiGLU projection weights (`ffn.fc1_weight`) are concatenated from `gate_proj` and `up_proj` [converters/esm_lm.py:74-75]().

```python
def derive_dims(sd, family):
  """Extracts layer count, model dimension, and head counts from checkpoint tensors."""
  ...
```
Sources: `[converters/esm_lm.py:32-104]()`

---

## 5. LM Shim and Pair Representation Integration

Certain ported architectures (such as Chai-1 from ESM2 3B and ESMFold2 from ESM-C) ingest language model embeddings directly into their downstream trunk features (`TOKEN` or pair representation streams) [src/alphafold3/model/esm.py:8-13](). 

* **ESM-C Layer Mixing**: Unlike ESM2 which extracts only the final hidden state, ESM-C consumes all $n+1$ hidden states and mixes them via a learned softmax. The attention mass peaks heavily on deeper layers (e.g., layers 78–80 hold over 58% of the mass in the 6B model) [src/alphafold3/model/esm.py:11-14]().
* **Int8 Quantisation**: Large towers (such as the ESM-C 6B model) are quantised to `int8` in-line during conversion to prevent memory exhaustion, streaming through `lax.scan` while dequantising dynamically per block [converters/README.md:105-111]().

Sources: `[src/alphafold3/model/esm.py:11-15]`, `[converters/README.md:91-111]()`

---