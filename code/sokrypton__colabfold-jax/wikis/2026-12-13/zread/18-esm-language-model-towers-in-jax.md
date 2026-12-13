

This page documents the two protein language-model towers that this fork runs natively in JAX — **ESM2** (chai-1's token feature stream) and **ESM-C** (ESMFold2's MSA substitute) — their shared forward scan, the int8 weight engineering behind them, the pair-representation shim that turns ESM-C hidden states into ESMFold2's `lm_pair`, and the parity gates that verify all of it. The runtime is one file, `src/alphafold3/model/esm.py`; the weight mapping is `converters/esm_lm.py`; the verification harness lives under `dev/oracles/`. This page sits in the Deep Dive track between the [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network) and [BioEmu2 Trunk & Steering Modes](19-bioemu2-trunk-and-steering-modes), and assumes you have read the [Architecture Overview](6-architecture-overview).

## Why Two Towers Share One File

The split between running and converting is deliberate and structural: running a tower is inference, so it lives in `alphafold3.model.esm`, while `converters/esm_lm.py` only maps weights. The stated invariant is that *loading a published blob must never depend on the conversion package being installed*, for the same reason `params._dequantise_records` does not import it. This also means `esm.py` imports jax softly at module level — the vocabularies below are read by native-parity gates that run in torch-only environments, so nothing heavier than numpy may be imported at module scope.
Sources: [esm.py](src/alphafold3/model/esm.py#L1-L37), [esm_lm.py](converters/esm_lm.py#L1-L16)

Both towers are pre-LayerNorm transformer stacks with rotary attention and the same `head_dim` of 64, so a single `lax.scan` body template carries both. They differ in exactly five places, which is the whole reason one file can carry them — and the docstring tabulates those differences as the architecture's contract:

| Aspect | ESM2 (chai-1) | ESM-C (ESMFold2) |
|---|---|---|
| QKV projection | three separate Linears, with bias | one fused Linear, no bias |
| Q/K normalisation | none | LayerNorm over the **full** `d_model` |
| FFN | GELU, with biases | SwiGLU, no biases |
| Residual | `x + f(x)` | `x + f(x) / sqrt(n_layers / 36)` |
| Embedding scaling | scaled by `1 - 0.15·0.8` (token dropout at inference) | used as-is |
| Read-out | the LAST hidden state | ALL `n+1` hidden states |

Sources: [esm.py](src/alphafold3/model/esm.py#L8-L36), [esm_lm.py](converters/esm_lm.py#L82-L103)

The downstream roles justify why both matter. ESM2 3B supplies most of chai-1's token feature stream — zeroing it drops the token embedding to correlation 0.327 of chai's and folds a natural protein to 5.70 Å where chai reaches 0.642. ESM-C is ESMFold2's *alternative to an MSA, not an extra on top of one*: it consumes all `n+1` hidden states and mixes them with a learned softmax, so the tower cannot be truncated from the top — the mix peaks on the last layers, with layers 79/80/78 holding 58% of the mass for the 6B.
Sources: [esm.py](src/alphafold3/model/esm.py#L8-L14)

The end-to-end dataflow, from sequence to the two consumers:

```mermaid
flowchart TB
    subgraph TOK["Tokenisation — numpy only, no jax required"]
        SEQ["protein sequences"] --> IDS["sequence_ids → lm_input_ids<br/>[BOS, ids..., EOS]"]
    end
    subgraph TOWER["Shared forward — _forward_impl"]
        IDS --> EMB["embed gather<br/>(soft one-hot → matmul, precision 'highest')"]
        EMB --> SCAN["jax.lax.scan(jax.checkpoint(body))<br/>weights stay int8, dequantised per block"]
        SCAN --> FN["final LayerNorm"]
    end
    FN -->|"esm2: last state"| E2["(L, d_model)<br/>chai-1 token stream"]
    FN -->|"esmc: all n+1 states"| EC["(L, n_layers+1, d_model)"]
    E2 --> CHAI["chai-1 trunk<br/>(featurisation convention 'esm')"]
    EC --> SHIM["shim: layer mix → lm_projection →<br/>downproject → outer product → pair MLP"]
    SHIM --> LP["lm_pair (L, L, c_z)<br/>→ ESMFold2 trunk"]
```

Sources: [esm.py](src/alphafold3/model/esm.py#L253-L298), [esm.py](src/alphafold3/model/esm.py#L754-L779)

## Vocabularies and Tokenisation

The two alphabets are the same 33 tokens in the same order and differ in exactly one slot: index 31 is ESM2's `<null_1>` and ESM-C's chain separator `|`. They are kept apart rather than shared because a silent one-token drift is precisely the failure that would survive every shape check — the comment calls this out as the one thing that must not drift between this side and the native one. Special indices are `BOS=0, PAD=1, EOS=2, MASK=32`.
Sources: [esm.py](src/alphafold3/model/esm.py#L54-L69)

`sequence_ids` maps one-letter codes to residue token ids and carries a semantically loaded option: `mask_x` sends `X` to `<mask>` rather than to the X token. The distinction is not cosmetic — X is a residue the model has *seen* in real sequences, while `<mask>` is the token the model was *trained to fill in*, so its embedding is the LM's prior over what belongs there; the docstring cites Protein-Hunter's `replace_x_with_mask` as using exactly this for binders whose sequence is not yet decided. `lm_input_ids` then wraps one chain as `[BOS, ids..., EOS]`; multi-chain inputs insert `[EOS, BOS]` between chains with `sequence_id = cumsum(ids == BOS) - 1`, set to `-1` on PAD, restricting attention to within a chain.
Sources: [esm.py](src/alphafold3/model/esm.py#L72-L97)

## One Scan, Two Block Bodies

The block bodies are where the five-difference table becomes code. `_esmc_forward_block` computes `LayerNorm(x) @ fused_qkv`, splits into q/k/v, applies the q/k LayerNorms over the full `d_model` (explicitly *not* per head), attends, and scales *both* residuals by `1/sqrt(n_layers/36)` — the ESM3 scheme, read off the checkpoint by `derive_dims`. Its FFN splits the fused `fc1` in half and computes `silu(h[:n]) * h[n:]` — SwiGLU. `_esm2_forward_block` deletes the scale (ESM2 does not scale residuals), projects q/k/v separately with biases, and uses exact GELU (`approximate=False`).
Sources: [esm.py](src/alphafold3/model/esm.py#L218-L243), [esm_lm.py](converters/esm_lm.py#L82-L103)

Rotary position embedding is shared but carries one family asymmetry: `half_inv_freq` rounds the frequencies to float16 for ESM2, because chai's ESM2 trace stores `rot_emb.inv_freq` as an fp16 *buffer* of `traced_sdpa_esm2_t36_3B_UR50D_fp16` — so even cast to fp32 it rotates by fp16-rounded angles. Exact frequencies read 1e-2 max|d|/rms against that trace on a 458-residue chain; rounded, 2e-5. The angles themselves are always computed in float32 (the position index is exact there and not in bfloat16) and then cast to the carry dtype so the residual stream is not promoted — breaking the scan's carry dtype would break the scan.
Sources: [esm.py](src/alphafold3/model/esm.py#L120-L144)

ESM2 has one final easy-to-miss input scalar: `_ESM2_TOKEN_DROPOUT = 1 - 0.15·0.8`. Native training rescales the embedding by `(1 - mask_ratio_train)/(1 - mask_ratio_observed)`; at inference there are no `<mask>` tokens so the observed ratio is 0 and this collapses to a constant. Dropping it shifts *every* hidden state.
Sources: [esm.py](src/alphafold3/model/esm.py#L245-L250)

Attention runs on the shared kernel — `components.attention.dot_product_attention`, the same dispatch the AF3 trunk and AF2 use — rather than a hand-rolled `(heads, i, j)` logits softmax, so flash dispatch, odd-length padding guards and float32 fallbacks reach the tower too. No mask or bias is passed: the towers run one sequence at a time at exact length, so there is no padding to exclude. The compute dtype is float32 throughout, with bfloat16 *measured and rejected*: native runs ESM-C at bf16 and accuracy would be acceptable (`lm_z` correlation 0.999969 vs 0.999976), but the forward is weight-bound at these lengths — the 6B streams 6.36 GB of int8 through the scan against attention over a few hundred tokens, so peak VRAM was identical (7.93 GB) either way. LayerNorm is float32 regardless, since a mean/variance over the full `d_model` is the reduction bf16 is worst at.
Sources: [esm.py](src/alphafold3/model/esm.py#L147-L215)

## Performance Engineering: int8, Scan, and Compile Caches

The single most consequential implementation decision is `lax.scan` over the blocks with **weights as the scanned axis**. A Python loop traced all 80 of ESM-C's blocks into one graph and moved each block's weights to the device as it went, so the whole 25 GB tower ended up resident and a 23 GB card ran out on the last few layers — native torch never hits this because it executes eagerly and frees as it goes. Scanning compiles one block body and keeps the weights int8 on the device, dequantising inside the body via `_deq`: 6.35 GB resident instead of 25.4 GB.
Sources: [esm.py](src/alphafold3/model/esm.py#L335-L376), [esm.py](src/alphafold3/model/esm.py#L162-L166)

The scan body is wrapped in `jax.checkpoint`: a backward pass through an unrematerialised scan stores all 80 blocks' activations — 10.55 GiB on a 70-token sequence. It is free when there is no backward pass, since checkpoint only recomputes during one. The forward itself is jitted with a small `_JIT_CACHE` keyed on everything the trace depends on (`family, heads, head_dim, scale, all_states`); weights are a runtime argument so they do not bake into the executable. Jitting was not a micro-optimisation: un-jitted cost ~2 s per call of pure tracing (8 blocks took 2.09 s, 80 took 2.20 s), and jitting took L=68 from 1.86 s to 0.13 s.
Sources: [esm.py](src/alphafold3/model/esm.py#L285-L293), [esm.py](src/alphafold3/model/esm.py#L349-L355)

Because `jax.jit` compiles per input shape, every new sequence length pays a fresh compile — measured at 4.24 s, 3.19 s and 2.72 s for L=68, 69, 70, versus 0.05 s for an already-compiled length. `precompile(lengths, p, dims)` builds those executables from `ShapeDtypeStruct`s alone, so ~3 s of compilation and 0.46 s of tracing can happen before the first fold; the executables land in jax's own caches and persist across processes when `--cache_dir` is set.
Sources: [esm.py](src/alphafold3/model/esm.py#L467-L506)

Two storage caches complete the path. The unpacked `.npy` cache eliminates repeated zstd decompression — zstd buys 14% (5.5 GB vs 6.4) but costs 13 s of single-threaded decompression on every load, which was 59% of a 21 s load, and one-frame decompression cannot be parallelised; the cache is written to a temp directory and renamed so an interrupted write leaves nothing to trust, and read back memory-mapped because the scan uploads each block's pages exactly once, in order. The device cache (`AF3_ESM_DEVICE_CACHE=1`) is OFF by default — the default is the point: holding 6.36 GB for the 6B tower on a 23 GB card trades 2% of one fold (~0.6 s upload per ~2.6 s call) against a materially higher OOM risk during the fold itself.
Sources: [esm.py](src/alphafold3/model/esm.py#L412-L464), [esm.py](src/alphafold3/model/esm.py#L383-L409)

`load()` reads the blob deliberately *not* through `params.get_model_haiku_params`, which would dequantise on load and put 25.4 GB of float32 into host memory on the way to a 23 GB card. Only the block weights stay int8 (only they are scanned and only they are big enough to matter); everything else — notably `embed/weights`, the input to the whole stack — is dequantised at load. The tower is also fetched on demand (5.5 GB) if absent, but *refuses rather than fetches* when the directory holds a *different* tower's blob: running a different tower at a different width shows up as nothing worse than a shape mismatch several steps later, or a silently worse fold.
Sources: [esm.py](src/alphafold3/model/esm.py#L509-L601)

> [!TIP]
> Leaving the embedding table as raw int8 codes silently scaled the tower's input by its per-channel scales and read correlation 0.19 against native — with layer 0 already at 0.89. The int8/dequantise boundary (blocks yes, embedding no) is load-bearing, not an aesthetic choice.

## Weight Engineering: From Checkpoints to int8 Blobs

ESM2 arrives as a **traced TorchScript archive**, not a state dict — which is why chai-1's language model stayed in torch for so long. The archive is not opaque: `torch.jit.load(...).state_dict()` yields the 621 tensors under their ordinary ESM2 names, so it converts like any other checkpoint.
Sources: [esm_lm.py](converters/esm_lm.py#L8-L16), [esm_lm.py](converters/esm_lm.py#L166-L176)

ESM-C has the opposite problem: the *same tower ships in two layouts*. The native layout uses a fused QKV (`esmc.transformer.blocks.N.attn.layernorm_qkv.weight`) and a fused SwiGLU `ffn.fc1_weight`; biohub's newer ESMC-300M-1500000 and ESMC-600M-1500000 ship the HF-transformers layout (separate q/k/v, separate gate/up/down), and a fresh conversion died on `KeyError: 'esmc.embed.weight'` — an error naming neither the layout nor the repo. `normalise_esmc_layout` rewrites the HF layout into the native one, and critically, every correspondence was *measured against a native copy of the same 300M tower*, not inferred from names: all are exact to 0.0, and the two orderings a name cannot settle came out as `concat(q, k, v)` and `concat(gate, up)` — the reverse reads max|d| 3.88. A checkpoint already in native layout is returned untouched.
Sources: [esm_lm.py](converters/esm_lm.py#L32-L79), [esm_lm_layout_test.py](converters/esm_lm_layout_test.py#L24-L35)

Dimensions are read off the checkpoint rather than hard-coded (`derive_dims`): layer count from block-key fan-out, `d_model` from the embedding, `ffn_hidden` from the fused fc1 (halved for ESM-C's SwiGLU), head count as `d_model // 64`, and `residual_scale = sqrt(n/36)` for ESM-C versus 1.0 for ESM2. The layout test then pins the whole normalisation: the two concat orderings ("the reverse of either is a silently wrong tower"), pass-through of native and non-ESM-C checkpoints, and identical dims from both layouts.
Sources: [esm_lm.py](converters/esm_lm.py#L82-L103), [esm_lm_layout_test.py](converters/esm_lm_layout_test.py#L36-L62)

Quantisation is fixed at `QUANT_SCHEME = 'int8'` — "the towers are int8, full stop," not an overridable default. For ESM-C float32 *cannot* be written at all: the record header packs payload length as a signed 32-bit int and the fused fc1 stack is a single 5.27 GiB tensor, so an fp32 write dies partway with a `struct.error`. Conversion happens in `convert_tower` rather than through [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage)'s `requantise_blob`, because there is no fp32 blob to read — and for ESM-C there could not be one. The measured cost: ESM2 reads correlation 0.9999498 against the traced torch model and ESM-C's hidden states are ≥ 0.9998 per layer.
Sources: [esm_lm.py](converters/esm_lm.py#L179-L222)

One blob-layout choice is ESM-specific: `split_stacked_blocks` writes the transformer blocks one record per layer instead of one stacked array. ESM-C's stacked fc1 is 17.8 GB in float32 and still 4.4 GB in int8 — over the 2 GiB a record header can describe — so splitting puts the largest record at ~56 MB and makes the int8 scales *per block* rather than shared across all layers, which is strictly more accurate; `load` restacks them on read. Blobs are named after the **tower** (`esmc`, `esmc_300m`, `esmc_600m`), not the family, because ESMFold2's variants are trained against step-matched ESM-C snapshots and the directory must say which one it holds. This is the same remap-then-emit discipline as the [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping), with unmapped tensors policed by the [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors).
Sources: [esm_lm.py](converters/esm_lm.py#L215-L252)

> [!TIP]
> The read-out asymmetry is hidden in `_forward_impl`: for ESM-C, layer `n+1` is set *post* the stack's final LayerNorm while the other n are the raw residual stream. Returning the pre-norm value on the last layer reads correlation 0.909 against native where every other layer is ≥ 0.9998 — a one-line bug that only the last layer catches.

## The LanguageModelShim: Hidden States to Pair Representation

The tower forward stops at ESM-C's hidden states; turning those into ESMFold2's pair representation is ESMFold2's own machinery — a layer mix over all `n+1` states, a projection, a downprojection, and an outer product — with no AlphaFold 3 counterpart to reuse. It runs at fold time, which is what decides its home in `esm.py` rather than the converters. Each ESMFold2 release trains its own shim, written beside the blob as `<model>.lm.npz`, and the coupling is quantified: using another release's shim reads correlation 0.026 against native and moves a fold from 0.96 Å to 8.8. `lm_pair_for` exists precisely so this three-step knowledge (pick the release's tower, run it, apply its own shim) lives in one place.
Sources: [esm.py](src/alphafold3/model/esm.py#L722-L751), [esm.py](src/alphafold3/model/esm.py#L782-L809)

The shim's arithmetic has three measured subtleties. The layer mix `combine` is softmaxed at conversion time, so it folds to a plain `(num_layers,)` array, and it is applied *before* the projection: `lm_projection` is linear and shared across layers, so `sum_k c_k(LN_k @ W) == (sum_k c_k LN_k) @ W` exactly (7e-7 relative) — one matmul instead of `num_layers` of them. Matmuls run under `jax.default_matmul_precision('float32')`: tf32 took the shim to 7e-4 relative, and the trunk amplifies an injection error by ~50x, landing at the same magnitude as a bug this port already fixed. And the `SingleToPair` outer product carries *both* the product and the difference `[x⊗x, x−x]`, so the pair rep sees magnitude and direction, not just agreement.
Sources: [esm.py](src/alphafold3/model/esm.py#L754-L779), [esm.py](src/alphafold3/model/esm.py#L812-L833)

It is jax rather than numpy because the `(L, L, c_z)` tensors made it anything but cold-path: on the host it cost more than the 6B tower's forward and grew as L² — 2.4 s at 340 tokens, of which the GELU's erf and two LayerNorms were 86%. The returned value is a jax array, deliberately not `np.asarray` — that conversion was the last host round trip in the chain and it severed the gradient (see below).
Sources: [esm.py](src/alphafold3/model/esm.py#L733-L734), [esm.py](src/alphafold3/model/esm.py#L825-L832)

## Multi-Chain Equivalence: Separately Is Exactly

Native ESMFold2 wraps a complex as `[BOS] a [EOS BOS] b [EOS]` with `sequence_id = cumsum(ids == BOS) - 1` and builds its attention mask as `sequence_id_i == sequence_id_j`. That means every chain sees exactly its own `[BOS, chain, EOS]` window and nothing else — and since rotary attention depends only on the relative offset `i - j`, which does not change with where the chain starts in the stream, running each chain *separately* is bit-for-bit **equal** to the wrapped form, not an approximation of it. The comment stresses this was read off the native source rather than assumed: no self-consistency test can distinguish "attention restricted to a chain" from "no restriction", because both give the same answer on one chain.
Sources: [esm.py](src/alphafold3/model/esm.py#L641-L667)

This design also buys speed for free: native's own multi-chain path *refuses* `sequence_id > 0` under `flash_attention_2` and tells the caller to reload with sdpa or eager, while one-chain-at-a-time never builds a mask and keeps the fast kernel. `embed()` returns ESM-C states as `(sum(len(s)), n_layers+1, d_model)` and ESM2 as `(sum(len(s)), d_model)`, with chains concatenated in the order the featuriser lays protein tokens out — the rows must land on the batch's tokens in order.
Sources: [esm.py](src/alphafold3/model/esm.py#L664-L672)

## Differentiability: lm_pair_in_graph

The plain-integer embedding *gather* is why the tower was originally not differentiable at its input, and that single line is the structural reason `lm_pair` entered the AF3 graph as a constant: a design loop changes `soft_seq` and the ESM-C hidden states do not move. This is the measured cause of the gradient attenuation for the ESMFold2 family — `esmfold2_fast` loses 38x once its real ESM-C input is supplied. The fix: when `ids` is a `(n_len, vocab)` distribution, `_forward_impl` substitutes a matmul against the embedding table — identical arithmetic for a one-hot, since every other term is exactly `0·x` — which carries a gradient.
Sources: [esm.py](src/alphafold3/model/esm.py#L256-L278)

The soft path has a precision contract: `precision='highest'` is *required, not tidiness*. A plain float32 matmul goes through TF32 on Ampere-or-later GPUs, and at a 10-bit mantissa even `1.0·x` loses precision — measured max 9.15e-04 on values of scale 0.209, ~4e-3 relative, against an exact gather.
Sources: [esm.py](src/alphafold3/model/esm.py#L268-L276)

Even with the tower differentiable, `lm_pair` still reached the graph as a constant via the host round trip: hidden states pulled back to numpy and re-attached by `model_features._attach_lm_pair` sever the chain. `lm_pair_in_graph` performs the same computation traced *into the caller's graph*, called from inside a haiku transform so one `jax.grad` runs `soft_seq → tower → shim → trunk`. It is deliberately **not** jitted — `forward()`'s own jit cache is right for a standalone call and wrong here, since a nested jit would compile the tower separately and hand back a constant again.
Sources: [esm.py](src/alphafold3/model/esm.py#L302-L332)

```mermaid
flowchart LR
    subgraph OFFLINE["Offline — converters/esm_lm.py"]
        CKPT["TorchScript (ESM2)<br/>or HF/native ESM-C"] --> NORM["normalise_esmc_layout"]
        NORM --> MAP["map_tower → records"]
        MAP --> Q["quantise int8<br/>split_stacked_blocks"]
        Q --> BLOB["tower.bin.zst<br/>+ release .lm.npz shim"]
    end
    subgraph FOLD["Fold time — alphafold3.model.esm"]
        BLOB --> LOAD["load(): restack, dequantise non-blocks"]
        LOAD --> FWD["forward(): scan + jit cache"]
        FWD --> SHIM["shim(): layer mix → pair rep"]
        SHIM --> ATT["model_features._attach_lm_pair<br/>(host path: constant)"]
        SHIM -.->|"lm_pair_in_graph<br/>(haiku transform: gradient kept)"| TRUNK["AF3 trunk"]
        ATT --> TRUNK
    end
    REG["model_registry + weights<br/>(tower fetch, ESMFOLD2_VARIANTS)"] --> LOAD
```

Sources: [esm_lm.py](converters/esm_lm.py#L195-L252), [esm.py](src/alphafold3/model/esm.py#L782-L833)

## Parity Gates and Operating Interface

The tower's claims are enforced by gates in `dev/oracles/`, consistent with the methodology in [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code): `esm2_tower_parity.py` (the fp16-rounded rotary frequencies), `esmfold2_gate_esmc_int8.py` (int8 acceptance), `esmfold2_ablate_lm.py` and `esmfold2_msa_vs_lm.py` (what the language model buys against an MSA), `esmfold2_bench_lm_cost.py` and `esmfold2_bench_sweep.sh` (cost), plus `lm_inputs.py` for native-side input construction. The headline parity numbers to hold any change against: ESM2 correlation 0.9999498 against the traced torch model; ESM-C hidden states ≥ 0.9998 per layer (with the layer-80 read-out caveat above); layout normalisation exact to 0.0.
Sources: [esm_lm.py](converters/esm_lm.py#L179-L192), [esm.py](src/alphafold3/model/esm.py#L356-L361)

For direct operation, the module is its own CLI and the embedding entry points share one contract:

| Interface | Signature / flags | Returns |
|---|---|---|
| CLI | `python -m alphafold3.model.esm --family esm2 --sequence ... --out esm.npz` | ESM2: `esm` + `sequences` arrays |
| CLI | `python -m alphafold3.model.esm --family esmc --json fold.json --out hid.npz` | ESM-C: `lm_hidden`, `(L, n_layers+1, d_model)` |
| `embed()` | `(sequences, model_dir, family, tower, mask_x)` | BOS/EOS-stripped rows, float32 |
| `forward()` | `(ids, params, dims, all_states)` | hidden states, BOS/EOS still attached |
| `precompile()` | `(lengths, params, dims)` | compiled executables from shapes alone |
| `lm_pair_for()` | `(model_name, sequences, model_dir)` | `(L, L, c_z)` pair rep, or `None` for LM-less models |

Sources: [esm.py](src/alphafold3/model/esm.py#L28-L29), [esm.py](src/alphafold3/model/esm.py#L614-L715), [esm.py](src/alphafold3/model/esm.py#L782-L809)

Tower selection follows the family/tower split: `family` is the *architecture* and names the blob, `tower` is the *trained tower* and names the directory and published file — ESMFold2's variants (`esmc`, `esmc_300m`, `esmc_600m`) are trained against step-matched ESM-C snapshots, so the registry wiring through [Model Registry & Per-Model Config](7-model-registry-and-per-model-config) decides which tower each ESMFold2 release consumes.
Sources: [esm.py](src/alphafold3/model/esm.py#L522-L554), [esm.py](src/alphafold3/model/esm.py#L691-L695)

## Where This Fits, and What to Read Next

The ESM towers are the input-producing periphery of the ported models, not part of the AF3 graph itself: chai-1 consumes ESM2's last state through the `esm` featurisation convention, and the ESMFold2 family consumes `lm_pair` into its trunk alongside the MSA pathway documented in [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer). If you are porting another LM-backed model, the branch-versus-transform calculus in [Porting Notes: Branches vs Weight Transforms](15-porting-notes-branches-vs-weight-transforms) applies directly here — the ESM-C layout normalisation is a pure weight transform, while the read-out asymmetry is a branch the weights force. The practical walkthrough for registering a new consumer is [Adding a New Model Guide](16-adding-a-new-model-guide), and the confidence heads that read downstream of the trunk are in [Confidence Heads & pLDDT/PAE](10-confidence-heads-and-plddt-pae).
