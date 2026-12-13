

The `converters/` package is the offline machinery that turns a published AF3-family PyTorch checkpoint — Boltz-2, Protenix-v2, OpenFold3, chai-1, ESMFold2 and siblings — into the single haiku parameter blob (`<model>.bin.zst`) that `run_alphafold.py` loads. This page documents the three load-bearing pieces: the **registry** that maps a `--model` name to an entry point, the **source table** that fetches the original checkpoint, and the **shared remapping primitives** that translate torch leaf names, layouts, and fusion conventions into AF3-haiku parameters. Quantization of the resulting blob, coverage auditing, and parity testing are covered on their own pages.

The design invariant that shapes everything: the served model path never imports torch, never downloads a multi-GB checkpoint, and never runs a converter. Conversion happens exactly once, here; the product is published and a normal run reads the finished blob.

Sources: [README.md](converters/README.md#L1-L9), [convert.py](converters/convert.py#L1-L13)

## Why Conversion Lives Outside the Runtime

The package is deliberately placed outside `src/alphafold3`. Conversion reads PyTorch checkpoints (a CPU `torch` build suffices) and imports `alphafold3` only for the blob record format in `alphafold3.model.params`, so `src` must be on `PYTHONPATH` — but nothing of this runs at inference or in CI. The runtime side of the contract is `model_registry`, which loads an already-converted `<model>.bin.zst` from a local `--model_dir` or Hugging Face. Each `<model>.py` module splits the same way: it maps *weights*, while the *forward* that consumes them lives in `src/alphafold3` — so loading a published blob never depends on the converter package.

Sources: [README.md](converters/README.md#L4-L6), [common.py](converters/common.py#L1-L12), [sources.py](converters/sources.py#L1-L7)

## The Conversion Pipeline

A conversion run is a three-stage pipeline driven by `python -m converters.convert --model <name> --out <dir>`: fetch the original checkpoint (unless `--checkpoint` is given), dispatch through the registry, and write every produced blob. The CLI then reports each `*.bin.zst` with its size and fails loudly if a converter produced none.

```mermaid
flowchart LR
    S["SOURCES table<br/>url / files / repo / local"] --> F["convert.fetch_checkpoint<br/>download or locate"]
    F --> R["CONVERTERS['--model']<br/>lazy entry point"]
    R --> M["family converter<br/>Dialect + weight map"]
    M --> P["common.py primitives<br/>t / interleave / stack_blocks ..."]
    P --> T["params tree<br/>{scope: {name: array}}"]
    T --> W["write_params_blob<br/>sorted records + __meta__"]
    W --> B["&lt;model&gt;.bin.zst"]
    B --> L["run_alphafold.py<br/>--model &lt;name&gt; --model_dir"]
```

Sources: [convert.py](converters/convert.py#L68-L116), [convert.py](converters/convert.py#L44-L75)

## The Registry: Lazy Entry Points and Variant Binding

The registry is a plain name table, `_ENTRY_POINTS`, mapping model name → `(module, function)` — one module per model or family, named for the model and matching the runner's `WEIGHTS` keys and `global_config.model`. The interesting behavior lives in the `_Converters` dict wrapper. Its `__missing__` resolves the name through `importlib` **on first use**, because importing a converter pulls in `alphafold3` and numpy, and the registry itself should stay importable without the whole model stack.

There is a subtler mechanism for families where one function serves several names: if the resolved function declares a `model_name` parameter, `__missing__` binds it with `functools.partial(fn, model_name=key)` after inspecting the signature. All ESMFold2-family releases (`esmfold2`, `esmfold2_fast`, `esmfold2_1`, `esmfold2_1_fast`, `esmfold2_lm600m`, `esmfold2_lm300m`) share `convert_esmfold2_weights`, whose parameter defaults to `'esmfold2'` — without the binding, converting any variant built the base model's graph and died in the variant-table check against the wrong row. Binding by signature inspection rather than a hand-maintained list means a converter that grows the parameter inherits the behavior automatically. Sibling entries that share a module without a `model_name` parameter enforce their identity instead at call time: `openbind0` and `protenix1` pin the *name* and refuse a checkpoint whose shape does not match it.

> [!TIP]
> When adding a registry entry whose converter already accepts a `model_name`/variant argument, you get correct per-variant binding for free — do not wrap the function yourself, or you defeat the signature-inspection path.

| registry name | module | entry point | multi-name handling |
|---|---|---|---|
| `openfold3`, `openbind0` | `openfold3.py` | `convert_openfold3_weights` / `convert_openbind0_weights` | same module; refuses a mismatched checkpoint by name |
| `esmfold2`, `esmfold2_fast`, `esmfold2_1`, `esmfold2_1_fast`, `esmfold2_lm600m`, `esmfold2_lm300m` | `esmfold2.py` | `convert_esmfold2_weights` | variant bound via `model_name` in `__missing__` |
| `protenix1`, `protenix2` | `protenix2.py` | `convert_protenix1_weights` / `convert_protenix2_weights` | same mapping; entry point pins the name, shape-checked |
| `intellifold2`, `opendde`, `boltz2`, `rosettafold3`, `chai1`, `bioemu2`, `helixfold3` | `<model>.py` | `convert_<model>_weights` | one-to-one |
| `mol1` | `mol1.py` | `convert_mol1_weights` | protenix2's mappers outside its split trunk |
| `esmc`, `esm2` | `esm_lm.py` | `convert_esmc_weights` / `convert_esm2_weights` | language-model towers, not AF3 models |

A module-level `__getattr__` completes the lazy surface: fetching e.g. `converters.boltz2`-style attributes resolves any entry-point function by name, and the four blob-io functions (`encode_record`, `read_blob`, `read_records`, `write_params_blob`) resolve into `common`. This keeps the import graph thin for callers that only want the io.

Sources: [__init__.py](converters/__init__.py#L1-L11), [__init__.py](converters/__init__.py#L12-L55), [__init__.py](converters/__init__.py#L58-L92), [__init__.py](converters/__init__.py#L95-L107)

## The Source Table: Four Delivery Modes

`sources.py` records, per model, where each *original* checkpoint comes from and why that particular one was chosen — pinned commits, mirrored buckets, and provenance notes are all captured here, not in prose. `convert.fetch_checkpoint` dispatches on which keys a row carries:

| row shape | fetch behavior | used by |
|---|---|---|
| `url` + `file` | download single archive into `--out`, skipping if present | openfold3, openbind0, protenix1/2, intellifold2, opendde, bioemu2, helixfold3, boltz2, mol1, rosettafold3 |
| `files` (list of `(url, rel)`) | download several archives into a directory; the converter receives the *directory* | chai-1 (five TorchScript modules + `distogram_head.pt` from `sokrypton/chai-lab@dgram`) |
| `repo` (+ `revision`, `allow`) | `huggingface_hub.snapshot_download` of a pinned snapshot — the converter needs `config.json` alongside the weights | esmfold2 family, esmc towers |
| `local` | not downloadable alone; raises with instructions to pass `--checkpoint` | `esm2` (ships inside chai-1's assets as a traced TorchScript archive) |

Two provenance details matter downstream. The ESMFold2 rows are pinned to 2.0 revisions because today's `main` of both repos is a 26 GB six-shard transformers layout; the 600M/300M tier points at Synthyra's repos, whose folding weights were verified bit-identical (all 820 tensors) to biohub's while adding exactly 93 confidence-head tensors. And the `esmfold2_1` rows carry a nested `confidence_head` spec — 2.1 is the pinned 2.0 checkpoint with the confidence head grafted from a second repo, since 2.1 ships only in the transformers layout. AlphaFold3 itself has no row: DeepMind already publishes a haiku blob, and its terms require a request rather than a fetch.

Sources: [sources.py](converters/sources.py#L1-L11), [sources.py](converters/sources.py#L20-L52), [sources.py](converters/sources.py#L115-L151), [convert.py](converters/convert.py#L44-L75)

## The Blob: A Self-Describing Record Format

`common.write_params_blob` is the single encoder of the `.bin` record format. Three properties define it. First, records are written **scope/name-sorted**, giving a stable byte layout for any converter that builds the same tree. Second, `add_meta` prepends the 64-byte `__meta__/__identifier__` record AlphaFold3's own blob carries — filled with the blob's file stem so a run can stamp weight provenance into every structure it writes. Third, the `convention` parameter (defaulted, so no converter needed touching) writes a separate `__meta__/__convention__` int32 record: it lands under the `__meta__` scope that loaders either skip or pass through to params, where haiku ignores what the graph never asks for — making every new blob self-describing even for an older library.

The convention counter exists to cover *interpretation*, not provenance: it is bumped when a fix changes what the weights **mean** rather than only their values, so a blob and a library that disagree fail loudly instead of predicting quietly. Its history is instructive — v1 caught ESMFold2's restype alphabet being a *permutation* rather than a shift (a pre-permutation library would silently put AF3's gap column on a nucleic weight row); v2 recorded the DNA/N class ordering; v3 caught chai-1's confidence single→pair projections sitting on crossed token axes; v4 enforced ESMFold2's widened 451-column `z_init`/s_inputs.

```mermaid
flowchart TD
    P["params tree {scope: {name: array}}"] --> G["_check_no_dead_sibling<br/>X / X_1 all-zero-pair guard"]
    G --> B1["record: __meta__/__identifier__<br/>64-byte model-name stamp"]
    B1 --> B2["record: __meta__/__convention__<br/>int32 interpretation version"]
    B2 --> R["records: scope/name-sorted<br/>encode_record per tensor"]
    R --> Z["zstd stream (level 10)"]
    Z --> F["&lt;model&gt;.bin.zst"]
```

`write_records_blob` is the low-level sibling that writes `(scope, name, array)` records verbatim with no dtype coercion — required for quantised blobs and for ESM-C at all, because the record header packs payload length as a *signed* 32-bit int and the tower's fused fc1 stack is one 5.27 GiB tensor (quantising to int8 during conversion keeps every record under the 2 GiB ceiling and never materialises the unwritable float32 blob). `read_blob` closes the loop for round-trip checks, and `tree_to_records` flattens a tree into the sorted record list.

Sources: [common.py](converters/common.py#L27-L40), [common.py](converters/common.py#L42-L76), [common.py](converters/common.py#L128-L160), [common.py](converters/common.py#L195-L200)

## Write-Time Guards: The Dead-Sibling Check

`_check_no_dead_sibling` refuses a blob where one of a `X` / `X_1` pair is all-zero and the other is not. Haiku appends `_1` when a transform creates the same module name twice, so converters sometimes satisfy both names by zero-filling one — and that belief ("only `_1` is live") is a property of the *forward*, not of the checkpoint. The incident that motivated the guard: the OpenDDE atom encoder used to build the atom pair twice with the first output discarded, so the live parameters were the `_1` set and the base names were zero-filled. When the discarded call became `need_pair=False`, nothing created `_1` any more — and the diffusion atom encoder silently moved onto the zero base params. Both names were present, the loader was satisfied, the coverage gate reported zero unmapped; the only signal was the numbers: 0.464 Å/atom versus 0.0054 Å/atom on a denoise step. Hence the guard sits at *write* time, where intent is expressible, and the fix is to write the real weights to **both** names.

Sources: [common.py](converters/common.py#L79-L126)

## Weight Remapping Primitives: The Four Schema Tags as Functions

The remapping core rests on an observation: the AF3-lineage families all target the *same* vendored haiku graph, so the reshape/transpose math per module is identical across them — only the torch leaf names and the fusion mode differ. The primitives therefore encode exactly the four schema tags:

| primitive | torch layout → haiku layout | schema tag |
|---|---|---|
| `t(w)` | Linear `(out, in)` → `(in, out)` | `T` |
| `qk_grid(w, H, D)` | GridSelfAttention Q/K `(H·D, in)` → `(H, D, in)` | `reshape` |
| `v_std(w, H, D)` | V / standard Q/K `(H·D, in)` → transpose → `(in, H, D)` | `T_reshape` |
| `gating_grid(w)` | trunk gating, kept as `(H·D, in)` | `id` |

On top sit per-module helpers: `ln` maps torch `weight/bias` to haiku `scale/offset`; and the two *fusions* that recur everywhere — `interleave` fuses GLU `a/b` projections into `(in, 2·hidden)` with **a on even, b on odd columns** (triangle-multiplication projection/gate), while `block_concat` fuses SwiGLU halves as **contiguous blocks `[a|b]`** (transition1). Which of the two a graph reads is the single most consequential layout fact in the whole package.

> [!TIP]
> Fusion-axis confusion is the canonical silent-parity bug in this domain: a checkpoint fused as contiguous halves written straight into a graph that reads the axis as an interleave runs fine and predicts subtly wrong. The converters handle it by *splitting the source, then re-fusing with the correct axis* — see `triangle_mul`'s `block` mode.

Sources: [common.py](converters/common.py#L203-L254), [common.py](converters/common.py#L1-L12)

## The Dialect Pattern: Leaf Names + Fusion Mode

`Dialect` is a frozen dataclass holding one family's torch leaf names for every shared module — transition, triangle multiplication, grid attention, single attention, MSA pair-weighted averaging, outer product mean, adaLN, and the diffusion block — plus its fusion mode flags (`tr_mode`, `tm_fused`, `opm_out_direct`, `d_ct_mode`). `DIALECT_INTELLIFOLD2` supplies the defaults, because IntelliFold-v2 is "AF3 except the hidden sizes": the stock module tree at widened channels, so its converter is a dialect at defaults plus a map of prefix paths.

| fusion knob | values | meaning |
|---|---|---|
| `tr_mode` (transition) | `prefused` / `swiglu` / `block` / `fused` | single `linear`+`linear_o` vs. two SwiGLU halves concatenated vs. block halves vs. one `2·hidden` Linear split by torch `.split` |
| `tm_fused` (tri-mul) | `True` / `False` / `bundle` / `block` | pre-fused pair of projections vs. separate a/b tensors vs. one `4·h` `proj_bundle` chunked four ways vs. `2·dim` chunked two ways |
| `opm_out_direct` | bool | OPM output stored as `output_w/output_b` directly vs. reconstructed `(c_z, c_h²) → (c_h, c_h, c_z)` |
| `ga_mha` / `sa_mha` | sub-module name or `''` | nested `mha.` q/k/v leaves vs. flat names (RF3's `to_q`/`to_k`/…) |

A telling detail in `triangle_mul`: the **incoming** direction swaps the a/b roles — for the split, bundle, and block modes alike — because AF3's incoming triangle multiplication reads the paired projections in the opposite order. The bundle path also demonstrates the split-then-refuse discipline: the forward splits `proj_bundle` into `(signal, gate_logits)` then chunks each half into `(left, right)`, while the haiku graph reads the projection axis as an interleave — so the converter cuts the fused tensor to a/b and re-fuses with `interleave`.

Sources: [common.py](converters/common.py#L257-L333), [common.py](converters/common.py#L359-L405)

## Module Primitives: Composition from Blocks to Trunks

Each primitive returns a flat `{'sub/param': array}` dict under the block scope, reading leaf names through the dialect. `grid_attention` emits the q/k/v/gate/out projections plus the pair-bias projection, conditionally carrying RF3's gate/output **biases** (AF3's GridSelfAttention is bias-free) only when present in the checkpoint — so a dialect can add keys the graph feeds via a `use_bias` branch without breaking other families. `single_attention` composes the pair-logits norm/projection with the attention block; `msa_attention` handles the pair-weighted averaging; `outer_product_mean` takes an `lr_bias` escape hatch for RF3's trained left/right projection biases, which stock AF3's bias-free OPM has no slot for.

Two composites assemble the shared stacks. `pair_block` builds the pairformer pair stack (two tri-muls with outgoing/incoming roles, two grid attentions, one transition) — also the body of template blocks. `pairformer_block` adds single attention and single transition. In the diffusion column, `adaln` maps the adaptive LayerNorm into `single_cond_layer_norm/scale/bias` parameters, and `diff_attn_block` assembles one diffusion/atom-transformer block — with `cross=True` emitting per-key adaLN for q and k — while explicitly *omitting* the stack-level `pair_input_layer_norm`/`pair_logits_projection`, which belong to the caller because they are not per-block in the haiku layout.

```mermaid
flowchart TD
    D["Dialect<br/>leaf names + fusion modes"] --> T["transition"]
    D --> TM["triangle_mul"]
    D --> GA["grid_attention"]
    D --> SA["single_attention"]
    D --> MSA["msa_attention"]
    D --> OPM["outer_product_mean"]
    D --> AL["adaln / _cond_transition"]
    T & TM & GA --> PB["pair_block"]
    PB & SA & T --> PF["pairformer_block"]
    AL --> DAB["diff_attn_block"]
    ST["stack_blocks / stack_super<br/>zero-fill · reshape to super-blocks"] --> PF
    ST --> DAB
    PF & DAB & OPM & MSA --> MAP["family map<br/>map_intellifold2_to_af3 ..."]
    MAP --> PT["params tree"]
    PT --> WB["write_params_blob"]
```

Sources: [common.py](converters/common.py#L408-L528), [common.py](converters/common.py#L535-L589)

## Assembling the Tree: Stacks, Nesting, and the Key Grammar

The stacking layer turns per-block dicts into haiku's collapsed layer-stack parameters. `stack_blocks` stacks along a leading block axis with **block 0 as the key/shape reference**; a later block that omits a submodule (IntelliFold-v2's "dead" final MSA block, whose MSA-update submodules are absent) gets that slot **zero-filled**, matching the OF3/OpenDDE convention that the layer-stack parameter spans every block. A stack of *zero* blocks returns `{}` rather than crashing on `blocks[0]` — a fix prompted by ESMFold2's experimental line setting both `coda` and `lm_enc` to 0, where the IndexError read as a broken adapter and silently skipped two encoders across six releases. `stack_super` is the diffusion transformer's nested variant, reshaping `(n_blocks, …)` into `(n_super, inner, …)`.

The tree-building grammar is deliberately tiny, carried by `nest` and `populate`: a key `'sub/param'` nests a sub-scope; a bare `'param'` stays at the block scope; and the `'::'` marker (`'sub::name'`) denotes a parameter living at a *module's own scope* rather than inside a child module — the device behind `outer_product_mean`'s `'::output_w'`. `populate` decodes these into `params.setdefault(scope, {})[name]` merges, so a family map reads as a sequence of `C.populate(params, scope, C.nest(prefix, primitive(...)))` calls.

One primitive deserves special mention because it repairs a featurization mismatch **in weight space**: `fold_element_index_shift`. OpenFold3-lineage checkpoints featurise elements as `GetAtomicNumber() - 1` (0-indexed) while the graph uses 1-indexed atomic numbers. The graph once reconciled this by shifting the input inside the forward — with a per-model list of "who needs shifting" that fails silently when wrong (boltz2 and rf3 are 1-indexed and must *not* shift). The weight-space identity `one_hot(max(0, e−1)) @ W == one_hot(e) @ W[max(0, arange(n) − 1)]` replaces all of that with a single row gather, verified to `max|d| = 0`.

Sources: [common.py](converters/common.py#L596-L638), [common.py](converters/common.py#L641-L657), [common.py](converters/common.py#L162-L177)

## Layout Normalisation and Derived Dimensions (`esm_lm.py`)

The two protein-language-model towers — chai-1's ESM2 3B and ESMFold2's ESM-C — convert through the same machinery, and `esm_lm.py` holds only their **weight maps**; the forwards, vocabularies, and loader live in `alphafold3/model/esm` (see [ESM Language Model Towers in JAX](18-esm-language-model-towers-in-jax)). ESM2 arrives as a traced TorchScript archive rather than a state dict, but it is not opaque: `state_dict()` exposes the 621 tensors under ordinary ESM2 names.

ESM-C ships in two checkpoint layouts — the native Megatron-style one (`esmc.transformer.blocks.N.attn.layernorm_qkv.weight`, fused QKV; fused SwiGLU `ffn.fc1_weight`) and the HF-transformers one (`esmc.layers.N.self_attn.q_proj.weight`, separate q/k/v and gate/up/down). `normalise_esmc_layout` rewrites the transformers layout into native names before mapping; every correspondence was *measured* against a native copy of the same 300M tower, not inferred from names — exact to 0.0, and the two orderings a name cannot settle resolved as `concat(q, k, v)` and `concat(gate, up)` (reading gate/up the other way gives `max|d| = 3.88`). A checkpoint already in native layout passes through untouched, and the masked-LM `lm_head` is dropped since the tower consumes hidden states only. `derive_dims` then reads the tower's shape off the checkpoint itself — layer count from the block prefixes, `d_model` from the embedding, heads as `d_model // 64`, residual scale as the ESM3 scheme `sqrt(n/36)` — rather than hard-coding any of it, which is the same discipline the protenix2 converter applies to its family.

Sources: [esm_lm.py](converters/esm_lm.py#L1-L27), [esm_lm.py](converters/esm_lm.py#L32-L79), [esm_lm.py](converters/esm_lm.py#L82-L100)

## Correctness Boundaries and What This Page Does Not Cover

The package states its ground truth explicitly. The IntelliFold-v2 converter is **validated bit-for-bit** against IntelliGen's published `intellifold_v2.bin.zst`, including the reproduction of the fixed `__meta__/__identifier__` hash — so the composition of dialect, primitives, and map has an end-to-end byte-level witness, not just per-tensor checks. Conversely, the registry refuses ambiguity: entry points that share a module either bind the variant (`model_name`) or pin the name and shape-check the checkpoint.

Three adjacent topics are owned by other pages. Rewriting an existing blob under fp16/bf16/int8 storage is [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage) (`quantise.py`); finding checkpoint tensors the graph has *no slot for* — the direction load-time failures cannot see — is [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors) (`dev/audit_coverage.py`, with its four-outcome triage of duplicate/inert/sliced/real hits); and proving numerical equivalence against vendor code is [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code). The registry interacts with the runtime through [Model Registry & Per-Model Config](7-model-registry-and-per-model-config), whose `WEIGHTS` keys these converter names match.

Sources: [intellifold2.py](converters/intellifold2.py#L1-L24), [__init__.py](converters/__init__.py#L60-L73), [README.md](converters/README.md#L178-L200)

## Where to Go Next

To add a model of your own, follow [Adding a New Model Guide](16-adding-a-new-model-guide) — the recipe is exactly this page's pattern: register a name in `_ENTRY_POINTS`, record the checkpoint in `SOURCES`, write a `Dialect` (reusing `DIALECT_INTELLIFOLD2` when the module tree is stock AF3), compose the `common.py` primitives into a map, and validate against a published blob or the parity harness in [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code). For how the converted blobs are stored smaller and read back at run time, continue to [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage); for how unmapped checkpoint tensors are hunted down, see [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors).
