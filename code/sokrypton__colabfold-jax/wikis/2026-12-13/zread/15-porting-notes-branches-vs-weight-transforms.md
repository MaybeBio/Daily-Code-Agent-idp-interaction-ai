

This page is the engineering record of this repository's first weight port — OpenFold3 (PyTorch) weights onto the AlphaFold3 (JAX/Haiku) graph — and the decision framework that port produced. Every difference between two implementations of the same architecture resolves into one of two mechanisms: an offline **weight transform** inside `converters/`, or a runtime **forward branch** gated on `global_config.model`. The skill this page teaches is knowing which side a given difference belongs to — and what silently breaks when you guess wrong. It covers the OpenFold3 port specifically; the models that followed are catalogued in [Ported Models](docs/ported_models.md) and the general registry in [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping).

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L1-L7), [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L30-L41)

## Two Mechanisms, One Port

The prerequisite for reading this page: PyTorch and the AF3 Haiku graph implement the *same algorithm* (which is why the weights are portable at all), but they disagree in two distinct ways. First, they store weights differently — names, layouts, fusion — which is pure representation. Second, they occasionally *compute* differently — masking semantics, LayerNorm placement, which axes a bias is read along — which is behaviour. Representation differences belong to the converter; behaviour differences belong to the graph. No amount of array reshaping can express "mask padded keys from every query", and no forward branch can absorb "this matrix is stored transposed" without contorting the shared code.

```mermaid
flowchart LR
    CKPT["PyTorch checkpoint<br/>(of3-p2-155k.pt)"] --> CV["converters/openfold3.py<br/>offline weight transforms:<br/>rename / transpose / fuse /<br/>permute / stack / fold"]
    CV --> BLOB["openfold3.bin.zst<br/>Haiku parameter blob"]
    BLOB --> LD["params loader<br/>(runtime never imports torch)"]
    LD --> GRAPH["shared AF3 Haiku graph"]
    MC["model_config.py<br/>membership tables<br/>(OPENFOLD3_LINEAGE,<br/>PER_BLOCK_PAIR_LAYER_NORM, ...)"] -- "gates forward branches" --> GRAPH
    CV -. "conventions folded<br/>into weight rows" .-> BLOB
```

The converter is deliberately *offline and outside* the served package: a normal run never imports torch, never downloads the checkpoint, never converts — it loads an already-converted blob. Conversion happens once, here, and the product is published. The forward branches, by contrast, live in the graph and execute on every inference — which is exactly why they are kept as narrow, table-gated exceptions rather than sprawled through the network code.

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L44-L48), [converters/README.md](converters/README.md#L7-L11), [converters/common.py](converters/common.py#L1-L12)

## What Belongs on the Transform Side

The transform side is systematic PyTorch → Haiku translation, and the OF3 port needed six classes of it. The reshape/transpose math for each module is identical across every AF3-lineage family, so `common.py` exposes shared primitives and each family is a `Dialect` — torch leaf names plus a fusion mode — plus a map:

| Difference | Transform | Why a transform suffices |
|---|---|---|
| Parameter names | `weight` → `weights`; `LayerNorm.weight` → `scale`; `LayerNorm.bias` → `offset` | Pure renaming; shapes and semantics unchanged |
| Linear storage order | Transpose: PyTorch `(out, in)` → AF3 `(in, out)` | Same bilinear form, different storage convention |
| Attention head layout | Q/K as `(H, D, in)` with `transpose_weights=True`; V as `(in, H, D)` | AF3's Q/K use per-head transposed weights, V does not |
| SwiGLU projection | Separate `linear_a` (gate) + `linear_b` → fused `[gate \| linear]` | A single fused matrix is column-concatenation of the two |
| Layer stacks | `blocks.0.*`, `blocks.1.*` → leading stacked axis | `hk.experimental.layer_stack` wants one stacked axis |
| Residue alphabet | Permute rows via `_AF3_TO_OF3_AATYPE` / `_AF3_TO_OF3_MSA` | Two codebases order residue classes differently |

The alphabet permutation is the subtlest of the six: AF3 uses 31 classes (`0-19` protein, `20` UNK, `21` GAP, `22-25` A/G/C/U, `26-29` DNA, `30` N) while OF3 uses 32 (`0-19` protein, `20` UNK, `21-25` RNA+N, `26-30` DNA+DN, `31` GAP). Protein and DNA indices coincide, but **RNA is offset by one and GAP/N occupy completely different slots** — and because every permuted matrix (`input_embedder.linear_s/linear_z_i/linear_z_j`, `msa_module_embedder.linear_s_input/linear_m`, the aux-head pairformer embeddings, the template pair embedder) has identical shape before and after, a shape check is structurally blind to getting it wrong.

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L66-L92), [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L77-L84), [converters/README.md](converters/README.md#L89-L91)

> [!TIP]
> The port's best example of the *migration pattern* branch → transform: the 0-indexed vs 1-indexed element convention was originally a forward branch that shifted the input inside the graph (`max(0, element - 1)`, requiring batch mutation plus a per-model list that is silent when wrong). It was later folded into the weights entirely: `fold_element_index_shift` gathers embedding rows instead — `one_hot(max(0, e-1)) @ W` equals `one_hot(e) @ W[max(0, arange(n) - 1)]` exactly, verified to `max|d| = 0`. When an algebraic identity exists, prefer folding the convention into the weights; the branch list that must be maintained disappears.

Sources: [converters/common.py](converters/common.py#L177-L192)

## What Belongs on the Branch Side

These changes live in `src/alphafold3/model/` and *cannot* be handled by the converter, because they reflect genuine differences in how OF3 and AF3 implement or apply the same algorithm. Each one changes what the computation does, not merely what the arrays look like:

| File | Change | Why |
|---|---|---|
| `model.py` | Element one-hot index shifted by −1 | OF3 featurizes elements as `GetAtomicNumber() - 1`; AF3 uses 1-indexed `GetAtomicNum()` |
| `network/atom_cross_attention.py` | `queries_single_cond *= queries_mask`; `keys_ref_space_uid` sourced from queries layout; `offsets_valid &= keys_mask` | OF3 masks padded query atoms and keys; unmasked AF3 code let padded atoms with `ref_space_uid=0` collide with token 0 — N-terminal CA–C read ~0.85 Å instead of 1.52 Å |
| `network/evoformer.py` | Bond matrix symmetrized in `_embed_bonds` | OF3 sets both `[i,j]` and `[j,i]` per bond; AF3 featurizes one direction only — ring bonds break without it (ATP ribose C–C ~2.0 Å) |
| `network/modules.py` | Pair bias axes swapped for column attention (`transpose=True`) | OF3 computes `Linear(z[k,q])` as the bias; AF3 computes `Linear(z[q,k])`. Weights were trained with OF3's convention |
| `network/diffusion_transformer.py` | Per-block pair LayerNorm + linear projection branch | OF3's `AttentionPairBias` carries its own `layer_norm_z` + `linear_z` per block; AF3 used one shared LN before the whole stack |
| `network/diffusion_head.py` + `noise_level_embeddings.py` | Fourier `w`/`b` loaded as Haiku params | OF3 stores them as `register_buffer`; AF3 hardcodes JAX constants that differ from PyTorch's RNG even at the same seed |
| `network/diffusion_head.py` | Two zero columns re-inserted into `features_1d` | OF3's restype/profile carries 32 classes to AF3's 31; elsewhere the extra class can be dropped from weights, but `single_cond` cannot |

Notice the pattern in the last row: the *same* 32-vs-31 alphabet difference appears on **both** sides of the divide. Where a bare `Linear` consumes the one-hot, the extra class contributes nothing and is dropped at conversion; where the width is structural (concatenated features feeding conditioning), the graph itself must widen. The side is decided by the computation, not by the symptom.

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L50-L63)

## How Branches Are Gated Today: Membership Tables, Not Flags

When the port was first written, every OF3 branch was gated on a single boolean, `global_config.of3_weights`, set via `--of3_weights`. That mechanism has been generalized, and the rename record is part of the documentation's own porting notes:

| Written then | Now |
|---|---|
| `global_config.of3_weights`, `--of3_weights` | Removed; each branch gated on `global_config.model` via membership tables in `src/alphafold3/model/model_config.py` |
| `convert_of3_weights.py` + `of3_weight_converter.py` | [`converters/openfold3.py`](converters/openfold3.py), run via `python -m converters.convert --model openfold3` |
| `of3_weight_converter_test.py` | `dev/openfold3_test.py` |
| `map_of3_to_af3` | `map_openfold3_to_af3` |

Either gating style leaves standard AF3 behaviour untouched when the model is `alphafold3` — that invariant is what makes the shared graph safe to extend. The registry itself now spans roughly twenty model names ([model_config.py](src/alphafold3/model/model_config.py#L33-L87)), and the branch-gating tables grew into a structured vocabulary, of which the OF3 port introduced the archetypes:

| Table | Members (OF3-relevant) | Governs |
|---|---|---|
| `OPENFOLD3_LINEAGE` | `openfold3`, `openbind0`, `opendde`, `boltz2`, `rosettafold3` + `PROTENIX_FAMILY` | Provenance: bond symmetrisation, element index, Fourier weight source |
| `PER_BLOCK_PAIR_LAYER_NORM` | `openfold3`, `opendde`, `boltz2`, `rosettafold3` + `PROTENIX_FAMILY` — **not** `openbind0` | Convention: where the diffusion transformer's pair LayerNorm runs |
| `TRANSPOSED_COLUMN_PAIR_BIAS` | models with OF3's transposed column-attention bias | The `modules.py` swap of pair-bias axes |
| `MASK_TRANSITIONS` | `openfold3`, `openbind0` only | Whether transition outputs are multiplied by the axis mask |
| `AFFINE_LAYER_NORMS` | Keyed by norm name, not by model | Which LayerNorms carry a trained offset |

The deepest lesson in that table is the **lineage-vs-convention split**, and `openbind0` is why it exists. Lineage is provenance — who derived their model from whom — and it correctly decides the bond symmetrisation, the element shift and the Fourier weights. But the per-block pair LayerNorm is a *convention*, and OpenFold3 changed it between releases: openbind is OpenFold3 by lineage and AlphaFold3 on this exact point. Deriving one list from the other would have made that impossible to express. Better still, the checkpoint *states* which convention it uses — preview-2 carries 24 per-block `blocks.N.attention_pair_bias.layer_norm_z.weight` tensors while openbind carries a single `diffusion_transformer.layer_norm_z.weight` — so membership can be read off the tensor tree instead of remembered.

> [!TIP]
> When adding a branch, first ask whether membership is provenance (key it on a lineage table) or behaviour (key it on a convention table whose membership you verify against the checkpoint's own parameter tree). The project's own history records family membership being stated per-release and then silently lost by the next release — naming the distinction explicitly is what prevents that class of bug.

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L8-L21), [model_config.py](src/alphafold3/model/model_config.py#L536-L563), [model_config.py](src/alphafold3/model/model_config.py#L209-L233), [model_config.py](src/alphafold3/model/model_config.py#L302-L308)

The framework has a hard boundary worth knowing: AlphaFold 2 is deliberately *not* in the `MODELS` registry. Every name there is a set of weights for the AF3 graph, selected by `global_config.model` — but AF2's trunk is MSA row/column attention where AF3 uses pair-weighted averaging, and its head is IPA over backbone frames where AF3 diffuses coordinates. **There is no weight transform between those graphs.** AF2 runs as a sibling network reached by its own runner (see [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network)) — the transform approach requires a shared architecture to begin with.

Sources: [model_config.py](src/alphafold3/model/model_config.py#L89-L105)

## The i/j Trap: When Correct-by-Name Is Wrong-by-Semantics

The most instructive porting bug in the record is not a layout error — it is a *semantic* error that every shape check passes. AF3 builds a pair representation from a single representation in three places, and the meaning of its `left`/`right` naming is **not consistent across them**:

```python
# evoformer._seq_pair_embedding
left_single[:, None] + right_single[None]          # out[i,j] = left[i] + right[j] → left is ROW i

# confidence_head._embed_features
out  = Linear(name='left_target_feat_project')(target_feat)            # [N, c]
out += Linear(name='right_target_feat_project')(target_feat)[:, None]  # out[i,j] = left[j] + right[i] → left is COLUMN j

# template_modules: to_concat order
to_concat.append((aatype[None, :, :], 1))          # index 2 → column j
to_concat.append((aatype[:, None, :], 1))          # index 3 → row i
```

OpenFold3, by contrast, consistently uses the evoformer convention — `linear_i` is always the row-i projection. So the by-name mapping `linear_i → left` is **correct in the trunk and wrong in the confidence head**, and `aatype_linear_1 → template_pair_embedding_2` is wrong for the same reason. The converter originally had both mappings by name; they are now crossed where required.

The symptom tells you where to look: a swap here transposes the pair embedding the confidence pairformer starts from, and **PAE is where it shows** — it is the only asymmetric confidence output, since PDE is explicitly symmetrized (`logits + logitsᵀ`) and pLDDT / experimentally-resolved come from the single representation. The general lesson for anyone building a converter: by-name weight maps embed assumptions about the *target graph's* semantics, and when the target is internally inconsistent, name-based mapping transposes silently. Square-matrix transposes and same-width projections match in shape no matter which way they are wired — only module-level numerical comparison against the native code can catch them.

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L86-L121)

## Silent-Error Classes, and the Guards Built Against Them

The i/j trap belongs to a family of errors the porting notes call out explicitly: TriangularMultiplication's incoming `a`/`b` projection weights were swapped; and `msa_module_embedder.linear_m` was transposed but **not** permuted through the residue alphabet — its input is `[restype one-hot(32), has_deletion, deletion_value]` in both codebases, so shapes matched at 34 rows and the error was completely silent, embedding AF3's MSA gaps under OF3's class indices. These are the error classes no shape check can see: square-matrix transposes, SwiGLU gate-vs-value order, block ordering within a stack, permutations with matching shapes.

The infrastructure answers with guards that fire at *write* or *load* time rather than trusting the converter's author:

| Guard | Mechanism | Failure it catches |
|---|---|---|
| `BLOB_CONVENTION` version record | Every converted blob carries a `__meta__/__convention__` record; bumped when a fix changes what the weights **mean** rather than their values (convention 1: alphabet permutation; 3: crossed chai-1 confidence projections; 4: widened s_inputs) | A stale blob under a newer library "predicting quietly" — a pre-permutation blob puts AF3's gap column on a nucleic weight row, silently |
| `MIN_BLOB_CONVENTION` per model | The loader refuses a model whose published blob predates its required convention | Half-applied fixes reaching users through cached blobs |
| `_check_no_dead_sibling` | Refuses a blob where one of a Haiku `X` / `X_1` sibling pair is zero while the other is not | The opendde incident: the forward stopped creating `_1`, the converter's zero-filled base names became live, and four of five atom-pair terms stopped contributing — 0.464 Å/atom — with *nothing failing* |

Sources: [converters/common.py](converters/common.py#L29-L47), [converters/common.py](converters/common.py#L89-L137), [model_config.py](src/alphafold3/model/model_config.py#L670-L691)

## Verification: Auditing Both Sides

The conversion was audited three ways, and each method targets an error class the previous one cannot see — this layered structure is the reusable template for any port:

```mermaid
flowchart TD
    A["1. Weight coverage<br/>instrument _get/_has over conversion"] --> A1["4172 / 4936 tensors read;<br/>764 remainder = bit-identical<br/>sample_diffusion.* duplicates + version_tensor"]
    A1 --> B["2. Structural comparison<br/>vs native af3.bin.zst param tree"]
    B --> B1["Every array matches in name+shape<br/>except legitimate OF3 branch deltas<br/>(stack layout, per-block LN, Fourier,<br/>833-row norms)"]
    B1 --> C["3. Numerical module comparison<br/>real PyTorch vs converted Haiku<br/>on identical inputs"]
    C --> C1["Catches square transposes,<br/>gate/value order, block order —<br/>99% of 368M params covered"]
```

The coverage audit proves no trained tensor is silently dropped and no key is probed without being used. The structural pass yields **zero shape mismatches** elsewhere — which also rules out every head-dimension swap, since `num_head != head_dim` in all attention configs. The numerical pass is what actually closes the loop, with residual errors attributable to float32 accumulation noise:

| Module | Relative error |
|---|---|
| Trunk PairFormer block (0 and 47 of 48) | 2e-5 |
| MSA module block (0 and 3 of 4) | 3e-6 |
| Diffusion transformer (all 24 blocks) | 3e-5 |
| Template pair-stack block (0 and 1) | 2e-6 |
| Confidence pairformer block (0 and 3 of 4) | 1e-5 |
| Diffusion conditioning (Algorithm 21) | 4e-7 |
| Trunk/MSA input embeddings, confidence pair embed | 1e-5 |
| pae / pde / plddt / experimentally-resolved / distogram heads | exactly 0 |

Testing both ends of each stack confirms block order is not reversed, and — critically — each harness was validated to *fail* when a single weight is deliberately transposed or scaled. An oracle that cannot fail proves nothing. The deliberately uncovered 1% (atom cross-attention transformers at 2.81M params, atom feature embedders, evoformer miscellany) is a documented judgement call: AF3's `CrossAttTransformer` needs a constructed `queries_to_keys` gather layout, and a hand-built stand-in risks a false result more than it buys confidence. The audit also documented four *benign* asymmetries so future readers do not re-derive them — zero-filled missing sub-modules in OF3's final MSA block (a true skip, though it could hide a genuine omission), an unreachable zero-padded pLDDT slot (23 vs 24 atoms), dead non-`_1` pair-conditioning params, and identical relative-position layouts. The duplicate/inert triage discipline was later formalized into the standalone coverage-audit tool described in [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors).

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L125-L174), [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L156-L165), [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L176-L197)

## What the Port Taught Us About Released AF3 Code

Because the port compares two independent implementations line by line, it doubles as a review of the released AF3 source. Five findings emerged, each classified by whether it affects AlphaFold3's *own* weights or only ported ones — the practical output of the branch analysis:

| Issue | Severity | Affects AF3 weights too? |
|---|---|---|
| `offsets_valid` missing `keys_mask` gate (N-terminal distortion) | High — ~0.85 Å CA–C at residue 0 | Likely yes |
| Bond matrix one-directional (ring ligand geometry) | Medium — ring bonds broken | Depends on training convention |
| Column attention pair bias transposed (OF3 deviation from the paper) | Low — model compensates during training | No — OF3 weights only |
| Diffusion transformer pair conditioning per-block vs shared | Architectural — incompatible param layouts | Only relevant if training from scratch |
| Fourier embedding constants differ between JAX and PyTorch RNG | Medium — wrong noise conditioning without fix | No — OF3 weights only |

The first finding is a bug in the *released AF3 source itself*, not something specific to OF3 weights: AF3 pads atom arrays to fixed size, padded slots get `ref_space_uid=0`, and since the first real residue also has `ref_space_uid=0`, every padded key atom was treated as a valid key for the N-terminal residue. The fix is a one-line mask conjunction:

```python
offsets_valid = (
    queries_ref_space_uid[:, :, None] == keys_ref_space_uid[:, None, :]
) & keys_mask[:, None, :].astype(jnp.bool_)
```

The third finding is the most conceptually interesting: OF3's column attention transposes the pair representation *before* `linear_z`, producing `Linear(z[k,q])` where AF3's Algorithm 15 specifies `Linear(z[q,k])` — a deviation from the paper. The model trained with its convention and learned to compensate, so predictions are fine in practice; the branch exists only to match the training-time convention, and the guidance for anyone reimplementing from scratch is to follow the paper. This is the branch-side counterpart of the fold-time lesson: conventions must be tracked to *what the weights saw during training*, not to what the paper says they should have seen.

Sources: [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L200-L247), [of3_af3_porting_notes.md](docs/of3_af3_porting_notes.md#L250-L259)

## The Decision Framework

Distilled, the port's methodology is a decision procedure you can apply to the next difference you discover between a vendor checkpoint and the shared graph:

```mermaid
flowchart TD
    Q{"Does the difference change the<br/>computation itself?"}
    Q -- "No: pure representation<br/>(name / layout / fusion /<br/>alphabet order)" --> T["Weight transform in<br/>converters/&lt;model&gt;.py"]
    Q -- "Yes: masking, placement,<br/>axis semantics, RNG" --> Q2{"Lineage-wide, or specific<br/>to this checkpoint?"}
    Q2 -- "Provenance" --> L1["Lineage membership table<br/>(e.g. OPENFOLD3_LINEAGE)"]
    Q2 -- "Behaviour" --> L2["Convention table; verify<br/>membership against the<br/>checkpoint's tensor tree"]
    T --> V{"Does a numerical identity<br/>exist for it?"}
    V -- "Yes" --> F["Fold into the weights<br/>(e.g. fold_element_index_shift)"]
    V -- "No" --> T
    L1 --> G["Forward branch gated on<br/>global_config.model"]
    L2 --> G
    F --> P["Verify: coverage + shape diff +<br/>module-level numerical parity<br/>against native code"]
    G --> P
    T --> P
```

Three habits make the procedure safe in practice. First, when a transform is ambiguous — the residue permutation, the i/j crossings — assume the shape check will *not* save you and build the module-level numerical gate. Second, when a branch is added, state its membership in one table rather than inline tuples, because a literal list edited by pattern is exactly how a width leaked between families in this project's history. Third, when a fix changes what weights *mean* rather than their values, bump the blob convention version — a blob and a library that disagree should fail loudly, never predict quietly.

From here, the natural next steps in this catalog: [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping) for the registry and per-family converters, [Quantization: int8 & fp16 Storage](12-quantization-int8-and-fp16-storage) for what happens to a blob after conversion, [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors) for the tool that operationalizes the duplicate/inert/real triage, [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code) for the gate infrastructure behind the numerical tables above, and [Adding a New Model Guide](16-adding-a-new-model-guide) to apply this entire framework to a checkpoint of your own.
