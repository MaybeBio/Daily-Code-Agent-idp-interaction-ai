

This page dissects the trunk of the network graph: the `Evoformer` module that builds the pair (`z`) and single (`s`) representations from token features, embeds bonds / templates / MSA / relative positions, and then runs them through the 48-block **Pairformer** stack consumed by the diffusion and confidence heads. Everything here lives in `src/alphafold3/model/network/evoformer.py` and `modules.py`, and every stage is parameterised per model family (AF3, OpenFold3, Boltz-2, Chai-1, ESMFold2, Protenix, Mol-1, …), which is why the trunk reads as a dispatch over `global_config.model`. The diffusion sampler and confidence heads are covered in [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding) and [Confidence Heads & pLDDT/PAE](10-confidence-heads-and-plddt-pae); how weights for each family land in these modules is the subject of [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping).

## Position in the Network Graph

The trunk is the deterministic "backbone" stage between featurisation and the generative heads. A prerequisite for reading the diagram: in this codebase one *token* is a residue for polymers and an atom for ligands; `z` is the pair representation `(L, L, pair_channel)` and `s` the single representation `(L, seq_channel)`. Each recycle pass (default handled by the caller's loop) re-enters `Evoformer.__call__` with the previous pass's `z`/`s` as `prev`.

```mermaid
flowchart TD
    TF["target_feat / token_features"] --> PI["_seq_pair_embedding<br/>left_single + right_single → z_init"]
    PI --> REC{"recycle add<br/>_add_prev"}
    PREV["prev: pair / single"] --> REC
    REC --> RE["_relative_encoding<br/>(gather-based)"]
    RE --> BONDS["_embed_bonds<br/>bond_embedding Linear"]
    BONDS --> TPL["_embed_template_pair<br/>per-family template module"]
    TPL --> SINIT["single_activations Linear<br/>+ prev_single_embedding"]
    SINIT --> MSA["_embed_process_msa<br/>shuffle → feat → EvoformerIteration ×N"]
    MSA --> PF["Pairformer trunk<br/>PairFormerIteration ×48<br/>(layer_stack + remat)"]
    PF --> OUT["z, s → distogram / diffusion / confidence heads"]
```

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L912-L1141), [evoformer.py](src/alphafold3/model/network/evoformer.py#L1144-L1176)

## The Evoformer Entry Point and Its Config

Despite the file name, `Evoformer` is not AF2's co-evolution stack — it is the AF3-style trunk module whose docstring is simply *"Creates 'single' and 'pair' embeddings"*. Its `Config` fixes the stock channel geometry: `msa_channel=64`, `seq_channel=384`, `pair_channel=128`, `num_msa=1024`, `max_relative_idx=32`, `max_relative_chain=2`, and `pairformer.num_layer=48` with `single_transition` / `single_attention` sub-configs. Four extension points hang off the same config and are zero for AF3: a post-trunk pair **coda** (ESMFold2 runs two blocks once after the recycle loop), an in-loop **lm_encoder** (ESMFold2's four pair-only blocks over the language-model pair representation), Mol-1's **pairmixer** (pairformer blocks *without* triangle attention, run at full pair width before the trunk), and `trunk_pair_channel` for a Mol-1-specific trunk pair width (320 against the model-wide 448) bridged by bias-free projections.

A second, critical config lives on `Evoformer.PairformerConfig`: `block_remat=True` and `remat_block_size=8`. The `_stack` helper wraps each block in `hk.remat` before `hk.experimental.layer_stack`. The vendor default of `False` is described bluntly in the code as a prediction-only default: without checkpointing, AF3's trunk stores every block's activations — 16.3 GiB at L=92 — which "does not fit on a 23 GiB card," and XLA's automatic rematerialisation stalls at 15.8 GiB even on a 68-residue gradient run. The measured cost of the flag is zero on forward-only folds (compile 80.7–81.8 s, run 47.3–49.3 s, peak 1.71 GB either way on openfold3/6MRR), because `hk.remat` only recomputes during backward.

> [!TIP]
> `block_remat` is the single most consequential trunk knob in this repo: it decides whether a *design* (gradient) run fits at all, while leaving predictions bit-identical. If a training-path OOM reads like a hardware limit, check this flag before scaling down.

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L354-L425), [evoformer.py](src/alphafold3/model/network/evoformer.py#L43-L58), [evoformer.py](src/alphafold3/model/network/evoformer.py#L357-L374)

## Pair Initialisation and the Recycle Merge

Trunk execution begins in `__call__` under `utils.bfloat16_context()`. The pair activations are built by `_seq_pair_embedding`: two Linears (`left_single`, `right_single`) project the token target features to `pair_channel`, broadcast to `(L,1,C)` and `(1,L,C)`, and sum — the outer-sum pair init that all families share. One variant matters: OpenDDE derives the init from a precomputed single embedding (`s_init`) rather than `target_feat`, and ESMFold2 (a "pair-only trunk" family) widens its 451-wide `s_inputs` with a DNA unknown class before the same projection. The pair mask is the outer product of the token mask.

The recycle merge `_add_prev` is where per-family recycling semantics diverge, and the code documents three distinct equations. Stock AF3/OF3: `z = z_inject + prev_embedding(LN(z_prev))`. Chai-1 seeds its carry with the *initial* representations (`token_pair_trunk_repr = token_pair_initial_repr` before the loop), so pass 1 already adds `recycle_proj(LN(z_init))` — handled by a `recycle_first` flag in the carry because a `fori_loop` cannot branch on iteration. ESMFold2 recycles through a discretised diagonal **SSM** ("parcae"): `z = a * z_prev + b(norm(z_inject))` with an input-independent per-channel `recycle_decay`, which reduces to AF3's form at decay = 1 with the operands swapped. Protenix additionally applies its native **MC dropout** on the recycled pair (`_native_mc_dropout`), replaying torch Philox draws so float32 and bfloat16 parity runs land on identical masks — the vector width (8 vs 4) determines which draw hits which element, a subtlety that had silently corrupted two parity cells before being traced.

> [!TIP]
> The single track recycles symmetrically: after `single_activations = Linear(target_feat)`, a `prev_single_embedding` Linear over `LayerNorm(s_prev)` is added — and Chai-1 seeds `s_prev` with `s_init` on pass 1 exactly as it does for `z`.

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L504-L541), [evoformer.py](src/alphafold3/model/network/evoformer.py#L941-L1002), [evoformer.py](src/alphafold3/model/network/evoformer.py#L1090-L1112), [evoformer.py](src/alphafold3/model/network/evoformer.py#L336-L351)

## Pair Conditioning Inputs: Relative Encoding, Bonds, Templates

Three conditioning stages enrich `z` before the MSA stack, and their ordering differs by family. The stock order is: recycle add → relative encoding → bonds → templates. ESMFold2 assembles its *entire* injection (relative encoding + bonds + MSA encoder output) *before* the SSM recurrence reads it, because for the SSM the injection is what gets normalised and projected — running the MSA encoder afterwards would feed it `a*z_prev + b(...)` and re-inject the recycled term every pass. Chai-1 places its recycle add directly after its init-plus-bonds/restraints block and has *no* AF3 bond embedding at all.

**Relative encoding** is the `position_activations` projection over `concat([one_hot(pos_closer/farther/clip), one_hot(token), same_entity, one_hot(chain)])` — nominally 139 features at `max_relative_idx=32, max_relative_chain=2`. The repo reimplements it as `_RelativeEncodingProjection`, a row-gather rather than a one-hot matmul: `one_hot(idx, N) @ W == W[idx]`, and building the one-hot first materialises an `(L, L, 139)` float32 array — 82 MB at 384 tokens, 583 MB at 1024, rebuilt on every recycle. The subclass deliberately keeps the Haiku name, weight shape and path (`.../position_activations/weights`) so every existing checkpoint loads unchanged; it also pins the weight to compute dtype because the official AF3 blob stores it in bfloat16 and bf16 gather-and-add on an A10 diverged from upstream's f32-promoted matmul. Chai-1 replaces the whole mechanism: its two relative-separation features are members of the token-pair stream, encoded via `searchsorted` over bins `[-32..32]` (collapsing to `clip(rel+33, 0, 65)`, so `+32` and `>+32` share the top index) plus separate chain/entity embedding tables.

**Bond embedding** projects the `(L, L)` inter-token contact matrix from `token_bond_matrix` through a `bond_embedding` Linear. That helper is factored out so the confidence head can rebuild the identical matrix (Boltz-2 re-embeds token bonds inside its confidence module), and it carries three per-family behaviours: `symmetrize` (OF3 lineage and Boltz-2 were trained with both `i→j` and `j→i` set; AF3's CCD table provides only one direction), `link_atomised_residues` (reconstructs the peptide bonds AF3's implicit connectivity leaves unstated when a modified residue is atomised into per-atom tokens), and a `(0,0)` padding reset followed by a `self_bond_type` diagonal. Boltz-2 adds two further terms that contribute even on unconstrained inputs — `token_bonds_type_embed` over a 7-class bond-order embedding (whose row 0 is a learned nonzero constant) and `boltz2_contact_conditioning` (Boltz's `ContactConditioning`, shared verbatim with the confidence head where the two sites hold *different* weights by virtue of Haiku's call-site parameter naming).

**Templates** dispatch through `_embed_template_pair` to a per-family module (`TemplateEmbedding`, `Boltz2TemplateEmbedding`, `Protenix2TemplateEmbedding`, `HelixFold3TemplateEmbedding`, `RoseTTAFold3TemplateEmbedding`), each called with an intra-chain `multichain_mask`. A template stack configured with **zero blocks means no template path at all** — running the embedder anyway would add `u_proj(relu(v_norm(z_proj(z_norm(z)))))`, a term native never computes even when no templates are present.

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L437-L502), [evoformer.py](src/alphafold3/model/network/evoformer.py#L274-L311), [evoformer.py](src/alphafold3/model/network/evoformer.py#L543-L600), [evoformer.py](src/alphafold3/model/network/evoformer.py#L61-L208), [evoformer.py](src/alphafold3/model/network/evoformer.py#L232-L271), [evoformer.py](src/alphafold3/model/network/evoformer.py#L602-L668), [evoformer.py](src/alphafold3/model/network/evoformer.py#L1004-L1079)

## The MSA Stack (EvoformerIteration)

`_embed_process_msa` turns the batch MSA into the thin Evoformer pass that feeds the trunk. Row handling is per-family: chai-1 takes rows in the given order keeping the query first; the stock path shuffles then truncates to `num_msa=1024`; ESMFold2 uses `subsample_msa_keep_query` so the query survives the *subsample* itself. Feature construction differs on deletion scaling — AF3 multiplies by `2/π`, ESMFold2 and Boltz-2 by `π/2·arctan(d/3)` — and on the `is_paired` column appended for Boltz-2 and RoseTTAFold3, where the two families disagree on meaning (Boltz marks the query row paired; RF3 marks cross-chain-paired rows, query-only unless an alignment supplies pairing). ESMFold2 zeroes the one-hot under the padding mask ("Bias-free MSAEncoder.embed requires zeroed padding"), and both HelixFold3 and Boltz-2 inject a learned DNA-unknown correction for columns reading the shared nucleic unknown class.

The features project to `msa_channel=64` via `msa_activations` (bias only for chai-1), get the `extra_msa_target_feat` broadcast row, and run through `num_layer × EvoformerIteration` under name `'msa_stack'` — ESMFold2's variant drops pair attention entirely (`with_pair_attention=False`). One asymmetry worth knowing: **Boltz-2 and chai-1 double-add**. Boltz's `MSAModule` *returns* the updated `z` (each layer residual-updates it) and its caller then adds `z + msa_module(z)`, so the trained weights encode `2·z_in + delta`; the code reproduces this via `pair_out = pair_out + pair_activations` unless `AF3_NO_MSA_DOUBLE_ADD` is set for A/B testing. Chai-1's double count was discovered by trunk-trace: ablating every trunk output projection to zero returned exactly `2.0003·z_init + 1.9988·recycle` on the pair track while the single stayed at `1.0007`.

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L722-L902), [evoformer.py](src/alphafold3/model/network/evoformer.py#L855-L902), [evoformer.py](src/alphafold3/model/network/evoformer.py#L1114-L1140)

## The Pairformer Trunk: 48 Blocks Under `layer_stack`

The trunk itself is a `_stack` of `modules.PairFormerIteration` under name `'trunk_pairformer'`, configured by `Evoformer.PairformerConfig` (48 layers) and closed over the flags `with_single=not pair_only` and `with_pair_attention=not pair_only` — ESMFold2's blocks carry no triangle attention and no single track, and for that family the single track is *never built* (its structure head receives `s_trunk=None`), because building-and-zeroing would still pass the residual through and create parameters no checkpoint can fill. Each iteration composes the AF3 pair update chain — TriangleMultiplication outgoing/incoming, TriangleAttention starting/ending node, single attention (`single_attention`), a transition (`single_transition`/`TransitionBlock` with `num_intermediate_factor=4` and a GLU fast path) — and the repo installs optional **fused ColabFold kernels** (`PACKED_ATTENTION`, `PAIR_PROJECTIONS`, `TRIMUL_KERNELS`, `GLU_TRANSITION`, plus `PAD_KEEP` row-block skipping) under `--use-fast-kernels`; `None` keeps the stock graph. Mol-1 optionally prepends `pairmixer` blocks (pairformer iterations with `with_pair_attention=False`) at full width, then bridges through the bias-free `trunk_pair_in` projection when `trunk_pair_channel` differs.

Two cross-cutting behaviours complete the picture. First, **design-mode dropout**: `_pair_dropout` restores the pair-stack regularisation AF3 was *trained* with (DropoutRowwise 0.25 on TriangleMultiplication outgoing/incoming and TriangleAttentionStartingNode; DropoutColumnwise 0.25 on TriangleAttentionEndingNode) but which the released inference code stripped; the mask is shared along one axis of the pair tensor, and the no-recompile toggle keeps the op in the graph with rate 0 so OFF is an exact identity. Second, the ESMFold2 language-model injection `_embed_lm_pair` refines ESM-C's pair shim output through four *pair-only* `PairFormerIteration` blocks — and is deliberately **not** `hk.transparent`, because `layer_stack` scopes are positional: a transparent optional stack renumbers the trunk and coda and would make blobs converted with ESM-C unloadable without it.

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L1144-L1199), [modules.py](src/alphafold3/model/network/modules.py#L37-L52), [modules.py](src/alphafold3/model/network/modules.py#L62-L88), [modules.py](src/alphafold3/model/network/modules.py#L104-L150), [evoformer.py](src/alphafold3/model/network/evoformer.py#L670-L719)

## Per-Family Trunk Variants at a Glance

The trunk is one graph with family switches; the table summarises the axes verified in code.

| Variant axis | Stock AF3/OF3 | Boltz-2 | Chai-1 | ESMFold2 | Mol-1 |
|---|---|---|---|---|---|
| Recycle equation | `z + prev_embedding(LN(z_prev))` | stock + **double-add** MSA output | seeded with `z_init`/`s_init` on pass 1 | **SSM** `a·z_prev + b(norm(z_inject))` + protenix-style MC dropout (protenix family) | stock |
| Relative encoding | gather projection (139 feat) | gather projection | own 67+67 one-hot + chain/entity tables | widened 451-d `s_inputs` path | stock |
| Bond input | `bond_embedding` (asymmetric) | `bond_embedding` + order embedding + contact conditioning, **symmetrised** | declared-bond + restraint Linears only | `bond_embedding` on injection | stock |
| MSA rows | shuffle → truncate 1024 | shuffle + `is_paired` (query=1) | keep order, query first, no pad-up | subsample keep-query, zeroed padding | stock |
| Trunk blocks | 48, triangle attn + single | 48 | 48 | 48 **pair-only**, no triangle attn | pairmixer (no attn) then 48 at width 320→448 |
| Post-trunk | — | — | — | coda: 2 pair blocks | — |

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L376-L425), [evoformer.py](src/alphafold3/model/network/evoformer.py#L962-L1071), [evoformer.py](src/alphafold3/model/network/evoformer.py#L855-L902)

## Debugging the Trunk: Stage Taps

Stage taps are exported under the `AF3_ESM_TRUNK_TAPS` environment variable into `ESM_TRUNK_TAPS`, keyed to names the parity harness (`esmfold2_reference.TAPS`) compares directly: `z_before_prev`, `z_after_prev`, `z_init_generic`, `z_after_template`, `z_after_msa`, and for ESMFold2 `z_init`, `z_after_msa_encoder`, `z_inject`, `z_parcae`, plus `lm_refined`. The file's comment is candid about the design lesson: the taps "existed while the port was being built and were deleted afterwards on the principle that debug taps should not ship. That was wrong twice over" — when a late-graded parity cell failed, there was no way to localise a divergence inside the recurrence. A gated-off tap costs nothing and is, in the authors' words, "the difference between a number and a diagnosis." These taps complement the offline tracing harness in `dev/module_trace/` and the parity oracles in `dev/oracles/` (e.g. `trunk_parity.py`, `trunk_stage_parity.py`, `trunk_init_parity.py`), covered in [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code).

Sources: [evoformer.py](src/alphafold3/model/network/evoformer.py#L313-L333), [evoformer.py](src/alphafold3/model/network/evoformer.py#L1021-L1140)

## Where the Trunk Hands Off

Downstream of the stack, the trunk's outputs feed three consumers: the distogram head, the diffusion head (conditioned on the final `z`/`s`), and the confidence heads — each documented separately. For the remainder of the trunk-to-output path see [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding) and [Confidence Heads & pLDDT/PAE](10-confidence-heads-and-plddt-pae); for the AF2 sibling's genuinely different trunk (full Evoformer with MSA-track updates and IPA), see [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network); for how feature construction feeds `Evoformer.__call__`, see [Templates & Featurisation](21-templates-and-featurisation).
