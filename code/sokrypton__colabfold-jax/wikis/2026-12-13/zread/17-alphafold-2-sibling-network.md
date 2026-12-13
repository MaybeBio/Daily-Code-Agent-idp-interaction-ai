

This page documents the AlphaFold 2 implementation vendored under `src/alphafold3/af2/` — a self-contained port of ColabDesign v1's AF2 that runs behind the same inference pipeline, featurisation, and output writer as every AF3-family model in this repository. It explains why AF2 is architected as a *sibling network* reached by its own runner rather than a branch inside `model.Model`, how monomer checkpoints are converted onto a unified multimer graph at load time, and how the two engines share exactly one featurisation and one mmCIF path.

Sources: [runner.py](src/alphafold3/af2/runner.py#L1-L35), [inference.py](src/alphafold3/af2/inference.py#L1-L14), [__init__.py](src/alphafold3/af2/__init__.py#L1-L15)

## Why a Sibling, Not a Branch

Every other model in this repository is AF3-lineage: a pair+single trunk feeding a diffusion sampler. For those, porting is a weight remap plus a `global_config.model` forward branch, configured per-family in the model registry. AlphaFold 2 shares *neither end* of that architecture. Its trunk is Evoformer MSA row and column attention where AF3 uses pair-weighted averaging; its head is invariant point attention (IPA) over backbone frames and torsions where AF3 diffuses coordinates. There is no weight transform between those graphs, so AF2 cannot ride the AF3 network — it is a sibling reached by its own runner, `AF2Runner`, not a branch inside `model.Model`.

This decision is the defining architectural fact of the page: the model registry's `global_config.model` dispatch (covered in [Model Registry & Per-Model Config](7-model-registry-and-per-model-config)) and the AF3 trunk (covered in [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer)) are deliberately untouched by AF2.

```mermaid
flowchart TB
    P[run_alphafold.predict_structure] --> S{spec.engine}
    S -->|af3-family| A3["AF3-family path<br/>model.Model + global_config.model branches<br/>per-model config widening"]
    S -->|af2| A2["AF2ModelRunner<br/>same ModelRunner interface"]
    A2 --> R[AF2Runner.apply<br/>pure + differentiable]
    R --> V["Vendored AF2 graph<br/>alphafold3.af2.model.RunModel"]
    A3 --> W[Shared output path<br/>mmCIF / confidence JSON / ranking]
    V --> O[af2.output: atom37 → token_atoms_layout]
    O --> W
```

Sources: [runner.py](src/alphafold3/af2/runner.py#L30-L36), [model_registry.py](src/alphafold3/model/model_registry.py#L1-L11), [inference.py](src/alphafold3/af2/inference.py#L3-L14)

## The Vendored Implementation

AF2's model code is vendored under `alphafold3.af2.model`, copied from ColabDesign v1 main — the branch every numerical comparison was made against — with `colabdesign.af.alphafold` rewritten to `alphafold3.af2` and three JAX-compat fixes applied. The vendoring is self-contained: nothing in the tree reaches back into v1 or into colabdesign2. This matters for the same reason it did upstream: sharing the `colabdesign` name with a user's own install means imports resolve to whatever branch and JAX pin that user happens to have, and results change with no error.

The package layout:

| Module | Role |
|---|---|
| `af2/runner.py` | `AF2Runner` — parameters → outputs; recycling loop, sequence plumbing, config construction |
| `af2/inference.py` | `AF2ModelRunner` — the `run_alphafold.ModelRunner`-shaped adapter |
| `af2/convert.py` | monomer → multimer-graph parameter conversion, in memory, at load |
| `af2/features.py` | AF3 featurised batch → AF2 input features (single featurisation) |
| `af2/output.py` | AF2 atom37 coordinates → the shared AF3 output path |
| `af2/sequence.py` | soft-sequence parameters, copy expansion, fixed-position pinning |
| `af2/model/` | the vendored network: `modules.py`, `msa.py`, `config.py`, `folding.py`, geometry utilities |
| `af2/common/` | `residue_constants`, `confidence` |

Sources: [runner.py](src/alphafold3/af2/runner.py#L53-L62), [runner.py](src/alphafold3/af2/runner.py#L5-L25), [inference.py](src/alphafold3/af2/inference.py#L17-L30)

## Engine Selection and the ModelRunner Interface

`AF2ModelRunner` presents the interface `run_alphafold.ModelRunner` presents — `model_name`, `model_dir`, `model_params`, `run_inference`, `extract_inference_results`, `extract_embeddings`, `extract_distogram` — so `predict_structure` and everything downstream of it (the mmCIF writer, the confidence JSONs, the ranking CSV, the terms-of-use file) run unchanged. AF2 is selected by `spec.engine`, not by a branch threaded through the pipeline. The constructor knobs map directly onto the vendored runner: `num_recycles`, `num_msa=512`, `num_extra_msa=1024`, `use_cluster_profile`, `use_templates`, `use_mlm`, and `use_dropout`.

| Interface member | Behaviour on the AF2 backend |
|---|---|
| `model_name` | taken from the spec (e.g. `af2_ptm`, `af2_multimer`) |
| `model_params` | the five DeepMind parameter sets found in `model_dir`, loaded eagerly so a missing params directory fails before a fold starts |
| `run_inference` | one forward pass on the *same featurised batch* an AF3 model gets; `model_index` picks which parameter set |
| `num_param_sets` | how many of the five sets are loaded — the basis of ColabFold-style multi-model ranking |

Each of the five parameter sets is a separately trained model, not a seed: two of them on one input disagree about as much as two different methods would, which is why running several and ranking is worth the time.

Sources: [inference.py](src/alphafold3/af2/inference.py#L17-L70), [inference.py](src/alphafold3/af2/inference.py#L157-L200)

## One Featurisation, One Output Path

The integration contract is deliberately narrow: there is no second featurisation pipeline for AF2. `alphafold3.data.featurisation` builds the batch exactly as it does for every AF3-family model, and `af2.features.from_af3_batch` re-reads the parts of it AF2 wants. The MSA AF2 folds with is the MSA the AF3 data pipeline produced, chain pairing and all, so a complex does not need a second pairing implementation. On the exit side, `af2.output` gathers AF2's atom37 coordinates into the batch's `token_atoms_layout` and hands them to `model.predicted_structure_from_coords`, so the same input JSON produces comparable artifacts on either engine, written by one writer. There is deliberately no second mmCIF path to drift out of step.

AF2's scope is protein-only: no ligands, no DNA or RNA, no covalent bonds, one token per residue. Because that is a strict subset of what a fold input can express, anything else *raises* rather than being silently reduced — a prediction quietly missing its ligand looks exactly like a prediction that has one. `protein_chains` names exactly what it refused. Similarly, `num_real_tokens` hands AF2 only the real (non-bucket-padded) tokens — AF2 has no padding concept, so a masked token would still be folded — and requires the real tokens to form a contiguous prefix of the batch.

```mermaid
flowchart LR
    J[Input JSON] --> F["alphafold3.data.featurisation<br/>(ONE pipeline)"]
    F --> B[Featurised batch]
    B -->|"features.from_af3_batch<br/>aatype table + MSA + templates"| A2[AF2 graph]
    A2 -->|"structure_module.final_atom_positions<br/>(atom37, 37 slots/residue)"| G["atom37_to_token_atoms<br/>name → atom37 slot gather"]
    B --> L[token_atoms_layout]
    L --> G
    G --> PS["predicted_structure_from_coords<br/>(shared with AF3)"]
    PS --> OUT[mmCIF + confidence files]
```

Sources: [features.py](src/alphafold3/af2/features.py#L1-L21), [output.py](src/alphafold3/af2/output.py#L1-L17), [features.py](src/alphafold3/af2/features.py#L108-L170), [output.py](src/alphafold3/af2/output.py#L19-L60)

The output bridge carries two guarded conversions of its own. First, the AF3→AF2 aatype table is *derived* through residue names rather than hardcoded: the two orderings happen to agree on all 22 indices AF2 can represent (both amino-acid blocks are alphabetical by three-letter code), and an assertion fails loudly if a reordering upstream ever breaks that coincidence, since it would silently relabel every sequence, MSA row and profile. Second, pLDDT is read from AF2's 50-bin predicted_lddt logits as the bin-centre expectation, not an argmax — reading logits as if they were a score is a trap this repository has hit before — and the per-residue score is broadcast onto each token's atoms for the b-factor column, which is what AlphaFold itself writes there.

> [!TIP]
> The template alphabet is a separate silent-failure hazard: AF2's monomer template pipeline writes `template_aatype` in the HHBLITS ordering (ACDEFGHIKLMNPQRSTVWYX-), while `aatype` and the MSA use the restype ordering (ARNDCQEGHILKMFPSTWYVX-) — **17 of the 22 positions differ**, and because class 0 is alanine in both, a mislabelled template looks plausible rather than broken. Which alphabet a checkpoint expects is a property of the *weights*, so it is measured by folding a target with its own structure as the template and checking which ordering collapses the RMSD (`AF2_TEMPLATE_ALPHABET`, overridable via `AF2_TEMPLATE_ALPHABET` env var).

Sources: [features.py](src/alphafold3/af2/features.py#L26-L105), [features.py](src/alphafold3/af2/features.py#L172-L200), [output.py](src/alphafold3/af2/output.py#L97-L113)

## The Unified Multimer Graph and Monomer Conversion

There is ONE graph: everything runs on the multimer network. A monomer model has its weights converted at load (`convert_monomer_params`) and the config put in the monomer regime (`position_scale=10`, `outer_product_mean.first=False`). This was verified bit-exact against the retired monomer graph's golden in `test_af2_convert`, and the merge history in `dev/AF2_MERGE_NOTES.md` records why the merge was safe: 103 of 109 monomer scopes exist in multimer, 234 of 239 shared tensors have identical shapes, and the five shape mismatches are all alphabet widths. Nothing is written to disk — the params directory stays the canonical DeepMind `.npz` files and conversion runs each load.

The conversion is a fixed map of value/shape transforms with no free parameters:

| Monomer (fused) | Multimer (split) | Transform |
|---|---|---|
| IPA `q_scalar` (D, 12×16) | `q_scalar_projection` (D,12,16) | reshape C-order |
| IPA `kv_scalar` (D, 12×32) | `k_` + `v_scalar_projection` | reshape (D,12,32), split last axis **per head** at 16 (num_scalar_qk), not a flat split at 192 |
| IPA `q_point_local` (D, 144) | `q_point_projection` (D,12,12) | monomer packs **coord-major** (D,3,head,npt) → transpose to head-major → flatten |
| IPA `kv_point_local` (D, 432) | `k_` (12×4 pts) + `v_` (12×8 pts) | same transpose, split per head into 4 qk then 8 v points |
| `affine_update` (D,6) | `quat_rigid/rigid` (D,6) | rename only |
| `pair_activiations` (65,128) | `position_activations` (73,128) | zero-pad the 8 chain-feature columns |
| `left/right_single`, `preprocess_1d` (22,·) | (21,·) | drop the **leading** row |

Template weights pass through unchanged, not dropped: the graph instantiates the *monomer* template embedder when the monomer template config is grafted in (see below), and its scope names are exactly the ones these arrays carry. Dropping them is what made a template-bearing input fold as if it had none. Conversion is idempotent by construction: `looks_monomer_shaped` keys on *shape* — a 22-wide `preprocess_1d` means "monomer, unconverted", 21 means "already on the multimer graph" — so a boolean flag that would silently drop a second restype row on double conversion cannot happen. This also protects callers who share weights with ColabDesign v1, where handing monomer params straight to the multimer graph fails as a `preprocess_1d ... does not match shape=(21, 256)` error that reads like a corrupt checkpoint rather than a missing conversion.

> [!TIP]
> The merge's "one real blocker" was precision, not shape: multimer's IPA scalar projections have no bias, while monomer's do and are **not zero** (`q_scalar` bias |max| 0.904). `fit_to_multimer_graph` gives the multimer projections an optional bias field — zeros for native multimer checkpoints (adding 0 is a numerical no-op), the converted monomer's real biases otherwise. The payoff is architectural: monomer and multimer are graph-identical, so switching weights is a value swap, never a recompile.

Sources: [runner.py](src/alphafold3/af2/runner.py#L269-L307), [runner.py](src/alphafold3/af2/runner.py#L65-L94), [convert.py](src/alphafold3/af2/convert.py#L1-L43), [convert.py](src/alphafold3/af2/convert.py#L44-L155), [AF2_MERGE_NOTES.md](dev/AF2_MERGE_NOTES.md#L1-L60)

## Regime Scalars, Templates, and Config Discipline

The two graphs that were merged differed in two config fields that matter. `position_scale` (monomer 10.0, multimer 20.0) is injected as a *traced runtime scalar* into the batch rather than baked into the config, so one compiled graph serves both regimes with no recompile on switch. `outer_product_mean.first` (False monomer, True multimer) cannot get that treatment — it is read at graph-construction time — so it stays a compile-time setting baked into the config, and a monomer↔multimer switch recompiles. Alphabet-width tensors are also handled at load, as covered above.

Templates are not just a feature flag on the prediction path. `use_templates` picks a template-enabled config (`model_1_ptm` rather than `model_3_ptm`), *keeps* the template weights (dropped by `rm_templates` otherwise), and selects the parameter sets trained with templates (models 1–2, not 1–5). With it False, populated template features reach a graph that ignores them and the fold is bit-for-bit the no-template fold. Because the multimer template embedder is architecturally different from the monomer one and only the monomer one exists in `*_ptm` checkpoints, running monomer templates on the unified graph *grafts the monomer template config* into the multimer config — `modules.py` then selects `MonomerTemplateEmbedding` from it, scope names match the checkpoint, and template weights pass through unconverted. `default_model_names` returns `model_1..5_ptm` (or 1–2 with templates) for monomer types and `model_1..5_multimer_v3` for multimer.

`make_config` carries several defensive measures worth knowing at this level. It deep-copies the ml_collections config on every call because v1's `model_config` shares nested mutable state across calls — mutating `outer_product_mean.first` or `position_scale` on one returned config leaks into the next, which would let an on-multimer-graph runner silently corrupt a later native-multimer runner in the same process. It also wires AF3's flash attention kernel (tokamax) onto AF2's tensors: AF2 materialises the full `(batch, heads, q, k)` logits matrix, quadratic in sequence length, while the flash kernels are linear — and since q/k/v and the bias are already in tokamax's layout, this is a dispatch rather than a rewrite, gated by `flash_attention_min_len=256` because AF2's MSA column attention over a single sequence has length 1, which flash kernels reject. Finally, the `heads` argument zeroes any head's config weight the objective does not read — a dgram_cce objective needs the distogram head alone, and the structure module's 8 IPA layers, confidence heads and experimentally-resolved head are pure cost — but it requires `num_recycle=0`, because recycling reads `prev_pos` from the structure module.

Sources: [runner.py](src/alphafold3/af2/runner.py#L97-L172), [runner.py](src/alphafold3/af2/runner.py#L185-L307), [runner.py](src/alphafold3/af2/runner.py#L175-L182), [AF2_MERGE_NOTES.md](dev/AF2_MERGE_NOTES.md#L61-L77)

## Recycling, MLM, and the Design/Prediction Duality

Recycling runs inside `AF2Runner.apply`, which is pure and differentiable. The recycle body is wrapped in `jax.checkpoint` by default so the gradient flows through every pass while only one pass's activations are kept — the alternative v1 modes are exposed as `recycle_backprop` (keep every pass's activations, memory grows linearly in the recycle count) and detach-`prev` (v1's cheapest "last" mode, where the sequence only affects the final pass — measured as a 13× smaller gradient at one recycle). An `on_recycle(pass_index, outputs)` callback watches each pass and, returning truthy, *ends the loop there* — that is ColabFold's `recycle_early_stop_tolerance`, decided by the caller which holds the previous pass to measure against. On the prediction path, `AF2ModelRunner` passes `recycle_remat=False` deliberately: prediction takes no gradient, and wrapped, the recycles and the final pass compile as two different programs, costing a second full-network compile (11 s on an A100) that early-stopping folds pay for nothing.

Two behaviour switches encode the prediction-versus-design split:

| Concern | Prediction | Design |
|---|---|---|
| BERT MLM masking (15% of MSA) | ON — stock AF2 applies it at inference, and it is what makes two seeds give two answers | OFF — mutating the sequence under optimisation is a different thing |
| `pssm_hard` | config default | TRUE on multimer by default (v1-main behaviour): the multimer trunk reads profile channels as a real MSA profile, and a soft profile derails design — measured, plddt stuck ~0.29 where the hard profile reaches 0.88 |

For design, `AF2ModelRunner.forward` accepts a `soft_seq` distribution over the 20 standard amino acids plus a `design_mask` selecting which tokens it replaces — the same interface `alphafold3.model.Model.__call__` takes, so ONE design loop drives either engine. AF2's own soft/hard transform is pinned at `soft=0, hard=0`, where it is an exact identity, which is what makes one convention possible across engines; the relaxation schedule deliberately stays with the caller. `run_inference` is exactly `forward` with `soft_seq=None` — prediction and design are not two code paths. BindCraft-style `sample_models` optimises against a different AF2 model each step: the param sets stay a plain list and one set is chosen *host-side* per step and passed to the jitted apply as an argument, so only 1× params ever live in the compiled graph (an earlier version gathered a traced index inside the jit, putting 5× params — ~0.37 GB per multimer_v3 set — in the graph and OOM-ing big complexes at compile).

Sources: [runner.py](src/alphafold3/af2/runner.py#L592-L658), [runner.py](src/alphafold3/af2/runner.py#L215-L235), [inference.py](src/alphafold3/af2/inference.py#L44-L95), [runner.py](src/alphafold3/af2/runner.py#L309-L333), [runner.py](src/alphafold3/af2/runner.py#L498-L560)

## Oracle Verification and Merge History

The merge of `modules_multimer.py` into a single `modules.py` was gated on numerical oracles, and the notes record a instructive debugging sequence. A first attempt to pin multimer to v1 found huge output divergence (CA positions maxabs ~30 Å) — feature-for-feature comparison localised it to `residue_index` conventions and MSA feature layout, but against *gamma* (the actual vendoring source, distinct from v1 main on these points) those were false alarms. At matched f32 precision, gamma's exact inputs through the vendored `RunModel` reproduce gamma's distogram and pLDDT to maxabs 0.000000, and featurisation matches to <1e-6 on every feature except a deliberately-divergent `template_mask`; the earlier scary numbers were bf16-vs-f32 precision plus a `pssm_hard` mismatch in the comparison harness itself. The conclusion: the structure-module code is faithfully vendored, so the module merge was a refactor, not a numerical rewrite — and the golden snapshot (`multimer_golden.npz`) is now the safety net for exactly the class of silent-degradation change the IPA bias work represented.

Sources: [AF2_MERGE_NOTES.md](dev/AF2_MERGE_NOTES.md#L78-L140), [AF2_MERGE_NOTES.md](dev/AF2_MERGE_NOTES.md#L178-L200), [runner.py](src/alphafold3/af2/runner.py#L262-L268)

## Reading Progression

This page sits in the *Network Graph Internals* group. For the trunk AF2 shares featurisation with but not architecture, see [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer); for how AF3-family siblings *are* wired as branches, see [Architecture Overview](6-architecture-overview) and [Model Registry & Per-Model Config](7-model-registry-and-per-model-config). The weight-loading discipline AF2 shares with every other model — idempotent conversions, coverage audits, oracle parity — generalises the practices covered in [Converter Registry & Weight Remapping](11-converter-registry-and-weight-remapping), [Coverage Audit for Unmapped Tensors](13-coverage-audit-for-unmapped-tensors), and [Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code). To see where AF2's MSA comes from, continue to [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server); the confidence scores it emits are interpreted in [Output & Confidence Scores](5-output-and-confidence-scores).
