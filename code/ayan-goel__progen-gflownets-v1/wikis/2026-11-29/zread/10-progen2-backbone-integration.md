

This page explains how the repository adapts the upstream Salesforce ProGen2 protein language model into a **frozen, verifiable backbone** that serves three distinct roles in the GFlowNet system: the generative prior `p0`, the feature extractor for the learned guidance head, and the pooled-feature source for the fixed stability scorer. The integration lives in two layers — an application-side adapter (`backbone.py`) and an unmodified vendored copy of the upstream model (`vendor/progen/`) — with a third trainable extension (`LastBlockProGen`) used by the IDR experiments.

Sources: [backbone.py](src/stability_gfn/backbone.py#L1-L2), [provenance.md](src/stability_gfn/vendor/progen/provenance.md#L1-L5), [architecture.md](docs/architecture.md#L79)

## Why a Frozen Backbone Anchors the GFlowNet

The design follows a first principle stated in the architecture invariants: **no ProGen or scorer parameter belongs to the guidance optimizer**. The backbone stays in evaluation mode with `requires_grad_(False)` on every parameter, and all returned tensors are cast through `.float()` under `@torch.no_grad()`. Learning happens exclusively in a small residual head that adds corrections to frozen logits, so the trajectory-balance loss operates on `log p0 + β·score` rather than backpropagating through a 28-layer language model. This is what makes training cheap enough to repeat on enumerable candidate supports, and what allows head/normalizer checkpoints to be saved without duplicating pretrained weights.

Sources: [architecture.md](docs/architecture.md#L105-L108), [backbone.py](src/stability_gfn/backbone.py#L14-L25), [pipeline.py](src/stability_gfn/pipeline.py#L80-L82)

The full data flow positions the backbone once per experiment, upstream of everything trainable:

```mermaid
graph TD
    CP["Local ProGen2 checkpoint<br/>(read-only input)"] --> FP["FrozenProGen adapter<br/>(eval + frozen)"]
    TK["vendor/progen/tokenizer.json"] --> FP
    VP["vendor/progen/<br/>unmodified upstream code"] --> FP
    FP -- "forward(): teacher-forced states + logits" --> CT["cache_tree() prefix extraction"]
    FP -- "sequence_features(): pooled full-sequence states" --> SC["StabilityScorer → fixed rewards"]
    FP -- "step(): KV-cache decoding" --> ID["Online rollouts / LastBlockProGen"]
    CT -- "features + alphabet-restricted logits" --> GT["CachedTask"]
    GT -- "frozen base logits" --> GH["GuidanceHead (residual)"]
    GH --> TB["TB / supervised training"]
    SC -- "terminal scores" --> TB
```

Sources: [architecture.md](docs/architecture.md#L57-L71), [guidance.py](src/stability_gfn/guidance.py#L8-L20)

## Vendored Upstream Code and Provenance Isolation

The upstream model files are copied **unmodified** from the Salesforce/progen repository at a pinned commit (`c27a419c234a0997923761e1fe7daffcebf0eaf5`), with original license headers and the repository license preserved. The adapter deliberately lives outside `vendor/progen/` so that the vendored tree remains a byte-identical reference. The provenance record also documents a deliberate engineering choice: the adapter calls the model directly with `past_key_values` instead of upstream `generate()`, avoiding a known compatibility issue with the pinned Transformers 4.27.4 dependency without patching upstream source. Checkpoint weights are treated as separate read-only inputs — never committed, never modified.

Sources: [provenance.md](src/stability_gfn/vendor/progen/provenance.md#L1-L12), [architecture.md](docs/architecture.md#L90-L92)

## The FrozenProGen Adapter Contract

`FrozenProGen` exposes a deliberately narrow API. Loading is strictly local (`local_files_only=True`), construction enforces the frozen/eval invariant immediately, and a lightweight `work` dictionary counts every forward call, sequence, and token so run reports can separate frozen-model cost from scorer and lookup cost. The class also validates its own tokenization assumptions at construction time — a fail-fast pattern that prevents silent misalignment between residue identities and action indices later.

Sources: [backbone.py](src/stability_gfn/backbone.py#L14-L46), [architecture.md](docs/architecture.md#L119-L121)

| Method | Signature | Purpose | Gradient behavior |
|---|---|---|---|
| `from_checkpoint` | `(path, device, precision="float32")` | Load local ProGen2 weights only | None (frozen) |
| `tiny` | `(seed=0)` | Random 2-layer CPU fixture using the real implementation | None (frozen) |
| `residue_ids` | `(alphabet)` | Verify one-residue/one-token round-trip; return unique IDs | — |
| `encode` | `(sequences)` | Boundary marker + tokens; equal-length, unpadded batch | — |
| `forward` | `(sequences)` | Teacher-forced final-layer states and logits at every position | `@torch.no_grad()` |
| `step` | `(token_ids, past_key_values)` | Incremental one-position decode with KV cache | `@torch.no_grad()` |
| `sequence_features` | `(sequences)` | Mean final-layer states over residues (marker excluded, no EOS) | `@torch.no_grad()` |
| `cache_tree` | `(backbone, tree, batch_size)` | One pass per distinct prefix, grouped by length | Module-level function |

Sources: [backbone.py](src/stability_gfn/backbone.py#L14-L151)

> [!TIP]
> The direction marker is the literal character `"1"` passed through `tokenizer.encode("1")` — the code explicitly guards that this is **not** the tokenizer's special BOS ID (token 1). Every sequence fed to the backbone is `[boundary_id, residue tokens...]`, so position 0 of every state tensor corresponds to the forward-direction marker, and `sequence_features` slices with `states[:, 1:]` to exclude it. Confusing this marker with token ID 1 would silently corrupt both policy conditioning and pooled scorer features.

Sources: [backbone.py](src/stability_gfn/backbone.py#L18-L22), [architecture.md](docs/architecture.md#L94-L99), [test_backbone.py](tests/test_backbone.py#L23-L26)

## Precision and Device Discipline

Precision is an explicit, validated configuration rather than an ambient default. `from_checkpoint` accepts `float32`, `float16`, or `bfloat16`, but rejects any non-float32 precision on CPU; the smoke-test config path force-overrides precision to `float32`; and the runtime validation gate uses position-dependent tolerances (1e-4 for float32, 0.08 for reduced precision) when checking that incremental decoding matches teacher-forced output. GPU execution is always an explicit caller decision — there is no automatic device selection anywhere in the CLI.

| Constraint | Rule | Enforcement point |
|---|---|---|
| CPU precision | float32 only | `from_checkpoint` raises `ValueError` |
| Local loading | `local_files_only=True` | `from_checkpoint` |
| Reduced-precision alignment | tolerance 0.08 | `validate_backbone` |
| Float32 alignment | tolerance 1e-4 | `validate_backbone` |
| Smoke runs | forced `precision="float32"` | `smoke_config` |

Sources: [backbone.py](src/stability_gfn/backbone.py#L27-L46), [pipeline.py](src/stability_gfn/pipeline.py#L61-L97), [biological.json](configs/biological.json#L3-L4)

## Model Architecture: GPT-J Lineage

The vendored model is a GPT-J-derived causal transformer with **rotary position embeddings applied inside each attention block** — there is no added positional embedding table. The vendored configuration defaults (vocab 50,400, 28 layers, hidden 4096, 16 heads, `rotary_dim` 64) describe the upstream model family; the actual dimensions come from whichever local checkpoint a config names, such as `progen2-medium` in the biological configuration. This rotary-inside-block design has one operational consequence the IDR extension exploits: cached decoding must apply a prefix-offset rotary transformation per layer, which the vendored code already implements.

Sources: [modeling_progen.py](src/stability_gfn/vendor/progen/modeling_progen.py#L22-L41), [configuration_progen.py](src/stability_gfn/vendor/progen/configuration_progen.py#L23-L35), [biological.json](configs/biological.json#L3), [lastblock_backbone.py](src/stability_gfn/idr/lastblock_backbone.py#L81-L85)

For testing, the `tiny()` factory builds a genuinely random model with the **real** ProGen implementation — vocab 32, 2 layers, hidden 64, rotary dimension 8 — inside a `fork_rng` guard so global RNG state is untouched. Tests therefore verify adapter logic against the actual rotary/attention code path, not a mock.

Sources: [backbone.py](src/stability_gfn/backbone.py#L48-L63), [test_backbone.py](tests/test_backbone.py#L10-L19)

## Two Consumption Modes: Cached Prefixes vs Incremental Decoding

The backbone supports two execution strategies, and the experiments choose between them based on support size. The finite-support runs (256 synthetic completions, 204 held-out variants) use **cache-then-train**: the model runs once during setup, and neither head training nor saved-run evaluation executes ProGen again. The IDR online runs use **incremental decoding** with `step()`, consuming the marker or one residue at a time while preserving KV state. The architecture documentation is explicit that the caching speedup is specific to enumerable supports and must not be presented as unrestricted-generation deployment speed.

```mermaid
flowchart LR
    A["Enumerate candidate identities"] --> B["Compile PrefixTree<br/>(unique paths, legal edges)"]
    B --> C["Group distinct prefixes<br/>by length"]
    C --> D["Batched backbone.forward()<br/>(batch_size=16 default)"]
    D --> E["Store final states +<br/>alphabet-restricted logits"]
    E --> F{"All outputs finite?"}
    F -- yes --> G["Training/evaluation<br/>without ProGen"]
    F -- no --> H["ValueError: non-finite<br/>frozen backbone output"]
```

Sources: [architecture.md](docs/architecture.md#L110-L122), [backbone.py](src/stability_gfn/backbone.py#L126-L151), [guidance.py](src/stability_gfn/guidance.py#L44-L64)

| Property | `cache_tree` (finite support) | `step` loop (online) | `LastBlockProGen` |
|---|---|---|---|
| ProGen executions | Once per distinct prefix | One per position per rollout | Lower blocks frozen; final block twice (policy + reference) |
| Gradients | None (detached cache) | None (sampling) | Through copied block only; frozen weights still transmit gradient |
| KV cache | Not needed (full prefixes) | Per-layer, preserved across positions | Per-layer; discarded when copied weights change |
| Used by | `exact` / `biological` runs | IDR rollout scoring | `idr-lastblock` / `idr-objective` experiments |
| Verification | Full-forward equivalence test | Incremental-vs-full alignment test | Identity-at-init + post-update separation test |

Sources: [backbone.py](src/stability_gfn/backbone.py#L126-L151), [lastblock_backbone.py](src/stability_gfn/idr/lastblock_backbone.py#L104-L159), [architecture.md](docs/architecture.md#L112-L117)

## cache_tree: Distinct-Prefix Extraction

`cache_tree` embodies the equal-length batching rule — sequences in a batch must share a length because the adapter forbids padding (and there is no artificial stop action, since all candidates share the reference length). It iterates over prefix lengths, selects all tree nodes of that length, and batches them. Two details matter for correctness: features come from `states[:, -1]` (the last real prefix token, since input index 0 is the marker), and logits are restricted to `full_logits[:, -1, residue_ids]` — the alphabet's columns only — producing tensors whose shapes exactly match the prefix-tree legality mask. A finiteness gate aborts setup rather than allowing NaNs to poison training.

Sources: [backbone.py](src/stability_gfn/backbone.py#L76-L86), [backbone.py](src/stability_gfn/backbone.py#L126-L151)

## Wiring into Guidance and Reward

The cached tensors feed `CachedTask`, which computes `base_conditionals` by applying `log_softmax` to the frozen logits after masking illegal actions to `-inf`, then sums per-path conditionals into `base_log_probabilities` — the trajectory-level `log p0`. The `GuidanceHead` adds a learned correction to these frozen logits before the same masked softmax, and its output projection is **zero-initialized**, which exactly reproduces the constrained prior at initialization. This anchoring matters for experiment design: any log-probability comparison between a trained policy and the prior starts from an identical, exactly-known point.

Sources: [guidance.py](src/stability_gfn/guidance.py#L24-L75), [guidance.py](src/stability_gfn/guidance.py#L98-L113), [architecture.md](docs/architecture.md#L101-L108)

On the reward side, `sequence_features` pools mean final-layer residue states from the **complete** generated sequence (marker excluded), and `pipeline.extract_features` runs it over all task sequences in equal-length batches. The scorer consumes these pooled features through train-only normalization, producing the fixed terminal scores used by TB. The architecture invariants add a separation rule: scorer features never become inputs to the guidance head, keeping the reward pipeline and the policy pipeline architecturally disjoint.

Sources: [backbone.py](src/stability_gfn/backbone.py#L117-L124), [pipeline.py](src/stability_gfn/pipeline.py#L99-L105), [scorer.py](src/stability_gfn/scorer.py#L34-L52), [architecture.md](docs/architecture.md#L101-L103)

> [!TIP]
> Because the backbone is frozen, the cached-prefix approach makes head training and evaluation **backbone-free**: the `evaluate` CLI command explicitly loads saved checkpoints "without retraining or loading ProGen," and CPU recovery of failed evaluations never touches the model. This is why the artifacts system records the frozen task cache and checkpoint hashes — reproducing results requires the cache, not the language model.

Sources: [__main__.py](src/stability_gfn/__main__.py#L38-L43), [runbook.md](docs/runbook.md#L25-L31), [architecture.md](docs/architecture.md#L119-L121)

## LastBlockProGen: The Trainable Adaptation Extension

The IDR experiments relax the fully-frozen rule with a controlled exception: `LastBlockProGen` deep-copies only the final transformer block, makes that copy the sole trainable component, and shares everything else (embeddings, lower blocks, final layer norm, output projection) read-only with the untouched reference. Construction refuses any reference that is not already frozen and in eval mode, or that spans multiple devices. This preserves an **immutable reference distribution** — the original final block defines the fixed `p0` used in terminal rewards — while a policy likelihood still carries gradients through the copied block.

```mermaid
classDiagram
    class FrozenProGen {
        +model : eval, requires_grad False
        +tokenizer
        +encode(sequences)
        +forward(sequences)
        +step(token_ids, past)
        +sequence_features(sequences)
    }
    class LastBlockProGen {
        +reference : FrozenProGen
        +last_block : deep-copied, trainable, eval
        +parameters() : copied block only
        +forward(sequences)
        +forward_with_reference(sequences)
        +step(token_ids, past)
    }
    LastBlockProGen --> FrozenProGen : validates frozen + eval state<br/>shares encode/residue_ids
```

Sources: [lastblock_backbone.py](src/stability_gfn/idr/lastblock_backbone.py#L1-L47), [lastblock_backbone.py](src/stability_gfn/idr/lastblock_backbone.py#L49-L51)

Its `forward_with_reference` method runs the shared frozen lower states once, adapts them through the copied block for the policy path, then replays the **original** final block under `no_grad` for the reference path — returning `(policy features, policy logits, reference features, reference logits)` in a single call. A fine-grained `work` counter set (`frozen_lower_block_token_evaluations`, `adapted_block_token_evaluations`, `reference_block_token_evaluations`) makes the doubled final-block cost of this design auditable in run reports. Sampling via `step` returns detached outputs and per-layer caches, with the documented rule that caches must be discarded whenever copied weights change — which is why likelihood fitting always recomputes full trajectories instead of reusing sampling caches.

Sources: [lastblock_backbone.py](src/stability_gfn/idr/lastblock_backbone.py#L115-L159), [lastblock_backbone.py](src/stability_gfn/idr/lastblock_backbone.py#L53-L90)

## Verification Strategy

Backbone correctness is pinned by two test files plus a runtime gate, all running the tiny fixture on single-threaded CPU. The checks target exactly the failure modes this integration could suffer: incremental/full misalignment, marker-token confusion, checkpoint loading drift, future-leakage into prefix features, and accidental unfreezing.

| Verification | What it proves | Where |
|---|---|---|
| Direction marker ≠ `[1]` | Literal `1` is not special BOS ID | `test_direction_marker_and_cache_alignment` |
| Per-position `step` == `forward` | KV-cache decoding is causally exact | same test, `assert_close` at 1e-6 |
| Checkpoint round-trip at atol 0 | Save/load is bit-exact; CPU float16 rejected | `test_local_checkpoint_loader_round_trip` |
| Shared-prefix states identical | No future leakage into prefix features | `test_prefix_features_have_no_future_leakage` |
| `cache_tree` matches full-forward slices | Cached features/logits equal recomputation | same test |
| Identity at init (`assert_close` atol 0) | Adaptation starts as the exact reference | `test_initial_identity_and_shared_frozen_weights` |
| `data_ptr` separation + state-dict freeze | Optimizer touches only the copied block | `test_only_copied_block_changes...` |
| Frozen/eval + alignment on real prefix | Runtime gate before any experiment | `pipeline.validate_backbone` |

Sources: [test_backbone.py](tests/test_backbone.py#L16-L74), [test_idr_lastblock_backbone.py](tests/test_idr_lastblock_backbone.py#L23-L121), [pipeline.py](src/stability_gfn/pipeline.py#L75-L97)

The runtime gate `validate_backbone` runs during experiment launch and emits a machine-readable report — `cache_max_logit_difference`, `direction_marker_id`, `hidden_size`, and total parameter count — that lands in run artifacts as provenance for which checkpoint shape and marker ID the run actually used. It also hard-fails if the backbone is found training or any parameter requires grad.

Sources: [pipeline.py](src/stability_gfn/pipeline.py#L75-L97), [architecture.md](docs/architecture.md#L86)

## Where to Go Next

The backbone sits at the top of the Core Generative Stack; the natural reading progression is:

- **How frozen features become a trainable policy** — residual head mechanics and the masked prior: [Residual Guidance Head](6-residual-guidance-head)
- **How the frozen prior enters the training objective** — TB in log space: [Trajectory Balance Training Objective](7-trajectory-balance-training-objective)
- **How the prefix cache is organized** — tree construction behind `cache_tree`: [Prefix Tree and Frozen Feature Caching](9-prefix-tree-and-frozen-feature-caching)
- **How pooled features become fixed rewards** — the scorer consuming `sequence_features`: [Stability Scorer Pipeline](12-stability-scorer-pipeline)
