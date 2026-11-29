

This page documents the structural core of the retained stability stack: how the declared finite support is compiled into a prefix-sharing tree (`PrefixTree`), how the frozen ProGen backbone is invoked exactly once per distinct prefix to materialize teacher-forced features and logits (`cache_tree`), and how both are bundled into a self-contained numerical contract (`CachedTask`). Everything downstream — trajectory-balance training, exact distribution monitoring, and offline evaluation — operates on these cached tensors without loading ProGen again.

## Why a Prefix Tree, and Why Cache Once

The task domain is deliberately finite: a reference sequence, a mutation budget, and a residue alphabet define every legal candidate through `SequenceContext`, whose `legal_actions` keep forced residues explicit once the budget is exhausted and whose `enumerate_sequences` refuses to materialize neighborhoods above 20,000 sequences. Because every candidate is known before training begins, the entire transition graph can be compiled offline as a **prefix tree**, and every backbone query needed for the whole project — features and logits at every node — can be answered in a single setup pass.

```mermaid
flowchart TD
    A["SequenceContext<br/>(reference + mutation budget)"] --> B["Declared support<br/>(enumerated or candidates.json)"]
    B --> C["PrefixTree<br/>children / leaves / paths / actions / legal"]
    C --> D["cache_tree(backbone, tree)<br/>length-grouped forward passes"]
    D --> E["Frozen features P×H<br/>Residue logits P×A"]
    E --> F["CachedTask<br/>base_conditionals, base_log_probabilities"]
    F --> G["task.pt persisted; backbone deleted"]
    G --> H["train_tb / train_supervised<br/>(cached tensors only)"]
    G --> I["load_task on CPU<br/>backbone_calls: 0"]
```

The repository's architecture notes describe this exact pipeline stage — "Candidate identities → prefix tree → frozen prefix features/base logits → residual guidance head + locally legal normalization" — as the seam between frozen scoring and learned guidance.

Sources: [environment.py](src/stability_gfn/environment.py#L19-L75), [architecture.md](docs/architecture.md#L37-L50), [guidance.py](src/stability_gfn/guidance.py#L25-L26)

## Compiling the Support: `PrefixTree`

`PrefixTree` compiles the declared support "without consulting any stability labels" — it is purely structural, with rewards attached later as leaf-indexed tensors. Construction validates that sequences are nonempty, duplicate-free, canonical in the alphabet, and within the mutation budget, then derives the set of all proper prefixes, sorted by `(length, lexicographic)` so the empty prefix (root) is node 0. Five dense arrays encode the graph: `children[p, a]` maps a node/action pair to the next internal node, `leaves[p, a]` maps it to the completed-sequence identifier, `paths[n, t]` and `actions[n, t]` record each sequence's unique trajectory, and `legal[p, a]` marks admissible edges. Because internal nodes are prefixes, every full sequence has exactly one trajectory, and leaf identifiers double as row indices into the sorted `sequences` list — which is exactly how sampled leaf IDs are translated back into strings and how `scores[leaves]` indexes rewards during training.

| Array | Shape | Meaning |
|---|---|---|
| `prefixes` | `[P]` | Sorted unique prefixes; index 0 is the empty root |
| `children` | `[P, A]` | Next node per action, `-1` if absent |
| `leaves` | `[P, A]` | Completed-sequence ID per action, `-1` if absent |
| `paths` | `[N, L]` | Node visited at each position per sequence |
| `actions` | `[N, L]` | Action taken at each position per sequence |
| `legal` | `[P, A]` | `children >= 0 \| leaves >= 0` |

Beyond the graph, `context_features()` emits a label-free handcrafted context per node — normalized position, normalized remaining budget, and a one-hot reference residue — which later feeds the guidance head alongside frozen backbone features.

Sources: [environment.py](src/stability_gfn/environment.py#L78-L121), [environment.py](src/stability_gfn/environment.py#L123-L138), [environment.py](src/stability_gfn/environment.py#L35-L46)

## One-Pass Frozen Caching: `cache_tree`

`FrozenProGen` pins the upstream model in evaluation mode with `requires_grad_(False)`, verifies the one-residue/one-token round-trip before any action indexing is trusted, and encodes prefixes as a direction marker followed by residue tokens — no padding, no stop token. Its `forward` returns final-layer states and logits at *every* input position, which is what makes prefix-level extraction sound: causality guarantees that a prefix's state is identical whether computed alone or inside a longer sequence.

> [!TIP]
> `cache_tree` groups prefixes by length before batching because `encode()` rejects unequal-length batches — this grouping is a correctness requirement of padding-free encoding, not a performance nicety.

The cache function iterates over prefix lengths, batches equal-length prefixes, and stores two tensors per node: the **last-position hidden state** as the node feature, and the **last-position logits restricted to residue token IDs** as the node's prior distribution over actions. A finiteness gate rejects any non-finite backbone output before caching. The test suite proves the causality contract directly: cached prefix features and logits are asserted equal (atol=0, rtol=0) to teacher-forced states of the full sequences at the corresponding positions, and `requires_grad` is confirmed `False`.

Sources: [backbone.py](src/stability_gfn/backbone.py#L15-L29), [backbone.py](src/stability_gfn/backbone.py#L55-L78), [backbone.py](src/stability_gfn/backbone.py#L80-L123), [backbone.py](src/stability_gfn/backbone.py#L132-L150), [test_backbone.py](tests/test_backbone.py#L52-L68)

## `CachedTask`: The Frozen Numerical Contract

`CachedTask` is the single object every downstream consumer sees. Its constructor detaches and moves the frozen tensors to the target device, copies the tree's index arrays into tensors, and validates three invariants before proceeding: one finite score per sequence, feature/logit shapes matching the tree, and all-finite cached model outputs. It then precomputes the two quantities every method shares: `base_conditionals`, the residue logits masked to `-inf` on illegal actions and log-softmax normalized, and `base_log_probabilities`, the per-sequence sum of prior conditionals along each unique path.

```mermaid
flowchart LR
    PT["PrefixTree<br/>(structure)"] --> TASK
    CACHE["cache_tree<br/>(features, logits)"] --> TASK["CachedTask<br/>frozen tensors + base policy"]
    TASK --> GH["GuidanceHead<br/>(zero-init residual)"]
    GH --> COND["conditionals()<br/>base + correction, masked log-softmax"]
    COND --> SAMP["sample()<br/>multinomial traversal"]
    COND --> LP["log_probabilities()<br/>differentiable path recompute"]
    COND --> ALL["all_log_probabilities()<br/>each prefix evaluated once"]
    SAMP --> TB["trajectory_balance()"]
    LP --> TB
    TB --> TRAIN["train_tb"]
    ALL --> EVAL["exact distribution metrics / evaluation"]
```

The learned policy is always expressed as a **residual correction** on top of the cached logits: `conditionals` adds the head output (zero for `head=None`, and exactly zero at initialization because `GuidanceHead` is zero-initialized) before the same masked log-softmax. Sampling traverses the tree from root node 0, drawing actions with `torch.multinomial` per depth and returning leaf IDs at the final position; a runtime guard raises if traversal ever reaches an invalid edge. `log_probabilities` recomputes differentiable likelihoods only along sampled paths, while `all_log_probabilities` evaluates every node in batches of 512 so exact distribution metrics cost `O(P)` head calls instead of re-evaluating shared prefixes across all `N` trajectories. Trajectory balance then consumes these directly, with backward probability one by the unique-path construction.

> [!TIP]
> Because `base_log_probabilities` is computed under the same legal-action mask as the guided policy, β=0 training must leave the policy unchanged — a property the pipeline asserts byte-for-byte (`atol=0, rtol=0`) with a freshly built zero head, and the tests confirm the TB residual is exactly zero at the exact target.

Sources: [guidance.py](src/stability_gfn/guidance.py#L9-L22), [guidance.py](src/stability_gfn/guidance.py#L25-L59), [guidance.py](src/stability_gfn/guidance.py#L69-L93), [guidance.py](src/stability_gfn/guidance.py#L95-L112), [guidance.py](src/stability_gfn/guidance.py#L115-L118), [test_guidance.py](tests/test_guidance.py#L35-L56)

## Lifecycle: Cache Once, Then Train and Evaluate Offline

The pipeline's setup phase executes the entire caching story in sequence: build `PrefixTree` from the candidate list, call `cache_tree`, and record the cost triple — `prefix_count`, `prefix_input_tokens` (sum of `len(prefix) + 1`), and `prefix_cache_seconds`. It then asserts the backbone still has no trainable parameters, **deletes the model** (`del backbone`), constructs the `CachedTask`, and persists everything needed downstream to `task.pt`: context, sequences, features, logits, scores, scorer predictions, and partition bookkeeping. Two normalization gates close setup: the zero-head distribution must equal `base_log_probabilities` exactly, and the constrained sequence probabilities must sum to 1 within `1e-5`.

| `task.pt` payload | Role after setup |
|---|---|
| `context`, `sequences` | Rebuilds `PrefixTree` on load |
| `features`, `logits` | Frozen backbone outputs per prefix |
| `scores`, `predictions` | Fixed rewards and scorer proxy per leaf |
| `training_sequences`, reference fields | Partition and selection bookkeeping |
| `evaluation_labels_sha256` | Sealed-label integrity check (biological) |

Training then runs purely against the cached object — `train_tb` samples leaves with `task.sample`, and its TB loss is assembled from `task.log_probabilities`, `task.base_log_probabilities[leaves]`, and `task.scores[leaves]` with no model in scope. Evaluation reloads the run via `load_task`, which restores `task.pt` with `weights_only=True`, reconstructs the tree from the payload context, and rebuilds `CachedTask` — its docstring states the contract plainly: "evaluation needs no ProGen weights or GPU." Each evaluation record even files its evidence: `backbone_calls: 0` alongside `terminal_score_lookups: count`, showing reward lookup replaced model inference.

Sources: [pipeline.py](src/stability_gfn/pipeline.py#L393-L429), [pipeline.py](src/stability_gfn/pipeline.py#L430-L468), [evaluation.py](src/stability_gfn/evaluation.py#L15-L31), [evaluation.py](src/stability_gfn/evaluation.py#L115-L136), [training.py](src/stability_gfn/training.py#L82-L136)

## Design Consequences and Trade-offs

Caching at prefix granularity converts the dominant cost from `N × L` token passes (one per sequence position) to `P` equal-length passes, where prefix sharing typically makes `P ≪ N × L`; the recorded `prefix_input_tokens` makes this ratio auditable per run. It also buys **method parity**: TB, the supervised baseline, and the unguided ProGen control all consume the identical `CachedTask` normalization, so comparisons cannot drift on policy plumbing. The exact-distribution monitor and evaluation-time distribution metrics reuse `all_log_probabilities`, making exhaustive finite-support observation cheap enough to run inside training loops when configured.

The trade-off is memory: the full tree and all node tensors must fit on device, which is why support enumeration is hard-capped and candidate counts are gated against `maximum_sequences`. Later IDR experiments made a different point on this axis — the charge pilot "retains only the current rollout's detached states, rather than enumerating a prefix tree," and SubTB likewise operates on detached cached prefix states per sampled trajectory, reusing cumulative log-ratios so that "no additional ProGen passes" are needed beyond the rollout itself:

| Stack | State storage | Backbone after setup |
|---|---|---|
| Exact / biological (retained) | Full prefix tree + all frozen features/logits in `task.pt` | None (`backbone_calls: 0`) |
| `idr/charge` | Current rollout's detached states only | Per rollout batch |
| `idr/subtb` | Detached per-trajectory prefix states; flow on `features[:, 1:]` interior | Per rollout; constraints reuse cached ratios |
| `idr/replay` | Detached causal ProGen features reconstructed from a training-only bank | Replay-time reconstruction only |

Sources: [pipeline.py](src/stability_gfn/pipeline.py#L400-L405), [environment.py](src/stability_gfn/environment.py#L48-L59), [architecture.md](docs/architecture.md#L1-L5), [architecture.md](docs/architecture.md#L17-L33), [idr/subtb.py](src/stability_gfn/idr/subtb.py#L60-L80)

## Invariants and How They Are Enforced

The caching design is only as trustworthy as its checks, and nearly every guarantee is pinned by an assertion in setup code or a dedicated test:

| Invariant | Enforced at | Evidence |
|---|---|---|
| Zero guidance exactly recovers the cached prior | `pipeline.py` assert with `atol=0, rtol=0` | [test_guidance.py](tests/test_guidance.py#L35-L38) |
| Constrained probabilities normalize to 1 | Setup gate within `1e-5` | [pipeline.py](src/stability_gfn/pipeline.py#L426-L429) |
| Forced edges carry probability one | Masked log-softmax in `conditionals` | [test_guidance.py](tests/test_guidance.py#L44-L47) |
| TB updates the head, never the backbone | Cached-only training scope | [test_guidance.py](tests/test_guidance.py#L58-L79) |
| Prefix features have no future leakage | Causal prefix-level extraction | [test_backbone.py](tests/test_backbone.py#L52-L68) |
| Backbone remains frozen end-to-end | Runtime `requires_grad` check + `validate_backbone` causal/KV alignment | [pipeline.py](src/stability_gfn/pipeline.py#L89-L113) |
| Sampling frequencies match the base policy | Multinomial traversal over cached conditionals | [test_guidance.py](tests/test_guidance.py#L81-L88) |
| Traversal never touches an illegal edge | Explicit runtime guard in `sample` | [guidance.py](src/stability_gfn/guidance.py#L91-L93) |

Sources: [guidance.py](src/stability_gfn/guidance.py#L25-L93), [pipeline.py](src/stability_gfn/pipeline.py#L406-L429), [architecture.md](docs/architecture.md#L91-L100)

## Where This Fits and What to Read Next

The prefix tree and its frozen cache are the substrate that the rest of the Core Generative Stack builds on: the residual correction applied on top of cached logits is documented in [Residual Guidance Head](6-residual-guidance-head), the loss assembled from cached path likelihoods in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective), and the interior-state extension that consumes per-trajectory cached states in [SubTB Credit Assignment](8-subtb-credit-assignment). The frozen backbone itself — checkpoint loading, precision policy, and KV-cache alignment checks — is covered in [ProGen2 Backbone Integration](10-progen2-backbone-integration).

For the operational consequences of this design, [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery) explains how `task.pt` enables scoring recovery without model weights, [Artifacts and Provenance Management](19-artifacts-and-provenance-management) covers how cache inputs are hashed and versioned inside immutable runs, and [Testing Strategy](22-testing-strategy) situates the invariant tests cited above. If you need the knobs that size the cache (`feature_batch_size`, support caps), see [Configuration Reference](23-configuration-reference).