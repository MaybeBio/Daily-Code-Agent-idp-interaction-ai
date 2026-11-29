

The residual guidance head is the only trainable neural component in this repository's protein-generation policy. Rather than fine-tuning ProGen2, a small two-layer network learns a per-position *correction* to the frozen backbone's next-residue logits, steering the policy toward high-stability sequences while remaining mathematically identical to the original model whenever the correction is zero. This page explains the head's architecture, its exact inputs, the composition rule that merges its output with the frozen prior, and the probability invariants that the test suite enforces. The objective that optimizes the head is covered in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective); the production of its frozen inputs is covered in [Prefix Tree and Frozen Feature Caching](9-prefix-tree-and-frozen-feature-caching) and [ProGen2 Backbone Integration](10-progen2-backbone-integration).

Sources: [guidance.py](/src/stability_gfn/guidance.py#L9-L22), [architecture.md](/docs/architecture.md#L80)

## Where the Head Sits in the Generative Stack

The head operates on a finite, pre-enumerated sequence support. Candidate sequences are compiled into a prefix tree, each distinct prefix is passed through the frozen backbone exactly once to produce cached features and residue logits, and the head then reshapes that fixed prior into a learned policy. Training and evaluation therefore never invoke ProGen again — the head composes with cached tensors only, and the recorded cost ledger for training reports `backbone_calls_during_training: 0`. This division of labor is stated explicitly in the architecture's data-flow diagram, where the head plus "locally legal normalization" sits between the frozen prefix cache and the TB/supervised training stages.

Sources: [architecture.md](/docs/architecture.md#L57-L71), [training.py](/src/stability_gfn/training.py#L166-L181)

The composition is a strict residual parameterization: the policy is a function of frozen logits plus a head correction, never a replacement for them.

```mermaid
flowchart LR
    subgraph FROZEN["Frozen cache (detached, no gradients)"]
        FEAT["Per-prefix features<br/>N × feature_size"]
        LOG["Per-prefix residue logits<br/>N × |alphabet|"]
    end
    CTX["Task context per prefix<br/>N × (2 + |alphabet|)"]
    HEAD["GuidanceHead<br/>correction: N × |alphabet|"]
    ADD["logits + correction"]
    MASK["mask illegal actions to −∞"]
    LS["log_softmax"]
    POL["Learned policy q(· | prefix)"]
    FEAT --> HEAD
    CTX --> HEAD
    HEAD --> ADD
    LOG --> ADD
    ADD --> MASK --> LS --> POL
```

Sources: [guidance.py](/src/stability_gfn/guidance.py#L69-L78), [backbone.py](/src/stability_gfn/backbone.py#L132-L151)

## Head Architecture

`GuidanceHead` is deliberately minimal: one LayerNorm, one hidden linear layer with SiLU activation, and one output linear layer. Its output dimensionality equals the number of residue actions (the alphabet size), so the head produces exactly one additive correction logit per legal-choice edge of the prefix tree. The module docstring states the design contract directly — *"Small shared correction head; zero output exactly recovers the prior"* — and this is implemented by zero-initializing both the weight and the bias of the output projection.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L9-L22)

| Stage | Operation | Input → Output dimensions | Design note |
|---|---|---|---|
| Normalization | `nn.LayerNorm` | `feature_size → feature_size` | Applied to backbone features only; the task-context vector bypasses it and is concatenated raw |
| Hidden | `nn.Linear` + SiLU | `(feature_size + context_size) → hidden_size` | Default width 128; the test fixture uses 32 |
| Output | `nn.Linear` | `hidden_size → actions` (= \|alphabet\|) | Weight **and** bias initialized to zero |

The default `hidden_size=128` is what production configs use: `configs/exact.json` sets `hidden_size: 128` in both the TB training and supervised blocks, while the unit-test fixture shrinks it to 32 for CPU speed. Width is the head's only capacity knob — depth is fixed.

Sources: [configs/exact.json](/configs/exact.json#L13-L24), [test_guidance.py](/tests/test_guidance.py#L14-L33)

> [!TIP]
> The zero initialization is load-bearing, not cosmetic. Because the output layer starts at exactly zero, step 0 of any training run is *bit-identical* to the frozen prior — the tests assert this with `atol=0, rtol=0`. This converts "the head only moves probability mass away from ProGen" from an approximation into a checkable invariant of every experiment.

## Inputs: Frozen Cache and Task Context

The head consumes two concatenated vectors per prefix node. The first is the frozen backbone's final-layer hidden state at the prefix tip, produced once by `cache_tree`, which batches prefixes by equal length (avoiding padding), reads the last-position state as the feature, and slices the full-vocabulary logits down to the residue token IDs after verifying that every residue round-trips as exactly one token. The second is a small hand-crafted context vector from `PrefixTree.context_features()`: the normalized position in the sequence, the normalized remaining mutation budget, and a one-hot encoding of the reference residue at the next position — dimension `2 + |alphabet|`.

Sources: [backbone.py](/src/stability_gfn/backbone.py#L132-L151), [environment.py](/src/stability_gfn/environment.py#L124-L139)

`CachedTask` snapshots all of this into a single device-resident bundle: detached features and logits, context features, the legal-action mask, the tree traversal indices (`paths`, `actions`, `children`, `leaves`), and the fixed terminal scores. Construction validates the snapshot — one finite score per sequence, feature count matching the prefix count, logit shape matching the legal mask, and finiteness of every cached tensor — so a corrupt cache fails loudly before any training begins. The legality mask itself comes from the tree: an edge is legal exactly when it leads to either a child node or a leaf.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L25-L59), [environment.py](/src/stability_gfn/environment.py#L122)

The module-interaction picture below shows how the pieces connect: the environment defines the tree and context, the backbone fills the cache, and both training objectives and the diagnostic layer consume the resulting task through the same head factory.

```mermaid
graph TD
    ENV["environment.PrefixTree"] -->|"prefixes, legal, paths,<br/>actions, children, leaves,<br/>context_features()"| TASK
    BB["backbone.FrozenProGen<br/>eval mode, requires_grad_(False)"] -->|"cache_tree():<br/>features, residue logits"| TASK["guidance.CachedTask"]
    TASK -->|"head() factory"| HEAD["guidance.GuidanceHead"]
    TASK -->|"conditionals / sample /<br/>log_probabilities /<br/>all_log_probabilities"| TRAIN["training.train_tb<br/>training.train_supervised"]
    HEAD --> TRAIN
    TRAIN --> TB["guidance.trajectory_balance"]
    DIAG["diagnostics.fit_exact_conditionals"] -->|"same head factory +<br/>exact conditional targets"| TASK
```

Sources: [environment.py](/src/stability_gfn/environment.py#L86-L122), [backbone.py](/src/stability_gfn/backbone.py#L18-L29), [training.py](/src/stability_gfn/training.py#L89-L101)

## The Composition Rule: Add Before Masking, Normalize Over Legals

The single most important method is `CachedTask.conditionals(head, nodes)`. It computes the policy's per-node conditional as `(frozen logits + head correction) → mask illegal actions to −∞ → log_softmax` in float32. Passing `head=None` (or an untrained head) yields the base conditionals, which are precomputed once at construction as `base_conditionals` and summed along each tree path into `base_log_probabilities` — the frozen reference distribution every experiment measures against.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L54-L78)

| Property | Base conditional (`head=None` or zero head) | Guided conditional (trained head) |
|---|---|---|
| Logit source | Cached frozen logits alone | Frozen logits + additive correction |
| Illegal actions | Masked to −∞ before softmax | Masked to −∞ *after* adding the correction |
| Budget-exhausted forced edges | Probability exactly 1 | Probability exactly 1, regardless of correction magnitude |
| Role in the codebase | `base_conditionals` / `base_log_probabilities` snapshot | `conditionals(head, nodes)` — the trainable policy |

Ordering matters: because masking and normalization happen *after* the correction is added, no finite head output can assign probability to an illegal action or break the distribution's normalization. The environment guarantees at least one legal edge per prefix (forced residues become explicit single-choice nodes when the mutation budget is exhausted), so the log-softmax is always well-defined, and forced edges are pinned at probability one under both the prior and the learned policy.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L69-L78), [environment.py](/src/stability_gfn/environment.py#L36-L47)

> [!TIP]
> The correction is added in *logit* space, before the legality mask — not to probabilities and not after normalization. This is what makes the head a valid residual parameterization of a conditional distribution over legal actions: the sum of frozen logits and any finite correction still passes through a proper log-softmax restricted to legal edges, so constraint satisfaction is structural rather than learned.

## Policy Interfaces and Gradient Flow

`CachedTask` exposes three policy primitives, each tuned to a different phase of the training loop, plus the loss function itself. Sampling is a discrete tree walk under `torch.no_grad()` — no gradients flow through the multinomial choices. Likelihood recomputation is the differentiable counterpart: given sampled leaves, it gathers the chosen actions' log-conditionals along each stored path and sums them into per-trajectory log-likelihoods. For exact evaluation over the whole support, `all_log_probabilities` batches over prefix nodes so each shared prefix is evaluated once instead of once per trajectory.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L80-L112)

| Interface | Gradient behavior | Purpose |
|---|---|---|
| `conditionals(head, nodes)` | Differentiable through the head | The composition point; used by training, evaluation and diagnostics alike |
| `sample(head, count, generator)` | `@torch.no_grad()` | On-policy trajectory sampling via seeded multinomial tree traversal |
| `log_probabilities(head, leaves)` | Differentiable | Per-trajectory log-likelihoods feeding the TB residual |
| `all_log_probabilities(head, batch_size=512)` | Differentiable (batched) | Exact full-support likelihood; each prefix computed once |
| `trajectory_balance(log_q, log_p0, scores, log_z, beta)` | Differentiable | Squared log-space residual; detailed in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective) |

The full TB optimization loop wires these together with strict gradient isolation. `train_tb` instantiates the head through `task.head(hidden_size)`, creates a scalar `log_normalizer` initialized to zero, and builds a two-group Adam optimizer whose parameter list contains *only* head weights and the log-normalizer. Each step samples a batch of leaves under the current head, recomputes differentiable log-likelihoods, forms the TB residual against the frozen `base_log_probabilities` and fixed terminal scores, clips the global gradient norm across head plus normalizer, and steps. A supervised variant (`train_supervised`, a FUDGE-style future-reward regression over baseline rollouts) reuses the identical head factory and likelihood machinery.

Sources: [training.py](/src/stability_gfn/training.py#L89-L144), [training.py](/src/stability_gfn/training.py#L184-L200)

Every gradient path into the loss terminates at the head or the scalar normalizer. The cached features, logits and scores are `.detach()`-ed at construction, the backbone runs in eval mode with `requires_grad_(False)`, and the architecture invariant states it outright: no ProGen or scorer parameter ever belongs to the guidance optimizer. The sequence diagram traces one training step and shows where the no-grad/differentiable boundary sits.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L31-L41), [backbone.py](/src/stability_gfn/backbone.py#L18-L21), [architecture.md](/docs/architecture.md#L105-L108)

```mermaid
sequenceDiagram
    participant T as training.train_tb
    participant K as CachedTask
    participant H as GuidanceHead
    participant Z as scalar log_normalizer
    T->>K: head(hidden_size)
    K-->>T: zero-initialized GuidanceHead
    loop each optimization step
        T->>K: sample(head, batch_size, generator)
        K->>H: forward(features[nodes], context[nodes]) under no_grad
        K-->>T: sampled leaves (discrete, no gradient)
        T->>K: log_probabilities(head, leaves)
        K->>H: forward again — this time differentiable
        K-->>T: log q(trajectory) summed over path
        T->>T: trajectory_balance(log_q, log_p0[leaves], scores[leaves], log_z, beta)
        T->>H: clip grads + Adam step (head group only)
        T->>Z: Adam step (separate learning-rate group)
    end
```

Sources: [training.py](/src/stability_gfn/training.py#L125-L144), [guidance.py](/src/stability_gfn/guidance.py#L115-L118)

## What the Tests Guarantee

The test suite treats the head as a probability object first and a neural network second: every claim about its behavior is stated as a probability identity or a tiny CPU optimization check. The guarantees below are what make the residual parameterization trustworthy as a baseline for the experiment catalog — if any of them failed, every downstream comparison would be suspect.

Sources: [test_guidance.py](/tests/test_guidance.py#L1-L12)

| Test | Guarantee enforced |
|---|---|
| `test_zero_guidance_normalization_and_forced_probabilities` | Zero head reproduces `base_log_probabilities` exactly (`atol=0, rtol=0`); likelihoods sum to 1 to six decimal places; a forced-only task has total path log-probability 0 |
| `test_exact_target_has_zero_tb_residual` | The exact reward-weighted target distribution is a zero of the TB loss (residual < 1e-12) |
| `test_cpu_tb_changes_head_but_not_backbone` | TB training drives TV < 0.1 against the exact target while every backbone tensor stays bit-identical; `log_probabilities` matches `all_log_probabilities` exactly |
| `test_supervised_baseline_runs` | The same head trains under the supervised loss and its policy stays normalized |
| `test_sample_frequencies_and_beta_zero_training` | Prior-only sampling frequencies match base probabilities within 0.04; with `beta=0`, three TB steps leave the policy exactly at the prior and log Z exactly at 0 |

Sources: [test_guidance.py](/tests/test_guidance.py#L35-L103)

The beta-zero test deserves emphasis because it closes the loop on the identity guarantee: an objective that cannot distinguish the head from the prior must not move it, and the test confirms the fixed point exactly rather than approximately. Together with the bit-identical backbone check, this establishes that *all* learned change is attributable to the head's parameters alone.

Sources: [test_guidance.py](/tests/test_guidance.py#L88-L103)

## Reuse of the Same Head Across Studies

The head's contract — cached inputs in, additive logits out — is what lets the rest of the repository extend it without forking it. The diagnostics layer fits the *unchanged* head architecture (`task.head(hidden_size)`) against privileged exact conditional targets computed by backward summation through the tree, deliberately framed as a capacity probe whose failure does not prove incapacity; this mechanism is the subject of [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies). In the IDR line of work, the open-continuation charge pilot explicitly "reuses the frozen adapter, residual head and TB loss," and a paired experiment tests a zero-initialized task-context output branch against the unchanged head — architectural variations that inherit the identity guarantee for free. The reward-contract questions those studies raise are covered in [IDR Reward Contract Evolution](13-idr-reward-contract-evolution).

Sources: [diagnostics.py](/src/stability_gfn/diagnostics.py#L111-L168), [architecture.md](/docs/architecture.md#L23-L38)

The practical consequence of this reuse discipline is provenance: every study trains the same `GuidanceHead` class over the same legality-masked composition rule, differing only in cached task, reward, or optimizer grouping. When a run saves its head checkpoint, the behavior it encodes is fully determined by the cached task it was fitted on — which is exactly what makes hash-checked CPU replay possible without the original run directory or the backbone.

Sources: [architecture.md](/docs/architecture.md#L110-L122), [diagnostics.py](/src/stability_gfn/diagnostics.py#L155-L184)

## Configuration Surface

The head's production hyperparameters live under each experiment's `training` block, and width 128 is the configured default across the catalog. The table shows the reference `exact` configuration; per-experiment values and their rationale are consolidated in [Configuration Reference](23-configuration-reference).

| Parameter | `exact.json` value | Effect on the head |
|---|---|---|
| `hidden_size` | 128 | Hidden-layer width (only capacity knob) |
| `steps` | 2000 | Number of TB updates applied to the head |
| `batch_size` | 64 | Sampled trajectories per update |
| `learning_rate` | 0.001 | Adam rate for the head parameter group |
| `normalizer_learning_rate` | 0.01 | Adam rate for the scalar log Z group |
| `beta` | 1.0 | Reward sharpness inside the TB residual |
| `gradient_clip` | 1.0 | Global norm bound over head + log Z |

Sources: [configs/exact.json](/configs/exact.json#L13-L21), [training.py](/src/stability_gfn/training.py#L96-L101)

## Where to Go Next

The head is one layer of a four-piece stack. To understand what the frozen inputs actually are and how prefix sharing makes training backbone-free, continue to [Prefix Tree and Frozen Feature Caching](9-prefix-tree-and-frozen-feature-caching) and [ProGen2 Backbone Integration](10-progen2-backbone-integration). To see exactly how the squared log-space residual turns sampled trajectories into head updates — including the learned log normalizer — continue to [Trajectory Balance Training Objective](7-trajectory-balance-training-objective), and for the segmented generalization used in later studies, [SubTB Credit Assignment](8-subtb-credit-assignment). For how this head is stress-tested when optimization stalls, see [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies).
