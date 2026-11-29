

This page explains how the repository formulates and optimizes its trajectory balance (TB) objective. The implementation is deliberately minimal — a two-line loss function and a single training loop — but every design choice in it (unique-path backward probabilities, prior-factored parameterization, split optimizer groups) follows from the structure of the environment. We trace the math from `trajectory_balance()` through the `train_tb()` loop, document the learning-rate and monitoring machinery, and close with the verified invariants and the boundary with the SubTB extension.

## The Objective in Two Lines

The entire TB objective is contained in one function:

```python
def trajectory_balance(log_q, log_p0, scores, log_normalizer, beta):
    """Unique-path TB; backward probability is one and reward stays in log space."""
    residual = log_normalizer + log_q - log_p0 - beta * scores
    return residual.square().mean()
```

For a sampled trajectory ending at sequence *x*, the loss enforces the constraint **log Z + log q(τ) − log p₀(τ) − β·s(x) = 0**, averaged over an on-policy batch. Solving the residual for log *q* shows the implied target distribution: **q(x) = (1/Z) · p₀(x) · exp(β·s(x))** — the frozen prior reweighted exponentially by the score. Because the reward enters as `beta * scores` in log space, no exponentiation of rewards ever occurs inside the loss; overflow risk is confined to the partition function's initialization.

| Symbol | Code identifier | Meaning | Defined at |
|---|---|---|---|
| log q(τ) | `log_q` | Sum of forward log-probabilities of the sampled path under the *guided* policy | `task.log_probabilities(head, leaves)` |
| log p₀(τ) | `log_p0` | Same sum under the *frozen* ProGen baseline | `task.base_log_probabilities[leaves]` |
| β·s(x) | `beta * scores` | Inverse temperature times terminal score | `task.scores[leaves]` |
| log Z | `log_normalizer` | Single scalar `nn.Parameter`, initialized to zero | `torch.nn.Parameter(torch.zeros(()))` |
| L_TB | return value | Mean of squared residuals | `residual.square().mean()` |

Sources: [guidance.py](/src/stability_gfn/guidance.py#L115-L118), [training.py](/src/stability_gfn/training.py#L89-L101)

## Why the Backward Probability Vanishes

Classic TB includes a −log P_B(τ) term accounting for stochastic backward transitions. This implementation omits it because the environment makes P_B(τ) ≡ 1: every full sequence corresponds to **exactly one trajectory** through the prefix tree. The `PrefixTree` constructor stores, per leaf, the node and action tensors `paths` and `actions` — one row per sequence, one entry per position — so a leaf identifier uniquely determines the entire edge sequence backward to the root. There is no backward branching to marginalize.

The uniqueness claim is asserted in the class docstring ("Every full sequence has exactly one trajectory") and structurally guaranteed by the children/leaves adjacency construction: each (node, action) pair maps to at most one child or one leaf.

```mermaid
flowchart LR
    R["root ∅"] -->|action a₁| N1["prefix p₁"]
    N1 -->|action a₂| N2["prefix p₂"]
    N2 -->|"..."| NL["prefix p_{T}"]
    NL -->|final action| L["leaf = sequence x"]
    L -.->|"P_B(τ) = 1<br/>(unique reversal)"| R
    style L fill:#e8f5e9
    style R fill:#eceff1
```

Sources: [environment.py](/src/stability_gfn/environment.py#L78-L121)

## The Prior-Factored Policy Parameterization

The TB constraint above is only satisfiable at the desired fixed point because the guided policy is parameterized as a *residual correction on top of the frozen baseline*. The `CachedTask.conditionals` method computes, for any set of tree nodes:

```
log π(a|prefix) = log_softmax( mask_legal( logits₀[node] + correction[node] ) )
```

where `logits₀` are frozen backbone logits cached per prefix and `correction` is the guidance head's output. Two properties follow directly from this construction:

1. **The zero-initialized head exactly recovers the prior.** `GuidanceHead` zero-initializes its output layer's weights *and* bias, so at initialization `correction = 0` and `log_q` equals `base_log_probabilities` to floating-point exactness — asserted with `atol=0, rtol=0` in the test suite.
2. **The fixed point of TB is the prior-times-exponential-score distribution.** With the parameterization q(x) ∝ p₀(x)·exp(g(x)) and the constraint log Z + log q − log p₀ − βs = 0, the optimal correction is g(x) = β·s(x) − log Z, i.e., the head shifts frozen logits by exactly the (tempered, normalized) score. This identity is pinned by a dedicated test that constructs the exact solution via `logsumexp` and verifies the loss drops below 1e-12.

The partition function itself is a lone scalar parameter, so the fixed point is simultaneously expressed in two places: the head's residual outputs and `log_normalizer`.

```mermaid
flowchart TB
    BB["Frozen ProGen backbone"] -->|"one-time cache<br/>(no calls during training)"| LOG["Frozen logits per prefix"]
    LOG --> ADD["logits₀ + g(prefix)"]
    HEAD["GuidanceHead<br/>(zero-init output)"] -->|"g"| ADD
    ADD --> LSM["masked log_softmax<br/>(legal actions only)"]
    LSM --> Q["log q(τ) = Σ per-step log π"]
    Q --> RES["TB residual<br/>logZ + log q − log p₀ − βs"]
    Z["scalar log_normalizer"] --> RES
    BASE["base_log_probabilities<br/>(precomputed, detached)"] --> RES
    S["scores (detached)"] --> RES
    RES --> LOSS["mean of squares"]
    style BB fill:#eceff1,stroke:#607d8b
    style HEAD fill:#e8f5e9
    style Z fill:#e8f5e9
```

Sources: [guidance.py](/src/stability_gfn/guidance.py#L9-L22), [guidance.py](/src/stability_gfn/guidance.py#L54-L78), [tests/test_guidance.py](/tests/test_guidance.py#L35-L56)

## Training Loop Mechanics

`train_tb` orchestrates optimization as a strictly on-policy loop. Per step it performs the following sequence, with two structural guarantees worth internalizing:

**Sampling and optimization are gradient-decoupled.** `task.sample` runs under `@torch.no_grad()` and draws complete trajectories via `torch.multinomial` over the current policy — no gradient flows through the discrete choices. Gradients then re-enter through `task.log_probabilities(head, leaves)`, which recomputes the differentiable likelihoods of the *already-sampled* paths by gathering from fresh log-softmax conditionals. This sample-then-rescore pattern is the standard GFN approach adapted to the cached-feature setting.

**Failure is loud, not silent.** A non-finite loss raises `FloatingPointError` immediately at the offending step, and gradient clipping uses `error_if_nonfinite=True` so that even a non-finite gradient norm aborts before `optimizer.step()` can corrupt parameters.

```mermaid
flowchart TB
    S0["Init: zero-init head,<br/>logZ = 0, two-group Adam"] --> L1
    subgraph LOOP["for step in 1..steps"]
        L1["Apply LR schedule<br/>(set rates, preserve Adam moments)"] --> L2["Sample batch of leaves<br/>(no_grad, multinomial, seeded generator)"]
        L2 --> L3["Recompute differentiable<br/>log q of sampled paths"] --> L4["loss = trajectory_balance(...)"]
        L4 --> L5{"loss finite?"}
        L5 -->|no| ERR["raise FloatingPointError"]
        L5 -->|yes| L6["zero_grad → backward →<br/>clip_grad_norm_(error_if_nonfinite)"] --> L7["optimizer.step()"]
        L7 --> L8{"log step?"}
        L8 -->|yes| L9["record loss, logZ, grad norm, LRs;<br/>optionally monitor distribution"]
        L8 -->|no| L1
        L9 --> L1
    end
    LOOP --> OUT["return head, detached logZ,<br/>history, cost ledger"]
    style ERR fill:#ffebee
    style OUT fill:#e8f5e9
```

The loop is fully deterministic per seed: both the global torch seed and a device-local `torch.Generator` (which feeds every multinomial draw) are seeded from the same integer, so batch composition is reproducible independently of any other RNG consumer.

Sources: [training.py](/src/stability_gfn/training.py#L89-L144), [guidance.py](/src/stability_gfn/guidance.py#L80-L100)

## Asymmetric Learning Rates for the Partition Function

The optimizer is constructed with two explicit parameter groups: the head's parameters at `learning_rate` and the scalar `log_normalizer` at `normalizer_learning_rate`. The reference configuration uses **0.001 for the head and 0.01 for the partition function** — a deliberate 10× asymmetry, since a single scalar must track the batch-level reward scale while the head learns per-prefix corrections.

The optional `lr_decay` schedule implements exactly **one predeclared rate reduction**: after `after_fraction` of total steps, both groups' rates are multiplied by `factor`. Crucially, `_set_learning_rates` *assigns* rates from configuration each step rather than repeatedly multiplying — which preserves the Adam moment buffers across the transition instead of rescaling them as a chained optimizer would. Validation enforces that `after_fraction` and `factor` are strictly in (0, 1) and that at least one update remains in each phase.

| Key | Type / constraint | Effect | Example |
|---|---|---|---|
| `learning_rate` | positive | Head Adam rate | 0.001 |
| `normalizer_learning_rate` | positive | logZ Adam rate (group 2) | 0.01 |
| `beta` | ≥ 0 | Reward inverse temperature; must match between TB and supervised methods | 1.0 |
| `gradient_clip` | positive | Global norm clip, `error_if_nonfinite=True` | 1.0 |
| `steps`, `batch_size` | positive | Loop length and on-policy batch size | 2000, 64 |
| `hidden_size` | positive | Guidance head width | 128 |
| `log_every` | positive | History recording cadence | 100 |
| `lr_decay` | `{after_fraction, factor}`, both ∈ (0,1) | Single predeclared rate reduction | `{0.8, 0.1}` |
| `monitor_exact_distribution` | bool, exact experiment only | Adds distribution monitoring to history | `true` |

Sources: [training.py](/src/stability_gfn/training.py#L11-L51), [configs/exact.json](/configs/exact.json#L13-L22), [configs/exact-decay.json](/configs/exact-decay.json#L17-L31), [pipeline.py](/src/stability_gfn/pipeline.py#L41-L64)

> [!TIP]
> The logging cadence is deliberately perturbed around the decay boundary: `_should_log` force-records at both `boundary` and `boundary + 1`, so every experiment history contains direct observations of the last pre-decay update and the first post-decay update — no interpolation needed when diagnosing a rate-change artifact.

## Exact-Distribution Monitoring and Honest Cost Accounting

When `monitor_exact_distribution` is enabled (restricted to the finite "exact" experiment), the loop periodically computes exact distribution metrics — including total variation against the true prior-times-score target — from `task.all_log_probabilities(head)`, which evaluates each prefix once and aggregates over shared paths. The monitoring path is wrapped in `@torch.no_grad()`, synchronizes outstanding CUDA work before timing, and never touches the training RNG, so observation cannot perturb the optimization trajectory. Monitor time is separately accumulated so wall-clock training cost can be reported with and without observation overhead.

The returned cost ledger also quantifies the architectural payoff of cached features: it reports `cached_terminal_reward_lookups = steps × batch_size` (every reward is a lookup), `new_scorer_forward_calls: 0`, and `backbone_calls_during_training: 0`. The backbone is invoked exactly once per run to fill the feature cache; the TB loop then operates entirely on frozen tensors.

Sources: [training.py](/src/stability_gfn/training.py#L53-L86), [training.py](/src/stability_gfn/training.py#L165-L181), [guidance.py](/src/stability_gfn/guidance.py#L102-L112)

## Verified Invariants

The test suite pins down the objective's mathematical contracts with tiny CPU fixtures (a 4-sequence tree over reference "AA", alphabet "AG", budget 2):

| Test | Property verified | Threshold |
|---|---|---|
| `test_zero_guidance_normalization_and_forced_probabilities` | Zero-init head ⇒ `log_q == base_log_probabilities` exactly; probabilities normalize to 1; loss is exactly 0 when logZ=0, β=0; forced (single-legal-action) edges get probability 1 | exact / places=6 |
| `test_exact_target_has_zero_tb_residual` | Constructing log q = log(p₀·e^{βs}) − log Z with Z from `logsumexp` yields the global TB optimum | < 1e-12 |
| `test_cpu_tb_changes_head_but_not_backbone` | Training mutates only head + logZ; every backbone state-dict entry is bit-identical after training; sampled-path log q equals full enumeration | TV < 0.1 |
| `test_sample_frequencies_and_beta_zero_training` | Base sampler matches prior frequencies; with β=0 the trained policy stays at the prior and logZ stays exactly 0 | atol=0 |

The β=0 result is the cleanest sanity check on the parameterization: an uninformative reward must leave the policy at the frozen prior *and* the partition function at its initialization, which holds because the residual reduces to logZ + (log q − log p₀), whose optimum is zero correction and zero normalizer.

Sources: [tests/test_guidance.py](/tests/test_guidance.py#L35-L103)

> [!TIP]
> When adapting this objective to a new environment, the two things you must re-derive are the backward probability (here, one, by unique-path construction) and the terminal-reward access pattern (here, cached per-leaf scores). Both `trajectory_balance`'s signature and the cost ledger's zero-forward-call guarantees encode assumptions that will silently break elsewhere.

## Boundary with SubTB Credit Assignment

This page's objective applies the full-trajectory residual per sampled path. The repository also ships a **prior-factored subtrajectory balance** for longer-horizon settings, which decomposes the same equality into all T(T+1)/2 segment constraints per trajectory, learns per-prefix flow ratios log F(prefix) − log p₀(prefix), and applies length-weighted λ-normalized segment weighting. That machinery lives in a separate module with its own experiment lineage and is documented in [SubTB Credit Assignment](8-subtb-credit-assignment); its core solver is `segment_residuals` / `subtrajectory_balance` in the IDR package.

Sources: [idr/subtb.py](/src/stability_gfn/idr/subtb.py#L1-L47)

## Navigating Further

The TB objective sits mid-stack, consuming outputs from and feeding into several neighbors. Natural next steps depending on your direction:

- Upstream mechanics: [Residual Guidance Head](6-residual-guidance-head) for the head architecture this loop optimizes, and [Prefix Tree and Frozen Feature Caching](9-prefix-tree-and-frozen-feature-caching) for how `CachedTask` tensors get built.
- Downstream semantics: [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation) for why the target is p₀·e^{βs} rather than a standalone reward model.
- Extension path: [SubTB Credit Assignment](8-subtb-credit-assignment) for the segment-residual generalization.
- Operational context: [Testing Strategy](22-testing-strategy) and [Configuration Reference](23-configuration-reference) for the surrounding reproducibility contract.