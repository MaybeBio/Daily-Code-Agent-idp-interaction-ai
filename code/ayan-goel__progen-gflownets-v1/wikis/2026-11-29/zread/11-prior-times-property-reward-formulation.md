

This page explains the central modeling decision of the stability-GFN pipeline: the reward that defines *what distribution the policy should learn* is not a raw property score, but a **product of two factors** — a frozen sequence-likelihood prior from ProGen2, multiplied by an exponential of a property score. We trace the mathematical contract from `spec.md` through its exact implementation in `CachedTask`, the trajectory-balance objective, and the exact-normalization machinery that makes this formulation uniquely auditable on finite support. Reading this page equips you to reason about why every reward change in this repository is a *property-factor* change, never a prior change.

## The Target Distribution Contract

The specification fixes the formulation as a target distribution, not merely a reward signal:

\[
R(x\mid c)=p_0(x\mid c)\exp\{\beta S(x,c)\},\qquad
p^*(x\mid c)=R(x\mid c)/Z(c),\qquad
q_\theta(x\mid c)\approx p^*(x\mid c).
\]

Here `x` is the complete generated sequence tail, `c` is a fixed design context (prompt, length, allowed sequence space, requested property profile), `p_0` is the frozen-ProGen probability under an explicitly declared generation convention, `S` is a dimensionless property score (higher is better), `β` is the nonnegative guidance strength, and `Z(c)` normalizes the weights over allowed completed sequences. The exponential is what makes the combined weight positive even when the property score itself is negative; at `β = 0` the target degenerates exactly to the baseline prior.

Sources: [spec.md](/spec.md#L104-L133)

Two consequences follow directly from this form. First, the target is always a reweighting of the frozen prior within the declared support — perfect fitting never guarantees biological novelty, because relative probabilities among passing tails equal those of the frozen prior. Second, the normalization `Z(c)` depends only on the support and the scores, so for any *finite* support it can be computed exactly rather than estimated. The repository exploits both properties heavily, as shown below.

Sources: [spec.md](/spec.md#L104-L139), [reward_study.py](/src/stability_gfn/reward_study.py#L68-L78)

## Anatomy of the Two Factors

### The prior term: masked frozen conditionals summed over a unique path

The prior is materialized once, at task-construction time, in `CachedTask.__init__`. The frozen ProGen logits cached per prefix node are masked to **legal actions only** (the prefix tree's substitution-budget constraints) before a log-softmax, and the per-position log-probabilities of each sequence's unique trajectory are summed:

```python
self.base_conditionals = self.logits.masked_fill(~self.legal, -torch.inf).log_softmax(-1)
self.base_log_probabilities = self.base_conditionals[self.paths, self.actions].sum(-1)
```

This is `log p_0(x|c)` — the frozen model restricted to the explicitly declared support, with probability mass redistributed among legal residues at each position. The legality itself comes from `SequenceContext.legal_actions`, which admits the full alphabet until the mutation budget is exhausted, then forces the reference residue to keep completions legal. The prefix tree guarantees every sequence has exactly one trajectory, so "backward probability is one" holds and the TB loss needs only a forward probability.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L54-L59), [environment.py](/src/stability_gfn/environment.py#L35-L46), [environment.py](/src/stability_gfn/environment.py#L78-L83)

The prior is *verified*, not assumed. After assembling the task, the pipeline re-evaluates the zero-initialized head (whose output layer starts at exactly zero, so it recovers the prior bit-for-bit) and asserts agreement with `base_log_probabilities` at zero tolerance, then checks that the constrained sequence probabilities sum to 1 within `1e-5`. This closes the loop: the declared generation convention and the cached prior cannot silently diverge.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L16-L22), [pipeline.py](/src/stability_gfn/pipeline.py#L426-L429)

### The property term: a dimensionless improvement score

The property factor `S(x,c)` is deliberately scale-free. `stability_scores` computes `(prediction − reference_prediction) / label_scale`, where `label_scale` is the training-set standard deviation of the stability labels, and the reference is the trained scorer's own prediction on the wild-type reference sequence. The result is "predicted improvement over reference, in units of label standard deviation" — so `β` multiplies a dimensionless quantity and is comparable across scorer retrains. Notably, the first pilot applies no clipping to this term.

Sources: [scorer.py](/src/stability_gfn/scorer.py#L195-L202), [pipeline.py](/src/stability_gfn/pipeline.py#L379-L391)

For the `exact` toy experiment, the same slot is filled by an analytic descriptor — `scores = -((count of G) − 2)²` — with `predictions = scores.clone()`, bypassing the scorer entirely. This is what makes the formulation testable: when `S` is exact and the support is tiny, the GFN either matches the target distribution or demonstrably cannot.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L282-L294)

> [!TIP]
> The `capped` variant in `reward_study.reward_distribution` clamps scores at zero before exponentiation — utility stops improving at reference-level stability. Choosing between `linear` and `capped` property factors changes the *shape* of the target tail, not the prior factor.

Sources: [reward_study.py](/src/stability_gfn/reward_study.py#L16-L25)

## How Training Consumes the Reward

The trajectory-balance loss is the formulation's direct log-space restatement:

```python
residual = log_normalizer + log_q - log_p0 - beta * scores
return residual.square().mean()
```

Setting `log_q = log_p0 + β·S − log Z` makes the residual zero; the learned scalar `log_normalizer` is the running estimate of `log Z(c)`. Because the prefix tree gives each sequence a unique path with deterministic forced edges, the backward probability is one and no P(G)·F(s→x) term appears. Training optimizes only the guidance head and this single scalar — the backbone stays frozen and is deleted from memory after caching, enforced by a `requires_grad` check.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L115-L118), [pipeline.py](/src/stability_gfn/pipeline.py#L406-L409)

The formulation enforces **beta discipline** across methods: `β` must be nonnegative and must be *identical* between the `training` (TB) and `supervised` sections — `validate_config` rejects otherwise. This is what makes the matched GFN-versus-supervised comparison meaningful: both methods consume the same `R(x|c)`, differing only in how they regress toward it.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L61-L64)

The following diagram shows the assembly flow of the reward from frozen components to the training objective:

```mermaid
flowchart TB
    subgraph Frozen["Frozen, computed once at setup"]
        BP["ProGen2 backbone<br/>(frozen, validated)"] -->|"per-prefix logits"| CT["CachedTask"]
        PT["PrefixTree<br/>(legal actions, unique paths)"] -->|"~legal mask"| CT
        SC["Ridge/MLP scorer<br/>(gate-checked)"] -->|"(pred − ref)/label_scale"| S["scores S(x)"]
        S --> CT
    end
    CT -->|"base_log_probabilities = Σ log softmax(masked logits)"| LP0["log p₀"]
    CT -->|"log q via head-corrected conditionals"| LQ["log q_θ"]
    LP0 --> TB["trajectory_balance:<br/>(log Z + log q − log p₀ − β·S)²"]
    LQ --> TB
    S --> TB
    TB --> H["GuidanceHead + scalar log Z"]
    LP0 --> DM["distribution_metrics:<br/>exact Z = logsumexp(log p₀ + β·S)"]
    S --> DM
    H --> DM
```

Sources: [guidance.py](/src/stability_gfn/guidance.py#L25-L78), [guidance.py](/src/stability_gfn/guidance.py#L115-L118), [metrics.py](/src/stability_gfn/metrics.py#L9-L32)

## Exact Normalization on Finite Support

Most GFlowNet implementations must estimate `Z` or live with bias; this repository does not, because the declared support is finite. `distribution_metrics` computes the *exact* target: `log_weights = log_p0 + β·scores`, `exact_log_z = logsumexp(log_weights)`, then `log_target = log_weights − exact_log_z`. It reports total variation, KL in both directions, the entropy, and — crucially — `absolute_log_z_error`, the gap between the learned scalar normalizer and the truth. The exact-experiment gate passes only when every seed's `total_variation` falls below the configured threshold, and the gate record persists `zero_guidance_matches_prior` alongside `beta_zero_normalizer` as standing evidence that `β = 0` reproduces the baseline exactly.

Sources: [metrics.py](/src/stability_gfn/metrics.py#L9-L32), [pipeline.py](/src/stability_gfn/pipeline.py#L444-L452), [pipeline.py](/src/stability_gfn/pipeline.py#L472-L486)

This exactness also powers post-hoc auditing without retraining. `audit_pilot` reloads a completed run, recomputes the scores from saved predictions and `label_scale`, asserts reconstruction agreement against `task.scores`, then rebuilds both `prior = softmax(base_log_probabilities)` and `target = softmax(log_prior + β·scores)` from scratch. It attributes expectation shifts as `(target − prior) · (labels − prior@labels)` per sequence — identifying which candidates the property factor promoted or demoted relative to the prior, with hashes pinning every input.

Sources: [reward_study.py](/src/stability_gfn/reward_study.py#L48-L78), [reward_study.py](/src/stability_gfn/reward_study.py#L28-L45)

## Perturbing the Property Factor Under Controlled Conditions

Because the prior factor is frozen and pinned by hashes, reward-quality experiments reduce to perturbing `S` alone. The reward-noise study adds fixed per-sequence corruption `clean + σ·standard`, drawn once per identity from a local CPU generator whose seed is reused across all `σ` levels — pairing the identical perturbation direction across magnitudes and keeping it independent of training RNG. The docstring is explicit about the interpretation boundary: scores are dimensionless, so `σ` is *not* an assay-error estimate; the study translates it to `σ · label_scale` for readability only.

Sources: [reward_noise.py](/src/stability_gfn/reward_noise.py#L20-L32), [reward_noise.py](/src/stability_gfn/reward_noise.py#L84-L93)

The noise study also pins `β = 1` (`check_noise_inputs` rejects anything else), requiring the clean ridge baseline with a finite positive reward scale. This keeps "noise on the property term" the sole experimental factor — prior, support, beta, and scorer family are all frozen inputs verified by `input_sha256`.

Sources: [reward_noise.py](/src/stability_gfn/reward_noise.py#L75-L83)

## Contract Evolution: Changing S, Preserving the Structure

Later reward generations are best read as property-factor replacements under an invariant `R = p_0 · (property multiplier)` skeleton. The comparison below shows each contract keeps `log p_0` as the leading term:

| Contract | Property factor | Failure behavior | Prior factor |
|---|---|---|---|
| `exponential` (original) | `exp(β·S)` | Graded by score distance | `log p_0(x\|c)` |
| `joint_acceptance_v1` | `w(x) = 1` on joint pass; `{ρ + (1−ρ)e^{−V(x)}}/M` on failure (ρ=0.25, M=20) | Bounded floor 0.0125–0.05, β=1 by construction of `S_new = log w` | `log p_0(x\|c)` |
| `success_bonus_v1` | `log(9)·1_A(x) − 2.5·V(x)` | `exp(−2.5V)` graded failures; ×9 joint-pass multiplier; effective β=1 | `log p_0(x\|c)` |

Each version explicitly preserves the preceding ordering among failures and all acceptance thresholds, and each is a *new fixed target* — not annealing. The spec's framing "ninefold weight is not ninefold probability" is the prior-times-property structure speaking: the property multiplier reshapes relative weights, but the target remains `R/Z` over the same declared support.

Sources: [spec.md](/spec.md#L141-L157), [spec.md](/spec.md#L159-L188)

The `define the prior anew for this task` clause matters for interpretation discipline: the prior is always the frozen model under the *explicitly declared* generation convention (fixed-length canonical-residue masking, explicit termination). The spec forbids comparing guidance gains against mismatched priors or silently conditioning on a post-generation filter — the support is part of the reward's definition, not an afterthought.

Sources: [spec.md](/spec.md#L135-L139), [environment.py](/src/stability_gfn/environment.py#L19-L46)

> [!TIP]
> When reading any runner in `src/stability_gfn/idr/`, the fastest way to identify its reward generation is to look for how the property factor enters the TB call: `base_log_probabilities` is always the same frozen prior; only the `scores` tensor (or an acceptance multiplier with β=1) changes between experiments.

## Summary: What the Formulation Buys You

The prior-times-property formulation yields four engineering guarantees visible in the code: (1) **monotone guidance** — `β` interpolates smoothly between the frozen baseline and a property-focused target, with `β = 0` verified to recover the prior exactly; (2) **exact target arithmetic** — finite support makes `Z`, TV, and both KL directions computable, turning distribution fitting into a checkable gate; (3) **factor decomposition** — attribution, noise, and reward-version studies perturb only `S`, since `p_0` is hash-pinned; (4) **method parity** — matched comparisons require identical `β` and consume identical cached rewards.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L426-L486), [metrics.py](/src/stability_gfn/metrics.py#L9-L32), [reward_noise.py](/src/stability_gfn/reward_noise.py#L20-L32)

## Where to Go Next

- For the loss that consumes `log p_0` and `β·S`, including the learned normalizer and learning-rate groups, see [Trajectory Balance Training Objective](7-trajectory-balance-training-objective).
- For how the property score `S` is trained, gated, and frozen, see [Stability Scorer Pipeline](12-stability-scorer-pipeline).
- For the full history of property-factor replacements (`joint_acceptance_v1` → `success_bonus_v1` and beyond), see [IDR Reward Contract Evolution](13-idr-reward-contract-evolution).
- For the legal-action mask and unique-path structure that define the prior's support, see [Prefix Tree and Frozen Feature Caching](9-prefix-tree-and-frozen-feature-caching).
- For how noise on the property term degrades the learned distribution, see [Reward Noise and Split Robustness Studies](18-reward-noise-and-split-robustness-studies).