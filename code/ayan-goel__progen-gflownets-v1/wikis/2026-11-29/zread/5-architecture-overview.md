

This page maps the end-to-end architecture of the `stability_gfn` package: a GFlowNet-based sequence generation system built on a **frozen ProGen2 protein language model**, in which a small trainable residual head reshapes the model's output distribution toward a specified property target. The repository spans two research eras sharing one architectural skeleton — early **stability-guidance experiments on finite substitution neighborhoods** and the current **IDR (intrinsically disordered region) property-guidance program with open continuations** — so this page covers the invariant core, the orchestration layer, and how the IDR era extends it without breaking it.

Sources: [spec.md](/spec.md#L3-L16), [architecture.md](/docs/architecture.md#L1-L9)

## Architectural Philosophy: Frozen Base, Trainable Residual

The system's central design decision is that the pretrained backbone never trains. `FrozenProGen` loads the original ProGen2 weights, forces evaluation mode, and disables gradients across every parameter; it serves exclusively as a **reference probability oracle** whose causal features and next-token logits define the prior policy. Every learned behavior lives in a small `GuidanceHead` whose output projection is **zero-initialized**, which means at initialization the guided policy is mathematically identical to the constrained prior — training can only move the policy away from the prior, never corrupt the starting point.

Sources: [backbone.py](/src/stability_gfn/backbone.py#L15-L29), [guidance.py](/src/stability_gfn/guidance.py#L9-L22), [architecture.md](/docs/architecture.md#L94-L108)

A second invariant is strict **separation of information channels**. The prefix head sees only the current causal state plus known context features; the scorer sees pooled final-layer states from the *complete* sequence, and scorer features never become inputs to the head — preventing reward leakage. Frozen tensors are always detached, no ProGen or scorer parameter ever enters the guidance optimizer's parameter groups, and Trajectory Balance operates in **log space** (`log prior + β·score`), never on raw positive rewards that risk underflow.

Sources: [architecture.md](/docs/architecture.md#L94-L108), [guidance.py](/src/stability_gfn/guidance.py#L115-L119)

## Layered System Map

The package is organized as five layers with one-directional dependencies: a frozen generative base feeds a compile-time caching layer, which feeds a trainable policy layer driven by fixed rewards, all wrapped in a reproducibility shell. The diagram below shows how a training signal reaches the two learnable objects (head + scalar log normalizer) without any gradient ever touching the backbone.

```mermaid
flowchart TB
    subgraph base["Frozen Generative Base"]
        PG["ProGen2 backbone<br/>backbone.py + vendor/progen"]
        PT["PrefixTree<br/>environment.py<br/>finite support, unique paths"]
    end
    subgraph cache["Compile-time Caching"]
        FEAT["Frozen prefix features<br/>+ masked base logits"]
        SCORE["Fixed terminal scores<br/>scorer.py"]
    end
    subgraph policy["Trainable Policy Layer"]
        HEAD["GuidanceHead<br/>zero-init residual correction"]
        LOGZ["Scalar log Z normalizer"]
    end
    subgraph obj["Training Objectives"]
        TB["train_tb<br/>trajectory_balance loss"]
        SUP["Supervised future-reward<br/>regression baseline"]
    end
    subgraph shell["Reproducibility Shell"]
        PIPE["pipeline.py<br/>stage gates + provenance"]
        ART["artifacts.py<br/>strict JSON, no-overwrite runs"]
        EVAL["evaluation.py<br/>CPU replay"]
    end
    PG -->|"causal features, logits"| FEAT
    PT -->|"prefix indices, legal mask"| FEAT
    SCORE -->|"β · score (fixed)"| TB
    FEAT --> HEAD
    HEAD --> TB
    LOGZ --> TB
    HEAD --> SUP
    TB --> PIPE
    SUP --> PIPE
    PIPE --> ART
    PIPE --> EVAL
```

Sources: [architecture.md](/docs/architecture.md#L57-L71), [pipeline.py](/src/stability_gfn/pipeline.py#L18-L26)

## The Environment Layer: Finite Support and Unique Trajectories

`SequenceContext` defines the task shape as an immutable dataclass: a reference protein sequence, a 20-residue alphabet, and a **mutation budget**. Its `legal_actions` method enforces the budget positionally — once the Hamming distance from the reference hits the budget, only the reference residue is legal at every remaining position — and `enumerate_sequences` refuses to construct neighborhoods larger than a configured cap, failing loudly before any model work begins.

Sources: [environment.py](/src/stability_gfn/environment.py#L19-L46), [environment.py](/src/stability_gfn/environment.py#L48-L75)

`PrefixTree` then compiles the declared support into a tensor-backed trie: internal nodes are prefixes, edges index residues, and each full sequence has **exactly one root-to-leaf trajectory**. Crucially, this compilation consults no stability labels — it is pure structure. Because paths are unique, the backward "probability" in the TB objective is deterministically one, which simplifies the learning problem to matching a single forward trajectory against log-reward.

Sources: [environment.py](/src/stability_gfn/environment.py#L78-L107), [guidance.py](/src/stability_gfn/guidance.py#L115-L119)

## The Backbone Layer: Vendored, Verified, Frozen

ProGen2 lives unmodified in `vendor/progen/`, with its license and a provenance file recording the source commit — the package imports it but never edits it. `FrozenProGen` adds behavioral contracts on top: it verifies the **one-residue/one-token assumption** for all 20 canonical residues before any action index is used, and it distinguishes the literal direction-marker token `1` from tokenizer special ID 1, a subtle correctness invariant documented for both policies.

Sources: [architecture.md](/docs/architecture.md#L90-L92), [backbone.py](/src/stability_gfn/backbone.py#L69-L79), [backbone.py](/src/stability_gfn/backbone.py#L23-L26)

Two loading paths serve different purposes: `from_checkpoint` loads only local weight files (GPU execution is an explicit caller decision, and CPU checks are pinned to float32), while the `tiny` classmethod builds a random 2-layer fixture using the *real* ProGen implementation — enabling fast CPU tests without shipping real weights. Encoding is deliberately strict: equal-length prefixes, no padding, no artificial stop action, since fixed length means there is no sampled stop action anywhere in the system.

Sources: [backbone.py](/src/stability_gfn/backbone.py#L31-L67), [backbone.py](/src/stability_gfn/backbone.py#L81-L90), [architecture.md](/docs/architecture.md#L94-L99)

## The Guidance Layer: Cached Task and Residual Correction

`CachedTask` is the compute-saving heart of the design. At setup time it freezes, per prefix node: detached backbone features, raw next-token logits, the legal-action mask, tree topology, and one fixed terminal score per sequence. From the masked logits it precomputes base conditionals and base log-probabilities once. During training and sampling, only the tiny head runs — **head training and saved-run evaluation never execute ProGen again**, a speedup valid specifically because the support is enumerable.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L25-L60), [architecture.md](/docs/architecture.md#L110-L122)

The head itself is a LayerNorm → concat-with-context → hidden linear + SiLU → output linear, with the output projection zero-initialized as described above. `CachedTask.conditionals` adds the head correction to cached logits, masks illegal actions to −∞, and takes a float32 log-softmax; forced edges (budget-exhausted positions) naturally get conditional probability one under both base and guided policies. Sampling walks the tree with `torch.multinomial` (no gradient through discrete choices), while `log_probabilities` recomputes *differentiable* likelihoods of sampled paths for the TB update.

Sources: [guidance.py](/src/stability_gfn/guidance.py#L9-L22), [guidance.py](/src/stability_gfn/guidance.py#L69-L93), [guidance.py](/src/stability_gfn/guidance.py#L95-L100)

> [!TIP]
> The `conditionals` method is the single convergence point where base logits, head correction, and legality masking meet — every objective (TB, supervised, SubTB, ridge guidance) reads probabilities through it. When reading any experiment variant, asking "does it call `conditionals` with the same legal mask?" is the fastest way to verify it is a matched comparison.

## The Reward Layer: Frozen Scorers Define Fixed Targets

`StabilityScorer` is a small regressor (ridge or one-hidden-layer MLP) whose **normalization buffers are computed from training-set moments only** and then frozen — evaluation data never touches its statistics. `fit_scorer` selects between ridge and MLP families by validation RMSE and explicitly refuses test labels; the ridge branch solves the smaller of the primal/dual systems depending on matrix shape, which matters when panels have more rows than frozen feature dimensions.

Sources: [scorer.py](/src/stability_gfn/scorer.py#L37-L70), [scorer.py](/src/stability_gfn/scorer.py#L73-L120)

Once fitted, the scorer produces **fixed terminal scores for every support sequence before guidance training starts**, so the reward surface is static for the whole run. This "reward freeze" is what makes the finite-support caching sound, and it is why reward-quality studies (noise, predictor families, splits) can be run as controlled perturbations on identical caches. The IDR program later generalizes this with analytically computed property scores (charge profiles) and a versioned acceptance-reward contract, covered in [IDR Reward Contract Evolution](13-idr-reward-contract-evolution).

Sources: [architecture.md](/docs/architecture.md#L73-L84), [charge.py](/src/stability_gfn/idr/charge.py#L23-L43)

## Orchestration and the Reproducibility Shell

`pipeline.py` sits above the stack: it validates configurations (rejecting unsupported experiment types, negative betas, or inconsistent selection counts **before** model weights load), injects bounded smoke fixtures for CPU tests, and verifies cached-versus-full backbone alignment within precision-dependent tolerances. It declares that only the user launches real runs — the code orchestrates, it never self-initiates expensive work.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L35-L74), [pipeline.py](/src/stability_gfn/pipeline.py#L77-L100)

Every run gets its own directory (reuse raises an error), and artifacts.py records configuration, package versions, checkpoint/tokenizer hashes, source snapshots, data manifests, training curves, samples, metrics, timing, and status. Failure is conservative: a scorer-gate failure blocks guidance and test-label access; an exact-gate failure retains results but blocks the biological run; there is no automatic restart or overwrite. The CLI in `__main__.py` exposes this discipline as subcommands:

Sources: [architecture.md](/docs/architecture.md#L136-L147), [__main__.py](/src/stability_gfn/__main__.py#L17-L55)

| Command | Purpose | Model loading |
|---|---|---|
| `prepare` | Audit Mega-scale CSV, create local task | None (CPU data work) |
| `run` | Train and evaluate a configured experiment | Explicit `--device` (CUDA or CPU smoke) |
| `evaluate` | Score saved checkpoints without retraining | None — never loads ProGen |
| `doctor` | CPU-only environment/file readiness checks | None |
| `diagnose-capacity` / `inspect-fit` | Privileged exact-conditional fits + read-only audits | Cached features only |
| `reward-study`, `ridge-gfn`, `audit-reward` | Reward/predictor investigation on saved artifacts | Optional, cached-first |

Sources: [__main__.py](/src/stability_gfn/__main__.py#L21-L55)

## End-to-End Data Flow

The full pipeline, from published data to held-out evaluation, follows the sequence documented in the architecture notes — note that each stage's output is an immutable artifact consumed by later stages, and the frozen-feature extraction happens exactly once:

```mermaid
flowchart TD
    CSV["Published Mega-scale CSV"] --> DATA["data.py<br/>filter labels, map refs,<br/>collapse duplicates, immutable splits"]
    DATA --> POOL["Frozen ProGen full-sequence<br/>pooled features (once)"]
    POOL --> SCORER["Ridge/MLP scorer fit<br/>train-only normalization"]
    SCORER --> REWARD["Fixed terminal rewards"]
    REWARD --> TREE["Candidate identities → PrefixTree"]
    TREE --> CACHE["Per-prefix frozen features<br/>+ masked base logits"]
    CACHE --> HEADTRAIN["GuidanceHead + log Z<br/>TB or supervised regression"]
    HEADTRAIN --> SAMPLE["Raw sampling /<br/>declared selection"]
    SAMPLE --> EVAL["Held-out evaluation<br/>diversity, novelty, stability"]
    CACHE -.->|"CPU replay, no ProGen"| EVAL
```

Sources: [architecture.md](/docs/architecture.md#L57-L71), [architecture.md](/docs/architecture.md#L110-L122)

## Two Eras, One Skeleton: Stability Support vs. IDR Open Continuation

The `idr/` subpackage reimplements the same skeleton for a fundamentally different action space: instead of enumerating a bounded substitution neighborhood, IDR experiments roll out **open ProGen continuations** of fixed-length tails after a prompt, scoring analytically computed properties. The charge pilot, for example, scores a two-block mean-charge profile plus charged-fraction targets, and feeds the head context features exposing only progress and accumulated charge — never future reward labels.

Sources: [architecture.md](/docs/architecture.md#L23-L30), [charge.py](/src/stability_gfn/idr/charge.py#L23-L43), [charge.py](/src/stability_gfn/idr/charge.py#L53-L70)

The IDR era also introduced the one sanctioned capacity extension: `LastBlockProGen` wraps the frozen backbone and makes a **trainable copy of only the final transformer block**, keeping the untouched original as the reference prior and exposing just the copied block's parameters to the optimizer. Fitting recomputes complete trajectories so gradients flow through the adapted block, while sampling uses detached caches.

Sources: [lastblock_backbone.py](/src/stability_gfn/idr/lastblock_backbone.py#L1-L53), [lastblock_backbone.py](/src/stability_gfn/idr/lastblock_backbone.py#L61-L70)

| Dimension | Stability era | IDR era (current) |
|---|---|---|
| Action space | Substitutions within a budget on a reference | Open next-residue generation of a fixed-length tail |
| Support | Finite, enumerated (`PrefixTree`, ≤20k cap) | Unbounded continuations from prompts |
| Reward | Fitted ridge/MLP stability predictor, frozen | Analytic charge profile + versioned acceptance contract |
| Trainable set | Head + scalar log Z | Head + context branch, or head + copied last block |
| Reward model access | Cached per-sequence scores | On-the-fly scoring of generated tails (CPU) |
| Comparison discipline | Matched TB vs supervised future-reward regression | Matched budgets, pinned controls, supervised token-likelihood baselines |

Sources: [architecture.md](/docs/architecture.md#L73-L84), [charge.py](/src/stability_gfn/idr/charge.py#L46-L50), [spec.md](/spec.md#L76-L90)

Both eras share the same per-experiment discipline in `idr/`: each experiment is split into `*_data.py` (verify source, build banks), `*_experiment.py` (fixed-budget paired execution), and `*_evaluation.py` (raw outcomes plus CPU recovery), with a dated protocol document owning budgets and decision rules. This pattern is the reason 40+ experiment protocols and their matching tests coexist without entangling each other's state.

Sources: [architecture.md](/docs/architecture.md#L3-L9), [architecture.md](/docs/architecture.md#L17-L22)

## Module Responsibility Reference

The maintained module contract table, cross-checked against source, is the authoritative map for navigating the codebase:

| Module | Contract |
|---|---|
| `data.py` | Filter ML labels, map references, collapse duplicates, split unique variants |
| `environment.py` | Substitution budget, finite support, unique paths and legal edges |
| `backbone.py` | Frozen local ProGen loading, token checks, causal/KV and complete-sequence features |
| `guidance.py` | Residual head, locally constrained policy, sampling, likelihoods, TB loss |
| `scorer.py` | Train-only normalization, ridge/MLP validation, frozen reward transform |
| `training.py` | On-policy TB and baseline-rollout future-reward regression |
| `metrics.py` | Explicit distribution, diversity, novelty, coverage, stability metrics |
| `evaluation.py` | Load cached inputs and heads; produce samples/reports without retraining |
| `diagnostics.py` | Privileged exact-target head fit for capacity diagnosis |
| `pipeline.py` | Stage gates, immutable outputs, provenance, costs |
| `artifacts.py` | Strict JSON, streaming hashes, no-overwrite run creation |
| `__main__.py` | Preparation, doctor, run, evaluation, diagnostic commands |

Sources: [architecture.md](/docs/architecture.md#L73-L88)

A useful visual companion for the stability-era architecture and its measured results is the team's weekly presentation deck (PDF): ![stability-weekly-presentation](https://github.com/ayan-goel/progen-gflownets-v1/blob/main/docs/presentations/stability-weekly-2026-11-03.pdf?raw=true)

Sources: [architecture.md](/docs/architecture.md#L136-L147)

> [!TIP]
> When tracing any experiment, start from its dated protocol under `docs/experiments/` — the code intentionally defers budgets, seeds, and decision rules to those documents, while `pipeline.py`'s `validate_config` enforces only structural consistency. The protocol-to-code split is deliberate: parameters live in protocols, invariants live in code.

## Suggested Reading Progression

To build on this map, follow the catalog in dependency order: first [Residual Guidance Head](6-residual-guidance-head) and [Trajectory Balance Training Objective](7-trajectory-balance-training-objective) formalize the two trainable objects and the core loss introduced above; [SubTB Credit Assignment](8-subtb-credit-assignment) then extends credit assignment for the IDR setting; [Prefix Tree and Frozen Feature Caching](9-prefix-tree-and-frozen-feature-caching) and [ProGen2 Backbone Integration](10-progen2-backbone-integration) deepen the caching and frozen-base layers.

For the reward side, continue with [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation), [Stability Scorer Pipeline](12-stability-scorer-pipeline), and [IDR Reward Contract Evolution](13-idr-reward-contract-evolution), then [Data Preparation and Splitting](14-data-preparation-and-splitting). For methodology and infrastructure, [Experiment Protocol Discipline](16-experiment-protocol-discipline), [Artifacts and Provenance Management](19-artifacts-and-provenance-management), and [Testing Strategy](22-testing-strategy) explain why the architecture enforces the immutability guarantees described on this page.
