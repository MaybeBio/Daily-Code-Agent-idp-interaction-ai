

This page documents the repository's central methodology for answering one question: **does trajectory-balance (TB) GFlowNet training produce better candidates than reward-weighted supervised fine-tuning when both methods receive the same initialization, the same adaptable parameters, the same scored examples, the same update budget, and the same reward?** The methodology is anchored by two completed paired experiments on the IDR charge task — `runs/idr-objective-v1` (two paired repeats) and `runs/idr-success-bonus-v1` (three paired repeats under a ninefold success-bonus reward) — and the same matched-pairing discipline recurs in the stability-domain comparisons between trained GFN policies and exact supervised targets. This page covers the motivation for matched designs, the pairing contract, the two objectives, code-level enforcement, predeclared decision rules, and the observed outcomes.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L1-L12), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L1-L12), [status.md](docs/status.md#L1-L12)

## Why the Comparison Must Be Matched

The design exists to remove a specific capacity confound. In the preceding 1,600-versus-800 budget study, the successful GFN recipe adapted ProGen's final transformer block while its supervised control trained **only the guidance head** — so that comparison could not isolate the benefit of the GFlowNet objective itself. After the user clarified that the research goal is a *substantial GFN advantage over fine-tuning*, supervision had to be granted the same capacity before any superiority claim could be evaluated. Both objectives are therefore **fit afresh** from the original initialization: reusing an old trained GFN checkpoint against a newly trained supervised model would not constitute an equal data-access comparison, and the old 32.62% result is retained only as historical context.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L8-L31), [status.md](docs/status.md#L29-L54)

The comparison is explicitly a **coupled shared-data objective comparison**, not two independently costed pipelines. Both learners see discoveries from both policies inside their shared batch, which answers the objective/capacity question while deliberately leaving unanswered how efficiently each method would discover data alone. The experiment records also insist that equal steps and data access do not imply equal computation — proposal generation, scoring, update, and final-generation costs are reported separately, and the GFN update's extra reference-likelihood forward pass is labeled as implementation audit overhead rather than an unavoidable TB cost.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L33-L36), [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L107-L131)

## The Matched Design Contract

Every dimension that could otherwise explain an outcome difference is pinned before execution. The contract below is common to both paired experiments, with the success-bonus run adding a third replicate and the strengthened reward:

| Matched dimension | Fixed value | Enforcement point |
|---|---|---|
| Initialization | Original supervised step-800 guidance head + original ProGen final block, copied per arm; no continuation of the adapted 1,600-step policy | Pinned `control_checkpoint` hash in configs; `_check_models` reference-sharing check |
| Adaptable parameters | Per-arm copy of final block + guidance head; GFN alone additionally owns per-prompt normalizers `log Z` | Disjoint optimizer ownership assertion |
| Shared batch | 32 examples per refresh: 8 GFN + 8 supervised + 8 prior + 8 original-bank replay, **same ordered IDs for both learners** | `shared_batch` block, refresh every 4 updates |
| Budget | 1,600 updates per arm, final checkpoint only — no early stopping or best-step selection | `training_steps` |
| Reward | Same property log factor (penalty 2.5; bonus run adds `log(9)·1_A` on joint pass) | `penalty`, `pass_multiplier` |
| Optimizer | Adam (0.9, 0.999), eps 1e-8, no weight decay; separate norm-1 clipping; all rates ×0.1 after update 1,200 | Inherited schedule convention |
| Evaluation | 128 raw tails per prompt per arm (1,024 per arm/repeat); identical evaluation stream restarted per arm within each repeat | `evaluation_samples_per_prompt` + paired seed table |
| Copy accounting | One conservative union of original-bank tails plus fresh training tails from **all** new repeats, applied to every arm | Evaluation contract, per-repeat copy disclosure |

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L87-L131), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L37-L74), [configs/idr-objective.json](configs/idr-objective.json#L1-L37), [configs/idr-success-bonus.json](configs/idr-success-bonus.json#L1-L49)

The paired data flow, shared across both experiments:

```mermaid
flowchart TB
    INIT["Common init: original step-800 head + copy of original ProGen final block"]
    subgraph SHARED["Shared batch — identical ordered IDs, refreshed every 4 updates"]
        A["8 GFN trajectories"]
        B["8 supervised trajectories"]
        C["8 prior trajectories"]
        D["8 original-bank replay"]
    end
    GFN["GFN arm: TB loss + per-prompt log Z<br/>(own block copy + head copy)"]
    SFT["Supervised arm: reward-weighted mean-token NLL<br/>(own block copy + head copy)"]
    CK1["Final checkpoint only"]
    CK2["Final checkpoint only"]
    EVAL["Identical evaluation stream per repeat:<br/>128 raw tails × 8 prompts per arm"]
    SCREEN["Predeclared advantage screen"]
    INIT --> GFN
    INIT --> SFT
    SHARED --> GFN
    SHARED --> SFT
    GFN --> CK1 --> EVAL
    SFT --> CK2 --> EVAL
    EVAL --> SCREEN
```

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L87-L131), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L60-L74)

## Two Objectives, One Reward

Both arms score every training example with the **same detached terminal weight** `log R(x|c) = log p0(x|c) + ℓ(x,c)` where `ℓ = −2.5 Σ v_j` sums normalized outside-tolerance charge/disorder violations; the bonus variant adds `log(9)·1_A` for sequences passing all requirements, leaving failure weights and their relative ordering unchanged. All reward values are detached labels — neither learner optimizes through the scorer. The GFN arm fits the prior-times-property distribution with ordinary trajectory balance, `L_GFN = mean_i [log Z_θ(c_i) + log q_θ(x_i|c_i) − log p0(x_i|c_i) − ℓ_i]²`. The supervised arm instead minimizes **reward-weighted mean-token likelihood**, `L_SFT = −(1/|C|) Σ_c Σ_{i∈B_c} w_i · log q_φ(x_i|c)/T` with `T = 64`, where `w_i` is a detached softmax over the property factors of each prompt's shared trajectories.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L38-L74), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L14-L35)

| Aspect | GFN arm (trajectory balance) | Supervised arm (reward-weighted SFT) |
|---|---|---|
| Implicit target | `p0(x|c) · exp(ℓ)` — a full distribution | Reward-weighted shared proposal (not corrected to `p0`) |
| Extra parameters | One trainable per-prompt normalizer `log Z` | None |
| Weight computation | None | Stable within-prompt softmax, computed before microbatching |
| Per-prompt budgeting | Learner-controlled via `log Z` | Equal total weight per prompt (1/represented prompts) |
| All-failure batch | Penalized via reward, still contributes | Still supplies signal through nonzero softmax weights |
| Diagnostics | TV/KL to target, log-Z error | Weight concentration / effective sample size |

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L38-L82), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L28-L31)

The record is explicit about what the supervised baseline is **not**: it is not unweighted success-only SFT, not RL, and not an exact solver for the GFN target — weighting the shared proposal by the property factor does not correct its sampling distribution to `p0`, and no importance weights or prior-probability factors are silently added. Per-prompt normalization prevents an easier prompt from consuming another prompt's entire update while preserving signal from failure-heavy batches. The matched-capacity/matched-data framing follows the benchmark-roadmap motivation and Hu et al. (ICLR 2024) as literature context, but the specific weighting and normalization choices are declared engineering defaults, not claims of optimally tuned SFT.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L76-L85)

> [!TIP]
> Comparing GFN against a property-weighted — rather than prior-corrected — supervised baseline is a deliberate methodological choice: adding importance correction would change the supervised arm's *target*, not just its objective, and would make the result unattributable. Any reading of "supervision wins" must therefore include this fixed weighting scheme as part of the baseline definition.

## Enforcement in Code

The pairing is enforced structurally in `src/stability_gfn/idr/objective_training.py`, whose module docstring states the contract: both policies consume the same scored trajectories with independent copies of the final ProGen block and guidance head. The module declares `ARMS = ("gfn", "supervised")` and every paired helper asserts both arms are present. `make_objective_optimizer` mirrors the inherited Adam rate groups across arms with exactly one structural asymmetry — the normalizer parameter group that only the GFN arm receives.

```mermaid
flowchart LR
    DOC["ARMS = (gfn, supervised)"] --> OPT["make_objective_optimizer:<br/>mirrored rate groups, GFN-only log Z"]
    DOC --> CHK["_check_models:<br/>1) both arms present<br/>2) both LastBlockProGen<br/>3) shared frozen reference<br/>4) disjoint optimizer ownership"]
    DOC --> W["_supervised_weights:<br/>within-prompt softmax on detached rewards,<br/>rejects holdout bank records"]
    OPT --> FIT["Paired fit loop"]
    CHK --> FIT
    W --> FIT
```

Sources: [objective_training.py](src/stability_gfn/idr/objective_training.py#L1-L38)

`_check_models` performs the strongest guarantees: it rejects shared trainable parameters between arms, requires both policies to be `LastBlockProGen` instances that share the **same original frozen reference** (eval mode, gradient-free), requires a finite trainable normalizer vector to exist only for GFN, and verifies each optimizer's parameter groups own exactly the expected disjoint per-arm sets — raising immediately if any parameter appears in both arms' optimizers. `_supervised_weights` normalizes detached rewards within each **full prompt batch** before microbatch slicing so each represented prompt receives total weight 1/represented-prompts, rejects holdout bank records from entering training updates, and computes per-prompt ESS to describe reward concentration. The executable config selects this scheme via `sft_weighting: "property_factor_per_prompt"` and pins the 8/8/8/8 batch composition and paired replicate seeds.

Sources: [objective_training.py](src/stability_gfn/idr/objective_training.py#L40-L120), [configs/idr-objective.json](configs/idr-objective.json#L5-L36), [configs/idr-success-bonus.json](configs/idr-success-bonus.json#L8-L48)

> [!TIP]
> The disjoint-parameter-ownership assertion is what makes "matched capacity" mechanically verifiable rather than aspirational: if one arm's optimizer ever acquired a parameter owned by the other arm, the study would silently degrade into a capacity-confounded comparison. Failing fast at fit time converts that silent risk into a hard error.

## Predeclared Decision Rules

Both experiments commit to their success criteria **before** execution, as engineering screens rather than significance tests. The first comparison's provisional GFN advantage required **each repeat** to improve raw and noncopy joint success by at least five percentage points over supervised while losing no more than five points of uniqueness or predicted disorder. The follow-up hardened this into a *substantial* advantage screen: at least 0.10 absolute raw joint-success improvement in **every** paired repeat, strictly more distinct successful noncopy tails at the same output count, and no more than 0.05 absolute loss of predicted-disorder pass or overall uniqueness. The records explicitly forbid replacing the declared criterion with a more favorable metric after seeing results, and comparisons to older runs are development context only — new seeds and jointly generated data prevent exact paired attribution of changes to the reward.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L133-L161), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L76-L106)

| Study | Predeclared screen | Outcome |
|---|---|---|
| `idr-objective-v1` (2 repeats) | ≥5 pt per-repeat raw **and** noncopy joint gain; ≤5 pt uniqueness/disorder loss | Failed — supervision ahead in both repeats |
| `idr-success-bonus-v1` (3 repeats) | ≥10 pt raw gain every repeat; strictly more distinct successful noncopy tails; ≤5 pt quality losses | Failed — all three repeats |

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L147-L161), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L88-L106)

## Observed Results

The first matched comparison (`runs/idr-objective-v1`, 3 h 41 min 43 s, 1,024 raw outputs per arm per repeat) shows supervision ahead on raw success in both repeats, while GFN retains more predicted disorder and a higher unique-tail fraction. Excluding exact training copies shrinks but does not eliminate supervision's lead — and all 143 supervised successful-copy draws occur under the RPB1 prefix, where GFN has none.

| Joint charge/disorder success | Repeat 1 | Repeat 2 | Mean |
|---|---:|---:|---:|
| GFN (TB) | 30.08% | 32.62% | **31.35%** |
| Reward-weighted supervised | 38.57% | 43.26% | **40.92%** |
| Plain ProGen (context) | 1.56% | 3.32% | 2.44% |

Supervision's noncopy rate is 33.94% versus GFN's 31.35%; supervision also yields more distinct successful noncopy tails (695 vs 642) and successful noncopy clusters (687 vs 642). GFN retains predicted-disorder pass 91.60% vs 84.42% and pooled unique-tail fraction 98.68% vs 93.36%.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L180-L240), [status.md](docs/status.md#L29-L54)

The strengthened-reward comparison (`runs/idr-success-bonus-v1`, 5 h 57 min 2 s, 3,072 raw outputs per method across three repeats) gives both arms the ninefold joint-pass weight. Supervision again leads raw success in every repeat; the pooled noncopy margin collapses to a single candidate.

| Repeat | GFN raw | Supervised raw | GFN noncopy | Supervised noncopy |
|---|---:|---:|---:|---:|
| 1 | 37.60% | 42.29% | 37.60% | 37.30% |
| 2 | 38.09% | 48.44% | 38.09% | 42.48% |
| 3 | 40.92% | 42.58% | 40.92% | 36.72% |
| Pooled | **38.87%** | **44.43%** | **38.87%** | **38.83%** |

Pooled diagnostics (3,072 outputs per method): distinct successful noncopy tails 1,194 (GFN) vs 1,193 (supervised); overall unique-tail fraction 98.96% vs 94.60%; predicted-disorder pass 93.16% vs 89.16%; charge pass 42.19% vs 49.15%. Plain ProGen passes jointly on 2.02% — both methods steer substantially, but beating the prior is not this comparison's goal.

Sources: [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L128-L200), [status.md](docs/status.md#L1-L27)

## Reading the Outcomes Correctly

The recorded decision treats the two arms as complementary rather than resolving the contest: **keep both methods, keep the 1,600-update budget, and keep weighted supervision as a required comparator** — a general GFN advantage remains unproven. Training-copy contamination explains almost all of supervision's pooled raw lead in the bonus run (44.43% raw versus 38.87% noncopy), while GFN consistently retains more disorder compliance and overall uniqueness; the near-tied noncopy counts are explicitly *not* evidence of statistical equivalence, and the failed screen does not establish universal SFT superiority either. The follow-up instruction is equally constrained: if GFN remains weak, use its fitting/coverage diagnostics to select at most one separately specified learning intervention — no automatic reward sweep, budget increase, or checkpoint search follows from these results.

Sources: [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L188-L229), [status.md](docs/status.md#L20-L54)

## Matched Comparisons Outside the IDR Task

The same discipline appears earlier in the stability domain in a different form: **distribution-matching against a supervised target rather than a generator-vs-generator race**. In the ridge-reward GFN experiment, trained policies are evaluated against the *exact* full-data ridge target on the original 204-candidate support with guidance seeds 0/1/2 inherited unchanged from the original pilot, and the historical MLP-reward GFN heads are re-evaluated on the same identities without retraining as a "historical paired-seed comparator". The seed-mean result (expected measured stability 4.31953 kcal/mol) realized the exact ridge target's gain (4.31965) over constrained ProGen (4.28005) with final TV ≤ 0.0014 — the code enforces this framing with a hard `beta == 1` requirement ("This comparison requires the original beta=1") and evaluates ProGen, exact target, and every seed's policy in one table.

Sources: [ridge_gfn_2026-11-09.md](docs/experiments/ridge_gfn_2026-11-09.md#L36-L78), [ridge_gfn_2026-11-09.md](docs/experiments/ridge_gfn_2026-11-09.md#L88-L130), [ridge_guidance.py](src/stability_gfn/ridge_guidance.py#L52-L110)

In the position-held-out GFN follow-up, the records recognize that changing train/validation/evaluation splits also changed the allowed candidate support and the locally normalized ProGen prior, so earlier random- and position-split experiments did not isolate training-data effects. The comparison is therefore made **strictly within each fixed support**: each GFN is measured against its own exact ridge target and its own ProGen baseline, with the exact MLP target retained only as a mathematical distribution comparator. All nine fits (3 supports × 3 training seeds) realized their targets — final TV between 0.00003582 and 0.00197160, measured gains of +0.37946 to +1.36639 kcal/mol — with no best-seed selection and no cross-support aggregation.

Sources: [position_gfn_2026-11-09.md](docs/experiments/position_gfn_2026-11-09.md#L5-L14), [position_gfn_2026-11-09.md](docs/experiments/position_gfn_2026-11-09.md#L140-L200)

## What "Matched" Establishes — and What It Does Not

The paired design establishes a clean objective/capacity comparison on a fixed task, and it equally documents its own limits. Coupled shared-data collection means the two arms are not independently costed pipelines; no tuning allowance was allocated to either method, so matched learning rates are not evidence that either objective is optimally tuned; equal steps do not equalize compute; results cover one charge profile on eight development prompts; V3 predicted disorder is an optimized predictor, not independent biology; exact noncopy status does not establish external novelty; and any future superiority claim requires equal declared development allowance plus fresh confirmation after locking both recipes.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L107-L161), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L98-L106)

Correctness of the paired machinery itself is verified separately from the scientific outcome: 19 focused CPU tests for the objective study and 32 for the success-bonus run exercise both arms' copied-block/head updates against an unchanged reference, full-batch/microbatch objective agreement, matched-data and corruption checks, complete tiny fit/generate/evaluate paths, byte-identical scoring recovery without ancestor runs, and checkpoint preservation on simulated write failure. These establish execution correctness — never expected real performance.

Sources: [idr_objective_2026-11-18.md](docs/experiments/idr_objective_2026-11-18.md#L163-L178), [idr_success_bonus_2026-11-19.md](docs/experiments/idr_success_bonus_2026-11-19.md#L108-L126)

## Where This Fits in the Catalog

This page sits between the reward definition and the broader protocol discipline: the terminal weight `ℓ` and the `joint_acceptance_v1` acceptance criteria used by both arms are owned by [IDR Reward Contract Evolution](13-idr-reward-contract-evolution); the TB objective the GFN arm optimizes is detailed in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective); the predeclared-screen/no-post-hoc-selection conventions generalize into [Experiment Protocol Discipline](16-experiment-protocol-discipline); the follow-up fitting/coverage investigations this comparison motivates belong to [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies); and the cumulative decision trail — supervision retained as required comparator, budget frozen, no GFN advantage declared — is summarized in [Research Status and Key Findings](3-research-status-and-key-findings).
