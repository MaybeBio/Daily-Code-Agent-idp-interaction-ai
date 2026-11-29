

This page explains the two robustness studies that interrogate whether the ridge-reward pipeline's measured stability advantage reflects genuine reward utility or fragile experimental circumstances. The **reward-noise study** (`src/stability_gfn/reward_noise.py`) deliberately corrupts the reward signal to separate *target damage* from *learning failure*, while the **split-robustness study** (`src/stability_gfn/split_study.py`) rebuilds train/evaluation partitions to test whether the ridge target's advantage survives new data splits — both without changing the trajectory-balance training stack.

Sources: [reward_noise.py](src/stability_gfn/reward_noise.py#L1-L18), [split_study.py](src/stability_gfn/split_study.py#L1-L17), [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L5-L20), [split_robustness_2026-11-09.md](docs/experiments/split_robustness_2026-11-09.md#L5-L17)

## Why These Studies Exist: Two Robustness Questions

After the clean ridge GFN matched its target and improved expected measured stability by 0.03948 kcal/mol over ProGen on the original 204 variants, two rival explanations for any future degradation remained open: (1) the corrupted reward defines a biologically worse (or occasionally better) *target*, or (2) the GFN struggles to *learn* a fixed target. The noise study answers the first question by construction and measures the second; the split study then asks whether the reward itself — not the sampling — still works when *different sequence variants* are held out.

```mermaid
flowchart TB
    Q["Observed gain on the original split:<br/>ridge GFN +0.03948 kcal/mol over ProGen"] --> A{"What could break it?"}
    A -->|"reward signal corrupted"| B["Reward-Noise Study<br/>fixed score corruption σ ∈ {0.25, 0.5}"]
    A -->|"different held-out variants"| C["Split-Robustness Study<br/>resplits with seeds 43/44/45"]
    B --> B1["Decompose:<br/>target shift vs GFN−target gap"]
    C --> C1["No GFN training —<br/>exact target evaluation only"]
    B1 --> D["Finding: optimization stayed accurate;<br/>utility loss was reward-driven"]
    C1 --> E["Finding: ridge superiority did not generalize;<br/>position holdouts recommended next"]
```

Both studies inherit exact enumeration from the [Matched GFN versus Supervised Comparison](15-matched-gfn-versus-supervised-comparison) infrastructure and the prior-times-property target of [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation); neither introduces new literature claims or external datasets.

Sources: [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L5-L20), [split_robustness_2026-11-09.md](docs/experiments/split_robustness_2026-11-09.md#L5-L17)

## The Reward-Noise Study: Fixed Score Corruption

### Noise semantics: paired, pinned, never re-drawn

The core primitive `fixed_score_noise` draws one standard-normal value per sequence identity from a **local CPU generator seeded by `noise_seed`**, then scales it by σ: `clean + sigma * standard`. Four semantics are enforced by construction and guarded by `ValueError` checks: σ must be finite and nonnegative; the realized noise is never centered, normalized, clipped, or redrawn; reusing the local seed **pairs the same perturbation direction across σ values**, independent of training RNG; and σ is explicitly *not* an assay-error estimate — it is a sensitivity parameter on dimensionless scores.

Because the target is `p₀(x)·exp(β·s̃(x))`, adding Gaussian noise to the score is mathematically equivalent to multiplying the reward by a log-normal factor — the exponential keeps all terminal weights positive. No perturbation touches experimental evaluation labels, and the reference offset stays fixed.

```python
# src/stability_gfn/reward_noise.py L20-L32 (abridged)
def fixed_score_noise(scores, sigma, noise_seed):
    generator = torch.Generator(device="cpu").manual_seed(noise_seed)
    standard = torch.randn(len(scores), generator=generator, dtype=torch.float32)
    clean = torch.as_tensor(scores).detach().cpu().float()
    return clean + sigma * standard, standard
```

Sources: [reward_noise.py](src/stability_gfn/reward_noise.py#L20-L32), [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L22-L48), [test_reward_noise.py](tests/test_reward_noise.py#L83-L96)

### Preflight integrity: hash-pinned clean baseline

Before any GPU work, `check_noise_inputs` validates the entire experimental foundation on CPU: distinct positive σ levels, distinct nonnegative integer noise seeds, SHA-256 hashes for every pinned clean-run input (`task.pt`, `config.json`, `reward.json`, `status.json`, `evaluation_labels.json`, plus each `seed-N/gfn.pt`), a clean run whose status is `complete`/`smoke_complete`, β = 1, and a ridge reward with positive scale. It then returns a readiness summary translating σ into kcal/mol units (`equivalent_dg_noise_std = σ × reward["scale"]`) and counting the exact number of new fits required. The pinning strategy is shared with all experiment commands and detailed in [Artifacts and Provenance Management](19-artifacts-and-provenance-management).

Sources: [reward_noise.py](src/stability_gfn/reward_noise.py#L35-L93), [configs/reward-noise.json](configs/reward-noise.json#L1-L22)

## Anatomy of the Fully Crossed Noise Panel

### Design matrix

The panel crosses three factors so that optimization variability can be separated from noise-realization variability. The clean control is *reused*, not re-fit at σ = 0:

| Factor | Values | Rationale |
|---|---|---|
| Noise σ (score units) | 0.25, 0.5 | 0.2944 / 0.5888 kcal/mol equivalent — one quarter and one half of the training-label SD (1.177569) |
| Noise seeds | 100, 101, 102 | Three independent realizations; each vector is reused across both σ levels |
| Training seeds | 0, 1, 2 | Fully crossed per noisy target; replicates share a target and are **not** independent realizations |
| Total new fits | 2 × 3 × 3 = **18** | Three clean fits reused from `runs/ridge-gfn-v1` |
| Schedule | Unchanged TB, 20,000 steps, 128-unit head, batch 64, β = 1 | Budget kept identical to avoid confounding noise with shorter training |
| Noise structure | `noise-{seed}/sigma-{σ}` directories | Stable, readable names for crossed factors |

Sources: [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L50-L69), [reward_noise.py](src/stability_gfn/reward_noise.py#L96-L98), [configs/reward-noise.json](configs/reward-noise.json#L3-L8)

### Execution pipeline

`run_noise_study` snapshots the source tree and protocol into the output, copies the clean task, reward record, and all three clean heads as reference controls, then trains every condition with the inherited schedule. Each condition directory persists the exact realized noise (`noise.pt` stores both the corrupted scores and the raw standard draws) plus the realized sample moments in `noise.json` — finite realizations are reported as drawn, never forced to mean 0 / SD σ.

```mermaid
flowchart LR
    A["check_noise_inputs<br/>CPU hash preflight"] --> B["Snapshot source + protocol<br/>copy clean task, reward, heads"]
    B --> C["For each noise_seed × sigma:<br/>generate + persist noise.pt/noise.json"]
    C --> D["For each training seed:<br/>train_tb on CachedTask with noisy scores"]
    D --> E["save_head + history + per-fit status"]
    E --> F["evaluate_noise_study<br/>CPU-only, no ProGen loading"]
    F --> G["results.json + aggregates.json + report.md"]
```

Smoke runs (synthetic fixtures only, CPU-only) collapse to 4 steps and are permitted only when the *source* run was itself synthetic — the gate `bool(readiness["smoke_source"]) != smoke` rejects mismatched provenance in both directions. Device discipline is symmetrical: `--smoke` demands CPU and real training demands CUDA.

Sources: [reward_noise.py](src/stability_gfn/reward_noise.py#L277-L416), [reward_noise.py](src/stability_gfn/reward_noise.py#L286-L289)

## Reading Noise Results: The Target-Shift / Fitting-Gap Decomposition

### The diagnostic identity

`evaluate_noise_study` computes every metric **on the clean support** — no new sampling, fitting, or ProGen forward passes. For each condition it reports two additive quantities whose sum equals the GFN's total measured change from the clean target:

- **Target shift** = noisy-target measured expectation − clean-target expectation → measures *reward corruption*.
- **GFN−target gap** = policy measured expectation − noisy-target expectation → measures *learning fidelity*.

The interpretive rule from the protocol: close fit with reduced utility implicates reward corruption; poor fit to the noisy target implicates optimization sensitivity. A crucial labeling guard renames `expected_predicted_dg` to `expected_clean_ridge_predicted_dg` so that noisy scores are never presented as measured or calibrated predicted stability. Aggregation counts each noisy target **once** (filtered on the first training seed), never once per training replicate, and per-condition TV to the noisy target (via `distribution_metrics`) quantifies optimization fidelity.

Sources: [reward_noise.py](src/stability_gfn/reward_noise.py#L101-L274), [reward_noise.py](src/stability_gfn/reward_noise.py#L126-L130), [reward_noise.py](src/stability_gfn/reward_noise.py#L243-L248), [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L71-L95)

### Completed results (runs/reward-noise-v1)

All 18 fits completed the prescribed 20,000 updates in 5 h 02 m 31 s; independent CPU replay from saved noise vectors and final heads reproduced the entire results object exactly.

| Noise SD | Noise seed | Noisy target (measured dG) | GFN mean | Target shift | ProGen: 4.28005 |
|---|---|---:|---:|---:|---|
| 0 (clean) | — | 4.31965 | 4.31953 | 0 | — |
| 0.25 | 100 | 4.33343 | 4.33340 | +0.01378 | above |
| 0.25 | 101 | 4.29862 | 4.29858 | −0.02103 | above |
| 0.25 | 102 | 4.32837 | 4.32826 | +0.00872 | above |
| 0.50 | 100 | 4.34719 | 4.34721 | +0.02754 | above |
| 0.50 | 101 | 4.25410 | 4.25404 | **−0.06555** | **below** |
| 0.50 | 102 | 4.33670 | 4.33666 | +0.01705 | above |

The headline findings: the largest final TV to any noisy target was **0.000504** (largest GFN−target difference 0.000214 kcal/mol), so optimization remained accurate everywhere. Meanwhile the σ = 0.5 / seed-101 condition lost the clean advantage and fell *below* ProGen — a shift (−0.06555) roughly 400× larger than its fitting error. Reference-level success also degraded for that realization (75.26% at σ 0.5, vs 87.06% clean and 83.95% ProGen), showing that higher mean dG does not guarantee better success rates.

> [!TIP]
> The decomposition identity is the study's analytical engine: because target shift + fitting gap = total measured change, you can attribute any utility loss to the reward or the optimizer *without* retraining anything — just recompute both terms from saved heads on CPU. This is why the study saves exact noise vectors (`standard_noise`) rather than only corrupted scores: replay must be able to verify both terms bit-for-bit (`atol=0, rtol=0`).

**Decision after this experiment**: there was no optimization failure to motivate replacing TB; the priority became a predeclared within-parent reward-generalization check — which is precisely what the split study provides. Per-query stochastic reward noise would require a distinct protocol and objective interpretation.

Sources: [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L131-L183), [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L185-L204)

## The Split-Robustness Study: Matched Resplits Without GFN Training

### Split construction: identities only, labels never

`split_study.py` implements two partition schemes over the same 1,358 measured 1O6X sequences. The default `split_indices` applies the original rule: sort unique mutant identities, permute with `np.random.default_rng(seed)`, take floor(70%) training / through floor(85%) validation / remainder evaluation, and insert the reference sequence into training. The alternative `position_split_indices` (used by the follow-up position holdout) shuffles whole **mutation positions** so every substitution at a position stays in the same partition, rejecting indels and multi-mutants rather than assigning them to arbitrary groups. Two invariants hold in both schemes: split membership depends only on sequence identities and the seed — measured dG cannot influence it — and the reference always anchors training as the shared reward offset. Sorting evaluation identities aligns rows with `PrefixTree`'s canonical ordering.

`prepare_split_inputs` then performs a rigorous CPU audit: it verifies tokenizer/checkpoint/feature-cache hashes against provenance, requires the new seeds to *exclude* the original manifest seed, **reconstructs the original seed-42 split from cached identities** to prove integrity before anything new runs, and reports each new test set's overlap with the original evaluation set. Partition files are written to disk *before* any fitting begins.

| Setting | Choice |
|---|---|
| Split seeds | 43, 44, 45 — next three after the original 42, chosen without outcome screening |
| Counts per split | 950 training (reference + 949 mutants), 204 validation, 204 evaluation |
| Predictors | Constant mean, ridge, MLP — identical features and validation rules per split |
| Predictor seed | Fixed 0 across splits (isolates partition variation, not MLP init variability) |
| Normalization | Recomputed from each new training partition only |
| Ridge / MLP | Original penalty grid re-selected by validation RMSE / inherited 128-unit SiLU, 500 Adam updates |
| Targets | Uncapped linear reward, β = 0 (identity check) and β = 1; **no GFN fitting** |

Sources: [split_study.py](src/stability_gfn/split_study.py#L19-L91), [split_study.py](src/stability_gfn/split_study.py#L94-L192), [split_study.py](src/stability_gfn/split_study.py#L389-L401), [split_robustness_2026-11-09.md](docs/experiments/split_robustness_2026-11-09.md#L19-L40)

### Per-split priors: the non-negotiable baseline rule

Because different splits change the permitted candidate set, the original 204-candidate prior **cannot** be reused. For each split, `run_split_study` rebuilds the legal prefix tree over that split's test sequences, loads the frozen ProGen backbone once, and recomputes masked logits via the existing `cache_tree` implementation — with a hard normalization check (`sum of exp(log_prior)` within 1e-5 of 1). The primary comparison is therefore each predictor's β-1 target minus **that split's own** ProGen baseline in expected measured dG; absolute means across splits are never compared against the old 4.28005 value. Since each split also has its own freshly fitted predictors, results measure the robustness of the *whole local protocol*, not a pure causal effect of changing training data.

```mermaid
flowchart TB
    A["Pooled cache: 1,358 rows + frozen features"] --> B["Verify hashes +<br/>reconstruct original seed-42 split"]
    B --> C["Persist partitions.json<br/>for seeds 43 / 44 / 45"]
    C --> D["Per split: PrefixTree over test set"]
    D --> E["FrozenProGen + cache_tree →<br/>new masked prior (normalize check)"]
    E --> F["compare_predictors:<br/>constant / ridge / MLP, seed 0"]
    F --> G["Targets at β=0 and β=1<br/>via exact target_metrics"]
    G --> H["summarize_split_results:<br/>gain vs own prior, weighted errors,<br/>concentration, diversity"]
```

> [!TIP]
> The subtle trap this design prevents: a locally normalized prior over a *smaller or different* candidate set redistributes probability mass, so even a constant-predictor target can shift absolute expected stability without any learning. This is why `summarize_split_results` recomputes prior-weighted MAE/RMSE per split and why β=0 is run as an explicit identity check — the constant target must recover the split's own prior exactly.

Sources: [split_study.py](src/stability_gfn/split_study.py#L195-L345), [split_study.py](src/stability_gfn/split_study.py#L402-L465), [split_robustness_2026-11-09.md](docs/experiments/split_robustness_2026-11-09.md#L42-L56)

## Split Results: Does Ridge Superiority Generalize?

The completed run (`runs/split-robustness-v1`, 200.97 s) evaluated all nine predictor conditions plus β-0/β-1 targets. Exact expected **measured** stability in kcal/mol:

| Split | ProGen (own prior) | Ridge target | Ridge gain | MLP target | MLP gain |
|---|---:|---:|---:|---:|---:|
| 43 | 4.04954 | 4.05998 | +0.01044 | 4.07712 | +0.02758 |
| 44 | 4.11012 | 4.11073 | +0.00061 | 4.11072 | +0.00060 |
| 45 | 4.29341 | 4.32774 | +0.03433 | 4.33771 | +0.04430 |

Mean gains were +0.01512 (ridge) and +0.02416 (MLP), with constants recovering the baseline exactly. The decisive interpretation: **ridge's superiority on the original split does not generalize** — MLP is better on splits 43 and 45 and essentially tied on 44 (and achieves lower global evaluation RMSE on all three). Nor is MLP crowned a winner; both comparisons are retained with no model or hyperparameter selected from these inspected outcomes. Objectives also disagree: ridge achieves higher reference-level success than MLP on splits 43 and 45 despite lower mean stability, so neither error statistic alone orders target utility.

The post-hoc concentration diagnostic explains why split 44 shows negligible movement: the prior itself puts 98.36% probability on V1M, and the ridge/MLP targets concentrate 98.87%/98.97% there — a support-dominated effect, not a GFN or predictor failure (variants with measured dG up to 4.80879 exist in that evaluation set, but maximum available dG is not the target expectation).

**Next decision recorded in the protocol**: evaluate both predictors with entire mutation positions held out — implemented in the same module via `position_split_indices` and exposed as the `position-study` command — before proposing new mutation combinations. This recommendation was subsequently executed with the position holdout and position-GFN experiments (see [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies)).

Verification: the CPU replay reconstructs all split identities and all 18 expected measured target values exactly; all six saved scorer checkpoints reproduce saved predictions within 2.39e-6 kcal/mol; prior sums differ from 1 by at most 6.68e-8.

Sources: [split_robustness_2026-11-09.md](docs/experiments/split_robustness_2026-11-09.md#L113-L163), [split_robustness_2026-11-09.md](docs/experiments/split_robustness_2026-11-09.md#L165-L195)

## Shared Robustness Engineering

Both studies apply identical discipline from [Experiment Protocol Discipline](16-experiment-protocol-discipline), instantiated through a common module surface:

| Mechanism | Reward-noise implementation | Split-study implementation |
|---|---|---|
| Input pinning | 7 SHA-256 hashes over clean-run artifacts | 5 hashes incl. tokenizer + feature cache + provenance |
| Read-only preflight | `--check-only` → `check_noise_inputs` | `--check-only` → `prepare_split_inputs` |
| Smoke gate | Synthetic source only, CPU, 4 steps | Synthetic source only, CPU, tiny scorer |
| Device rule | `--smoke` → CPU; real → CUDA | Same, with `ValueError` on mismatch |
| Provenance record | `backbone_loaded: false` — no ProGen pass | Backbone frozen + `backbone.work` token count |
| Failure handling | `status.json` = `failed` with error; output dir never overwritten | Identical |
| Replay path | `evaluate-noise` re-evaluates saved heads | CPU verification JSON reconstructs all targets |
| Aggregation guard | Each target counted once, not per replicate | Each split compared to its own prior |

Synthetic unit tests pin the critical semantics: `test_reward_noise.py` verifies σ=0 identity, cross-σ pairing of the same standard draws (`high − clean == 2 × (low − clean)`), RNG-state isolation from the global generator, seed-dependent realization differences, and σ validation; `test_split_study.py` verifies position groups are disjoint/complete/order-invariant, that ambiguous groups (indels, duplicates, unequal lengths, missing reference) raise `ValueError`, and runs the full resplit pipeline end-to-end in smoke mode. Broader test infrastructure conventions are covered in [Testing Strategy](22-testing-strategy).

Sources: [reward_noise.py](src/stability_gfn/reward_noise.py#L279-L289), [split_study.py](src/stability_gfn/split_study.py#L350-L364), [test_reward_noise.py](tests/test_reward_noise.py#L83-L96), [test_split_study.py](tests/test_split_study.py#L25-L100)

## Running the Studies

All commands execute through `scripts/run.sh`, which activates the project venv, sets `PYTHONPATH`, and preserves your `CUDA_VISIBLE_DEVICES` selection. Key subcommands registered in the CLI (full reference in [Command-Line Interface Reference](4-command-line-interface-reference), flags in [Configuration Reference](23-configuration-reference)):

| Command | Config default | Purpose | Device discipline |
|---|---|---|---|
| `reward-noise --check-only` | `configs/reward-noise.json` | Read-only CPU preflight; no noise or GPU queried | CPU only |
| `reward-noise --output runs/reward-noise-v1 --device cuda` | `configs/reward-noise.json` | Train the 18-fit crossed panel, then evaluate automatically | CUDA required for real runs |
| `evaluate-noise --run … --output …` | — | Re-evaluate saved noise-study heads; no training or ProGen loading | CPU only |
| `split-study --check-only` | `configs/split-robustness.json` | Verify hashes, reconstruct original split, print readiness | CPU only |
| `split-study --output runs/split-robustness-v1 --device cuda` | `configs/split-robustness.json` | Fit 9 predictor conditions, compute per-split priors, evaluate targets | CUDA for ProGen priors |
| `position-study --check-only` | `configs/position-holdout.json` | Same module with `split_unit: "position"` | CPU only |

Both launchers refuse existing output directories and never auto-resume or overwrite; per-fit checkpoints and `status.json` are written immediately so partial progress survives failure.

Sources: [__main__.py](src/stability_gfn/__main__.py#L84-L111), [run.sh](scripts/run.sh#L1-L9), [reward_noise_2026-11-09.md](docs/experiments/reward_noise_2026-11-09.md#L97-L128), [split_robustness_2026-11-09.md](docs/experiments/split_robustness_2026-11-09.md#L83-L110)

## Where This Fits

These studies sit at the hinge of the project's research narrative: the noise study cleared the training stack of suspicion (keep TB unchanged), and the split study redirected attention from sampling to *reward generalization* — the thread continued by the position holdout and multiprotein work. To understand how the exact targets evaluated here are computed from frozen priors, read [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation) and [Matched GFN versus Supervised Comparison](15-matched-gfn-versus-supervised-comparison); for the training objective that the noise study exonerated, see [Trajectory Balance Training Objective](7-trajectory-balance-training-objective). For how the hash pinning and provenance records shown here generalize, continue to [Artifacts and Provenance Management](19-artifacts-and-provenance-management) and [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery).