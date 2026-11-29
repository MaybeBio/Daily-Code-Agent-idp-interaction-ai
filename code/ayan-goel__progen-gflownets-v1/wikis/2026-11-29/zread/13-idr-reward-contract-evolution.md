

This page documents how the terminal reward for IDR property-guided generation evolved across **four versioned contracts** — from the charge pilot's smooth quadratic score, through `joint_acceptance_v1` and the continuous `R_λ` penalty, to the current `success_bonus_v1`. Each transition was driven by a bounded audit or a failed predeclared screen, not by ad-hoc tuning. For each version we give the exact terminal weight, its implementation surface under `src/stability_gfn/idr/`, and the invariants every version preserves.

## Why the Reward Became a Versioned Contract

All IDR experiments inherit the same prior-times-property target: `R(x|c) = p0(x|c)·exp{β·S(x,c)}`, where `p0` is the frozen ProGen prior, `S` is a dimensionless property score, and the learned policy `q_θ` approximates `R/Z`. The exponential keeps terminal weights positive while allowing negative scores, and the frozen prior enters trajectory balance exactly once, via the residual `log Z + log q_θ − log p0 − log w`.

Sources: [spec.md](/spec.md#L76-L99), [docs/architecture.md](/docs/architecture.md#L150-L165)

The contract is versioned rather than edited because **historical commands must keep executing their historical rewards**: `idr-acceptance` explicitly selects `joint_acceptance_v1`, while earlier runners retain the original charge score. New contracts are separate, model-free modules — the acceptance scorer "consumes complete generated tails and supplied per-residue disorder scores... does not load a model" — so evaluation-only scoring (`scoring.py`, pinned to metapredict 3.0.2 on CPU with unrounded values) stays decoupled from the terminal-weight arithmetic.

```mermaid
graph LR
    TAILS["generated 64-residue tails"] --> CV["charge.charge_values<br/>nominal K/R +1, D/E −1"]
    TAILS --> MP["scoring.predict_disorder<br/>metapredict 3.0.2 · CPU · unrounded"]
    MP -->|"per-residue V3 scores"| AR["acceptance_reward.<br/>joint_acceptance_reward"]
    CV --> AR
    AR -->|"violations V · joint_pass"| CR["continuous_reward<br/>log factor = −2.5·ΣV"]
    CR --> SBR["success_bonus_reward<br/>+ log 9 on joint pass"]
    AR -->|"log_factor (v1 target)"| ACC["acceptance_experiment · TB"]
    SBR -->|"versioned rows"| SBX["success_bonus_experiment · TB/replay"]
    AR -->|"detached diagnostics"| EV["acceptance_evaluation · CPU recovery"]
```

Sources: [docs/architecture.md](/docs/architecture.md#L11-L18), [src/stability_gfn/idr/scoring.py](/src/stability_gfn/idr/scoring.py#L36-L65)

## v0 — The Smooth Charge Score and Its Audit

The charge pilot's reward was a smooth quadratic toward requested centers: `S = −½[((b₁−0.125)/0.125)² + ((b₂+0.125)/0.125)²] − ((f−0.25)/0.25)²` over two 32-residue block charges `b₁, b₂` and charged fraction `f`, with terminal reward `R = p0·exp(2S)` — **β = 2**. The code computes the score and a separately declared pass flag in the same function, but only the smooth score enters the objective.

Sources: [src/stability_gfn/idr/charge.py](/src/stability_gfn/idr/charge.py#L23-L46), [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L23-L100)

The 13 November audit exposed two structural defects. First, a **ranking mismatch**: the smooth score does not prioritize crossing pass thresholds — 21 of 24 saved prompt/seed groups contain a *failing* sequence whose score beats a *passing* one (e.g., a +0.0625/−0.1875/0.15625 sample scored −0.39 that passes, versus a closer-failing −0.285 sample that misses the positive block). Increasing β cannot repair this ordering. Second, **disorder was absent from the objective entirely**: stronger charge tilt monotonically *reduced* estimated disorder yield on the saved pool, so better charge fitting could reveal a tradeoff rather than produce better IDRs.

| β | Est. charge pass | Est. joint pass | Est. disorder pass |
|---:|---:|---:|---:|
| 0 (prior) | 4.39% | 2.10% | 66.32% |
| **2 (current)** | **24.65%** | **11.35%** | **56.43%** |
| 8 | 76.37% | 35.64% | 47.50% |
| 16 | 91.98% | 44.46% | 47.92% |

The audit also framed the target theoretically: for fixed prompt and β > 0 the normalized target maximizes `J(q) = E_q[S] − (1/β)·KL(q‖p0)` — a characterization of the ideal target, not a claim about the TB loss — and noted that scaling or shifting `S` cannot fix an ordering problem, only change effective β.

Sources: [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L42-L100), [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L96-L160)

## v1 — `joint_acceptance_v1`: Acceptance-Shaped Terminal Weight

The adopted candidate makes the *pass event* the objective. With `[u]₊ = max(u,0)`, the outside-tolerance violation is `V(x) = Σⱼ[|bⱼ−tⱼ|/τ_b − 1]₊ + [|f−0.25|/τ_f − 1]₊ + [(0.8−d)/0.2]₊`, where `d` is the fraction of isolated-tail residues with metapredict V3 score strictly above 0.5. The property multiplier is `w = 1` on joint passes and `(0.25 + 0.75·e^{−V})/20` otherwise, i.e. failures sit between 1/80 and 1/20. In TB notation `S_new = log(w)` with **β = 1** — the scaled log factor replaces `β·S` directly.

Sources: [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L124-L196)

Four deliberate design choices distinguish v1 from a smooth tilt: acceptable ranges form a **plateau** (no credit toward an arbitrary center, every pass outranks every failure in property factor); failures keep **positive partial credit** by proximity without cross-constraint compensation; the range is **bounded** (`log` factor spans at most `log 80 ≈ 4.382`, versus the old `[-51.625, 0]`); and **disorder becomes an optimized proxy** — V3 enters training, ending its evaluation-only status, with V2 retained as same-package sensitivity only. A zero-reward hard gate and a proximity-only variant were explicitly rejected (the latter survives as an offline ablation).

> [!TIP]
> The reward module's docstring is a hard interface rule: its `log_factor` *replaces* `beta * S` in trajectory balance and "must not be multiplied by the historical beta again." Double-scaling by β=2 silently produces a 20×-over-concentrated target.

The implementation validates every input (`AcceptanceRewardConfig` rejects non-finite or out-of-range targets, tolerances, `M ≤ 1`, and floors outside (0,1)), then returns detached log factors plus full diagnostics — violations, proximity factor, blocks, FCR, disorder fraction, and all pass flags — under `torch.no_grad`, never running a model. On the 6,144-proposal saved pool, v1 lifted estimated joint pass from 11.35% (historical β=2) to **47.86%** while compressing within-group log-factor variance from 2.36 to 0.58 — though median ESS fell to 16.8/256, and two prompt pools contained zero passing examples, so reweighting cannot recover unseen modes.

Sources: [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L197-L253), [src/stability_gfn/idr/acceptance_reward.py](/src/stability_gfn/idr/acceptance_reward.py#L16-L128)

| Target | Charge | Joint charge/V3 | V3 disorder | Median/min ESS |
|---|---:|---:|---:|---:|
| Prior | 4.39% | 2.10% | 66.32% | 256 / 256 |
| Historical β=2 score | 24.65% | 11.35% | 56.43% | 78.7 / 48.0 |
| Proximity-only ablation | 8.55% | 5.91% | 70.96% | 220.6 / 203.3 |
| **joint_acceptance_v1** | **49.20%** | **47.86%** | **84.34%** | **16.8 / 14.3** |

Sources: [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L228-L253)

## v2 — Continuous `R_λ`: Penalty Without the Floor

After the supervised-start comparison showed reward discrimination (not just fitting) was the bottleneck, a bounded **reward-only** comparison was authorized: `R_λ(x|c) = p0(x|c)·exp(−λ·V(x))` with the audited penalty **λ = 2.5** and effective β = 1. It preserves every pass criterion and the optimized V3 proxy while removing the failure floor `ρ`, the `1/M` scaling, and the pass bonus — changing only the target's shape among failures.

Sources: [spec.md](/spec.md#L250-L257)

The implementation is a thin wrapper over the v1 scorer: it calls `joint_acceptance_reward`, stashes the v1 factor as `current_log_factor` for diagnostics, and overwrites `log_factor` with `−penalty·ΣV`. No new descriptor or predictor logic exists — evidence that the violation decomposition `V` is the stable substrate across contracts.

Sources: [src/stability_gfn/idr/continuous_reward.py](/src/stability_gfn/idr/continuous_reward.py#L10-L21)

## v3 — `success_bonus_v1`: The Current Contract

The selected experiment strengthens the continuous reward with a discontinuous pass bonus:

$$\log R(x\mid c)=\log p_0(x\mid c)-2.5\,V(x)+\log(9)\cdot\mathbf{1}_A(x)$$

Every joint pass receives a ninefold property factor; failure ratios from the continuous reward are preserved exactly; effective β is 1. The spec is explicit that this is a **new fixed target, not annealing**, and that ninefold weight is not ninefold probability after normalization by `Z(c)`.

Sources: [spec.md](/spec.md#L105-L128), [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L255-L280)

Two implementation details make this contract safe under replay. `apply_success_bonus_rows` converts already-continuous-scored bank rows by cloning, adding `success_log_bonus = log(9)·1_A`, and tagging `reward_version = "success_bonus_v1"` — and it *refuses* rows that already carry a version tag. `validate_success_bonus_rows` then proves every replay row's stored `log_factor` equals `base_log_factor + bonus` exactly once, with the `joint_pass` label cross-checked against the violation sum. The multiplier guard rejects non-finite or non-strengthening values (`≤ 1`).

> [!TIP]
> Row-level version tagging is what lets fresh paths and the old replay bank share one target without double-applying the bonus: the transform fails loudly on `("base_log_factor", "success_log_bonus", "reward_version")` collisions instead of silently compounding multipliers.

Sources: [src/stability_gfn/idr/success_bonus_reward.py](/src/stability_gfn/idr/success_bonus_reward.py#L12-L14), [src/stability_gfn/idr/success_bonus_reward.py](/src/stability_gfn/idr/success_bonus_reward.py#L77-L131)

Boundary semantics were preserved deliberately across v1→v3, including the asymmetric strict/inclusive rules that the unit tests pin down (the 51/52-residue disorder boundary is explicitly tested):

| Boundary | Rule |
|---|---|
| Block charge pass | `|bⱼ − tⱼ| ≤ 0.0625` — **inclusive** |
| Charged fraction pass | `|f − 0.25| ≤ 0.125` — **inclusive** |
| Per-residue disorder | V3 score `> 0.5` — **strict** |
| Disorder fraction pass | `d ≥ 0.8` (≥ 52 of 64 residues) — **inclusive** |

Sources: [src/stability_gfn/idr/acceptance_reward.py](/src/stability_gfn/idr/acceptance_reward.py#L60-L96), [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L255-L280)

## The Decision Chain Behind Each Version

Every contract change followed a completed, predeclared experiment whose screen failed — a disciplined loop of *target redesign* rather than reward-constant sweeps:

| Contract under test | Follow-up experiment | Observed result | Consequence |
|---|---|---|---|
| v0 β=2 smooth score | Reward audit + ranking recomputation | TB outputs 4.30% joint vs 11.35% target estimate; pass/fail inversions | `joint_acceptance_v1` adopted |
| `joint_acceptance_v1` | TB vs old TB, 800 updates × 3 seeds | 3.13% vs 3.65% joint | Better target alignment ≠ learning; replay authorized |
| `joint_acceptance_v1` | Replay pilot, 800 updates | TB 3.91% / replay 4.79% / supervision 8.69% | +5-point screen failed; warm-start authorized |
| (unchanged reward) | Supervised-start comparison, 400 updates | 9.38% / 16.11% / 7.03% | Reward discrimination assessed → continuous `R_λ` authorized |
| `success_bonus_v1` | Ninefold comparison, 3 paired repeats × 1,600 updates | GFN 38.87% vs supervision 44.43% raw joint (38.87% vs 38.83% excluding exact copies) | Screen failed in all three repeats; budget retained; no new GPU experiment selected |

Sources: [spec.md](/spec.md#L3-L8), [spec.md](/spec.md#L289-L360)

The final entry is the current state: GFN retains more predicted disorder and overall uniqueness with nearly tied distinct successful non-copy yield (1,194 vs 1,193), but the substantial-advantage screen fails everywhere — so the reward contract is now **frozen** pending evidence, and "no new reward change" is authorized.

## Contract Invariants and Verification Surface

Across all four versions the following invariants hold: rewards are computed in **log space** (full-sequence probabilities can underflow); the **frozen prior enters once**; every reward function is **detached and model-free** (predictors are pinned externally, metapredict 3.0.2 on CPU); **pass thresholds are inherited unchanged** since the charge pilot; and **historical runners are immutable** — each contract is a separate module, not an edit.

Sources: [docs/architecture.md](/docs/architecture.md#L11-L18), [src/stability_gfn/idr/scoring.py](/src/stability_gfn/idr/scoring.py#L36-L65)

The verification surface mirrors the module boundaries: `scripts/audit_idr_acceptance_reward.py` and `scripts/audit_idr_continuous_reward.py` reproduce the audit tables from pinned saved pools; machine-readable audit records (source hashes, all β/bonus values, per-group estimates, bootstrap settings) back the 13 November protocol; and dedicated test files (`test_idr_acceptance_reward.py`, `test_idr_success_bonus_reward.py`, `test_idr_continuous.py`) cover the historical inversion, inclusive/strict boundaries, bounded weights, invalid inputs, and exact TB target arithmetic with the prior included once. Configurations `idr-acceptance.json`, `idr-continuous.json`, and `idr-success-bonus.json` select the corresponding contracts.

Sources: [docs/experiments/idr_reward_audit_2026-11-13.md](/docs/experiments/idr_reward_audit_2026-11-13.md#L255-L322)

## Where to Go Next

For the probabilistic foundation behind every version, read [Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation); for how these log factors enter optimization, see [Trajectory Balance Training Objective](7-trajectory-balance-training-objective). The experimental side of each transition — predeclared screens and post-hoc diagnoses — is covered in [Experiment Protocol Discipline](16-experiment-protocol-discipline) and [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies), while [Configuration Reference](23-configuration-reference) maps the `idr-*.json` files to their reward versions.