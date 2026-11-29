

This page documents how `stability_gfn` implements subtrajectory balance (SubTB) — a partial-trajectory credit assignment objective for GFlowNet training — as a **prior-factored variant** specialized for unique-parent sequence trees. The implementation lives in a single 100-line module (`src/stability_gfn/idr/subtb.py`), is exercised by a matched TB/SubTB comparison harness (`src/stability_gfn/idr/subtb_experiment.py`), and was evaluated against trajectory balance on a frozen ProGen2 backbone for IDR charge guidance. Unlike the whole-trajectory objective covered in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective), SubTB constrains *every* contiguous sub-segment of a sampled trajectory, decomposing one terminal reward signal into T(T+1)/2 flow-consistency constraints. This page covers the mathematical reformulation, the tensor mechanics that make it cheap, the boundary semantics that prevent reward leakage, the verification suite, and the empirical outcome that motivated the repository's later pivots.

## Motivation: Why Partial-Trajectory Credit

The trajectory-balance loss assigns exactly one scalar residual per sampled trajectory: `log Z + log q - log p0 - βS`. With 64 generated residues per trajectory and a training batch of 8, the terminal charge score is the *only* training signal, and it propagates to all 64 token decisions through a single squared residual. The SubTB experiment asks a pointed question: *"Can training on partial trajectories produce materially better charge guidance than whole-trajectory balance, at the same frozen-ProGen sampling budget?"* The motivating context was that a prior branch-rate experiment produced only 23 charge passes out of 384 generations (versus raw ProGen's 20), so better sensitivity had not translated into a useful margin — "Increasing evaluation alone would measure that margin more precisely; it would not improve the generator. This experiment changes the training signal." The design cites Madan et al. (ICML 2023), which introduces SubTB constraints on partial trajectories using learned state flows, while explicitly noting that "their protein models, budgets and tuned settings differ from ours" and that "SubTB is not inherently guaranteed to beat TB on a tree."

Sources: [idr_subtb_2026-11-13.md](docs/experiments/idr_subtb_2026-11-13.md#L7-L21), [guidance.py](src/stability_gfn/guidance.py#L115-L118)

## Prior-Factored Flow Parameterization

The unchanged terminal target is R(x|c) = p₀(x|c)·exp(βS(x)) with policy target π*(x|c) = R(x|c)/Z(c). Standard SubTB would learn the full state flow log F(s_t) at every prefix. This repository instead factors out the *known* frozen prior:

```
log F(s_t) = log p₀(s_t | c) + g(s_t)
```

so the learned scalar is `g = log F − log p₀`, "not a new reward." The three boundary classes have sharply different treatments:

| Boundary | State | Value of g(s_t) | Source | Trainable? |
|---|---|---|---|---|
| Root | s₀ (16-residue prompt) | log Z(c) | One learned scalar per prompt (`log_z`) | Yes |
| Interior | s₁ … s₆₃ | g(s_t) | Separate scalar MLP | Yes |
| Terminal | s₆₄ (completed tail) | β·S(x) | Fixed by the charge score | No (reward, β fixed at 2) |

At an exact solution, exp(g(s_t)) equals "the prior-conditional expected exponential property score of future completions. It is not the raw expected charge or an experimentally known reward for the partial sequence." No prefix is ever scored as if it were a completed IDR, and "No extra terminal ProGen pass is needed" — the factoring means partial-state priors come for free from the same frozen backbone logits already computed during sampling.

Sources: [subtb.py](src/stability_gfn/idr/subtb.py#L1-L6), [idr_subtb_2026-11-13.md](docs/experiments/idr_subtb_2026-11-13.md#L45-L74)

## Segment Residuals: One Trajectory Yields All Constraints

Because every sequence prefix has exactly one parent (autoregressive left-to-right generation), backward probabilities are one, and the prefix log-priors cancel algebraically from the usual SubTB equation. What remains is trained per segment from prefix i to later prefix j:

```
δ(i,j) = g(s_i) + Σ_{t=i}^{j-1} [ log q_θ(a_t|s_t) − log p₀(a_t|s_t) ] − g(s_j)
```

The loss is the λ^length-weighted normalized mean of squared residuals, with λ = 1 pinned in the shipped config, so "each of the 2,080 segments has equal weight" for T = 64. The implementation computes all segments in closed vectorized form:

```mermaid
graph LR
    subgraph T["One sampled trajectory, T = 64 stored steps"]
        direction LR
        S0["s₀<br/>g = log Z<br/>(root scalar)"] --> S1["s₁<br/>g = flow MLP"] --> S2["s₂<br/>g = flow MLP"] --> SD["…<br/>g = flow MLP"] --> S63["s₆₃<br/>g = flow MLP"] --> S64["s₆₄<br/>g = β·S(x)<br/>(terminal, fixed)"]
    end
    S0 -. "δ(0,64) — full segment ≡ TB residual" .-> S64
    S1 -. "δ(1,63)" .-> S63
    S2 -. "δ(2,5): 2,080 segments total<br/>via triu_indices + cumsum" .-> S5
```

Three mechanical details in `segment_residuals` deserve attention:

1. **`torch.triu_indices(T+1, T+1, offset=1)`** enumerates every start/end pair with i < j, producing all T(T+1)/2 = 2,080 constraints from one sampled trajectory — O(T²) training signal at O(T) sampling cost.
2. **Prefix cumulative sums**: `log_ratios.cumsum(-1)` turns the per-step log-ratio vector into prefix totals, so `residuals = flows[:, starts] − flows[:, ends] + cumulative[:, ends] − cumulative[:, starts]` recovers each segment sum by subtraction without a Python loop.
3. **The λ weighting is a softmax over the segment axis shared across the whole batch**: `weights = (lengths · log λ).softmax(0)`, mathematically identical to normalizing λ^length over all segment slots (a property verified numerically against a manual computation). At λ = 1 this degenerates to a plain mean over all B × 2,080 squared residuals.

> [!TIP]
> The weighting softmax normalizes jointly across the batch's flattened segment axis, not per trajectory. For λ = 1 this is invisible (uniform weights), but any λ ≠ 1 run would make trajectories' segments compete for weight mass across the entire batch — a subtle behavioral difference from per-trajectory normalization worth knowing before touching `subtb_lambda`.

Sources: [subtb.py](src/stability_gfn/idr/subtb.py#L16-L47), [idr_subtb_2026-11-13.md](docs/experiments/idr_subtb_2026-11-13.md#L76-L108), [test_idr_subtb.py](tests/test_idr_subtb.py#L101-L106)

**TB is the exact full-segment special case.** Setting i = 0, j = T recovers `log Z + Σ(log q − log p₀) − βS`, which is exactly the residual of `trajectory_balance` — and the test suite verifies equality of *both the loss value and its gradients* against the standalone TB function. This identity is what makes the two-arm comparison methodologically clean: the TB arm's loss is recovered inside the SubTB parameterization, and the harness logs the full-trajectory residual (`tb_loss`) for SubTB as a common diagnostic in every update.

Sources: [guidance.py](src/stability_gfn/guidance.py#L115-L118), [subtb.py](src/stability_gfn/idr/subtb.py#L89-L93), [test_idr_subtb.py](tests/test_idr_subtb.py#L83-L100)

## Boundary Assembly and the Off-By-One Guard

`update_subtb` assembles the flow vector per trajectory as `flows = concat([root, interior, terminal])` with shapes [B, 1], [B, T−1], [B, 1] — a [B, T+1] tensor matching the T+1 states s₀…s_T. The interior values come from `flow(batch["features"][:, 1:], batch["context"][:, 1:])`. The indexing subtlety is documented in-line: "Stored features at t describe the prefix **BEFORE** action t. The root and terminal boundaries are never supplied by the auxiliary network." Since `rollout` stores the state at which each action was chosen, slot 0 holds s₀'s features — but s₀'s flow is the root scalar `log_z[indices]` and s_T's flow is the fixed `β·scores`, so the MLP is fed only slots 1…T−1 (states s₁…s₆₃). Misaligned by one step, the network would receive features of the state *after* its own action and the learned interior flows would silently absorb terminal-reward information — the "off-by-one reward leak" the experiment doc explicitly guards against.

The log-ratio inputs follow the same on-policy/recompute split as TB: stored logits from the frozen backbone give `base_logps`, the live token head re-scores the stored states to give `policy_logps`, and `log_ratios = policy_logps − base_logps` is exactly the per-step `log q_θ(a_t|s_t) − log p₀(a_t|s_t)` needed by every segment simultaneously.

> [!TIP]
> When reading checkpoints, the flow head's inputs mirror the policy head's (normalized ProGen features + 5 charge/progress scalars + prompt identity) but with a scalar output and a forked RNG stream (seed 20000 + training seed) — "independent initialization leaves the token head intact," so both arms of the comparison start from identical policy weights regardless of SubTB's extra module.

Sources: [subtb.py](src/stability_gfn/idr/subtb.py#L60-L74), [charge.py](src/stability_gfn/idr/charge.py#L119-L123), [idr_subtb_2026-11-13.md](docs/experiments/idr_subtb_2026-11-13.md#L103-L108)

## Update Path and Optimization Protocol

The full update path threads four parameter sources through one loss:

```mermaid
graph TD
    R["charge.rollout<br/>frozen ProGen sampling (retain=True)"] -->|"detached features, context,<br/>base logits, actions"| U["subtb.update_subtb"]
    CR["charge.charge_reward<br/>(two-block charge score)"] -->|"S(x), success flags"| U
    H["GuidanceHead token policy<br/>(shared with TB arm)"] -->|"policy logits = base + correction"| U
    F["make_flow_head<br/>scalar MLP, forked seed 20000+seed"] -->|"interior g(s₁…s₆₃)"| U
    LZ["log_z — per-prompt scalars"] -->|"root g(s₀)"| U
    U --> SR["segment_residuals<br/>2,080 residuals via triu + cumsum"]
    SR --> SB["subtrajectory_balance<br/>λ-normalized squared loss"]
    SB --> O["branch_optimizer"]
    O --> C1["clip: head params + log_z<br/>joint norm 1.0"]
    O --> C2["clip: flow group<br/>independent norm 1.0"]
```

The optimizer is built by the branch-rate helper and extended with a named `"flow"` parameter group carrying its own `flow_learning_rate` (0.001). Both learning rates follow the same schedule — "Multiply every group's rate by 0.1 after update 600" — with the flow group's rate rescaled each step by the same decay factor as the policy group. Gradient clipping is deliberately split: "Keep the historical policy+normalizer clipping rule. Clip the new flow network separately so its norm cannot consume the policy's clipping budget," with `error_if_nonfinite=True` on both clips and a hard `ValueError` on any nonfinite loss. Nonfinite-loss detection is symmetric with the TB arm's contract.

The matched-comparison protocol fixes everything except the objective: same direct-context token head, same frozen ProGen2-medium, same charge score and β = 2, same 800 updates (batch 8), fresh matched initializations per seed (0/1/2), and identical RNG streams (training 30000+seed, prior pool 40000+seed, final sampling 50000+seed) so "same starting draws in both methods, trajectories diverge as policies learn."

| Protocol choice | Setting | Rationale |
|---|---|---|
| Training steps | 800, both arms | Bounded doubling of the earlier 400; no convergence claim |
| Segment weighting | All segments, λ = 1 | Equal weight per segment; no horizon or λ sweep |
| Flow Adam rate | 0.001 | "Engineering default… not a tuned optimum" |
| Gradient clipping | Joint norm 1 for policy + log_z; independent norm 1 for flow | Preserve historical policy clipping |
| LR schedule | × 0.1 after update 600, all groups | Same 75% boundary as prior experiments |
| Evaluation | 64 fresh continuations per prompt/seed/method | Fourfold earlier sample count |
| Prior controls | 256 per prompt per seed, shared | Cost attributed once to TB, marked reused for SubTB |

Sources: [subtb.py](src/stability_gfn/idr/subtb.py#L76-L99), [subtb_experiment.py](src/stability_gfn/idr/subtb_experiment.py#L55-L105), [idr_subtb_2026-11-13.md](docs/experiments/idr_subtb_2026-11-13.md#L109-L143)

The harness treats the two objectives asymmetrically on purpose. SubTB's terminal statistics include both its own `loss` (2,080 segments) and the `tb_loss` full-trajectory residual, while the TB arm reports `tb_loss` under both keys (`stats["loss"] = stats["tb_loss"]`). Checkpoints save `head`, `flow` (None for the TB arm), `log_z`, optimizer state, and the generator state every 100 updates — enabling the CPU replay path described in [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery). The comparison report closes with an explicit warning: "TB and SubTB objective magnitudes differ. Compare generated outcomes and common full-trajectory residuals, not raw objective values."

Sources: [subtb_experiment.py](src/stability_gfn/idr/subtb_experiment.py#L89-L140), [subtb_experiment.py](src/stability_gfn/idr/subtb_experiment.py#L279-L281)

## Verification Strategy

The test suite for SubTB is layered from pure mathematics to full-run replay, all CPU-only:

| Layer | Test | Assertion |
|---|---|---|
| Exact flows | 8-leaf nonuniform tree with backward-computed exact log-flows | Residuals shape (8, 6) for T = 3; lengths exactly [1, 2, 3, 1, 2, 1]; max residual < 1e-12; factored terminal flow equals the score; loss < 1e-24 for λ ∈ {0.5, 1, 2} |
| Zero-tilt consistency | Normalized prior, root Z = 1 | All prior-factored flows are zero and the loss is exactly 0 — the factored objective is consistent when β tilts nothing |
| TB equivalence | Random ratios/roots vs `trajectory_balance` | Full-segment loss value *and* both gradient tensors match to `assert_close` tolerance |
| Tiny optimization | 300 Adam steps on the 8-leaf tree | Learns the nonuniform target: total variation < 0.005, final loss < 1e-5 |
| Frozen run | `FrozenProGen.tiny` fixture end-to-end | Matched first-step `tb_loss` and `mean_score` across arms; equal `backbone_work` per method; source artifacts bit-identical after the run; CPU `reevaluate_subtb` replay reproduces `comparison.json`/`training_curves.json` exactly; checkpoint contains a nonzero flow head; duplicate run raises `FileExistsError` |

The experiment doc's verification section summarizes the same guarantees from the protocol side: "CPU checks verify exact nonuniform-tree flows, all segment residuals, normalized weighting, zero-tilt consistency, full-segment TB values/gradients and a tiny 8-leaf optimization," and reports **85 CPU tests passing** with lint clean. This is the same disciplined approach described in [Testing Strategy](22-testing-strategy).

Sources: [test_idr_subtb.py](tests/test_idr_subtb.py#L23-L126), [test_idr_subtb.py](tests/test_idr_subtb.py#L129-L262), [idr_subtb_2026-11-13.md](docs/experiments/idr_subtb_2026-11-13.md#L183-L214)

## Empirical Outcome: Smaller Loss, Weaker Steering

All six fits (2 methods × 3 seeds × 800 updates; 38,400 training trajectories) completed, and the results falsified the hypothesis under the predeclared screen:

| Method | Charge passes / 1,536 | Joint charge+disorder / 1,536 | Isolated disorder | Unique tails |
|---|---:|---:|---:|---:|
| Raw ProGen | 65 (4.23%) | 28 (1.82%) | 66.3% | 95.7% |
| TB | 127 (8.27%) | 66 (4.30%) | 64.9% | 95.8% |
| SubTB | 79 (5.14%) | 42 (2.73%) | 67.1% | 95.8% |

"TB exceeds SubTB on charge and joint success in every trained seed. SubTB fails the predeclared continuation screen." The saved diagnostics explain why the objective's apparent advantage was misleading: TB's policy gradient norm exceeded the clip threshold on **every** update while SubTB did so on only 10.1–10.9%; SubTB's final mean token KL to ProGen was ≈0.00009 nats versus TB's 0.00108; yet held-out whole-trajectory residual RMSE was *worse* for SubTB (2.470 vs 2.285). "Thus smaller SubTB objective values and less clipping did not imply better full-path consistency or steering" — a direct consequence of SubTB's different averaging (2,080 short-segment residuals versus one long one). Both methods still steered weakly: mean block charges reached only +0.0143/−0.0022 for SubTB against the requested +0.125/−0.125, and most training batches contained no fully charge-passing sequence despite continuous graded rewards. The documented conclusion stops at this boundary — no claim is made that all SubTB formulations fail, and fresh intermediate features were not retained to isolate the flow estimator's accuracy. Downstream methodological lessons feed into [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies) and [Experiment Protocol Discipline](16-experiment-protocol-discipline).

Sources: [idr_subtb_2026-11-13.md](docs/experiments/idr_subtb_2026-11-13.md#L217-L252), [subtb_experiment.py](src/stability_gfn/idr/subtb_experiment.py#L218-L246)

## Configuration and CLI Surface

The experiment is a thin pinned overlay on the completed context-run protocol: the config declares only the source run, hash-pinned source files, and the four SubTB-specific settings — everything else (prompts, lengths, charge thresholds, β, seeds, schedules) is inherited and hash-verified against the source at preflight.

| Key | Value | Meaning |
|---|---|---|
| `source_run` | `runs/idr-context-v1` | Pinned protocol donor |
| `branch_rate_multiplier` | 10 | Inherited tenfold task-branch rate, identical in both arms |
| `training_steps` | 800 | Updates per fit |
| `evaluation_samples_per_prompt` | 64 | Final-policy draws per prompt/seed/method |
| `subtb_lambda` | 1.0 | Segment weighting λ (validated finite and > 0) |
| `flow_learning_rate` | 0.001 | Adam rate for the named `"flow"` param group |

Two CLI commands expose it: `idr-subtb` (with `--check-only` CPU preflight) and `evaluate-idr-subtb` for ProGen-free CPU replay of the comparison. Run execution hashes every local `idr/*.py` helper into the provenance manifest so that the historical module versions backing the completed run are permanently identifiable.

Sources: [configs/idr-subtb.json](configs/idr-subtb.json#L1-L13), [__main__.py](src/stability_gfn/__main__.py#L238-L249), [subtb_experiment.py](src/stability_gfn/idr/subtb_experiment.py#L326-L327)

## Where to Go Next

Read this page as the middle of the Core Generative Stack: the objective it extends is defined in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective), the residual head architecture it reuses (for both the token policy and the scalar flow network) is described in [Residual Guidance Head](6-residual-guidance-head), and the unique-parent tree assumption that makes backward probabilities trivially one connects to [Prefix Tree and Frozen Feature Caching](9-prefix-tree-and-frozen-feature-caching). For the reward semantics feeding the terminal flow, see [IDR Reward Contract Evolution](13-idr-reward-contract-evolution); for how the SubTB experiment's negative result shaped subsequent reward and training interventions (acceptance rewards, replay, success bonuses), continue through [Experiment Protocol Discipline](16-experiment-protocol-discipline) and [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies).