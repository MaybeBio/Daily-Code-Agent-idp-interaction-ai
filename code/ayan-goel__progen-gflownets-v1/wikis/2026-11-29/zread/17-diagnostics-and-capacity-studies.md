

When a generative run fails — TV above gate, sampled sequences no better than the prior — the repository's methodology demands that you first determine *which kind* of failure occurred before touching architecture, rewards, or hyperparameters. This page documents the diagnostic machinery built for exactly that purpose: a privileged exact-supervision fitting harness with read-only audits ([`diagnostics.py`](src/stability_gfn/diagnostics.py#L1-L396)), an algebraic capacity witness ([`audit_idr_exact_capacity.py`](scripts/audit_idr_exact_capacity.py#L1-L175)), a saved-predictor error decomposer ([`predictor_diagnostics.py`](src/stability_gfn/predictor_diagnostics.py#L1-L183)), and the multi-stage IDR diagnostic cascade that culminated in a working sampled-TB repair. Everything here follows the experiment discipline established in [Experiment Protocol Discipline](16-experiment-protocol-discipline); the training objectives being diagnosed are covered in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective) and [SubTB Credit Assignment](8-subtb-credit-assignment).

## Diagnostic Philosophy: Separating Four Failure Hypotheses

Every failed run in this codebase is decomposed against four competing hypotheses: **(1) target validity** — the reward may not define a meaningfully better distribution; **(2) representation capacity** — the head architecture may be unable to express the target; **(3) optimization conditioning** — the loss may be representable but unreachable from the saved initialization due to input geometry; **(4) credit assignment and gradient noise** — the sampled objective's estimates may be too noisy or mis-weighted to descend. The diagnostic tooling is designed so that each hypothesis is tested with a *minimal, bounded, CPU-only* experiment on hash-pinned saved artifacts, never by retraining the full pipeline. The privileged-fit harness states this explicitly: "Failure to fit does not prove incapacity: finite optimization, input conditioning and implementation are alternatives."

Sources: [diagnostics.py](src/stability_gfn/diagnostics.py#L111-L117), [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L1-L12), [idr_charge_diagnosis_2026-11-12.md](docs/experiments/idr_charge_diagnosis_2026-11-12.md#L9-L15)

```mermaid
flowchart TD
    F["Training / generation failure"] --> Q1{"Does an exact-supervision fit<br/>converge on the unchanged head?"}
    Q1 -- "No" --> W["Run algebraic capacity witness<br/>(SiLU inversion + least squares)"]
    W -- "Constructed head fits exactly" --> C1["Capacity ruled out.<br/>Inspect optimization + conditioning"]
    W -- "No verified fit" --> C2["Capacity question open.<br/>Check feature conditioning / geometry"]
    Q1 -- "Yes" --> Q2{"Does expected (enumerated) TB<br/>fit at the same budget?"}
    Q2 -- "No" --> C3["Objective / update-scaling problem:<br/>inspect clipping, normalizers, coordinates"]
    Q2 -- "Yes" --> Q3{"Does sampled on-policy TB fit?"}
    Q3 -- "No" --> C4["Stochastic gradient estimation:<br/>attribute variance, add control variate"]
    Q3 -- "Yes" --> C5["Budget / schedule issue:<br/>redesign the production run"]
```

Each terminal node above corresponds to a stage the project actually executed — the cascade in the final section walks them in order. The critical invariant throughout: diagnostics never load the pretrained backbone, never initialize CUDA, and write only to new output directories, leaving source runs byte-identical.

Sources: [audit_idr_exact_capacity.py](scripts/audit_idr_exact_capacity.py#L1-L5), [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L120-L135)

## The Exact-Task Diagnostic Module

`src/stability_gfn/diagnostics.py` provides three operations over saved finite tasks. First, `exact_conditionals` computes the true target distribution by summing terminal mass backwards through the prefix tree in **float64 on CPU** — the reference against which everything else is measured. Second, `conditional_errors` decomposes policy error into an interpretable ledger: the conditional **entropy floor** (the irreducible minimum of the uniform-prefix cross-entropy objective), the **excess cross-entropy** above that floor, the whole-sequence **chain-rule KL** weighted by target visitation, and per-depth attribution of where sequence KL concentrates.

Sources: [diagnostics.py](src/stability_gfn/diagnostics.py#L15-L31), [diagnostics.py](src/stability_gfn/diagnostics.py#L34-L87)

> [!TIP]
> The fitting loop deliberately mirrors production arithmetic: targets are constructed in float64 then cast to float32, and the loss is the identical uniform-branching prefix cross-entropy with gradient clipping at 1. This is what makes the diagnostic a controlled comparison — only the *supervision signal* differs from TB, not the optimization mechanics.

Third, `fit_exact_conditionals` runs the **privileged fit**: the unchanged head and objective trained against fully enumerated exact conditionals instead of TB residuals. It is labeled `privileged` in every artifact because it is not a fair baseline — it consumes information (exact per-prefix targets) unavailable in real training. Logging is post-update at steps 0, 1, every 100 and the final step; the best observed TV is recorded as *diagnostic only* and never substituted for the final checkpoint. Finally, `inspect_saved_fit` is a strictly **read-only audit** with no optimizer steps and no backbone calls. It verifies the oracle itself (backward DP reconstruction TV ≈ 4.3e-16, cross-checked against an independent leaf-to-edge accumulation agreeing to 8.9e-16), confirms the chain-rule identity within float32 summation error, and performs a conditioning analysis: for the ten worst prefixes by sequence-KL contribution, it finds the nearest same-depth neighbor in the initial LayerNorm representation and contrasts the tiny normalized-feature RMS distance (e.g. 0.0067 for `GA`/`SA`) against the large required centered residual correction (RMS 0.673) — evidence for a conditioning hypothesis, not proof of one.

Sources: [diagnostics.py](src/stability_gfn/diagnostics.py#L111-L152), [diagnostics.py](src/stability_gfn/diagnostics.py#L155-L228), [diagnostics.py](src/stability_gfn/diagnostics.py#L231-L396), [exact_diagnostics_2026-10-14.md](docs/experiments/exact_diagnostics_2026-10-14.md#L62-L91)

## The Capacity Witness: Algebraic Construction

When even the privileged teacher underfits, the question "can this architecture represent the target at all?" is answered not with more training but with **linear algebra**. `audit_idr_exact_capacity.py` constructs, on the 168 cached branching states of the IDR bank, a head in the *same model class* (saved LayerNorm unchanged, 128-unit architecture, SiLU) whose weights are solved directly: desired per-edge corrections are computed from exact descendant target masses and centered over legal actions (softmax is invariant to a shared constant); a constant offset makes all desired hidden outputs positive; the positive branch of SiLU is inverted by 60 bisection iterations; and the hidden affine map for 20 of the 128 units is solved by double-precision least squares (`rcond=1e-12`, `gelsd` driver).

Sources: [audit_idr_exact_capacity.py](scripts/audit_idr_exact_capacity.py#L22-L90), [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L64-L85)

The construction records its own numerical health — design rank, condition number, maximum linear residual — and the outcome was decisive: residual 6.04e-14, and after casting back to production float32, **mean TV 1.90e-6** versus 0.18536 for the privileged teacher at 400 updates. The script stamps its own interpretation boundary into the output: "Algebraic finite-state interpolation; no generalization, open-generation or optimizer-reachability guarantee. No constructed weights are deployed or saved."

| Evidence | Mechanism | Mean TV on IDR exact task | Permitted conclusion |
|---|---|---:|---|
| Exact target (enumerated) | Backward tree DP, float64 | 0 | Reference distribution is well-defined |
| Algebraic witness head | SiLU inversion + lstsq, 20 units | 0.0000019 | Model class **contains** a solution |
| Privileged teacher CE, 400 updates | Exact per-prefix supervision, Adam | 0.18536 | Inherited optimizer underfits a representable target |
| Sampled TB, 400 updates | On-policy + replay, production settings | 0.30865 | Sampling noise / conditioning implicated |

Sources: [audit_idr_exact_capacity.py](scripts/audit_idr_exact_capacity.py#L93-L175), [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L46-L62)

## Predictor Error Decomposition

A complementary read-only tool audits the supervised scorer side. `predictor_diagnostics.decompose_errors` splits predictor MSE **exactly** into a parent-mean (bias) component and a centered per-variant residual component, asserting the identity to 1e-10, and enriches each parent with measured-vs-predicted means, constant-baseline MSE, leave-parent-out excess MSE, and parent-mean Spearman. The surrounding `diagnose` routine is heavily guarded: feature/data hashes must match recorded provenance, saved checkpoints must reproduce their recorded validation RMSE to 1e-5, and scope is restricted to train/validation only — "preserve the inspected test panel unchanged." Its report explicitly warns that centered errors use observed parent means *for diagnosis only* and are not corrections available at generation time.

Sources: [predictor_diagnostics.py](src/stability_gfn/predictor_diagnostics.py#L16-L56), [predictor_diagnostics.py](src/stability_gfn/predictor_diagnostics.py#L59-L160)

## The IDR Diagnostic Cascade

The cascade below is the canonical worked example of this methodology — each stage was specified before execution, bounded in budget, and produced the evidence that selected the next intervention.

```mermaid
flowchart LR
    A["Charge pilot fails<br/>(400 updates)"] --> B["Checkpoint audit +<br/>toy exact TB controls"]
    B --> C["Real-state learning diagnostic<br/>768 captured trajectories"]
    C --> D["Exact cached-IDR diagnosis<br/>3 bounded fits"]
    D --> E["Algebraic capacity witness"]
    D --> F["Update diagnosis +<br/>SVD conditioning repair"]
    F --> G["Variance attribution +<br/>SVRG control variate<br/>6-seed confirmation"]
```

**Stage 1 — Charge diagnosis (12 Nov).** A post-hoc, CPU-only audit of the failed pilot's saved checkpoints established that settings ran as planned, gradients flowed, and no sign or alignment bug existed — but the policy barely moved from ProGen (pooled mean log(q/p₀) ≈ 0.003 nats), every one of 1,200 updates clipped, and a synthetic context probe showed the explicit progress/charge instruction route produced centered logit changes of only ~0.0002–0.0008. Tiny two-residue exact-TB controls proved the head/TB mechanism *can* learn when updates are low-noise (TV 0.000062 exact vs 0.0590 with 8 sampled trajectories), motivating measurement rather than rate-guessing.

Sources: [idr_charge_diagnosis_2026-11-12.md](docs/experiments/idr_charge_diagnosis_2026-11-12.md#L17-L50), [idr_charge_diagnosis_2026-11-12.md](docs/experiments/idr_charge_diagnosis_2026-11-12.md#L52-L91)

**Stage 2 — Real-state learning diagnostic (12 Nov).** Since the pilot had not retained frozen features or gradient vectors, a bounded capture was run: 6 cases (3 seeds × initial/final heads) × 16 batches × 8 trajectories = 768 real ProGen-state trajectories, ~286 seconds. Results: heads pushed charge *negative in both halves* (opposite of intent), token KL from the prior was ~0.0002–0.0004 nats, frozen-feature preactivation norms dominated task-context norms by 128–225×, and gradient cosine against an independent 64-trajectory reference improved with larger groups in only 3 of 6 cases — mixed evidence that ruled out "just use bigger batches" as a fix.

Sources: [idr_learning_diagnostic_2026-11-12.md](docs/experiments/idr_learning_diagnostic_2026-11-12.md#L17-L60), [idr_learning_diagnostic_2026-11-12.md](docs/experiments/idr_learning_diagnostic_2026-11-12.md#L196-L247)

**Stage 3 — Exact cached-IDR diagnosis (16 Nov).** Reusing actual cached states, the 408-leaf training bank, and the unchanged continuous reward, three bounded 400-update fits from the identical start separated the hypotheses: the exact teacher reached TV 0.185, expected TB 0.256, sampled TB 0.309 — and the algebraic witness reached 1.9e-6. Conclusion: target improves expected joint success 32.97% → 62.02%, representation is adequate, but the inherited update procedure is the failure; every TB update clips versus 0.5% of teacher updates.

Sources: [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L22-L62), [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L87-L98)

**Stage 4 — Update diagnosis and conditioning repair (16 Nov).** A first audit found 96.69% of input energy concentrated in the state-shared mean (pairwise cosine 0.9814) — a conditioning signature. Three optimizer arms under a fixed full-support proposal (clipped Adam TV 0.188, unclipped 0.214, L-BFGS 0.108) all failed the local gate; removing clipping alone was *worse*. The pre-specified repair was a **function-preserving SVD whitening**: with thin SVD `X = U diag(s) Vᵀ` over the 168 branching states, replace hidden weights `W` with `W P⁻¹` where `P = I + V diag(√N/s − 1) Vᵀ`, equalizing singular values on the observed row span without touching the target, parameter count, or labels.

> [!TIP]
> The whitening transform is label-blind and algebraically function-preserving, so the initial policy is unchanged (verified to TV 4.08e-6). Paired with L-BFGS it reached **mean TV 0.00163, worst prompt 0.00223**, learned from the TB loss itself — stronger than the witness, which merely proves existence. Folding trained weights back into an ordinary production head preserved the policy to TV 3.39e-6.

Sources: [idr_update_diagnosis_2026-11-16.md](docs/experiments/idr_update_diagnosis_2026-11-16.md#L23-L63), [idr_update_diagnosis_2026-11-16.md](docs/experiments/idr_update_diagnosis_2026-11-16.md#L82-L135)

**Stage 5 — Variance repair (16 Nov).** Conditioning fixed the deterministic full-batch fit; sampled TB remained. Gradient covariance attribution showed fresh draws contribute 25–64% of raw variance and replay 51–70% at fixed checkpoints, with 16-pair noise RMS 1.27–1.79 exceeding mean gradient norms 0.71–1.00. The repair is an SVRG-style control variate under a *fixed* proposal: every 20 updates compute a snapshot gradient `G_θ̃` on the full bank; each sampled update uses `ĝ = g_θ(B) − g_θ̃(B) + G_θ̃` — unbiased for the fixed-proposal gradient before clipping. Matched controls (identical sampled indices, no correction) failed at TV 0.115 while corrected fits passed all six seeds (development 0/1/2, confirmation 3/4/5) at TV ≈ 0.019–0.021 with joint-pass mass 61.6–61.7% versus the exact 62.02% target — with no checkpoint, seed, or threshold selected after viewing outcomes.

Sources: [idr_variance_repair_2026-11-16.md](docs/experiments/idr_variance_repair_2026-11-16.md#L16-L58), [idr_variance_repair_2026-11-16.md](docs/experiments/idr_variance_repair_2026-11-16.md#L60-L110)

## Interpretation Boundaries

The cascade's discipline is as much about what was *not* claimed as what was. Every diagnostic artifact carries explicit scope strings, and each post-hoc step (the capacity witness, the conditioning check) is labeled as such in the record rather than folded into the original protocol.

| Observed evidence | Permitted inference | Forbidden inference |
|---|---|---|
| Privileged exact fit passes TV gate | Architecture + budget can fit *this cache* | TB gate is satisfied; production is fixed |
| Algebraic witness fits to 1e-6 | Model class contains the solution | Optimizer can reach it; generalization to unseen states |
| Exact teacher fits, sampled TB doesn't | Stochastic estimation implicated on this task | SubTB/larger batches will fix full generation |
| Whitening + L-BFGS passes local gate | Conditioning is a tractable bottleneck on cached states | Correlated features are the sole cause of full-generation failure |
| 6-seed SVRG confirmation passes | Sampling-robust local repair on known bank | Bank covers the unrestricted generation target |

Two boundary statements from the record are worth internalizing. First, the locally masked prior used in all IDR diagnostics is *materially different* from original ProGen conditioned on the bank — global-conditioned success is near zero for five prompts — so finite-bank matching "must not be advertised as a validated full-generation target or a biological advance." Second, the bank's leaves are outcome-selected training examples with most residues forced, which is precisely why short branching trees cannot absorb all the blame for long-horizon failures. The recorded decision was accordingly conservative: **pause new full-length GPU experiments** until the learning procedure reliably fits this representable reference.

Sources: [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L13-L20), [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L100-L117), [idr_variance_repair_2026-11-16.md](docs/experiments/idr_variance_repair_2026-11-16.md#L112-L121)

## Running the Diagnostics

All diagnostics are CPU-only, single-threaded, and refuse to overwrite existing outputs; each run records input SHA-256 hashes and a source snapshot, so audits are reproducible and tamper-evident. The earlier exact-benchmark work established the same pattern with a two-arm controlled comparison (`scripts/diagnose_exact.sh`: original-rate vs lower-rate Adam at 10,000 updates) whose table of intermediate TVs is the template for later diagnostic reports.

| Entry point | Evidence class | Artifacts written |
|---|---|---|
| `diagnostics.fit_exact_conditionals` | Privileged fit | `progress.jsonl`, `diagnostics.json`, `head.pt`, `status.json` |
| `diagnostics.inspect_saved_fit` | Read-only audit | `audit.json`, `report.md`, `provenance.json` |
| `predictor_diagnostics.diagnose` | Read-only decomposition | `results.json`, `report.md` |
| `scripts/audit_idr_exact_capacity.py` | Algebraic witness | `capacity.json`, `provenance.json`, `status.json` |
| `scripts/diagnose_idr_updates_cpu.py` / `condition_idr_exact_cpu.py` | Optimizer + conditioning fits | Per-arm results + equivalence checks |
| `scripts/audit_idr_gradient_variance_cpu.py` / `fit_idr_variance_reduced_cpu.py` | Variance attribution; `--method plain\|svrg` | Fit metrics, gate outcomes |

Reproduction commands for the full cascade, including the SVRG confirmation seeds 3/4/5, are recorded verbatim in the experiment documents with `CUDA_VISIBLE_DEVICES=''` and pinned thread counts; verification suites (21 tests for the exact module, plus 5, 10, and 19 focused tests for the diagnostic stages) cover oracle reconstruction, gradient identities, budget accounting, source-weight immutability, and tamper rejection — the testing strategy is detailed in [Testing Strategy](22-testing-strategy), and artifact hash discipline in [Artifacts and Provenance Management](19-artifacts-and-provenance-management).

Sources: [diagnostics.py](src/stability_gfn/diagnostics.py#L90-L108), [exact_diagnostics_2026-10-14.md](docs/experiments/exact_diagnostics_2026-10-14.md#L93-L161), [idr_variance_repair_2026-11-16.md](docs/experiments/idr_variance_repair_2026-11-16.md#L122-L160), [idr_exact_diagnosis_2026-11-16.md](docs/experiments/idr_exact_diagnosis_2026-11-16.md#L120-L204)

## Where to Go Next

The cascade continues into interventions this page deliberately excludes: the sampled-conditioning transfer checks are covered alongside them in [Reward Noise and Split Robustness Studies](18-reward-noise-and-split-robustness-studies), and the objective-level alternatives (expected TB, SubTB) are treated in [Trajectory Balance Training Objective](7-trajectory-balance-training-objective) and [SubTB Credit Assignment](8-subtb-credit-assignment). If you need to replay any of these analyses without GPU access, see [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery).