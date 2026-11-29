

This page summarizes where the **progen-gflownets-v1** project stands today and what its completed experiments have actually established. The repository trains a small **GFlowNet (GFN)** head to steer the frozen **ProGen2** protein language model toward desired sequence properties. The project has moved through two research phases — a stability-guidance phase and the current IDR (intrinsically disordered region) guidance phase — and this page condenses the findings of both into beginner-friendly summaries, with every number traced to its source record. For the underlying methods, continue to [Architecture Overview](5-architecture-overview); for execution details, see [Command-Line Interface Reference](4-command-line-interface-reference).

Sources: [README.md](/README.md#L1-L20), [docs/status.md](/docs/status.md#L1-L7)

## Project at a Glance

The research proceeded in three recognizable eras, each closed by an explicit decision rather than by fading out. The standalone era (before this repository) validated the ingredients separately; the stability phase proved the local sampling machinery works and exposed reward quality as the bottleneck; the current IDR phase tests whether GFlowNets beat matched supervised fine-tuning on a property-guidance task.

```mermaid
timeline
    title Research phases of progen-gflownets-v1
    section Standalone era (test workspace)
        ProGen2-medium generation baseline : Quality issues found (repeats, empty sequences)
        TF-Bind-8 GFlowNet pipeline : Works, beats random, no full paper reproduction
    section Stability phase (Oct - early Nov 2026)
        Exact toy gate passes : TV below 0.05 on all 3 seeds
        Biological pilot + reward studies : GFN fits targets exactly; reward errors limit utility
        Multi-protein predictor fails gate : No reliable cross-protein reward promoted
    section IDR phase (12 - 19 Nov 2026)
        Pivot decision (2026-11-12) : Stability branch closed, IDR charge task opened
        Diagnostics, TB vs SubTB, reward audit : Weak steering, better reward adopted
        GFN vs supervised comparisons : Substantial GFN advantage NOT established
```

Every experiment is pre-registered with acceptance screens *before* the GPU run, and negative outcomes are kept and documented rather than retried until something passes. This discipline is visible throughout the decision record.

Sources: [docs/prior_results.md](/docs/prior_results.md#L1-L57), [docs/decisions.md](/docs/decisions.md#L501-L551), [docs/status.md](/docs/status.md#L409-L421)

## Where the Project Stands Today (19 November 2026)

The most recent experiment, the **ninefold success-bonus comparison**, is complete and its pre-declared verdict is negative for GFlowNets. Three paired training repeats gave both methods — GFN trajectory balance and reward-weighted supervised learning — identical rewards, the same adaptable layers, initialization, and 1,600-update budget. The headline numbers, pooled over 3,072 generated outputs per method:

| Measurement (pooled) | GFN | Weighted supervised |
|---|---:|---:|
| Joint charge + predicted-disorder success | 38.87% | 44.43% |
| Success excluding exact training copies | 38.87% | 38.83% |
| Distinct successful non-copy tails | 1,194 | 1,193 |
| Predicted-disorder pass | 93.16% | 89.16% |
| Overall unique-tail fraction | 98.96% | 94.60% |
| Plain ProGen joint success (reference) | — | 2.02% |

**All three repeats fail the substantial-GFN-advantage screen**: supervision wins raw success in every repeat, and its advantage over GFN almost disappears once exact training copies are excluded (38.83% vs 38.87%). GFN keeps better diversity and disorder metrics, but the team explicitly declined to swap in those favorable metrics after seeing the outcome. The recorded decision is to keep the 1,600-update budget, keep supervised learning as a required comparator, and select at most one new intervention after reviewing learning/coverage evidence — no automatic reward or step increases. Both methods remain far above plain ProGen's 2.02%, so guidance clearly works; the open question is whether the GFN objective is *substantially better* than fine-tuning, which remains unproven.

Sources: [docs/status.md](/docs/status.md#L8-L37), [docs/experiments/idr_success_bonus_2026-11-19.md](/docs/experiments/idr_success_bonus_2026-11-19.md#L163-L200), [README.md](/README.md#L8-L15)

> [!TIP]
> The reward used here is `success_bonus_v1`: log R = log p₀(x) − 2.5·V(x) + log(9)·𝟙_A(x), where V sums normalized charge/disorder violations and A marks a full joint pass. The docs are careful to note that a ninefold *reward weight* is not a ninefold *generation probability* — a distinction beginners often miss when reading GFN papers.

## Key Finding 1: The Local Sampling Machinery Works

The stability phase established that a frozen-backbone GFlowNet can match a fixed target distribution almost exactly on finite, enumerable tasks. The 20,000-update exact (toy) experiment passed the engineering gate on all three seeds with final total-variation distances of 0.040901 / 0.046860 / 0.044724, unlocking the first biological run. Follow-up sampler studies kept that accuracy at scale: across nine grouped-support fits on held-out mutation positions, the maximum final TV was 0.001972, and ridge-reward GFNs matched their targets to within ~0.0004–0.0014 TV while raising expected measured stability from 4.28005 (ProGen) to 4.31953 kcal/mol — essentially the ridge target value of 4.31965.

The first biological pilot (1O6X parent, 204 held-out single-substitution candidates) is preserved as an end-to-end implementation result: the GFN matched its predicted-reward target closely, but that target itself slightly *lowered* mean measured stability. The conclusion drawn was precise: accurate target matching does not make the predictor's ranking correct — fitting was never the problem.

Sources: [docs/status.md](/docs/status.md#L204-L221), [docs/status.md](/docs/status.md#L239-L255), [docs/status.md](/docs/status.md#L299-L312), [docs/decisions.md](/docs/decisions.md#L204-L226)

## Key Finding 2: Reward Quality Is the Bottleneck

A chain of controlled studies showed that reward errors — not optimization failures — limit biological utility:

- **Predictor/reward study** (27 predictor conditions, 216 exact target evaluations): ridge and MLP predictors have comparable full-data RMSE (~0.52–0.53 at 950 examples), yet their exact targets move measured stability in *opposite* directions. Errors on a few high-probability variants dominate guidance utility even when global accuracy looks fine.
- **Reward-noise study** (18 fits, 5 h): every GFN matched its noisy target (max TV 0.000504), yet one higher-noise realization fell *below* the unguided ProGen baseline. Accurate fitting of a bad target yields bad biology.
- **Split robustness and position holdout**: target gains persist across resplits, but the original ridge-over-MLP advantage does not generalize (MLP better on 2 of 3 splits), and on one split even the best target reached reference stability only 24.82% of the time.
- **Multi-protein benchmark** (64 parents): all learned predictors failed the validation gate (worse RMSE than a constant baseline), and stronger regularization (penalty 10⁶) fixed error metrics but *reversed* candidate-selection lift (+0.29 → −0.30 kcal/mol). Expanding training coverage to 86 parents did not close the gap. No cross-protein reward was promoted.

This evidence base directly motivated the pivot: the demonstrated bottleneck was reward quality and cross-protein prediction, not the GFN mechanism.

Sources: [docs/status.md](/docs/status.md#L223-L237), [docs/status.md](/docs/status.md#L257-L283), [docs/status.md](/docs/status.md#L314-L378), [docs/status.md](/docs/status.md#L380-L407)

## Key Finding 3: The Pivot to IDR Guidance

On 12 November 2026, the stability branch was deliberately closed. The recorded rationale: the central problem is *guiding an evolutionary sequence prior with a reliable property reward*, and building a general cross-protein stability predictor had become a separate research problem obscuring the guidance question. Importantly, the pivot record also preserves what the evidence did **not** show — terminal-reward GFlowNets are not inherently unable to optimize stability, and long-range credit assignment is a plausible difficulty rather than a diagnosed failure.

The new task was chosen for its *exact, transparent* scoring: a local **charge profile** on isolated 64-residue IDR tails (with fixed 16-residue natural prefixes), where the reward arithmetic is exact by construction, removing fitted-reward error from the first question. Disorder prediction (metapredict V3, with V2 as sensitivity-only) entered evaluation and later the reward itself. The historical stability specification and results remain preserved as completed groundwork.

Sources: [docs/decisions.md](/docs/decisions.md#L501-L551), [spec.md](/spec.md#L13-L74)

## Key Finding 4: The IDR Phase Learned Where Steering Struggles

The IDR experiment history (12–17 November) is a systematic diagnosis sequence, each step triggering the next:

| Experiment | Outcome | Interpretation |
|---|---|---|
| Frozen-ProGen baseline (2 min 58 s) | Prompted continuations pass disorder screen 65.1% vs 28.6% unprompted | Prompting is a useful starting prior; RPB1 prompt shows motif-repetition caveats |
| Charge pilot (74 min) | GFN and prior both pass charge on only 5.2% of outputs | Charge steering was **not** meaningfully learned |
| Checkpoint/tiny-CPU diagnosis | No missing-gradient, reward-sign, or token-alignment bug found | Weak/noisy policy learning is the leading explanation |
| Real-state learning diagnostic (4 min 46 s) | All heads push charge negative instead of learning opposing directions | Frozen-feature signals dominate the head's preactivation |
| Direct-context comparison (2 h 13 min) | 100-parameter route learns the right sign, small absolute effect | Context sensitivity is learnable but tiny at this scale |
| Branch-rate follow-up (1 h 5 min) | Higher rate improves charge in all 3 seeds (23/384 vs 20/384 ProGen) | Gain over ProGen is only ~3 extra passes — development evidence only |
| TB vs SubTB (4 h 52 min) | TB 127/66 vs SubTB 79/42 vs ProGen 65/28 (out of 1,536) | TB wins both endpoints in every seed; **SubTB fails its practical screen** |
| Reward audit | Failing sequences had *better* smooth charge scores than passing ones in 21/24 groups; disorder absent from objective | Led to the `joint_acceptance_v1` acceptance-style reward |
| Acceptance comparison (800 updates) | Fails the predeclared 5-point joint-gain screen | Reward fix alone did not establish a GFN advantage |

Two structural lessons stand out for beginners: first, the earlier 1,600-vs-800 update-budget study raised mean joint success from 29.39% to 32.62% but missed its own five-point gain rule — 1,600 was retained as a working budget, not declared optimal. Second, the reward was redesigned from a smooth charge score to a full-credit acceptance bonus because *better learning does not guarantee acceptable outputs* when the target's own attainable success rate is low (saved-pool importance estimates suggested only ~24.6% charge / 11.3% joint success under the old target, versus ~49.2% / 47.9% under the new one).

Sources: [docs/status.md](/docs/status.md#L84-L202), [spec.md](/spec.md#L150-L186)

## Key Finding 5: GFN versus Supervised — the Central Open Question

The project's stated methodological goal is a **substantial, reproducible advantage over matched fine-tuning** — beating plain ProGen is explicitly insufficient. Two matched comparisons addressed it directly:

| Comparison | GFN joint success | Supervised joint success | Noncopy comparison | Screen result |
|---|---:|---:|---|---|
| Objective comparison (2 repeats, 18 Nov) | 31.35% mean | 40.92% mean | 33.94% vs 31.35% after copy exclusion | GFN advantage fails |
| Success-bonus comparison (3 repeats, 19 Nov) | 38.87% pooled | 44.43% pooled | 38.83% vs 38.87% after copy exclusion | GFN advantage fails in all 3 repeats |

The pattern is consistent: supervision's raw-success edge comes largely from reproducing exact training copies (172 and 143 supervised copy draws respectively, all under the RPB1 prefix for the earlier run), while GFN retains higher disorder-pass and uniqueness. Both methods share generated data, so the comparisons are coupled rather than two independent pipelines, and the docs state that noncopy yield near-ties do not establish statistical equivalence either.

Sources: [docs/status.md](/docs/status.md#L38-L83), [docs/experiments/idr_success_bonus_2026-11-19.md](/docs/experiments/idr_success_bonus_2026-11-19.md#L103-L140), [spec.md](/spec.md#L18-L41)

> [!TIP]
> Note the experimental design principle here: acceptance screens (e.g., "at least 10 points raw joint gain, strictly more distinct noncopy successes, ≤5 points quality loss") were declared *before* running, and the team refused to substitute favorable diversity metrics after seeing negative raw results. This pre-registration habit is what makes the negative findings trustworthy.

## Established versus Unestablished

| Claim | Status |
|---|---|
| Frozen-backbone GFN matches finite targets accurately | **Established** (TV < 0.05 exact gate; ≤0.002 on later fits) |
| Reward errors can dominate biological utility despite exact fitting | **Established** (noise, predictor, and split studies) |
| GFN and supervised training both steer IDR generation far above plain ProGen | **Established** (2.02% prior vs ~39–44%) |
| Substantial GFN advantage over matched supervised fine-tuning | **Not established** (both comparisons fail pre-declared screens) |
| Cross-protein stability predictor as a generation reward | **Closed** (validation gate failed; pivot decision) |
| Biological function, external novelty, unseen-prefix generalization | **Unestablished** (noncopy ≠ biological novelty; V2 disorder is sensitivity only) |
| Broader IDP properties, external methods (e.g., IDiom), full-protein insertion behavior | **Deferred** (benchmark roadmap context only) |

The "evaluation boundaries" section is worth internalizing: all original labels have been inspected, so any re-analysis on them is development evidence, never fresh confirmation — full-data ridge seeds share training data and are not independent replication.

Sources: [docs/status.md](/docs/status.md#L409-L428), [spec.md](/spec.md#L1-L16), [docs/status.md](/docs/status.md#L78-L83)

## How to Read Further

If you want to continue from here, the natural progression is:

1. **[Command-Line Interface Reference](4-command-line-interface-reference)** — run the CPU-only test suite (`scripts/test_cpu.sh`) and reproduce completed results without GPU access.
2. **[Architecture Overview](5-architecture-overview)** — how the frozen ProGen2 backbone, prefix feature cache, guidance head, and trajectory-balance learner fit together.
3. **[Trajectory Balance Training Objective](7-trajectory-balance-training-objective)** and **[SubTB Credit Assignment](8-subtb-credit-assignment)** — why TB won the matched SubTB comparison.
4. **[Prior-Times-Property Reward Formulation](11-prior-times-property-reward-formulation)** and **[IDR Reward Contract Evolution](13-idr-reward-contract-evolution)** — the reward designs behind findings 2 and 4.
5. **[Matched GFN versus Supervised Comparison](15-matched-gfn-versus-supervised-comparison)** and **[Experiment Protocol Discipline](16-experiment-protocol-discipline)** — the methodology behind finding 5.
6. **[Artifacts and Provenance Management](19-artifacts-and-provenance-management)** and **[CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery)** — how every number above can be re-verified offline.
