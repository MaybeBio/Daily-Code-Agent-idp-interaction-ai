

This repository pairs a GPU-bound GFlowNet research program with a strict experimental governance system. Every real experiment — roughly forty of them over six weeks — follows the same contract: the question, comparators, data boundaries, seeds and pass/fail rules are written down and frozen *before* the GPU is touched, and the outcome is preserved verbatim, pass or fail. This page explains how that contract is expressed in the documentation layer, how the code enforces its guarantees, and how verification separates "the implementation is correct" from "the science worked." It deliberately stops at the mechanics of protocol discipline; the statistical and algorithmic content of the comparisons themselves belongs to [Matched GFN versus Supervised Comparison](15-matched-gfn-versus-supervised-comparison) and [Diagnostics and Capacity Studies](17-diagnostics-and-capacity-studies).

## Why the discipline exists: decisions accumulate as evidence

The protocol system grew out of the project's earliest decision record, which established the ground rules on day one: implement in one version only, gate GPU convergence and stability-model quality behind runs "the user must run, not results we can establish from toy CPU tests," and preserve failures instead of relaxing gates when an experiment misses its target. When the first exact-task experiment failed its gate, the response recorded in the decision log was to keep the failure, audit saved inputs on CPU without fitting, and design a bounded diagnostic — explicitly noting "Neither mean-score agreement nor completion status is a pass." That pattern — freeze the rule, execute, preserve the outcome, decide from evidence — repeats through the entire history and is what "protocol discipline" means here.

Sources: [decisions.md](docs/decisions.md#L1-L24), [decisions.md](docs/decisions.md#L134-L152)

## The protocol lifecycle

An experiment moves through a fixed lifecycle in which each stage produces an artifact that the next stage consumes. No stage is skipped, and no stage silently upgrades the claims of another: CPU tests establish implementation correctness, the preflight establishes input readiness, and only the user-run GPU stage establishes scientific results.

```mermaid
flowchart TD
    A["Question & motivation<br/>(evidence from prior records)"] --> B["Pre-registered protocol<br/>arms, seeds, screens, budgets"]
    B --> C["Implementation + focused CPU tests<br/>(tiny fixtures, CUDA never initialized)"]
    C --> D["Real-input preflight<br/>--check-only: no model/scorer execution"]
    D --> E["User-run GPU execution<br/>(fresh output dir, immutable artifacts)"]
    E --> F{"Generation sealed?"}
    F -- "scoring fails" --> G["Evaluation recovery<br/>fresh dir, CPU, no ProGen load"]
    F -- "complete" --> H["decision.json<br/>evaluated against predeclared screens"]
    G --> H
    H --> I["Completed results section<br/>+ verification audit (byte-for-byte)"]
    I --> J["status.md update<br/>next decision or explicit stop"]
    J --> A
```

Two properties of this loop are worth anchoring. First, the arrow from implementation back to a new question never bypasses the protocol stage — the experiment index states plainly that "New studies need explicit questions, comparators, data boundaries and decision rules before real execution." Second, termination is a first-class outcome: the current status ends with "No new GPU run is selected," making a deliberate stop a recorded decision rather than an absence of action.

Sources: [experiments/README.md](docs/experiments/README.md#L101-L104), [status.md](docs/status.md#L33-L36), [TEMPLATE.md](docs/experiments/TEMPLATE.md#L36-L41)

## One question, one record: the template contract

Every experiment lives in a dated markdown file under `docs/experiments/`, derived from a shared template. The template's five sections map directly onto the discipline rules, and the template instructs authors to "use only sections relevant" while never omitting the evidence-bearing ones.

| Template section | Discipline rule it encodes |
|---|---|
| Question and motivation | Cite primary evidence; distinguish established findings from hypotheses, engineering defaults and local derivations |
| Decision and rationale | Table of choices vs. alternatives; record splits, rewards, hyperparameters, seeds, budgets, baselines, stopping rules and outcome-access restrictions; link inherited settings instead of repeating them |
| Reproduction | Actual commands, config and artifact links; "clearly separate planned from executed work and synthetic checks from real experiments" |
| Results and interpretation | Compare against *declared* baselines; include negative results, uncertainty, duplicates and coverage; identify post-hoc analysis and protocol deviations |
| Next decision | What the evidence changed, what remains unresolved, and the specific test that follows — no housekeeping or status logs |

Sources: [TEMPLATE.md](docs/experiments/TEMPLATE.md#L6-L41)

The index in `docs/experiments/README.md` chains these records into a causal narrative: each entry names what completed, what the numbers were against which comparator, and which follow-up it motivated ("this motivated the bounded follow-up above"). The result is an append-only argument graph where a reader can walk from the current headline result back through every motivating experiment to the original failure records.

Sources: [experiments/README.md](docs/experiments/README.md#L3-L13), [experiments/README.md](docs/experiments/README.md#L74-L89)

## Pre-declared decision rules: screens before observation

The defining mechanism of the discipline is the pre-registered screen. A real protocol devotes a section literally titled "Decision before observing results" that fixes numeric thresholds — for example, "at least five percentage points over each of frozen-head TB and unchanged initialization," with disorder and uniqueness allowed to drop no more than five points — and states the aggregation rule in advance: "Confirmation passes only if both new repeats pass both screens... A favorable pooled average cannot override a failed repeat."

> [!TIP]
> The rule "a favorable pooled average cannot override a failed repeat" is the anti-Goodhart core of the whole system. Because screens are declared per-repeat before any data exists, no post-hoc aggregation, checkpoint selection or "best seed" narrative can manufacture a pass — the only degrees of freedom left after registration are the ones the protocol explicitly granted.

Screens are also scoped to their evidence class. The confirmation protocol explicitly states that its thresholds "retain the project's existing practical conventions, not a new power calculation or statistical significance claim," and that passing "checks training randomness, not unseen-prompt generalization, new properties or biological function." When a protocol fails its screen — as the success-bonus comparison did in all three repeats — the failure is recorded with the same precision as a pass, and the status page responds with a bounded next step rather than an automatic re-run.

Sources: [idr_lastblock_confirmation_2026-11-17.md](docs/experiments/idr_lastblock_confirmation_2026-11-17.md#L110-L138), [spec.md](spec.md#L139-L146), [status.md](docs/status.md#L23-L36)

## Matched arms and independent randomness

Protocols pin their comparisons mechanically. A representative protocol enumerates five evaluation arms in a table — plain ProGen, unchanged supervised head, saved continued supervision, frozen-head TB, last-block TB — each with a stated purpose ("isolate the gain from final-block adaptation under shared data"), and fixes exact sample budgets per arm and repeat (128 raw outputs per prompt and arm; 1,024 per arm; 10,240 across both repeats). Randomness is likewise tabulated: each repeat receives distinct, explicitly listed training/replay/evaluation seeds, streams are required to be distinct from each other and from the pilot, and evaluation draws are "generated after fitting and never consumed by training," with accidental overlaps counted as copies rather than successes.

| Mechanism | What it prevents |
|---|---|
| Shared initialization + arm table | Comparing a retrained method against a stale or differently-initialized baseline |
| Explicit per-repeat seed table | Accidental stream reuse between repeats, arms, or the motivating pilot |
| Training/evaluation draw separation | Evaluation "successes" that are memorized training tails |
| Union-based copy boundary shared by all arms | Denominator manipulation in noncopy metrics |
| Final-checkpoint-only, "no best-checkpoint selection" | Outcome-selected weights entering the reported numbers |

Sources: [idr_lastblock_confirmation_2026-11-17.md](docs/experiments/idr_lastblock_confirmation_2026-11-17.md#L31-L57), [idr_lastblock_confirmation_2026-11-17.md](docs/experiments/idr_lastblock_confirmation_2026-11-17.md#L79-L108)

## The evidence-hygiene vocabulary

A striking feature of the prose is a controlled vocabulary that classifies every number before it is interpreted. The template demands it; the protocols apply it consistently. For an intermediate reader, learning these distinctions is the fastest way to read any experiment record correctly.

| Distinction | Meaning in this repo |
|---|---|
| Planned vs. executed | Reproduction commands exist for completed runs, but are labeled "optional reproduction... not a selected next experiment" |
| Synthetic vs. real | CPU tests use "tiny random models and injected synthetic scorers"; they are "correctness checks, not real IDR experiments" |
| Exact vs. sampled | Exact conditional targets and finite-pool estimates are named as such; sampled quantities never masquerade as exact ones |
| Prospective vs. post-hoc | Screens evaluated on fresh data are prospective; analyses on saved pools are always labeled "post-hoc importance estimates, not trained GFN results" |
| Engineering screen vs. scientific claim | Validation gates (e.g., "validation MAE must beat a constant predictor") are engineering screens, "not proof of reliable design" |
| Development vs. holdout | Results on eight development prompts never become generalization claims |

Sources: [TEMPLATE.md](docs/experiments/TEMPLATE.md#L22-L34), [runbook.md](docs/runbook.md#L5-L7), [idr_lastblock_confirmation_2026-11-17.md](docs/experiments/idr_lastblock_confirmation_2026-11-17.md#L161-L166), [decisions.md](docs/decisions.md#L91-L93), [status.md](docs/status.md#L183-L189)

## Execution boundaries: who runs what

The division of labor is explicit and enforced by scripts. Real GPU experiments are user-run: the user inspects `nvidia-smi`, exports `CUDA_VISIBLE_DEVICES`, and the launcher preserves that variable — "The launcher preserves that variable and does not choose GPUs or submit jobs. This keeps resource allocation under user control." Development work stays on CPU by construction: the test script sets `CUDA_VISIBLE_DEVICES=""` with the comment "Never expose server GPUs to development tests," and pins `OMP_NUM_THREADS=1` for deterministic replay.

| Activity | Runner | Guard |
|---|---|---|
| Training/generation/scoring on GPU | User | `CUDA_VISIBLE_DEVICES` chosen manually; launcher preserves it |
| Unit + integration tests | Agent/dev | `CUDA_VISIBLE_DEVICES=""`, single thread |
| `--check-only` preflight | Agent/dev | Read-only input validation, "without running a model or scorer" |
| Evaluation recovery | User | Runs disorder scoring on saved sequences only; "does not resume training or launch ProGen generation" |
| Saved-run replay/audit | Agent/dev | CPU, frozen inputs, no ProGen inference |

Sources: [scripts/run.sh](scripts/run.sh#L1-L10), [scripts/test_cpu.sh](scripts/test_cpu.sh#L1-L9), [decisions.md](docs/decisions.md#L128-L133), [runbook.md](docs/runbook.md#L26-L40), [runbook.md](docs/runbook.md#L119-L131)

The runbook reinforces the boundary narratively: every command block for a finished experiment is framed as reproduction in a fresh directory, and each section states what the command will and will not do — including storage-failure postmortems ("The initial attempt failed at update 100 when scratch storage was full") so that rerun hygiene is part of the record.

Sources: [runbook.md](docs/runbook.md#L86-L117)

## Code-enforced immutability and provenance

Several protocol rules are enforced in code rather than by convention. The artifacts module's `new_run` creates output directories with `exist_ok=False` — "Refuse reuse, preserving both successful and failed experiments" — so a rerun cannot overwrite evidence. JSON artifacts are written atomically (temporary file plus `replace`), so a crash cannot leave a half-written `metrics.json`, and non-finite values are rejected outright. Checksums are streamed over file contents to hash large model weights, and generation manifests are pinned by hash in protocols (e.g., the confirmation protocol pins the pilot's manifest to a specific SHA-256).

> [!TIP]
> Notice that `write_json` uses `allow_nan=False`: the immutability design extends to numeric honesty. A NaN produced by a diverging run cannot silently enter `metrics.json` and later be averaged away — it fails at write time, forcing the protocol to record the failure as a failure.

Sources: [artifacts.py](src/stability_gfn/artifacts.py#L10-L40), [idr_lastblock_confirmation_2026-11-17.md](docs/experiments/idr_lastblock_confirmation_2026-11-17.md#L39-L43)

The CLI mirrors this structure: every experiment is its own subcommand with an explicit `--output`, an optional `--check-only` mode, and paired `evaluate-*` recovery commands that "evaluate saved checkpoints without retraining or loading ProGen." Under the hood, each protocol maps to a dedicated module triplet (`*_data.py`, `*_experiment.py`, `*_evaluation.py`) in `src/stability_gfn/idr/`, so a protocol's fixed behavior is inspectable in one place and never mutated after completion — decisions.md records that "completed run files and pinned training modules are not edited."

Sources: [__main__.py](src/stability_gfn/__main__.py#L17-L46), [idr_lastblock_confirmation_2026-11-17.md](docs/experiments/idr_lastblock_confirmation_2026-11-17.md#L75-L77)

## Verification: correctness is not evidence

Before any real run, the protocol must pass two CPU gates: a focused test suite (e.g., 32 focused tests for the success-bonus experiment, verifying shared examples, normalizer initialization, corruption rejection, atomic-write failure semantics and byte-for-byte recovery) and a real-input preflight that "validates protected source artifacts and declares three repeats, 1,600 updates per arm and 9,216 final outputs, without running ProGen or a scorer." After a run completes, a *separate* audit class re-verifies the outputs: cached-array scripts reproduce result files byte-for-byte from saved predictions, and independent arithmetic audits recompute success, copy and distinctness counts from raw saved sequences.

The verification log is as disciplined about its own limits as the protocols are about theirs: "These are correctness checks, not evidence that the bonus improves generation... These checks verify recorded computational evidence, not biological validity or independent statistical replication." This is the vocabulary discipline applied to the tooling itself.

Sources: [verification.md](docs/verification.md#L1-L23), [verification.md](docs/verification.md#L38-L57)

```mermaid
flowchart LR
    subgraph Docs["Documentation layer"]
        T["TEMPLATE.md"] --> ER["Experiment record<br/>protocol + results"]
        ER <--> D["decisions.md"]
        ER --> V["verification.md"]
        ER --> R["runbook.md"]
        D --> S["status.md"]
        ER --> IX["experiments/README.md"]
        S --> IX
    end
    subgraph Code["Code layer"]
        C["configs/*.json"] --> M["idr/*_experiment.py"]
        M --> CLI["CLI subcommand + --check-only"]
        CLI --> A["artifacts.py: immutable dirs,<br/>atomic writes, hashes"]
    end
    V -. "gates" .-> CLI
    R -. "reproduces" .-> CLI
    A -. "seals" .-> ER
```

The two layers interlock: documentation defines what *should* happen, code enforces what *can* happen (fresh directories, atomic writes, check-only preflight, recovery-only scoring), and verification closes the loop by reproducing recorded evidence from sealed inputs.

## Where a reader should start

To see the full discipline applied to a single, complete experiment, read the confirmation record end-to-end — question, pinned seeds, five-arm table, pre-declared screens, artifacts, and results with per-repeat outcomes. To see how the resulting evidence feeds strategy, read the current status and decision log. For the mechanics that support this page, continue to [Artifacts and Provenance Management](19-artifacts-and-provenance-management) and [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery); for the test and configuration layers behind the preflight gates, see [Testing Strategy](22-testing-strategy) and [Configuration Reference](23-configuration-reference).
