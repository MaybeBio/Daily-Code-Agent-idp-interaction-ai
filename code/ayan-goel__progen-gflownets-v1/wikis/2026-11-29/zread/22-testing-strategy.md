

The testing strategy in this repository is engineered around one governing constraint: **development tests must never touch a GPU, a real pretrained model, or a real disorder scorer**. The ~60-file suite therefore inverts the usual integration-test problem — instead of mocking the system under test with fakes, it executes the *real production code* against a miniature seeded backbone and deterministic scorer stubs, while a layer of guard patches makes any accidental real-model execution fail loudly. Correctness evidence is then codified per experiment into a three-artifact verification protocol that explicitly separates implementation readiness from scientific validation. This page documents that architecture, its conventions, and how to operate within it.

Sources: [test_cpu.sh](/scripts/test_cpu.sh#L1-L9), [verification.md](/docs/verification.md#L79-L110)

## The CPU-First Execution Contract

The single entry point for running tests is `scripts/test_cpu.sh`, whose header comment states the invariant directly: *"Never expose server GPUs to development tests."* The script exports `CUDA_VISIBLE_DEVICES=""` (CUDA uninitialized), pins `OMP_NUM_THREADS=1` for single-thread determinism, and invokes `python -m unittest discover -s tests -v` through the project's pinned `.venv`. This makes the entire suite runnable on any CPU-only machine in minutes rather than hours, and eliminates thread-scheduling nondeterminism from test outcomes.

A subtle dual-compatibility decision sits in `pyproject.toml`: pytest is fully configured (`testpaths = ["tests"]`, `pythonpath = ["src"]`), yet the canonical runner is `unittest discover`. The consequence is a hard style constraint — every test must be written as a plain `unittest.TestCase` with no pytest fixtures, markers, or parametrization. Tests do set `torch.set_num_threads(1)` in `setUpClass` as a belt-and-braces complement to the shell-level `OMP_NUM_THREADS` export, so determinism holds regardless of how the suite is launched.

Sources: [test_cpu.sh](/scripts/test_cpu.sh#L1-L9), [pyproject.toml](/pyproject.toml#L22-L24), [test_idr_success_bonus.py](/tests/test_idr_success_bonus.py#L27-L30), [test_idr_budget_data.py](/tests/test_idr_budget_data.py#L56-L59)

## Suite Organization: Core Modules and Experiment Layering

The suite divides into two taxonomies. Core generative-stack modules get one test file per module (`test_backbone.py`, `test_environment.py`, `test_scorer.py`, `test_pipeline.py`, `test_training_schedule.py`, and so on), covering token alignment, finite environments, zero-head identities, normalization, metrics, trajectory balance, and end-to-end synthetic CPU runs. The IDR research track uses a layered suffix convention that mirrors the experiment module decomposition in `src/stability_gfn/idr/`:

| Suffix pattern | Layer under test | Typical content | Representative file |
|---|---|---|---|
| `test_idr_<experiment>.py` | Integration | Tiny three-repeat end-to-end run, recovery | `test_idr_success_bonus.py` |
| `test_idr_<experiment>_data.py` | Input contract | Lineage hashes, schedules, config validation | `test_idr_budget_data.py` |
| `test_idr_<experiment>_evaluation.py` | Scoring replay | Sealed evaluation recovery, summary parity | `test_idr_budget_evaluation.py` |
| `test_idr_<experiment>_training.py` | Optimization | Matched batches, update mechanics | `test_idr_lastblock_training.py` |
| `test_idr_<experiment>_reward.py` | Reward math | Reward definitions and version gates | `test_idr_acceptance_reward.py` |

A distinctive pattern in this suite is **cross-module fixture import**: test files import fixture builders from sibling test modules (`from test_idr_replay import fixture_predictor`, `from test_idr_success_bonus_data import success_bonus_fixture`, `from test_idr_charge import configuration`). There is no `conftest.py` or shared fixtures package — the fixture library *is* the test directory, and dependencies between experiment layers are expressed through these imports.

Sources: [verification.md](/docs/verification.md#L86-L88), [test_idr_success_bonus.py](/tests/test_idr_success_bonus.py#L12-L13), [test_idr_budget_data.py](/tests/test_idr_budget_data.py#L12-L13), [test_idr_replay.py](/tests/test_idr_replay.py#L13)

## The Tiny-Fixture Architecture

The load-bearing decision of the whole strategy is `FrozenProGen.tiny(seed)`: it instantiates the **real** `ProGenForCausalLM` implementation with a miniature configuration (vocab 32, 128 positions, 64 embedding dim, 2 layers, 8 heads, rotary dim 8) and seeded random weights drawn inside `torch.random.fork_rng`. Tests therefore exercise genuine tokenization, rotary attention, forward passes, and the frozen-evaluation-mode contract — just at 1/1000th scale. This is deliberate: docstring language like *"using the real ProGen implementation, not weights"* encodes the philosophy that implementation code paths matter more than learned behavior in tests.

> [!TIP]
> Because `tiny()` uses the real model class, any refactor that changes backbone semantics (e.g., prefix encoding, boundary-token handling) breaks tests immediately. The fixture is a behavioral contract, not just a performance shortcut.

The scorer side mirrors this: `fixture_predictor(sequences, version)` returns deterministic constant disorder scores (`0.9` for V3, `0.85` otherwise) with the docstring *"Known deterministic scores, never execute metapredict."* Fixtures compose in chains — `budget_fixture` calls `confirmation_fixture`, which builds on replay-layer fixtures — each stage executing a real tiny experiment to produce **real artifact formats** (manifests with SHA-256 hashes, config JSON, JSONL outputs) rather than synthetic stand-ins. Every fixture writes `"fixture": true` into provenance and status files, so downstream code can assert it is operating on synthetic data.

```mermaid
flowchart TB
    subgraph R["Execution Layer"]
        SH["scripts/test_cpu.sh<br/>CUDA_VISIBLE_DEVICES=''" · "OMP_NUM_THREADS=1"]
        DISC["unittest discover (pytest-compatible)"]
        SH --> DISC
    end
    subgraph F["Tiny-Fixture Layer"]
        TINY["FrozenProGen.tiny(seed)<br/>real ProGen code · 2 layers · 64-dim"]
        PRED["fixture_predictor<br/>deterministic 0.9/0.85 scores"]
        CHAIN["Chained builders<br/>budget → confirmation → replay → charge<br/>real artifact formats, fixture: true"]
        TINY --> CHAIN
        PRED --> CHAIN
    end
    subgraph G["Guard Layer"]
        G1["from_checkpoint → AssertionError"]
        G2["metapredict.predict_disorder → AssertionError"]
        G3["torch.cuda.is_initialized() must be False"]
    end
    subgraph P["Production Code Under Test"]
        EXP["idr/*_experiment modules"]
        PIPE["pipeline.run_experiment(smoke=True)"]
        EVAL["evaluation replay (byte parity)"]
    end
    DISC --> F
    DISC --> G
    F --> P
    P --> EVAL
```

Sources: [backbone.py](/src/stability_gfn/backbone.py#L50-L67), [test_idr_replay.py](/tests/test_idr_replay.py#L33-L38), [test_idr_budget_data.py](/tests/test_idr_budget_data.py#L25-L38), [test_idr_replay.py](/tests/test_idr_replay.py#L71-L75)

## Guard Patterns: Making Real Execution Fail Loudly

Tiny fixtures alone cannot prevent the real disaster scenario — a test change that accidentally triggers a checkpoint load or a scorer download on a shared server. The suite therefore patches the real entry points with `AssertionError` side effects, converting silent potential hangs into immediate, attributable failures:

| Guard | Mechanism | Effect if triggered |
|---|---|---|
| Real backbone blocked | `patch.object(FrozenProGen, "from_checkpoint", side_effect=AssertionError("No real ProGen construction"))` | Loud test failure at the call site |
| Real scorer blocked | `patch("metapredict.predict_disorder", side_effect=AssertionError("No real disorder scorer execution"))` | Loud test failure at the call site |
| Accidental real CPU run | `run_experiment(..., smoke=False)` without writable real outputs raises `ValueError`; invalid beta raises `ValueError` via `validate_config` | `test_real_cpu_experiments_are_not_accidental` codifies both |
| CUDA guard | `self.assertFalse(torch.cuda.is_initialized())` after pipeline runs | Test failure if anything touched CUDA |
| Output-directory protection | Second `run_experiment` on the same path raises `FileExistsError` | Prevents clobbering completed runs |

The CUDA assertion appears inside the end-to-end smoke tests themselves, not just as a shell-level guarantee — so even a test invoked *outside* `test_cpu.sh` verifies no GPU was initialized. This defense-in-depth layering (shell export → fixture stubs → patch guards → in-test assertions) is what allows research code with heavyweight dependencies to be tested with complete confidence on a laptop.

> [!TIP]
> When writing a new experiment test, copy the guard-patch block from an existing file (e.g., `test_idr_success_bonus.py` lines 85–96) *before* adding assertions. The guards must be active while fixtures execute, because fixture builders themselves call the experiment entry points.

Sources: [test_idr_success_bonus.py](/tests/test_idr_success_bonus.py#L85-L96), [test_idr_budget_data.py](/tests/test_idr_budget_data.py#L62-L67), [test_pipeline.py](/tests/test_pipeline.py#L87-L93), [test_pipeline.py](/tests/test_pipeline.py#L44)

## Failure Injection and Recovery Testing

Beyond happy paths, the suite verifies durability contracts by injecting failures. The canonical example is `test_failed_atomic_write_preserves_previous_checkpoint`: it pre-writes a checkpoint file, patches `torch.save` with a function that writes partial replacement bytes and then raises `OSError`, and asserts afterward that the file still contains the exact original bytes. This verifies the atomic-write discipline that protects real 1,600-update training runs from disk-full failures — a scenario that actually occurred during the 1,600-update experiment (recorded in the runbook).

Recovery is tested symmetrically: the verification records document that *"source-independent recovery reproduces five scientific output files byte-for-byte"*, and integration tests remove ancestor folders and recover identical scientific JSON outputs from sealed generation artifacts. The complementary half — corruption rejection — asserts that saved-data checks refuse corrupted reward metadata, labels, checkpoints, and evaluation records, so a damaged artifact cannot silently pass as valid.

Sources: [test_idr_success_bonus.py](/tests/test_idr_success_bonus.py#L32-L57), [verification.md](/docs/verification.md#L9-L19), [runbook.md](/docs/runbook.md#L101-L104)

## Determinism, Replay Parity, and Semantic-vs-Hash Guards

The suite's determinism tests exploit the pipeline's own replay machinery: after a smoke run, `evaluate_run` re-scores the sealed generation into a fresh directory, and the test asserts the evaluation summary is **exactly equal** (`assertEqual(original, repeated)`) — JSON byte parity, not approximate tolerance. Scheduled-training tests additionally verify the persisted update schedule hits exactly the expected checkpoint steps (`[0, 1, 10, 16, 17, 20]`) with the expected learning-rate transitions (`0.001 → 0.0001`).

One of the most sophisticated patterns is the `repin()` helper in `test_idr_budget_data.py`, whose docstring explains its purpose: *"Re-pin synthetic hashes to exercise semantic guards rather than hash guards."* Because fixtures produce real manifest formats with SHA-256 lineages, a naive test could pass merely by checking hashes against themselves. By recomputing and re-pinning the synthetic hashes, the test forces validation through the *semantic* code path (config parsing, plan construction) rather than the hash-comparison shortcut — distinguishing "the guard logic is correct" from "the hashes match."

Sources: [test_pipeline.py](/tests/test_pipeline.py#L22-L52), [test_pipeline.py](/tests/test_pipeline.py#L54-L85), [test_idr_budget_data.py](/tests/test_idr_budget_data.py#L41-L53)

## Smoke Mode: Testing the Production Pipeline In Place

Rather than maintaining a parallel lightweight pipeline for tests, `pipeline.run_experiment` accepts a `smoke=True` flag that shrinks budgets while running the identical code path. The smoke contract is precise: status must report `"smoke_complete"`, the scientific `gate.json` must report `"passed": false` (a smoke run may never certify a scientific gate), and the `FileExistsError` rerun protection must still hold. This gives the suite true end-to-end coverage — data preparation, training loop, generation, scoring, metrics, and report writing — in production code, on a tiny backbone, in seconds.

The same machinery supports the `--check-only` CLI preflight mode, which validates protected source artifacts and declares planned budgets (repeats, updates, output counts) *without* running ProGen or a scorer — the same boundary the test guards enforce, applied at the command-line boundary.

Sources: [test_pipeline.py](/tests/test_pipeline.py#L22-L31), [test_pipeline.py](/tests/test_pipeline.py#L54-L85), [runbook.md](/docs/runbook.md#L26-L30)

## The Three-Artifact Verification Protocol

Testing in this repository extends beyond the test suite into a documentation protocol. Each experiment records three coupled artifacts: (1) a focused CPU **test transcript** (`docs/verification/<experiment>-tests-<date>.txt`), (2) a machine-readable **real-input preflight** record (`*-preflight-<date>.json`) validating pinned hashes and split reconstruction on real data without model execution, and (3) a narrative entry in `docs/verification.md` describing exactly what was checked and — critically — what was not. The index in `docs/verification/README.md` links every transcript and preflight, and completed-run audits add reconstruction scripts whose JSON outputs reproduce scientific files byte-for-byte from cached arrays.

| Artifact | Path pattern | Purpose |
|---|---|---|
| Test transcript | `docs/verification/*-tests-YYYY-MM-DD.txt` | Verbose unittest output as evidence of pass counts |
| Real-input preflight | `docs/verification/*-preflight-YYYY-MM-DD.json` | Real-data hash/split/checkpoint validation, no model execution |
| Verification narrative | `docs/verification.md` | Scope statement + explicit epistemic limits |
| Evidence index | `docs/verification/README.md` | Machine-readable links to all records |
| Result audit | `docs/verification/*-results-*.json` + scripts | Byte-for-byte reconstruction of completed runs |

The protocol enforces two disciplines worth internalizing. First, a **count ledger**: verification entries record cumulative suite size as it grows — 26 retained tests at the reset, then 28, 30, 33, 37, 40, 43, 47, and 85 — with each new experiment adding a focused subset counted separately. Second, **explicit epistemic boundaries**, stated in near-identical language across every entry: *"These are correctness checks, not evidence that the bonus improves generation"*, and the index's closing rule: *"a CPU smoke test is not a scientific validation."* The experiment template's Reproduction section operationalizes this by requiring protocol authors to *"clearly separate planned from executed work and synthetic checks from real experiments."*

```mermaid
flowchart LR
    A["Focused CPU tests<br/>tiny fixtures + guards"] --> B["verification/*-tests.txt<br/>transcript"]
    C["Real-input preflight<br/>--check-only, hashes only"] --> D["verification/*-preflight.json"]
    B --> E["docs/verification.md<br/>narrative + scope limits"]
    D --> E
    E --> F["docs/experiments/*.md<br/>Reproduction section"]
    G["Completed run"] --> H["Reconstruction script + JSON<br/>byte-for-byte audit"]
    H --> E
```

Sources: [verification.md](/docs/verification.md#L1-L23), [verification/README.md](/docs/verification/README.md#L1-L22), [verification/README.md](/docs/verification/README.md#L77-L92), [verification.md](/docs/verification.md#L90-L110), [TEMPLATE.md](/docs/experiments/TEMPLATE.md#L22-L28)

## Operating the Suite: Commands and Lint Discipline

To run the full suite, execute `scripts/test_cpu.sh` from the repository root — it activates the pinned venv, disables CUDA, and verbosely discovers all tests. To lint, run ruff under the project's narrow rule set (`E4`, `E7`, `E9`, `F`, `I` — correctness and import-order rules only, with the vendored ProGen code excluded), and verify whitespace hygiene with `git diff --check`; both checks are recorded as passing in every verification entry. When adding tests for a new experiment, follow the layering table above, import fixtures from the nearest upstream experiment layer, place guard patches before any fixture execution, and record the focused test count plus a real-input preflight in the verification protocol before the real run is scheduled.

Sources: [test_cpu.sh](/scripts/test_cpu.sh#L1-L9), [pyproject.toml](/pyproject.toml#L26-L34), [verification.md](/docs/verification.md#L23), [verification.md](/docs/verification.md#L74-L77)

## Where This Fits in the Documentation

The testing strategy is the enforcement mechanism behind several documented systems. The guard and fixture discipline pairs directly with the protocol conventions described in [Experiment Protocol Discipline](16-experiment-protocol-discipline); the replay-parity and recovery tests exercise the machinery detailed in [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery); the hash-lineage fixtures depend on the contracts in [Artifacts and Provenance Management](19-artifacts-and-provenance-management); and the `smoke=True` budgets consumed by pipeline tests are enumerated in [Configuration Reference](23-configuration-reference). For the scientific side of what these tests deliberately do *not* validate, continue to [Research Status and Key Findings](3-research-status-and-key-findings).