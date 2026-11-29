

This page explains how the repository makes every experiment self-describing, immutable, and independently auditable. The entire system rests on one deliberately tiny module — `src/stability_gfn/artifacts.py`, only 41 lines long — whose three primitives (`file_hash`, `write_json`, `new_run`) are composed by the pipeline, data preparation, and evaluation layers into a complete provenance chain. The design goal is stated in the module docstring itself: *"Small, explicit helpers for immutable run directories and provenance."* By the end of this page you will understand what a run directory contains, how hashes link artifacts across runs, how failures are preserved rather than cleaned up, and how completed runs are verified byte-for-byte without re-executing the model.

Sources: [artifacts.py](/src/stability_gfn/artifacts.py#L1-L2), [architecture.md](/docs/architecture.md#L136-L147)

## Three Primitives, Three Guarantees

The artifact system is built from exactly three functions, each enforcing one property that the rest of the codebase depends on. The first is **streaming content hashing**: `file_hash` reads files in 8 MB blocks and computes a SHA-256 digest, explicitly designed to handle *"large model weights"* that would not fit naively in memory. The second is **atomic, strict JSON persistence**: `write_json` serializes with `allow_nan=False` (NaN or infinity values fail loudly instead of silently corrupting records), writes to a `.tmp` sibling, then atomically `replace`s the target — so a crash mid-write can never leave a truncated or half-written artifact. The third is **no-overwrite run creation**: `new_run` calls `mkdir(parents=True, exist_ok=False)`, which raises if the directory already exists, then immediately writes the frozen `config.json` and an initial `status.json` recording UTC creation time and the Python version.

Sources: [artifacts.py](/src/stability_gfn/artifacts.py#L10-L40), [architecture.md](/docs/architecture.md#L85-L88)

> [!TIP]
> The atomic `.tmp` + `replace` pattern in `write_json` is load-bearing beyond JSON: the checkpoint-saving code in downstream experiments deliberately reuses this discipline, and the test suite includes tests that *simulate write failure* to confirm the preceding atomic checkpoint survives. Treat `write_json` as the only sanctioned way to persist state files.

## Anatomy of a Run Directory

When `run_experiment` executes, it creates an immutable output directory and fills it with a fixed inventory of artifacts. The directory is the unit of scientific record: a completed run can be fully reconstructed from its files alone, without access to the original GPU, checkpoint, or working directory. The table below maps each artifact to its producer and role.

| Artifact | Producer stage | Contents / role |
|---|---|---|
| `config.json` | Run creation | The exact, validated configuration used |
| `status.json` | Run creation → updates | Lifecycle state (`running`, `interrupted`, `failed`, `complete`, ...) with timestamps |
| `source/src`, `source/configs`, `source/spec.md` | Setup snapshot | Byte-exact copy of the code that ran (excluding `__pycache__`) |
| `provenance.json` | Setup | Package versions, device, tokenizer/checkpoint SHA-256 hashes, per-file source hashes |
| `backbone_checks.json`, `backbone_config.json` | Setup | Causal-cache alignment verification and the model's config |
| `data_manifest/` | Setup | Copied `manifest.json`, `train.json`, `validation.json`, `candidates.json` |
| `scorer.pt`, `scorer_validation.json` | Setup | Frozen scorer weights and its gate report |
| `evaluation_labels.json` | Setup (sealed) | Test labels, copied but hash-pinned until evaluation |
| `task.pt` | Setup | Prefix tree, cached features/logits, scores, and the embedded labels hash |
| `seed-{N}/gfn.pt`, `supervised.pt` | Training | Per-seed learned head weights (plus `log_z` for GFN) |
| `seed-{N}/*_progress.jsonl`, `*_history.json`, `*_distribution.json` | Training | Progress-flushed points and final learning curves/diagnostics |
| `costs.json` | Post-training | Setup and per-seed timings, backbone work, peak CUDA/host memory |
| `gate.json` | Post-training | Pass/fail decision with per-seed diagnostics and invariant checks |
| `evaluation/` | Evaluation | Raw samples, selection indices, metrics, `summary.json`, `report.md` |

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L226-L280), [pipeline.py](/src/stability_gfn/pipeline.py#L296-L368), [pipeline.py](/src/stability_gfn/pipeline.py#L433-L486), [evaluation.py](/src/stability_gfn/evaluation.py#L121-L173)

Three details in this inventory deserve emphasis. First, the **source snapshot** is taken by `shutil.copytree` before any computation begins, so the code that produced the results is preserved inside the run even if the repository later evolves. Second, **only learned weights are saved** — `save_head` stores the head's `state_dict` and hidden size, with the docstring noting *"Only learned head weights are saved; no duplicate pretrained checkpoints."* The frozen ProGen backbone is referenced by hash, never duplicated. Third, **training progress is flushed incrementally**: `progress_recorder` appends each observed point to a `{method}_progress.jsonl` file and prints it immediately, so a run killed at update N still preserves its first N observations.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L226-L232), [pipeline.py](/src/stability_gfn/pipeline.py#L136-L163), [pipeline.py](/src/stability_gfn/pipeline.py#L149-L163)

## The Provenance Chain

The `provenance.json` file is the anchor that ties a run to everything upstream of it. It records the Python/Torch/NumPy/Transformers/tokenizers versions, the CUDA runtime and visible devices, the GPU name, the tokenizer's SHA-256, and — for real runs — the checkpoint path plus SHA-256 hashes of both `config.json` and `pytorch_model.bin`. Most distinctively, it hashes **every file in the source snapshot** into a `source_sha256` map, making code identity verifiable per run rather than per repository state.

This creates a hash-linked chain across artifact layers. Data preparation writes a `manifest.json` containing the raw CSV's hash and the hashes of every partition file; the experiment verifies those hashes before trusting the data and embeds the evaluation-label hash inside `task.pt`; downstream runs verify upstream checkpoints against the exact gate run's recorded hashes. The chain means any single file substitution anywhere in the pipeline is detectable.

```mermaid
flowchart TD
    A["Published Mega-scale CSV"] -->|"source_sha256 recorded"| B["manifest.json<br/>(file_sha256 per partition)"]
    B -->|"hashes verified before load"| C["Run: data_manifest/ copy<br/>+ task.pt with labels hash"]
    C -->|"config.json + status.json<br/>created by new_run"| D["Run directory<br/>(source snapshot, provenance.json)"]
    D -->|"checkpoint_sha256 + gate.json"| E["Downstream run<br/>(e.g. biological gated on exact)"]
    D -->|"task.pt + *.pt heads"| F["CPU evaluation replay<br/>(hash-checked, no ProGen)"]
    F -->|"byte-for-byte reproduction"| G["verification/ evidence files"]
    E -.->|"hash mismatch = refusal"| D
```

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L233-L268), [data.py](/src/stability_gfn/data.py#L168-L201), [architecture.md](/docs/architecture.md#L57-L92)

The upstream third-party code has its own provenance record: `vendor/progen/provenance.md` documents that the ProGen2 files are unmodified copies of a specific Salesforce/progen commit (`c27a419c...`), with licenses preserved and the project's adapter deliberately kept outside the vendor folder. This separates *our* modifications (which are hashed in every run snapshot) from *inherited* code (which is pinned by commit reference).

Sources: [vendor/progen/provenance.md](/src/stability_gfn/vendor/progen/provenance.md#L1-L12), [architecture.md](/docs/architecture.md#L90-L92)

## Failure Semantics: Status Lifecycle

The repository treats failures as first-class artifacts. `run_experiment` wraps the entire run body in exception handlers that write a terminal `status.json` before re-raising: a `KeyboardInterrupt` records `"interrupted"`, any other exception records `"failed"` with the error type and message. This is why the architecture documentation can state that *"Every run has its own directory; reuse raises an error"* and that interruptions preserve written artifacts — nothing is ever deleted or rolled back on failure.

```mermaid
stateDiagram-v2
    [*] --> running: new_run() writes config + status
    running --> scorer_gate_failed: scorer_validation gate fails<br/>(costs.json still written)
    running --> interrupted: KeyboardInterrupt
    running --> failed: any exception<br/>(error_type + message recorded)
    running --> smoke_complete: smoke run finishes
    running --> complete: real run passes gate
    running --> exact_gate_failed: real exact run misses TV threshold
    complete --> [*]: evaluation/ written
    exact_gate_failed --> [*]: biological run will be refused
    scorer_gate_failed --> [*]: guidance never started
```

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L166-L216), [pipeline.py](/src/stability_gfn/pipeline.py#L355-L368), [pipeline.py](/src/stability_gfn/pipeline.py#L472-L499)

Two gates produce distinct non-terminal-failure states, and both preserve maximum evidence. A **scorer-gate failure** writes `costs.json` and a `scorer_gate_failed` status directing the operator to `scorer_validation.json` — the setup investment (feature extraction, scorer fitting) is retained, but guidance training never starts and test labels stay sealed. An **exact-gate failure** retains all results but records `exact_gate_failed`; this matters because the biological configuration *requires* a passing exact run: before starting, `run_experiment` reads the required exact run's `gate.json` and `status.json` and refuses to proceed unless the gate passed, was not smoke, and the run reached `complete`.

Sources: [architecture.md](/docs/architecture.md#L136-L147), [pipeline.py](/src/stability_gfn/pipeline.py#L184-L200)

> [!TIP]
> The status field is deliberately conservative: the docs warn that *"`running` after a hard kill is not proof of a live process or completion"* — a SIGKILL bypasses the exception handlers, leaving the initial status frozen. When auditing a run, trust the *artifact inventory* (does `gate.json` exist? is `evaluation/` populated?) rather than the status string alone. Training-resume support is explicitly out of scope; incomplete runs must be rerun in a fresh directory.

## Sealed Labels and Consumption-Time Verification

Data leakage prevention is enforced through the artifact system itself. During preparation, `prepare_local_task` writes test **identities** to `candidates.json` but test **labels** to a separate `test_labels.json`; the run setup copies the labels file into the run as `evaluation_labels.json` and embeds its SHA-256 inside `task.pt` — before any training occurs. The evaluation layer then enforces the seal: if `evaluation_labels.json` is present, `evaluate_run` recomputes its hash and raises *"Evaluation labels changed since experiment setup"* on any mismatch. Labels are thus physically available throughout the run but provably unopened and unmodified until the evaluation stage reads them.

Sources: [data.py](/src/stability_gfn/data.py#L162-L167), [pipeline.py](/src/stability_gfn/pipeline.py#L392-L424), [evaluation.py](/src/stability_gfn/evaluation.py#L40-L50)

The same hash-verification pattern protects training inputs: before loading biological data, the pipeline iterates the manifest's `file_sha256` entries and refuses to run if any prepared file has changed (*"Prepared input changed: {name}"*). The manifest itself is richly self-documenting — it records the raw source path and hash, the Zenodo release URL, label column and units, split seed and fractions, audit counts, replicate policy, and an explicit `generalization_claim` string bounding what the task does and does not support.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L296-L312), [data.py](/src/stability_gfn/data.py#L168-L201)

## Hash-Checked Evaluation Replay

Because `task.pt` contains the full prefix tree, cached features/logits, scores, and reference data, evaluation is designed to run **without ProGen weights, without a GPU, and without retraining**: `load_task` restores the frozen numerical inputs with `weights_only=True`, and `load_head` reconstructs a saved head purely from its checkpoint. Every evaluated method records `backbone_calls: 0` in its output as an explicit, auditable declaration that no backbone inference occurred.

| Replay property | Enforcement mechanism |
|---|---|
| Deterministic inputs | `task.pt` + `weights_only=True` deserialization |
| Label integrity | Embedded SHA-256 re-verified at evaluation time |
| Code identity | `source/` snapshot hashes compared against reference runs |
| No hidden compute | `backbone_calls: 0` recorded per method; costs kept in separate files |
| No overwrite | `evaluate_run` refuses an existing output directory |
| Reproducible selection | Fixed generator seeds; multiplicities and ties kept deterministic |

Sources: [evaluation.py](/src/stability_gfn/evaluation.py#L15-L51), [evaluation.py](/src/stability_gfn/evaluation.py#L121-L135)

This is what enables the recovery workflow described in the runbook: when *"generation is sealed but evaluation fails"*, an `evaluate-*` CLI command recovers scoring into a **fresh directory** from the saved run — checking sealed generation and source identity, but never repeating generation or resuming training. It also enables the byte-for-byte verification discipline: the verification records document that saved evaluations *"reproduce all 10 JSON files exactly, excluding only sampling_seconds"*, with variable timing deliberately isolated in separate cost records so that scientific outputs can be compared byte-identically.

Sources: [docs/runbook.md](/docs/runbook.md#L33-L39), [docs/verification.md](/docs/verification.md#L90-L107), [docs/verification.md](/docs/verification.md#L41-L56)

## Downstream Gate Chaining in Practice

The provenance system's cross-run enforcement is visible in the exact→biological gate. When a biological run starts, it reads the required exact run's `provenance.json` and compares `checkpoint_sha256` dictionaries; if the biological run's checkpoint differs from *"the one that passed the exact gate"*, it raises immediately. This means the hash chain is not merely descriptive — it actively prevents combining results across different backbone weights. The runbook reinforces the same discipline operationally: reproduction commands always target **fresh directories** (*"It refuses an existing output directory. Preserve completed or failed artifacts and choose a fresh output path for a rerun"*), and rolling checkpoints are replaced atomically with only final `checkpoint.pt` files surviving completed training.

Sources: [pipeline.py](/src/stability_gfn/pipeline.py#L250-L267), [docs/runbook.md](/docs/runbook.md#L20-L24), [docs/runbook.md](/docs/runbook.md#L63-L67)

## Verification as Consumable Evidence

The final layer of provenance is the `docs/verification/` index of machine-readable evidence: CPU test transcripts, preflight JSON files, audit scripts, and reconstruction results. The verification model is that **claims must be re-derivable from artifacts**: verification entries describe reproducing decision/metrics/report files byte-for-byte from saved arrays, independent arithmetic audits recomputing rewards from saved sequences, and protocol audits checking manifests and source identity — all while explicitly noting CUDA stayed uninitialized and no real model executed. Tests complement this by including *"Saved-data checks reject corrupted reward metadata, labels, checkpoints and evaluation records"* and verifying that simulated write failures preserve preceding atomic checkpoints.

Sources: [docs/verification.md](/docs/verification.md#L1-L23), [docs/verification.md](/docs/verification.md#L38-L56)

## Operational Rules Summary

| Rule | Rationale |
|---|---|
| Never reuse an output directory | Failed and successful runs are both evidence; overwrite destroys provenance |
| Never edit artifacts after writing | Hash chains (`source_sha256`, `file_sha256`, `evaluation_labels_sha256`) detect tampering |
| Rerun rather than resume | Checkpoints are analysis/generation weights, not optimizer/RNG resumptions |
| Recover evaluation only into fresh directories | Original run stays sealed; recovery is verifiable against it |
| Keep timing in separate cost fields | Enables byte-for-byte scientific reproduction |
| Use `--check-only` preflights | Validates input hashes without executing ProGen or scorers |

Sources: [docs/runbook.md](/docs/runbook.md#L20-L30), [docs/architecture.md](/docs/architecture.md#L136-L147)

## Where to Go Next

To see these artifact contracts applied in real experiments, continue with [CPU Replay and Evaluation Recovery](20-cpu-replay-and-evaluation-recovery), which details the recovery commands built on `task.pt` replay, and [Testing Strategy](22-testing-strategy), which covers the corruption-rejection and atomic-failure tests that guard this system. For the upstream artifact producers, see [Data Preparation and Splitting](14-data-preparation-and-splitting) for manifest construction and [Configuration Reference](23-configuration-reference) for the config files that `new_run` freezes into every run. The gate semantics introduced here are governed by [Experiment Protocol Discipline](16-experiment-protocol-discipline).
