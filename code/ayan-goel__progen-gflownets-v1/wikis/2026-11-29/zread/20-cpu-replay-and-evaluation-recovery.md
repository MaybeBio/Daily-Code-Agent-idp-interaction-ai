

This page documents the two reproducibility mechanisms that let the project decouple expensive GPU work from everything that happens afterward. **Evaluation recovery** rescues a run whose generation phase completed but whose scoring phase failed: a family of `evaluate-*` commands re-scores saved sequences on CPU without ever loading ProGen. **CPU replay** goes further — it re-derives entire scientific outputs (training diagnostics, metrics, reports) from saved artifacts, either by training against teacher-forced caches or by replaying metric computation byte-for-byte. Both mechanisms share one design contract: nothing that was already sealed is ever recomputed, and every recovered output lands in a fresh, refuse-to-overwrite directory.

## Why Computation Is Split into Sealed Generation and CPU Recovery

Every experiment writes its intermediate state to disk in a self-contained snapshot. For the IDR experiments, the generation phase seals `samples.jsonl`, `pilot_config.json`, `references.json`, `reward.json` and per-arm training logs into the run directory; evaluation then reconstructs all metrics purely from that snapshot plus a CPU disorder predictor. The runbook states the recovery contract explicitly: if final generation is sealed but evaluation fails, you recover scoring into a *fresh* directory without loading ProGen — the recovery checks the sealed generation and source identity, and "does not repeat generation or resume incomplete training" ([runbook](docs/runbook.md#L51-L64)). This separation matters because generation is the expensive, GPU-bound, non-deterministically-interruptible stage, while scoring is a deterministic CPU pass over already-saved sequences — a failure in scoring never invalidates the scientific content of the run.

The same split exists in the original core pipeline: `evaluate_run` loads a saved `task.pt` payload and notes that "evaluation needs no ProGen weights or GPU", while `load_head` reconstructs a saved residual head "without retraining" ([evaluation.py](src/stability_gfn/evaluation.py#L14-L33)). Each per-method JSON output records `"backbone_calls": 0`, making the no-backbone property a verifiable fact inside the artifact itself rather than a convention ([evaluation.py](src/stability_gfn/evaluation.py#L129-L146)).

```mermaid
flowchart TD
    A["Run experiment<br/>(GPU: train + generate)"] -->|"succeeds fully"| B["report.md / metrics.json / decision.json"]
    A -->|"generation sealed,<br/>scoring fails"| C["Run directory with sealed<br/>samples.jsonl + configs"]
    C -->|"CUDA_VISIBLE_DEVICES=''<br/>evaluate-idr-* --run --output"| D["Validate: manifest, status,<br/>protocol counts, sequence support"]
    D -->|"valid"| E["CPU disorder scoring<br/>(no ProGen load)"]
    E --> F["Fresh output dir:<br/>recovered metrics + report"]
    D -->|"guard fails"| G["ValueError —<br/>no partial recovery"]
```

Sources: [runbook.md](docs/runbook.md#L51-L64), [evaluation.py](src/stability_gfn/evaluation.py#L14-L33)

## The `evaluate-*` Recovery Command Family

The CLI registers a recovery command for every experiment that seals a generation snapshot. Each follows the identical two-argument shape — `--run` (completed source directory) and `--output` (fresh target) — and each help string declares its CPU-only, no-ProGen scope. The general `evaluate` command is documented as "Evaluate saved checkpoints without retraining or loading ProGen" ([\_\_main\_\_.py](src/stability_gfn/__main__.py#L35-L40)); the IDR family scales this pattern across every research phase, from the acceptance pilot's "CPU evaluation recovery for acceptance training" to the latest success-bonus recovery ([\_\_main\_\_.py](src/stability_gfn/__main__.py#L239-L266)).

| Command | Recovery scope | ProGen load? |
|---|---|---|
| `evaluate` | Saved checkpoints, exact distribution metrics | No |
| `evaluate-idr` | CPU disorder evaluation of saved IDR samples | No |
| `evaluate-idr-acceptance` | CPU evaluation recovery for acceptance training | No |
| `evaluate-idr-replay` | CPU scoring recovery for the replay comparison | No |
| `evaluate-idr-lastblock-1600` | Re-score saved 1600-vs-800 generation | No |
| `evaluate-idr-objective` | Recover objective-comparison scoring | No |
| `evaluate-idr-success-bonus` | Recover saved success-bonus evaluation | No |

The runbook documents concrete invocations, always with `CUDA_VISIBLE_DEVICES=''` to enforce CPU execution and always into a `*-eval` suffix directory, e.g. `evaluate-idr-success-bonus --run runs/idr-success-bonus-v1 --output runs/idr-success-bonus-v1-eval` ([runbook.md](docs/runbook.md#L51-L64)), with equivalent recipes for the objective and last-block-budget experiments ([runbook.md](docs/runbook.md#L108-L126), [runbook.md](docs/runbook.md#L218-L232)). Full argument reference lives in [Command-Line Interface Reference](4-command-line-interface-reference).

Sources: [\_\_main\_\_.py](src/stability_gfn/__main__.py#L35-L40), [\_\_main\_\_.py](src/stability_gfn/__main__.py#L239-L266), [runbook.md](docs/runbook.md#L51-L64)

## What Recovery Validates Before Scoring Anything

Recovery is not a blind re-run of scoring code — it is a guarded reconstruction that fails loudly on any protocol violation. `evaluate_replay`, the recovery function for the replay comparison, reads the self-contained generation snapshot and then checks that (a) record counts per arm/seed/prompt exactly match the declared `samples_per_prompt` and all record IDs are unique, (b) every sequence has the correct prefix, correct total length and correct evaluation-start offset, and (c) each arm's training log covers exactly steps 1..N with the protocol batch size, that every replayed bank ID exists in the train split, and that the supervised control never consumed failed examples ([replay_evaluation.py](src/stability_gfn/idr/replay_evaluation.py#L89-L145)). Any mismatch raises `ValueError` and produces no output — partial recovery is impossible by construction.

The `evaluate_run` path applies the same discipline with hash pinning: saved evaluation labels are only opened *after* training finishes ("sealed labels"), and their SHA-256 must match the hash recorded at experiment setup, otherwise the labels are rejected as changed ([evaluation.py](src/stability_gfn/evaluation.py#L42-L58)). The runbook summarizes the boundary for users: recovery "executes disorder scoring but does not resume training or launch ProGen generation. An incomplete training/generation stage requires inspection" ([runbook.md](docs/runbook.md#L218-L232)). This guard layer is what makes recovery safe to run months later — corrupted or incomplete sources cannot silently produce plausible-looking numbers.

Sources: [replay_evaluation.py](src/stability_gfn/idr/replay_evaluation.py#L89-L145), [evaluation.py](src/stability_gfn/evaluation.py#L42-L58), [runbook.md](docs/runbook.md#L218-L232)

## CPU Replay of Training: The Replay Bank and Teacher-Forced Caches

Beyond recovering *evaluation*, the `idr-replay` experiment demonstrates that *training itself* can be replayed from saved data. Its replay bank is built exclusively from a completed source run's training log — `check_replay_inputs` pins the source `generation.json` by SHA-256, requires `status.json` to report `complete`, verifies the manifest and implementation provenance, confirms the frozen ProGen checkpoint hash is unchanged, and rejects the whole procedure if any source reward value cannot be reconstructed to within `1e-10` ([replay_data.py](src/stability_gfn/idr/replay_data.py#L88-L212)). The docstring makes the CPU-first intent explicit: "Verify pinned completed inputs; no pretrained execution or GPU queries."

The key data structure is the teacher-forced cache. `cache_sequences` re-runs the frozen backbone once over bank sequences and stores float32 CPU tensors of frozen features, context features, base logits, actions and per-sequence log-prior — "Keep float32 CPU caches for detached head fitting" ([replay_data.py](src/stability_gfn/idr/replay_data.py#L215-L264)). The computed `log_prior` is cross-checked against the source trajectory's saved value with an explicit tolerance comment: "Incremental and batched kernels may differ slightly in float32," and any disagreement beyond `atol=0.003` aborts. During the 800 training updates, `cached_batch` transfers "only a head minibatch; frozen states never receive gradients" ([replay_data.py](src/stability_gfn/idr/replay_data.py#L267-L269)), so head fitting proceeds as a small-MLP problem on CPU-sized tensors while the backbone stays frozen.

Determinism is configured at the run boundary: `run_replay` sets `torch.set_num_threads(config["cpu_threads"])`, enables `torch.use_deterministic_algorithms(True)`, and disables TF32 matmul/cudnn flags before any computation ([replay_experiment.py](src/stability_gfn/idr/replay_experiment.py#L271-L295)). The cache itself is persisted as `bank_cache.pt`, and its construction cost is recorded separately in `costs.json` under `bank_cache` ([replay_experiment.py](src/stability_gfn/idr/replay_experiment.py#L296-L312)). For the experimental rationale (bank construction, leakage controls, arm design), see the protocol record ([idr_replay experiment](docs/experiments/idr_replay_2026-11-13.md#L54-L74)); this page covers only the replay *mechanics*.

Sources: [replay_data.py](src/stability_gfn/idr/replay_data.py#L88-L212), [replay_data.py](src/stability_gfn/idr/replay_data.py#L215-L269), [replay_experiment.py](src/stability_gfn/idr/replay_experiment.py#L271-L312)

## Byte-for-Byte Metric Replay for Verification

The strongest form of CPU replay is output-level reproduction: recomputing a run's scientific conclusions from saved arrays and comparing files byte-for-byte. The verification log records this pattern repeatedly. After the success-bonus experiment, "source-independent recovery reproduces five scientific output files byte-for-byte," with the real model constructor and disorder scorer blocked in the test fixtures ([verification.md](docs/verification.md#L5-L20)). The objective-comparison audit goes further: a cached-array reconstruction script "reproduces five files byte-for-byte — sequence metrics, aggregate metrics, decision, training summary and report — using saved V2/V3 arrays, blocking model/scorer execution," while confirming all 95 completed run files remain unchanged with CUDA uninitialized ([verification.md](docs/verification.md#L31-L40)). This converts recovery from a convenience into an audit instrument: if a refactor changes any scientific output, byte comparison fails.

Even the historical reset verification ran in replay mode: "Replay uses saved features/heads and inspected outcomes on CPU, with one compute thread. No ProGen inference, GPU execution or real fitting was performed," and the saved biological evaluation "reproduces all 10 JSON files exactly, excluding only sampling_seconds" ([verification.md](docs/verification.md#L63-L72)). The deliberate exclusion of timing fields acknowledges the one non-deterministic quantity — wall-clock cost — which is isolated into separate cost records so it cannot contaminate byte comparisons. This verification methodology belongs to the broader testing strategy documented in [Testing Strategy](22-testing-strategy).

Sources: [verification.md](docs/verification.md#L5-L40), [verification.md](docs/verification.md#L63-L72)

## Supporting Invariants: Atomic Writes, Refusal Semantics, and Hash Pinning

Three small helpers in `artifacts.py` underpin every recovery guarantee. `write_json` writes to a `.tmp` file and then `replace`s it — "Write strict JSON atomically; non-finite values must be handled explicitly" — so an interrupted write can never leave a truncated metrics file ([artifacts.py](src/stability_gfn/artifacts.py#L20-L25)). `new_run` creates directories with `exist_ok=False` — "Refuse reuse, preserving both successful and failed experiments" — and seeds each run with a `status.json` lifecycle marker ([artifacts.py](src/stability_gfn/artifacts.py#L27-L41)). Recovery outputs inherit both properties: `evaluate_run` begins with an explicit `FileExistsError` if the evaluation output already exists ([evaluation.py](src/stability_gfn/evaluation.py#L36-L44)), forcing every recovery into its own fresh directory rather than overwriting evidence of the failed attempt.

`file_hash` streams SHA-256 over 8 MB blocks "including large model weights" ([artifacts.py](src/stability_gfn/artifacts.py#L11-L18)), and it is the primitive behind the source-integrity checks described above — replay pins its source generation manifest ([replay_data.py](src/stability_gfn/idr/replay_data.py#L88-L99)), and evaluation pins its sealed label file ([evaluation.py](src/stability_gfn/evaluation.py#L48-L52)). Verification records also report that simulated atomic-write failures "preserve the preceding checkpoint" ([verification.md](docs/verification.md#L17-L20)), meaning a crashed run rolls back to its last consistent state instead of a corrupt hybrid. The fuller provenance system built on these primitives is covered in [Artifacts and Provenance Management](19-artifacts-and-provenance-management).

Sources: [artifacts.py](src/stability_gfn/artifacts.py#L11-L41), [evaluation.py](src/stability_gfn/evaluation.py#L36-L44), [verification.md](docs/verification.md#L17-L20)

## Operational Rules: When to Recover and When to Inspect

The runbook reduces the decision to a simple rule set. Recovery is appropriate **only** when generation is sealed and complete; anything else requires manual inspection, because recovery explicitly refuses to fabricate missing inputs. The commands are user-run (the project never auto-selects GPUs or auto-launches recoveries), and every runbook recovery block repeats the same three clauses: CPU-only via an empty `CUDA_VISIBLE_DEVICES`, a fresh output directory, and an explicit statement of what is *not* done — no ProGen, no training resume, no generation repeat ([runbook.md](docs/runbook.md#L51-L64), [runbook.md](docs/runbook.md#L108-L126)).

| Situation | Correct action | Why |
|---|---|---|
| Training finished, generation sealed, scoring failed | `evaluate-idr-*` into fresh `*-eval` dir | Deterministic CPU re-score of saved sequences |
| Evaluation output directory already exists | Choose a new output path | `FileExistsError` / `new_run` refusal protects prior artifacts |
| Training or generation incomplete | Manual inspection — do not recover | Recovery validates sealed inputs and fails loudly otherwise |
| Suspicious scientific output | Cached-array byte-for-byte replay audit | Reproduces report/metrics from saved arrays only |
| Need to verify inputs before a real run | `--check-only` preflight (e.g. `idr-replay --check-only`) | Hash/manifest validation with no model or scorer execution |

A worked example of the recovery path in practice: the 1,600-update comparison's first attempt failed at update 100 when scratch storage filled; the runbook documents preserving the completed `v1` artifacts and using a *new* directory for reproduction, with `evaluate-idr-lastblock-1600` available for the sealed-generation recovery case ([runbook.md](docs/runbook.md#L218-L232)). The protocol-discipline philosophy behind these rules is covered in [Experiment Protocol Discipline](16-experiment-protocol-discipline).

Sources: [runbook.md](docs/runbook.md#L51-L64), [runbook.md](docs/runbook.md#L108-L126), [runbook.md](docs/runbook.md#L218-L232)

## Concept Map: How the Pieces Fit Together

The recovery architecture forms a layered contract. At the bottom, `artifacts.py` provides atomicity and hashing; above it, experiment code seals self-contained snapshots (configs, references, samples, training logs); recovery functions re-validate those snapshots against the protocol before recomputing anything; and CPU replay — whether of evaluation, of training via teacher-forced caches, or of byte-for-byte outputs — treats the snapshot as the single source of scientific truth.

```mermaid
graph LR
    subgraph Sealed["Sealed run directory (never rewritten)"]
        S1["samples.jsonl"]
        S2["pilot_config / reward / references"]
        S3["training.jsonl + bank_fit.json"]
        S4["status.json + provenance.json"]
    end
    subgraph Guards["Validation layer"]
        G1["file_hash / manifest checks"]
        G2["Protocol count & support checks"]
        G3["Replay provenance checks"]
    end
    subgraph Recovery["CPU recomputation"]
        R1["evaluate-idr-*: disorder scoring"]
        R2["cache_sequences: teacher-forced cache"]
        R3["Cached-array metric replay"]
    end
    subgraph Output["Fresh output (refuse overwrite)"]
        O1["metrics.json / report.md"]
        O2["bank_cache.pt"]
        O3["Byte-identical JSON set"]
    end
    S1 & S2 & S3 & S4 --> G1 & G2 & G3
    G1 & G2 --> R1 --> O1
    G1 & G3 --> R2 --> O2
    G1 & G2 --> R3 --> O3
```

For the adjacent infrastructure this page builds on, continue with [Artifacts and Provenance Management](19-artifacts-and-provenance-management) for the hash/manifest layer, [Metrics and Diversity Evaluation](21-metrics-and-diversity-evaluation) for what recovery actually recomputes, [Testing Strategy](22-testing-strategy) for how replay appears in the test suite, and [Command-Line Interface Reference](4-command-line-interface-reference) for the complete `evaluate-*` argument reference.
