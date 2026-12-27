

X-EISDv2.2 treats provenance not as an afterthought but as an **architectural contract**: every study run produces a self-describing output tree in which inputs are cryptographically fingerprinted, every child-process invocation is journaled, all stochastic decisions derive from one declared seed, and results are only certified by an explicit `COMPLETE` marker. This page explains the mechanisms that make an X-EISD study auditable and re-runnable, and — equally important — the precise boundaries of what those mechanisms guarantee.

## Why Provenance Is a First-Class Concern

The orchestration layer in `components/study.py` is the provenance authority. Its design principle is that the output directory must be able to answer three questions without external context: *what exactly was run* (a byte-exact copy of the study configuration plus a JSONL journal of every executed command), *what exactly was consumed* (SHA-256 digests of every experimental file, back-calculated prediction, generator input, and pool conformer), and *whether the answers are still trustworthy* (post-run re-hashing that can invalidate the study). The function `run_study` enforces this by refusing to write into an existing output directory at all — `output.mkdir(parents=True, exist_ok=False)` — so no run can ever silently blend into a previous one.

Sources: [study.py](src/xeisd/components/study.py#L193-L209)

```mermaid
flowchart TB
    subgraph Config["Declarations (before execution)"]
        SJ["study.json<br/>(byte-exact snapshot)"]
        GI["generator_inputs.json<br/>(sha256 of seq/db/-fld/-csss)"]
    end
    subgraph Journal["Execution ledger"]
        CJ["commands.jsonl<br/>{directory, argv} per child process"]
        CL["es{N}/command.log<br/>(merged stdout+stderr)"]
    end
    subgraph Fingerprints["Input lineage"]
        IP["input_provenance.json<br/>(per branch)"]
        PC["pool.csv<br/>(pdb_name + sha256)"]
    end
    subgraph Verdict["Post-run certification"]
        ST["STALE.json<br/>(on any hash mismatch)"]
        CO["COMPLETE<br/>(marker file)"]
    end
    SJ --> Journal
    Config --> Fingerprints
    Journal --> Verdict
    Fingerprints --> Verdict
```

## The Output Ledger: Files That Prove What Happened

Three artifact families work together. The **configuration snapshot** is created by writing the resolved config back verbatim — `(output / 'study.json').write_bytes(config.read_bytes())` — so the study record is immune to later edits of the source file. The **command journal** is appended by `_run`, the single gateway through which every subprocess (conformer generation, every `xeisd optimize` epoch per branch and per ensemble size) is executed: it appends one JSON object per invocation containing the target directory and full `argv`, then runs the child with `stdout=log, stderr=subprocess.STDOUT` into a per-directory `command.log`, and raises `RuntimeError` with the log path if the child exits nonzero. The **lineage records** — `input_provenance.json`, `pool.csv`, and `generator_inputs.json` — are written *before* any scoring starts, establishing input identity independently of run success.

| Artifact | Written by | Contents | Role |
|---|---|---|---|
| `study.json` | `run_study` | Byte-exact copy of the study config | Immutable declaration of intent |
| `commands.jsonl` | `_run` via `journal.write(json.dumps(...))` | One `{'directory', 'argv'}` JSON line per subprocess | Complete execution replay log |
| `es{N}/command.log` | `_run` | Merged stdout+stderr of that epoch | Failure diagnosis |
| `input_provenance.json` | `run_study` per branch | Source path, `sha256`, `aligned_sha256`, line rules | Input identity per branch |
| `pool.csv` | `run_study` | `pdb_name` + `sha256` for every conformer | Candidate pool identity |
| `generator_inputs.json` | `run_study` | `sha256` of sequence/database/template/CSSS inputs | Generation-side lineage |
| `STALE.json` / `COMPLETE` | `run_study` | Mismatch report or success marker | Run validity verdict |

Sources: [study.py](src/xeisd/components/study.py#L19-L29), [study.py](src/xeisd/components/study.py#L208-L209), [study.py](src/xeisd/components/study.py#L229-L247), [study.py](src/xeisd/components/study.py#L261-L262)

> [!TIP]
> Because `commands.jsonl` captures the full `argv` of every `xeisd optimize` epoch (including the resolved `-rs` seed value and `-of` output paths), a study can be replayed step-by-step by re-issuing exactly those commands — the journal is a replay script, not merely a log.

## SHA-256 Fingerprinting and Staleness Detection

All hashing flows through one primitive, `sha256_file` in `components/covariance.py`, which streams the file in 1 MiB chunks and returns the hex digest — a purely binary read that never touches numeric representation, so hashing can never perturb the data it certifies. The orchestrator applies it at three checkpoints. **At copy time**, `_stage_inputs` hashes each experimental file before and after copying and raises `ValueError('Experimental input changed while copying ...')` on mismatch, protecting against files mutated mid-copy (e.g., by a concurrently running job). Experimental records additionally store `row_rule`, `line_count`, and the decoded `first_exact_line`/`last_exact_line`, so formatting drift is detectable even for line-based formats that a hash alone would flag only as opaque change. **At alignment time**, back-calculated JSON predictions are filtered to the pool's PDB names and written with exclusive-create mode (`target.open('x')`), with both the original `sha256` and the post-alignment `aligned_sha256` recorded. **At study end**, every experimental source *and* its staged copy are re-hashed; any mismatch writes `STALE.json` with `usable_for_production: False` plus expected vs. current digests, then aborts the run — meaning a `COMPLETE` marker certifies that no experimental input changed between staging and scoring.

```mermaid
sequenceDiagram
    participant S as run_study
    participant F as sha256_file
    participant D as Output tree
    S->>F: hash exp_* source
    S->>F: hash staged copy
    alt mismatch
        S-->>S: ValueError (copy-time corruption)
    end
    S->>D: input_provenance.json (sha256, aligned_sha256)
    S->>S: run all epochs...
    S->>F: re-hash every source AND copy
    alt any digest differs
        S->>D: STALE.json (usable_for_production: false)
        S-->>S: raise ValueError
    else all digests match
        S->>D: touch COMPLETE
    end
```

Sources: [covariance.py](src/xeisd/components/covariance.py#L16-L22), [study.py](src/xeisd/components/study.py#L32-L77), [study.py](src/xeisd/components/study.py#L334-L342)

## Deterministic Randomness: Seed Propagation Architecture

Stochastic behavior is concentrated into one user-declared value, `-rs`/`--random-seed`, wired in by `libcli.add_argument_random_seed` and consumed at two distinct points. In the optimizer CLI, the global seed is expanded into **per-epoch seeds** before any computation starts: `RANDOMSEEDS.clear(); for i in range(epochs): RANDOMSEEDS.append((i, random_seed + i))`, with the source comment stating explicitly that these derived seeds "are predictable." Each epoch then runs as one element of `pool_function(execute, RANDOMSEEDS, method='imap', ncores=ncores)` — epoch *i* is therefore reproducible independently of core count, because its RNG stream is fixed by `random_seed + i`, not by scheduling order. In the sampled-simplex reweighting path, the same seed is forwarded as `sample_seed=random_seed` into candidate generation, where `_sample_unique_integer_ranks` constructs a fresh `random.Random(int(seed))` per call and samples lexicographic grid ranks — the sampler state never leaks across calls, and `sorted(...)` returns candidates in rank order.

| Seed consumer | Mechanism | Derived from | Determinism anchor |
|---|---|---|---|
| Exchange/epoch optimization | `RANDOMSEEDS.append((i, random_seed + i))` | `--random-seed` + epoch index | Epoch index, not core scheduling |
| Pool dispatch | `pool_function(execute, RANDOMSEEDS, method='imap')` | Per-epoch seed tuples | `imap` yields results in input order |
| Sampled-simplex weights | `random.Random(int(seed))` per call | `sample_seed=random_seed` | Fresh PRNG per invocation, sorted ranks |
| Study launch | `base_command += ['-rs', seed]` | `search['seed']` in `study.json` | Recorded verbatim in `commands.jsonl` |

Sources: [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L647-L651), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L966-L984), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L723-L730), [optimizer.py](src/xeisd/components/optimizer.py#L146-L161), [optimize_args.py](src/xeisd/clis/optimize_args.py#L183)

## Determinism Beyond Seeding: Canonical Ordering and Tie-Breaking

Several reproducibility properties hold *without any seed at all*, because they are structural. Conformer lists are canonicalized with `os_sorted` (natural sort) both in the study (`pdbs = os_sorted(pool.glob('*.pdb'))`) and in the CLI (`pdbs2operate = os_sorted(pdbs2operate)`), so member indices in `indices.csv` always refer to the same stable ordering. In sampled-simplex generation, the uniform weight vector is always emitted first and explicitly excluded from the sampled rank space, fixing the candidate enumeration order. Most subtly, when multiple results tie, `_best_result_position` selects the winner with `min(tied, key=...)` over `(index, tuple(indices))` using a strict `atol=SYNERGY_ATOL=1e-12` closeness window — floating-point ties cannot flip to an arbitrary winner between runs, because the tiebreak is a lexicographic rule, not list order.

Sources: [study.py](src/xeisd/components/study.py#L240-L241), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L135-L155), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L689-L691), [optimizer.py](src/xeisd/components/optimizer.py#L27-L39)

> [!TIP]
> The combination of *structural determinism* (sorting, tie-breaking) and *seeded determinism* (per-epoch RNG) means reproducing an epoch requires exactly two facts from the ledger: the `-rs` seed recorded in `commands.jsonl` and the epoch number embedded in the `es{N}` directory name — no log-forensics of RNG states is ever needed.

## Full-Precision Serialization Contract

X-EISD refuses to launder numbers through presentation formatting. `write_json` emits `json.dumps(value, indent=2, allow_nan=False)` — the `allow_nan=False` flag converts any NaN/Infinity into an immediate `ValueError` rather than writing a non-standard JSON token, guaranteeing every provenance and result JSON stays strictly machine-parseable. In the optimizer's log sections, `_log_value` formats floats with `format(float(value), '.17g')` — enough digits to round-trip a IEEE-754 double — and booleans as lowercase `true`/`false`. On the read side, the study layer parses `results.csv` with `float_precision='round_trip'`, so scored values extracted for ranking are bit-faithful to what the scorer wrote. Back-calculated SAXS profiles saved by the CLI likewise use `json.dump(..., allow_nan=False)`.

| I/O surface | Function | Precision contract |
|---|---|---|
| Provenance JSON | `write_json` | `indent=2, allow_nan=False` — valid JSON or hard failure |
| Synergy log sections | `_log_value` | `.17g` float formatting, round-trippable |
| Score CSV consumption | `pd.read_csv(..., float_precision='round_trip')` | No silent decimal truncation on ranking inputs |
| New SAXS profiles | `json.dump(..., allow_nan=False)` | Finite values only, standard JSON |

Sources: [covariance.py](src/xeisd/components/covariance.py#L308-L310), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L158-L166), [study.py](src/xeisd/components/study.py#L80-L84), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L880-L886)

## Guardrails That Preserve Reproducibility Across Configuration Layers

The study layer defends its reproducibility contract against its own users. `_args` rejects any user-supplied `score_args`/`search_args`/generator `args` entries whose keys collide with a **reserved option blocklist** (`-pdbs`, `-rs`, `-eps`, `-nex`, `--saxs-backend`, `--save-saxs-profiles`, etc.) — these are owned by the study because they define identity (paths, sizes, seeds) and must not diverge between the study's own bookkeeping and the executed child commands. `_search_settings` goes further: it parses both the monad baseline (`-fc 1 -eps 1`) and the search configuration through the *same* argument parser, then fails if any scoring control (outside the whitelisted `search_fields` like `mode`/`mc_beta`/reweight switches) differs between the two — enforcing the invariant that single-conformer references and ensemble searches share identical scoring settings. Finally, `_result` validates each epoch's output before acceptance: row/shape dimensions, finiteness of every component score, and weight vectors that are finite, nonnegative, and summing to one — malformed epochs raise instead of silently entering the summary.

Sources: [study.py](src/xeisd/components/study.py#L165-L190), [study.py](src/xeisd/components/study.py#L80-L105), [study.py](src/xeisd/components/study.py#L278-L282)

## What the Guarantees Cover — and What They Do Not

The guarantees are precise about scope. **Covered**: input identity (hashes of experiments, predictions, pool conformers, generator inputs), execution identity (byte-exact config snapshot, full `argv` journal, per-epoch command logs), stochastic identity (one declared seed with deterministic per-epoch and per-call derivation), ordering identity (canonical natural sort), and result integrity (finiteness/shape validation, refuse-to-overwrite output tree, `COMPLETE` certification). **Not covered by the ledger**: library and dependency versions are not recorded in the study output tree — the environment fingerprint consists of the echoed command line via `libcli.get_cli_command()` (logged at run start and again at `Finished`) plus the `-v/--version` flag available on demand. A practical consequence: a study replayed from `commands.jsonl` reproduces its algorithmic trajectory for the same seed, but consumers comparing across environments should independently pin their `requirements.yml`/`requirements.txt` environment, since the journal deliberately records *commands*, not *containers*.

| Reproduction goal | Minimum facts needed | Where recorded |
|---|---|---|
| Re-run the whole study | Config + resolved commands | `study.json` snapshot, `commands.jsonl` |
| Reproduce one epoch's trajectory | Seed and epoch index | `-rs` value in journal `argv`; `es{N}` name |
| Verify inputs were not swapped | Original digests | `input_provenance.json`, `pool.csv`, `generator_inputs.json` |
| Trust a completed result set | Absence of `STALE.json` + presence of `COMPLETE` | Output tree root |
| Reconstruct the winning ensemble | Member indices and weights | `indices.csv`, `winning_members.csv`, `ensemble_sizes.csv` |

Sources: [libcli.py](src/xeisd/libs/libcli.py#L23-L25), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L655-L656), [cli_optimize.py](src/xeisd/clis/cli_optimize.py#L1044-L1048), [libcli.py](src/xeisd/libs/libcli.py#L139-L157)

## Where to Go Next

The provenance ledger is produced by the orchestration machinery described in [JSON Study Configuration](14-json-study-configuration) and [Conformer Generation Pipeline](15-conformer-generation-pipeline) — the `generator` and `search` blocks you hash-tracked here are specified there. The stochastic behavior whose seeds you just traced is governed by [Exchange Optimizer and Epochs](10-exchange-optimizer-and-epochs) and [Metropolis versus Max Acceptance](11-metropolis-versus-max-acceptance); the external SAXS calculators that appear in `commands.jsonl` invocations are covered in [SAXS Backends: CRYSOL and Pepsi-SAXS](17-saxs-backends-crysol-and-pepsi-saxs). To see how these guarantees are themselves verified, continue to [Testing and Validation Suite](22-testing-and-validation-suite).