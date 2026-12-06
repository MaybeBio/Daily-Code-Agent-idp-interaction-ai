

The `tests/` directory contains a self-contained regression suite for the LIS CLI, built around one central artifact: a **synthesized minimal AlphaFold 3 output fixture**. The suite exists to lock in two behavioral contracts — correct detection of the *official local* AF3 output layout (the fix for issue #14) and the "PAE-source generosity" that came with it — plus the manifest escape hatch and the security-gated pickle path. Everything is written as a plain Python script with zero external test dependencies: no pytest, no unittest, just assertions, subprocesses, and exit codes. This page explains how the suite is organized, how the fixture is engineered, and how to run and extend it.

Sources: [test_local_af3.py](tests/test_local_af3.py#L1-L6), [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L1-L8)

## Test Suite Architecture: A Zero-Dependency Runner

The entire suite lives in a single executable script, `tests/test_local_af3.py`, designed to run as `python tests/test_local_af3.py` with **exit 0 meaning all checks passed and 1 meaning at least one check failed** — a protocol that works identically for a human terminal and a CI job. Instead of a test framework, the script maintains a `failures` list and a five-line `check(cond, msg)` helper that prints `  ok  ` or `  FAIL ` per assertion and appends failures. Because the script imports `lis` by inserting the repo root into `sys.path`, it tests the real module in-place with no installation step.

Sources: [test_local_af3.py](tests/test_local_af3.py#L7-L18), [test_local_af3.py](tests/test_local_af3.py#L124-L125)

The suite is deliberately **layered from cheap to expensive**: filename-only unit checks run first (no file I/O at all), in-memory behavioral checks follow, and only then do full subprocess end-to-end runs execute the actual CLI. This ordering means a detection regression fails in milliseconds, while slower pipeline runs only execute if the earlier contracts hold. The six layers are examined in detail below.

Sources: [test_local_af3.py](tests/test_local_af3.py#L20-L43)

## The Fixture: A Synthesized Local-AF3 Job

Real AF3 outputs are heavyweight — thousands of tokens, multi-megabyte JSON. The fixture generator `tests/make_local_af3_fixture.py` instead synthesizes a **minimal but valid** official local-AF3 output: a 2-chain dimer of 3 alanine residues each, small enough to run in milliseconds yet structured enough to exercise the real mmCIF parser, PAE extractor, and scoring math. The geometry is engineered so the dimer produces a *non-trivial* iLIS: chains are placed along the same x-axis with a 5 Å backbone separation, keeping several Cβ pairs under the 8 Å contact cutoff (driving cLIR) while the synthetic PAE matrix keeps inter-chain error low (driving LIR).

Sources: [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L1-L8), [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L16-L23)

The precise atom placement follows a repeatable formula — `x = residue × 4.0`, `z = 0`, and a chain-dependent y offset per atom name — yielding these inter-chain gaps:

| Atom | Chain A (y) | Chain B (y) | Inter-chain gap |
|------|-------------|-------------|-----------------|
| N | −0.5 | 4.5 | 5.0 Å |
| CA | 0.0 | 5.0 | 5.0 Å |
| C | 0.5 | 5.5 | 5.0 Å |
| O | 1.0 | 6.0 | 5.0 Å |
| CB | 1.5 | 8.5 | 7.0 Å |

Every gap sits below the CLI's default 8 Å `--cb-cutoff`, guaranteeing contacts. The Cβ offset is asymmetric (1.5 vs 3.5) to mimic real backbone/Cβ geometry, and the pickle-path test in `test_local_af3.py` reconstructs this exact coordinate scheme inline, keeping both fixtures geometrically consistent.

Sources: [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L19-L23), [test_local_af3.py](tests/test_local_af3.py#L84-L94)

The synthetic confidence JSON encodes a 6×6 PAE matrix with three value classes, chosen so the interface is confidently modeled under default cutoffs:

| PAE value | Token pairs | Rationale |
|-----------|-------------|-----------|
| 0.5 | diagonal (i == j) | self-alignment error |
| 2.0 | same chain, i ≠ j | intra-chain confidence |
| 5.0 | inter-chain | interface PAE — below the default 12 `--pae-cutoff`, so the interface registers as low-error (LIR) |

Alongside `pae`, the fixture supplies `token_chain_ids`, `token_res_ids`, `atom_plddts` (90.0 for all 30 atoms), `contact_probs`, and a summary block (`iptm` 0.85, `ptm` 0.80, `chain_pair_iptm`) so companion-metric extraction is also exercised end-to-end.

Sources: [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L43-L57), [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L59-L66)

The fixture's file layout mirrors the official `google-deepmind/alphafold3` local output exactly — name-prefixed files with no `_N` index, plus per-seed/sample subdirectories:

```
dimer_A_B/
├── dimer_A_B_model.cif                     # top-level "best" model
├── dimer_A_B_confidences.json              # the real PAE lives here
├── dimer_A_B_summary_confidences.json
├── dimer_A_B_data.json                     # AF3 *input* — decoy, NO PAE
├── dimer_A_B_ranking_scores.csv
├── seed-1_sample-0/
│   ├── dimer_A_B_seed-1_sample-0_model.cif
│   ├── dimer_A_B_seed-1_sample-0_confidences.json
│   └── dimer_A_B_seed-1_sample-0_summary_confidences.json
└── seed-1_sample-1/
    └── ... (same trio)
```

Sources: [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L73-L88)

One deliberate trap is baked in: `*_data.json` is the AF3 *input* file and **carries no PAE**. Both the local-AF3 finder and the generic finder must pair structures with the sibling `*_confidences.json`, never the input JSON — and the test suite asserts this pairing explicitly at two independent layers. This guards against the plausible bug of a greedy filename matcher grabbing `*_data.json` because it shares the model's name prefix.

Sources: [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L68-L71), [test_local_af3.py](tests/test_local_af3.py#L35-L36)

> [!TIP]
> The local-AF3 detector in `detect_platform` is deliberately placed **last** among all platform checks (lines 366–375 of lis.py). The code comment states the invariant directly: it can only *upgrade* a folder that every other detector rejected — it can never re-classify one that already works. Layer 2's regression checks exist precisely to enforce this ordering invariant.

> [!TIP]
> The fixture contains **three** `*_model.cif` files (top-level + two seed-sample dirs), yet Layer 1 asserts `find_models` yields exactly **two** models. That is intentional: `_find_af3_local` prefers the per-sample ensemble because the top-level model is just a copy of the best sample — the check would fail loudly if that preference ever regressed.

The following diagram shows the data flow the end-to-end layer exercises: the synthesized fixture flows through the actual pipeline functions, and the assertion closes the loop on the CSV output. (Read it as: every box in the middle is production code, not test double.)

```mermaid
flowchart LR
    subgraph FIX["fixture: dimer_A_B/ — synthesized in a temp dir"]
        CIF["*_model.cif<br/>2 chains × 3 ALA, 7 Å Cβ gap"]
        CONF["*_confidences.json<br/>6×6 PAE: 0.5 / 2.0 / 5.0"]
        SUM["*_summary_confidences.json<br/>iptm 0.85 · ptm 0.80"]
        DATA["*_data.json<br/>input only — NO PAE"]
        SUB["seed-1_sample-0/1/"]
    end
    subgraph PIPE["lis.py under test"]
        D["detect_platform<br/>(local-AF3 detector)"] --> FM["find_models →<br/>_find_af3_local"]
        FM --> EP["extract_pae"]
        EP --> SC["contact map + PAE<br/>transform → iLIS"]
        SC --> CSV["CSV rows"]
    end
    FIX --> D
    CSV --> A{"assert:<br/>every row iLIS > 0"}
```

Sources: [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L2-L5), [test_local_af3.py](tests/test_local_af3.py#L54-L63)

## The Six Verification Layers

Each layer targets one contract of the pipeline. The execution order below is the literal control flow of the script — cheap checks gate expensive ones:

```mermaid
flowchart TD
    A["python tests/test_local_af3.py"] --> B["insert repo root in sys.path, import lis"]
    B --> L1["Layer 1 · filename-only local-AF3 detection"]
    B --> L2["Layer 2 · platform regression trio"]
    B --> L3["Layer 3 · generic PAE-source generosity"]
    L1 --> L4["Layer 4 · end-to-end fixture run (subprocess)"]
    L2 --> L4
    L3 --> L4
    L4 --> L5["Layer 5 · manifest escape hatch"]
    L5 --> L6["Layer 6 · pickle security gate (subprocess)"]
    L6 --> G{"failures empty?"}
    G -- yes --> P["print ALL PASS · exit 0"]
    G -- no --> F["print FAILED: N check(s) · exit 1"]
```

Sources: [test_local_af3.py](tests/test_local_af3.py#L1-L6), [test_local_af3.py](tests/test_local_af3.py#L124-L125)

| # | Layer | Key assertion | lis.py surface exercised |
|---|-------|---------------|--------------------------|
| 1 | Filename-only local-AF3 detection | detects as `alphafold3`; 2 models per seed_sample; PAE source is `*_confidences.json`, never `*_data.json` | `detect_platform` local block; `find_models` → `_find_af3_local` |
| 2 | Platform regression trio | indexed AF3, ColabFold, and plain cif+json detection unchanged | standard detectors in `detect_platform` |
| 3 | Generic PAE-source generosity | `p_scores.json` chosen over the decoy `p_data.json` | `_find_generic` filter + rescan |
| 4 | End-to-end local-AF3 run | CLI writes a CSV and every row has `iLIS > 0` | full pipeline via `python lis.py` |
| 5 | Manifest escape hatch | glob mode pairs declared PAE and carries `pae_key`; explicit `models` maps directly; layout vs platform distinguished | `_find_from_manifest`, `manifest_has_layout`, `extract_pae` |
| 6 | Pickle security gate | refuses `.pkl` without `--allow-pickle`; prints a hint; succeeds with the flag | `extract_pae` pickle branch, CLI flag |

Sources: [test_local_af3.py](tests/test_local_af3.py#L20-L122), [lis.py](lis.py#L366-L375)

**Layer 1** is the heart of the issue-#14 regression. It passes a file list shaped like a real local-AF3 job *plus a read function that always returns `None`* — proving detection and model discovery are purely filename-driven and never need to read a PAE file. It then asserts the per-sample ensemble contract (exactly 2 models from 3 candidate CIFs) and the PAE-pairing contract in a single check: every model's PAE path ends with `_confidences.json` and never with `_data.json`.

Sources: [test_local_af3.py](tests/test_local_af3.py#L20-L36), [lis.py](lis.py#L546-L578)

**Layers 2 and 3** guard the blast radius of the fix. Layer 2 re-verifies that the three pre-existing detection outcomes (indexed AF3, ColabFold, generic) still resolve identically — the price of adding a new detector late in the chain is that it must not disturb earlier matches. Layer 3 builds an in-memory file set where `p_data.json` is a PAE-less decoy and `p_scores.json` carries a real `predicted_aligned_error` matrix, then asserts the generic finder picks the PAE-bearing file. This verifies both halves of the generosity mechanism: the non-PAE candidate filter and the "if the chosen file has no readable PAE, rescan" fallback.

Sources: [test_local_af3.py](tests/test_local_af3.py#L38-L52), [lis.py](lis.py#L937-L943), [lis.py](lis.py#L968-L978)

**Layer 4** is the only check that runs the actual CLI as a subprocess: it invokes the fixture generator into a fresh temp directory, runs `python lis.py <job>`, then parses the emitted `dimer_A_B_lis_analysis.csv` and asserts every row has a positive `iLIS`. This is the minimal invariant that the parse → align → score → write chain works on genuine local-AF3-shaped input — a positive iLIS requires correct mmCIF coordinate parsing, correct 6×6 PAE extraction, token alignment, *and* a non-empty contact-filtered interface.

Sources: [test_local_af3.py](tests/test_local_af3.py#L54-L63), [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L1-L8)

**Layer 5** covers the manifest "declare your data" escape hatch with four checks: glob mode must pair the declared `*_ae.json` (not the decoy `x_data.json`) and carry `pae_key` as the extra tuple element; explicit `models` entries must map structure/PAE paths verbatim; `manifest_has_layout` must distinguish a *layout* declaration from a mere `platform` hint; and `extract_pae` must honor a manifest-declared, non-standard PAE key (`my_pae`). Together these pin the contract that a manifest overrides auto-detection without touching the scoring core.

Sources: [test_local_af3.py](tests/test_local_af3.py#L65-L79), [lis.py](lis.py#L1021-L1076), [lis.py](lis.py#L1174-L1182)

**Layer 6** tests the security boundary around pickle deserialization. Unpickling executes arbitrary code, so `extract_pae` refuses `.pkl`/`.pickle` files unless `allow_pickle=True` — and that path is *only* reachable through an explicit manifest `pae` entry, never auto-detection. The layer verifies the refusal at unit level, then goes end-to-end: it builds a 2-chain PDB inline (same geometry as the fixture), writes an AF2-style `result_*.pkl` with `predicted_aligned_error`, and a `lis.json` manifest. Without the flag, the CLI must fail *with a `--allow-pickle` hint in its output*; with the flag, it must produce a positive iLIS. The hint assertion matters operationally — the CLI routes all failure messages to stderr even when stdout is captured by the progress bar, so the hint always reaches the log.

Sources: [test_local_af3.py](tests/test_local_af3.py#L81-L122), [lis.py](lis.py#L1130-L1164), [lis.py](lis.py#L3034-L3037), [lis.py](lis.py#L2928-L2932)

## Running the Suite

The suite has no dependencies beyond the LIS runtime itself (numpy, scipy) and runs from the repo root in seconds. A typical pass prints one line per check followed by the summary:

```
$ python tests/test_local_af3.py
  ok   local AF3 layout detects as alphafold3
  ok   per-sample ensemble yields one model per seed_sample (got 2)
  ok   PAE source is *_confidences.json, never the *_data.json input
  ok   indexed (standard) AF3 still detects as alphafold3
  ...
  ok   end-to-end .pkl PAE with --allow-pickle produces a positive iLIS ([0.61, 0.61])

ALL PASS
$ echo $?
0
```

When a check fails, the script prints `  FAIL ` with the exact assertion message and, at the end, `FAILED: N check(s)` before exiting 1 — the message text is written to be self-diagnosing, so the failing contract is usually identifiable from the output alone.

Sources: [test_local_af3.py](tests/test_local_af3.py#L14-L18), [test_local_af3.py](tests/test_local_af3.py#L124-L125)

For debugging a Layer 4 failure, regenerate the fixture into a persistent directory and run the CLI manually — the same two subprocess calls the test performs:

```
python tests/make_local_af3_fixture.py /tmp/lis_fixture   # writes /tmp/lis_fixture/dimer_A_B/
python lis.py /tmp/lis_fixture/dimer_A_B --no-skip-existing
```

You can then inspect `dimer_A_B_lis_analysis.csv` directly or vary `--pae-cutoff` / `--cb-cutoff` to isolate whether discovery, extraction, or scoring is at fault. (The fixture generator's default output is `tests/fixtures` when no argument is given.)

Sources: [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L9-L14), [test_local_af3.py](tests/test_local_af3.py#L56-L59)

## Troubleshooting Guide

Each failure message maps to one specific contract in the pipeline:

| Symptom (check message) | Root cause | Where to investigate |
|--------------------------|-----------|----------------------|
| `FAIL local AF3 layout detects as alphafold3` | A detector added *before* the local block now matches first, violating the "placed LAST" ordering invariant | `detect_platform` ordering, lis.py L274–L377; see [Platform Auto-Detection Strategies](10-platform-auto-detection-strategies) |
| `FAIL per-sample ensemble yields one model per seed_sample` | `_find_af3_local` returned the top-level copy instead of preferring seed-sample subdirs (or vice versa, yielding 3) | lis.py L559–L578 |
| `FAIL PAE source is *_confidences.json...` | PAE pairing grabbed the input `*_data.json` sibling | sibling-requirement logic, lis.py L566–L570 |
| `FAIL indexed (standard) AF3 still detects...` / `ColabFold still detects...` | The local detector (or a new one) is shadowing an earlier platform match | detector order in `detect_platform` |
| `FAIL generic picks the PAE json...` | `is_non_pae` filter or the generosity rescan regressed | lis.py L937–L978 |
| `FAIL end-to-end ... positive iLIS` | Deeper regression in parsing, token alignment, or scoring — reproduce manually with the fixture dir | regenerate fixture + run `lis.py` by hand |
| `FAIL without --allow-pickle the .pkl fails with a hint` | The CLI swallowed the error (or lost the hint on stderr) | `_progress` error surfacing, lis.py L2928–L2932 |

Sources: [test_local_af3.py](tests/test_local_af3.py#L20-L122), [lis.py](lis.py#L366-L375)

## Extending the Suite

New checks follow one of two established patterns, and choosing correctly keeps the suite fast and diagnosable. The in-memory pattern (Layers 1, 2, 3, 5) constructs file *names* and, when needed, a dict-backed `read_fn` lambda — no disk I/O, millisecond execution, pinpoint failure isolation. The subprocess pattern (Layers 4, 6) generates real files into a `tempfile.mkdtemp()` directory and invokes `python lis.py` for granted end-to-end coverage at the cost of a full pipeline run.

| Aspect | In-memory unit check | Subprocess end-to-end |
|--------|----------------------|------------------------|
| File access | `read_fn` backed by a dict (or `none` lambda) | real filesystem + real readers |
| Scope | one function's contract | detect → discover → extract → score → CSV |
| Speed | milliseconds | full CLI invocation |
| Failure diagnosis | names the exact function | needs manual reproduction |

Sources: [test_local_af3.py](tests/test_local_af3.py#L31-L31), [test_local_af3.py](tests/test_local_af3.py#L46-L52), [test_local_af3.py](tests/test_local_af3.py#L55-L59)

When adding coverage, respect the suite's invariants: keep it framework-free (append `check()` calls and let the `failures` accumulator handle reporting), keep it deterministic (temp dirs, fixed synthetic values), and place a new platform detector's regression *before* adding the detector itself — Layer 2 exists precisely because detection changes ripple outward. If a new input format needs a fixture, extend `make_local_af3_fixture.py` (or add a sibling generator) rather than committing binary test data; the current fixture's ~90 lines produce the entire job from three small functions (`make_cif`, `make_confidences`, `make_summary`), a pattern that scales to new layouts without bloating the repo.

Sources: [test_local_af3.py](tests/test_local_af3.py#L14-L18), [make_local_af3_fixture.py](tests/make_local_af3_fixture.py#L25-L66)

The two manifest declaration modes checked in Layer 5 are worth internalizing if you extend coverage to exotic layouts — they are the suite's model for "test the contract, not the coincidence":

| Mode | Manifest shape | Best suited for |
|------|----------------|-----------------|
| Glob | `{"structure": "*.cif", "pae": "*_ae.json", "pae_key": "..."}` | a uniform naming scheme across many models |
| Explicit `models` | `{"models": [{"name", "structure", "pae", "summary"}]}` | one-off, irregular layouts needing exact paths |

Sources: [test_local_af3.py](tests/test_local_af3.py#L66-L74), [lis.py](lis.py#L1026-L1056)

## Where This Fits in the Documentation

The suite is the executable specification for three sibling topics: the detection ordering it protects is dissected in [Platform Auto-Detection Strategies](10-platform-auto-detection-strategies); the manifest mechanism it verifies is detailed in [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration); and the pipeline it runs end-to-end is framed in [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview). For the math behind the `iLIS > 0` assertion, see [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math), and for the CSV it validates, see [CSV Output Column Reference](17-csv-output-column-reference). To continue through this catalog section, the previous page covers [Notebooks and Metric Evolution History](18-notebooks-and-metric-evolution-history), and the next page moves from local testing to the hosted tooling in [LIVIA Web Tool and FlyPredictome](20-livia-web-tool-and-flypredictome).
