

When you point `lis.py` at a folder or archive of structure-prediction outputs, the first architectural decision the pipeline makes is: *which tool produced these files?* This page explains how that decision is made. The CLI supports **nine layout families** — AlphaFold3 (including the official *local* output, the AF3 Server layout, Tamarind, and Protenix-v2), ColabFold, AlphaPulldown (AF-Multimer), Boltz, Chai-1, OpenFold3, ESMFold2 (API and native folder layouts), plus a Generic fallback — and it classifies all of them from **filenames alone**, with exactly one content-reading exception. We walk through the detection contract, the ordered cascade of signature rules, how a detected platform token is dispatched into model discovery, and the three override layers that escape hatch when auto-detection is wrong. This page sits between the pipeline overview [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview) and the finder details in [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration).

Sources: [lis.py](/lis.py#L2-L12), [README.md](/README.md#L117-L120)

## The Detection Contract: Filenames First

The entry point is `detect_platform(filenames, read_fn)`, which receives the list of relative file paths produced by `scan_files()` and returns a single lowercase platform token. The design rests on three verifiable principles. First, **normalization happens before detection**: `scan_files()` strips `.gz`/`.xz` suffixes from names and flattens nested zip archives into a single namespace, so every regex downstream operates on clean paths and detection never needs to reason about compression. Second, **detection is name-based, not content-based** — `read_fn` (the lazy file-content reader) is consulted in only one place, so the classifier can run on a zip's namelist without decompressing a byte of payload. Third, **every rule requires two independent signals** — a structure file pattern *and* a PAE/confidence file pattern — before committing to a platform, which is what makes misclassification of a folder that merely contains a stray `.json` unlikely.

Sources: [lis.py](/lis.py#L79-L85), [lis.py](/lis.py#L105-L133), [lis.py](/lis.py#L274-L276)

The single content read is also the most subtle rule in the file. The Tamarind/OpenFold3 layout (`result_sample_N_model.pdb` + `result_sample_N_confidences.json`) is *shared* by two different tools, so detection opens the sibling `experiment_config.json` and inspects its `inference_ckpt_path` field: if the checkpoint path contains `of3`, the token is `openfold3`; otherwise it falls through to `alphafold3`. If the config is missing or unparseable, the rule degrades gracefully to `alphafold3`. Every other rule in the cascade is pure pattern matching on basenames or directory structure.

Sources: [lis.py](/lis.py#L278-L292)

> [!TIP]
> Because compression suffixes are stripped during the scan and content is decompressed lazily inside `_decode_content()` only when a file is actually read, detection and discovery run at namelist speed even on large multi-gigabyte archives. The cost of platform identification is one regex pass over the filename list — nothing is inflated or parsed until a model tuple is processed.

## The Ordered Detection Cascade

`detect_platform` is a strictly ordered sequence of if-blocks, each guarded by a comment documenting the layout it matches. The order is not cosmetic — it resolves real signature collisions between platforms. The table below lists every rule in evaluation order, with the exact filename signals each one requires:

| Order | Token returned | Structure signal | PAE/confidence signal | Scope |
|---|---|---|---|---|
| 1 | `openfold3` / `alphafold3` | `result_sample_N_model.pdb` | `result_sample_N_confidences.json` + `experiment_config.json` check | basename + content |
| 2 | `alphafold3` | `*_model_N.cif` | `*_summary_confidences_N.json` + `*_full_data_N.json` | basename |
| 3 | `alphafold3` | `*_sample_N.cif` | `*_summary_confidence_sample_N.json` + `*_full_data_sample_N.json` (Protenix-v2) | basename |
| 4 | `alphafold3` | `seed-N_sample-M/model.cif` | `seed-N_sample-M/confidences.json` | directory path |
| 5 | `colabfold` | `*_unrelaxed_rank_N.pdb/.cif` | `*_scores_rank_N.json` | basename |
| 6 | `alphapulldown` | — | `pae_model_N_*.json` + `confidence_model_N_*.json` | basename |
| 7 | `boltz` | any `.cif`/`.pdb` | `confidence_*.json` | basename |
| 8 | `chai` | `pred.(rank_N\|model_idx_N).cif` | `scores.(rank_N\|model_idx_N).(json\|npz)` | basename |
| 9 | `esmfold2` | `*_model.pdb` | `*_pae.json` | basename |
| 10 | `esmfold2_native` | ≥1 `.pdb`/`.cif` (any compression) in a folder | ≥1 `.npy`/`.npz` in the same folder | directory grouping |
| 11 | `alphafold3` | `*_model.cif` | `*_confidences.json` + `*_summary_confidences.json` (official local AF3) | basename |
| 12 | `generic` | — | fallback when nothing matched | — |

Sources: [lis.py](/lis.py#L274-L377)

Two ordering constraints are load-bearing and documented in the code itself. The AlphaPulldown rule must precede Boltz because **both platforms emit files starting with `confidence_`** — without the priority, a Boltz directory whose structure files were absent would be claimed by the narrower AlphaPulldown signature first, and vice versa a Boltz run could shadow AlphaPulldown's `pae_model_N_*` files. The comment at the guard states this explicitly: *"Must come before Boltz because both have confidence_*.json files."*

Sources: [lis.py](/lis.py#L321-L333)

The second constraint is the placement of the official local AlphaFold 3 rule at position 11, immediately before the generic fallback. Its signatures (`*_model.cif`, `*_confidences.json`, `*_summary_confidences.json`) are deliberately *loose suffixes* that could in principle overlap other layouts, so the rule is commented as **upgrade-only**: *"Placed LAST, so it only upgrades a folder that every other platform rejected — it can never re-classify one that already works."* This is a conservative-inference design: specific, distinctive signatures claim folders first; the loose rule mops up only unclaimed input.

Sources: [lis.py](/lis.py#L366-L375)

Note also that rules 3 and 11 return the token `alphafold3` rather than a Protenix- or local-specific token. The classification and discovery layers are decoupled: the platform token selects a *discovery strategy* (see next section), and the AF3 strategy itself understands all four AF3-family layouts (standard, Protenix, Tamarind, server, and local) internally.

> [!TIP]
> Rule 10 (`esmfold2_native`) is the only format-flexible rule: instead of matching names, it groups files by directory and asks a structural question — does this folder contain at least one structure file *and* at least one PAE-style array (`.npy`/`.npz`)? This is why arbitrary tool layouts that follow the "one folder per pair" convention work without any LIS-side changes: the folder basename becomes the prediction name, and sample pairing is handled later by longest-common-prefix logic in the finder.

Sources: [lis.py](/lis.py#L347-L364)

## From Platform Token to Model Discovery

Detection does not process anything itself — it returns a token that `find_models(filenames, platform, read_fn)` dispatches to a dedicated `_find_*` function. The dispatch is a clean strategy-pattern mapping, with `openfold3` deliberately routed through the same `_find_af3` path as `alphafold3`, and an important secondary path: if `_find_af3` yields nothing for an `alphafold3`-classified folder, `find_models` falls back to `_find_af3_local` to catch the official DeepMind layout that the indexed and server detectors miss. Every finder yields a uniform 7-element tuple — `(name, rank, model, struct_path, pae_path, scores_path, fmt)` — which is the pipeline's atomic unit of work, processed one model at a time downstream.

Sources: [lis.py](/lis.py#L395-L425)

```mermaid
flowchart LR
    IN["folder / zip / tar.zstd"] --> SCAN["scan_files()<br/>normalize names, flatten nested zips"]
    SCAN --> NAMES["relative path list + lazy read_fn"]
    NAMES --> MF["load_manifest()<br/>lis.json among inputs?"]
    NAMES --> DP["detect_platform()"]
    DP --> TOKEN["platform token"]
    MF --> PREC{"manifest_has_layout()?"}
    PREC -- "yes" --> FMAN["_find_from_manifest()"]
    PREC -- "no" --> RUNP["run() precedence:<br/>--platform > manifest hint > auto"]
    RUNP --> TOKEN
    TOKEN --> DISP["find_models() dispatch"]
    DISP --> FINDERS["_find_colabfold / _find_af3<br/>_find_af3_local / _find_alphapulldown<br/>_find_boltz / _find_chai<br/>_find_esmfold2 / _find_esmfold2_native<br/>_find_generic"]
    FMAN --> TUP
    FINDERS --> TUP["(name, rank, model, struct,<br/>pae, scores, fmt)"]
    TUP --> PROC["_do_process() per model"]
    PROC --> CSV["incremental CSV rows"]
```

The platform token survives past discovery and into computation: `_do_process()` receives it as `detected` and uses it for one behavior switch — AlphaPulldown inputs get an extra scalar-extraction step that reads exact per-model `ipTM`/`pTM` from `ranking_debug.json` (reconstructing `pTM` algebraically from the AF-Multimer composite `0.8·ipTM + 0.2·pTM`). No other platform branches on the token at compute time; PAE and confidence parsing are format-probed per file rather than platform-hardcoded.

Sources: [lis.py](/lis.py#L2717-L2754)

## Finder Pairing Strategies

Each `_find_*` function embodies a pairing strategy for joining structure files with their PAE/confidence files, and the strategies form a useful comparison for understanding robustness trade-offs:

| Strategy | Used by | Mechanism | Failure mode defended against |
|---|---|---|---|
| Exact sibling name | `_find_af3` | `{prefix}_full_data_{idx}.json` looked up via basename map | missing partner → model silently skipped |
| Prefix guard | `_find_colabfold` | scores file must start with `{prefix}_scores_`, not merely contain the prefix | prefix-collision when one prediction name is a prefix of another (`AAA___BBB` vs `AAA___BBB___CCC`) |
| Directory grouping + rank manifest | `_find_alphapulldown` | builds per-directory `pae_by_id`/`conf_by_id`/`struct_by_id` maps; reads `ranking_debug.json` order for true ranks; prefers `relaxed_` over `unrelaxed_` | three degrade paths: rank-ordered → sorted-id → `ranked_N.pdb` with mandatory manifest |
| Model-index matching | `_find_boltz` | extracts `model_N` index, matches confidence/pae by index with positional fallback | index absent → enumeration order |
| Directory + name convention | `_find_chai`, `_find_esmfold2` | fixed `pred./scores./pae.` or `_model/_pae` sibling conventions | fixed layouts, low ambiguity |
| Longest-common-prefix (LCP) | `_find_esmfold2_native` | sample ID = stem minus shared prefix; IDs appearing in both struct- and PAE-sets are paired | unpairable IDs → falls back to first struct/PAE as a single model |
| Name → index → positional | `_find_generic` | PAE json sharing the structure's name, then its numeric index, then positional | decoy JSON shadowing (see below) |

Sources: [lis.py](/lis.py#L428-L468), [lis.py](/lis.py#L471-L543), [lis.py](/lis.py#L581-L700), [lis.py](/lis.py#L703-L761), [lis.py](/lis.py#L764-L807), [lis.py](/lis.py#L810-L917), [lis.py](/lis.py#L920-L980)

Two finder behaviors deserve emphasis because they define the boundary between naming-based and content-based logic. `_find_af3_local` implements a *preference order*, not just a match: when both the per-sample ensemble (`seed-S_sample-M` subdirectories) and the top-level `job_model.cif` exist, it yields only the ensemble — because the top-level model is a copy of the best sample and would double-count it. Meanwhile `_find_generic` adds a content-level "generosity" pass: after its candidate PAE is chosen by naming, it actually attempts to parse that file, and if no PAE is readable, it rescans remaining JSON/NPZ candidates for one that contains a usable matrix. Together with the exclusion of known non-PAE JSONs (`*_data.json` input files, `ranking_debug`, summary/config files) from the candidate pool, this means the generic finder can rescue a layout it never saw before — but only when the naming-based pick already failed.

Sources: [lis.py](/lis.py#L546-L578), [lis.py](/lis.py#L920-L980)

## The Override Hierarchy

Auto-detection is a heuristic, and the pipeline formalizes three escape layers with a strict precedence order resolved in `run()`:

1. **`lis.json` manifest with a layout** (`models` list or `pae` glob present) — the manifest finder replaces discovery entirely; the token becomes the manifest's `platform` value or the literal `manifest`.
2. **`--platform` CLI flag** — forces one of the eight choice tokens (`alphafold3`, `alphapulldown`, `colabfold`, `boltz`, `chai`, `openfold3`, `esmfold2`, `generic`); note it takes precedence over a manifest's platform-only hint.
3. **Manifest platform-only hint** — a `lis.json` containing just `{"platform": "boltz"}` acts like `--platform` when no flag is given.
4. **Auto-detect** — the cascade described above, the default.

| Mechanism | Scope | Precedence | Security gate |
|---|---|---|---|
| `lis.json` full layout | picks exact structure/PAE files; may declare a custom `pae_key` as the 8th tuple element | highest | none |
| `--platform` | selects a built-in finder | above manifest hint | none |
| manifest `platform` hint | same as `--platform` | below `--platform` | none |
| auto-detect | full cascade | lowest | none |
| `--allow-pickle` + manifest `pae` | lets PAE come from a raw AF2 `result_*.pkl` | requires explicit manifest entry | `extract_pae` refuses `.pkl` unless the flag is set |

Sources: [lis.py](/lis.py#L2837-L2852), [lis.py](/lis.py#L3022-L3037), [lis.py](/lis.py#L1083-L1092)

```mermaid
flowchart TD
    S["run() begins"] --> M{"lis.json found?<br/>(input folder or --manifest)"}
    M -- "no" --> P{"--platform given?"}
    M -- "yes" --> L{"has 'models' or 'pae'?"}
    L -- "yes" --> MR["manifest finders handle everything<br/>detected = manifest platform or 'manifest'"]
    L -- "no (platform-only hint)" --> P
    P -- "yes" --> F["forced finder<br/>find_models(filenames, platform)"]
    P -- "no" --> A["detect_platform() cascade"]
    F --> D["find_models dispatch"]
    A --> D
    MR --> D
```

The manifest is intentionally minimal — every field optional, globs matched on basenames relative to the manifest's own directory, and `manifest_has_layout()` explicitly distinguishes a *layout declaration* (which bypasses detection) from a mere *platform hint* (which only overrides the token). The security gating of pickle-based PAE sources is part of this layer rather than the detection layer: `extract_pae` will not unpickle anything unless `--allow-pickle` is combined with an explicit manifest `pae` entry, because unpickling executes arbitrary code. The full manifest syntax and worked examples belong to [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration); here we only note its role as the highest-precedence detection override.

Sources: [lis.py](/lis.py#L987-L1023), [lis.py](/lis.py#L1026-L1076)

## Verification: Detection as a Tested Contract

The detection cascade is treated as a regression-tested contract rather than incidental code. `tests/test_local_af3.py` asserts, first, that the local-AF3 layout detects as `alphafold3` *from filenames only* — the test passes a `read_fn` that returns `None` for everything, proving no content read is involved. Second, it pins the platform token outcomes of the existing formats (standard AF3, ColabFold, plain cif+json → `generic`) so that adding new rules cannot silently reclassify working inputs. Third, it verifies the generic finder's generosity — a decoy `*_data.json` must not shadow the real PAE JSON — and the manifest glob/explicit modes, including that `pae_key` survives into the model tuple. Finally, an end-to-end run against a synthetic local-AF3 dimer fixture confirms the detected platform produces a valid positive `iLIS` in the CSV, and the `.pkl` path confirms both the refusal-with-hint behavior without `--allow-pickle` and success with it. For the fixture-generation details behind this test suite, see [Testing with AF3 Fixtures](19-testing-with-af3-fixtures).

Sources: [tests/test_local_af3.py](/tests/test_local_af3.py#L20-L53), [tests/test_local_af3.py](/tests/test_local_af3.py#L65-L79), [tests/test_local_af3.py](/tests/test_local_af3.py#L104-L122)

One small operational detail rounds out the picture: `PLATFORM_LABELS` maps most tokens to human-readable names for the `[LIS] Platform: ...` log line, but `esmfold2` and `esmfold2_native` are absent from the dict, so those runs display the raw token — a harmless cosmetic gap worth knowing when reading pipeline logs.

Sources: [lis.py](/lis.py#L2809-L2817), [lis.py](/lis.py#L2851)

## Summary and Where to Go Next

The auto-detection strategy is best summarized as **conservative layered inference**: a filename-only, two-signal, strictly ordered cascade that resolves collisions by rule priority, keeps its loosest rule last so it can only upgrade unclaimed input, and treats every mismatch as recoverable through the generic finder's content-level generosity and the manifest's explicit override. Detection returns a token; discovery turns the token into model tuples; computation consumes the tuples — three decoupled stages with a single shared contract.

To continue through the pipeline architecture in order, read [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration) next for the finder and manifest mechanics referenced above, then [Parallel Processing and Resumable Output](12-parallel-processing-and-resumable-output) for how those tuples are processed. For the per-platform input formats from a user's perspective, start at [Supported Platforms and Input Formats](3-supported-platforms-and-input-formats); for how the PAE file chosen by a finder is interpreted mathematically, see [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math), and for the resulting CSV columns, [CSV Output Column Reference](17-csv-output-column-reference).