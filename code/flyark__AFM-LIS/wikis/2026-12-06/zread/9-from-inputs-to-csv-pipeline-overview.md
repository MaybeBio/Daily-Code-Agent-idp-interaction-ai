

`lis.py` is the batch workhorse of AFM-LIS: a single-file command-line tool that turns a directory (or archive) of structure-prediction outputs into a tidy CSV of interaction scores — one row per model per chain pair, with no grouping and no averaging. This page maps the end-to-end pipeline: how raw inputs are scanned, how the layout is resolved into concrete models, how each model is processed in isolation, and how rows accumulate into a resumable CSV. Deeper mechanics (detection heuristics, discovery rules, concurrency, and the math inside each score) are deferred to the pages that follow in this catalog.

The design intent is stated in the module docstring itself: *"scan folder, process each structure+PAE pair independently, append results to CSV one model at a time. No grouping, no averaging"* [lis.py](/lis.py#L1-L25). Everything else in the file serves that contract.

## The Pipeline at a Glance

A single invocation of `python lis.py <path>` flows through four conceptual stages. Each stage produces a well-defined intermediate artifact, and each can fail independently without contaminating the rest of the batch.

```mermaid
flowchart TD
    A["Input path<br/>folder · .zip · nested zip · .tar.zst"] --> B["scan_files()<br/>filename map + lazy read_fn"]
    B --> C{"lis.json manifest<br/>present / --manifest?"}
    C -->|"yes"| D["Manifest-driven discovery<br/>globs or explicit models list"]
    C -->|"no"| E["detect_platform()<br/>filename fingerprints"]
    E --> F["find_models()<br/>platform-specific finder"]
    D --> G["Model tuples<br/>(name, rank, model, struct, pae, scores, fmt)"]
    F --> G
    G --> H["Resumability filter<br/>skip (name, rank) already in CSV"]
    H --> I["Sequential loop or<br/>multiprocessing Pool"]
    I --> J["_do_process()<br/>read structure · PAE · scores"]
    J --> K["analyze_single_model()<br/>per chain-pair metric dicts"]
    K --> L["format_row()<br/>one CSV row per chain pair"]
    L --> M["Append to CSV<br/>incremental, one model at a time"]
    M --> N["_sort_csv()<br/>sort by name, then rank"]
```

The orchestration of all these stages lives in a single function, `run()`, which is the pipeline's spine [lis.py](/lis.py#L2820-L2982). It is invoked by `main()` after argument parsing [lis.py](/lis.py#L2989-L3058).

## Stage 1 — Input Acquisition: One Virtual Filesystem

The first thing `run()` does is call `scan_files(path)`, which normalizes three very different input containers into one interface: a list of relative filenames plus a lazy `read_fn(name)` that fetches content on demand [lis.py](/lis.py#L105-L133).

| Input form | Handling | Notes |
|---|---|---|
| Directory | Recursive `os.walk` | Members of `.zip` files *inside* the folder are transparently indexed too [lis.py](/lis.py#L202-L212) |
| `.zip` archive | Indexed in place, never fully extracted | Nested zips are expanded through temp files with nesting chains [lis.py](/lis.py#L136-L167) |
| `.tar.zstd` / `.tar.zst` | Extracted once to a temp dir via the `zstd` CLI | Temp dir is removed at the end of the run [lis.py](/lis.py#L169-L199), [lis.py](/lis.py#L2976-L2980) |

Two properties of this layer matter downstream. First, decompression of `.gz` and `.xz` members happens transparently inside the reader, so every later stage sees clean `.pdb`/`.cif`/`.json` names and text [lis.py](/lis.py#L79-L102). Second, `read_fn` is lazy: filenames are enumerated without reading contents, and each file's bytes are fetched only when a finder or the processor asks for it — this is what keeps memory bounded on large prediction sets [lis.py](/lis.py#L105-L112).

## Stage 2 — Layout Resolution: Manifest First, Fingerprints Second

Once the virtual filesystem exists, the pipeline must answer: *which files belong to which prediction model?* Resolution follows a strict precedence order inside `run()` [lis.py](/lis.py#L2837-L2852):

1. **Manifest override** — if a `lis.json` is found (or passed via `--manifest`) and it declares a layout (`structure`/`pae` globs or an explicit `models` list), it drives model discovery directly, before any auto-detection runs [lis.py](/lis.py#L2839-L2843).
2. **Forced platform** — `--platform` (or a manifest that only specifies `platform`) selects a specific finder without layout declaration.
3. **Auto-detection** — `detect_platform()` classifies the folder by filename fingerprints, trying increasingly specific patterns (AF3 → ColabFold → AlphaPulldown → Boltz → Chai-1 → ESMFold2 → generic) [lis.py](/lis.py#L274-L377).

Detection and discovery are deliberately split: `detect_platform()` returns a platform label, and `find_models()` dispatches to a platform-specific finder that yields `(name, rank, model, struct_path, pae_path, scores_path, fmt)` tuples — one tuple per independent structure+PAE pair [lis.py](/lis.py#L395-L425). This tuple is the pipeline's central currency: everything after this stage operates on exactly one tuple at a time.

> [!TIP]
> The finders are intentionally ordered by specificity in `detect_platform()`, with the *least* specific matcher (generic "any PDB plus any PAE JSON") last — so an exotic layout can never shadow a well-known one. If you are debugging why a folder is misclassified, the fix is almost always a `lis.json` manifest, not a new regex.

## Stage 3 — Per-Model Processing: Failures Are Contained

Each model tuple is processed by `_do_process()`, which is the only place where file contents are actually parsed [lis.py](/lis.py#L2717-L2770). For one model it performs, in order:

1. **Read the structure** text via the lazy reader (PDB or mmCIF, decided by the tuple's `fmt`).
2. **Extract the PAE matrix** (`extract_pae`), normalizing NaN entries to 31.0 Å; pickle-based PAE is refused unless `--allow-pickle` was given, and the failure message says so [lis.py](/lis.py#L2728-L2739).
3. **Collect scalar confidences** (`extract_confidence_scores`) from the summary/full-data JSONs; for AlphaPulldown layouts, exact iPTM and a recovered pTM are pulled from `ranking_debug.json` [lis.py](/lis.py#L2741-L2754).
4. **Analyze all chain pairs** (`analyze_single_model`), which returns one metric dict per chain pair, including the headline integrations `iLIS = √(LIS × cLIS)` and `iLIA = √(LIA × cLIA)` [lis.py](/lis.py#L2421-L2429).
5. **Format rows** via `format_row()` — one CSV line per pair [lis.py](/lis.py#L2601-L2664).

The whole body is wrapped in defensive exception handling: a corrupt gzip, truncated JSON, or unreadable file returns an error message instead of raising, so **one bad prediction never kills the batch** — it surfaces as a `FAIL` line on stderr while the run continues [lis.py](/lis.py#L2765-L2770), [lis.py](/lis.py#L2928-L2932). Symmetric pairs (A–B vs B–A) are merged before output rather than duplicated, honoring the "no grouping, no averaging" contract at the pair level [lis.py](/lis.py#L2425-L2430).

The computation inside step 4 — coordinate parsing, PAE-token alignment, contact maps, and each metric's formula — has its own pages in this catalog ([Structure Parsing: PDB and mmCIF Coordinates](13-structure-parsing-pdb-and-mmcif-coordinates), [PAE-Coordinate Token Alignment](14-pae-coordinate-token-alignment), [Contact Map and PAE Transform Math](15-contact-map-and-pae-transform-math)).

## Stage 4 — Incremental, Resumable CSV Output

The output side is deliberately simple and crash-friendly. Rows are **appended** to the CSV one model at a time as they complete — there is no in-memory accumulation of the whole result set [lis.py](/lis.py#L2946-L2962). Three mechanisms support this:

| Mechanism | Where | Behavior |
|---|---|---|
| Resume check | Before processing | Existing CSV's `(name, rank)` combos are loaded into a set; matching models are skipped [lis.py](/lis.py#L2875-L2888) |
| Incremental append | During processing | Each completed model's rows are written immediately; `--no-skip-existing` forces reprocessing [lis.py](/lis.py#L2900-L2902) |
| Final sort | After the loop | The whole file is re-sorted by `name`, then rank (zero-padded, so rank 10 sorts after rank 9) [lis.py](/lis.py#L2785-L2802) |

The output filename defaults to `<input_basename>_lis_analysis.csv`, written next to the input (or to `--output-dir`) [lis.py](/lis.py#L2865-L2873). The header is the fixed 45-column schema defined as `CSV_HEADER` at module top [lis.py](/lis.py#L65-L72); a human-readable walkthrough of every column belongs to the dedicated reference page ([CSV Output Column Reference](17-csv-output-column-reference)), and the README keeps a condensed version [README.md](/README.md#L190-L215).

> [!TIP]
> Parallel mode (`-w N`) uses a `multiprocessing.Pool`, but only for **folder** inputs — the zip reader closure cannot be pickled, so archives silently fall back to sequential processing with a printed note [lis.py](/lis.py#L2934-L2954). If a large zip is slow, extract it to a folder first to unlock parallelism.

## CLI Surface Summary

`main()` exposes the full pipeline through a compact argument set [lis.py](/lis.py#L3013-L3044), [lis.py](/lis.py#L3018-L3037):

| Flag | Default | Pipeline effect |
|---|---|---|
| `path` (positional) | — | Folder or archive fed to `scan_files` |
| `--output / -o` | `<name>_lis_analysis.csv` | Renames the CSV |
| `--output-dir / -d` | input folder | Relocates the CSV |
| `--pae-cutoff` | 12 | PAE threshold (Å) used in the confidence transform |
| `--cb-cutoff` | 8 | Cβ distance threshold (Å) for physical contacts |
| `--platform` | auto-detect | Forces a specific finder |
| `--manifest` | — | Path to a `lis.json` layout declaration |
| `--workers / -w` | 1 | Parallel processes (folders only) |
| `--no-skip-existing` | off | Reprocess models already in the CSV |
| `--verbose / -v` | off | Extra error detail (failures always print) |
| `--allow-pickle` | off | Permit PAE from trusted `.pkl` files |
| `--fill-residue-gaps` | off | Keep atom-less residues as NaN placeholders for PAE alignment |

Dependencies are intentionally minimal — NumPy and SciPy only [README.md](/README.md#L218-L223) — which is what makes the tool trivially scriptable on clusters and in CI.

## Where the CSV Goes Next

The CSV is not a terminal artifact. The repo's companion script `lis_to_cxc.py` consumes `lis.py` output and emits per-fold ChimeraX `.cxc` scripts for figure-ready visualization of LIR/cLIR residues [README.md](/README.md#L157-L187). The core quantity it colors by — iLIS — is the geometric-mean metric summarized in the repository's master schematic:

![Figure 1: iLIS calculation scheme from the FlyPredictome paper](https://github.com/flyark/AFM-LIS/blob/main/Figure1_FlyPredictome.svg?raw=true)

End-to-end, the pipeline can be summarized as a sequence of narrowing contracts: *containers → filenames → model tuples → pair dicts → CSV rows*, with each narrowing step isolated, resumable, and individually testable ([Testing with AF3 Fixtures](19-testing-with-af3-fixtures)).

## Continue Reading

This page sketched the skeleton; the following pages flesh out each stage in order:

- [Platform Auto-Detection Strategies](10-platform-auto-detection-strategies) — every filename fingerprint `detect_platform()` tests, and why order matters
- [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration) — the finders behind `find_models()` and the full `lis.json` schema
- [Parallel Processing and Resumable Output](12-parallel-processing-and-resumable-output) — the worker pool and skip-existing mechanics in depth
- [Structure Parsing: PDB and mmCIF Coordinates](13-structure-parsing-pdb-and-mmcif-coordinates) — what `_do_process` step 1 actually extracts
- [CSV Output Column Reference](17-csv-output-column-reference) — the meaning of every one of the 45 columns
