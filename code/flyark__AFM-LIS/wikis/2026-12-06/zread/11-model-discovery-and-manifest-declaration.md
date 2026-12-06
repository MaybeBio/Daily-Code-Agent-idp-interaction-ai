

This page documents the discovery layer of the `lis.py` CLI: the code that turns an opaque directory, zip archive, or tar.zstd bundle of AlphaFold-family prediction outputs into an explicit, ordered **work list** of analyzable models. It sits between [Platform Auto-Detection Strategies](10-platform-auto-detection-strategies), which classifies *what kind* of data you handed the tool, and [Parallel Processing and Resumable Output](12-parallel-processing-and-resumable-output), which *consumes* the list produced here. The design goal is strict: discovery must yield exactly one tuple per independent structure+PAE pair, with no grouping and no averaging — each tuple becomes one CSV row-set ([lis.py](lis.py#L11-L12)).

Sources: [lis.py](lis.py#L1-L25)

## The Three-Stage Discovery Pipeline

Model discovery is implemented as a funnel with three stages, each producing a progressively more specific representation of your data. Stage 1 builds a **virtual flat file inventory** so that downstream code never cares whether files live on disk, inside a zip, or inside a zip inside a zip. Stage 2 classifies the inventory into a platform label. Stage 3 — either via platform-specific finders or via a user-declared `lis.json` manifest — emits the final **model tuples** that the processing stage iterates over.

```mermaid
flowchart TD
    A["Input path<br/>(folder / zip / nested zip / tar.zstd)"] --> B["scan_files()<br/>virtual flat inventory<br/>filenames + read_fn + file_map"]
    B --> C{"lis.json manifest<br/>with layout declared?"}
    C -- "yes" --> D["_find_from_manifest()<br/>explicit models or globs<br/>platform label = 'manifest'"]
    C -- "no" --> E["detect_platform()<br/>filename-regex classification<br/>(--platform overrides)"]
    E --> F["find_models()<br/>dispatch to per-platform finder"]
    F --> G
    D --> G["List of model tuples<br/>(name, rank, model, struct,<br/>pae, scores, fmt [, pae_key])"]
    G --> H["Filter '._' artifacts,<br/>deduplicate against existing CSV<br/>(name, rank) keys"]
    H --> I["models_todo →<br/>processing / parallel workers<br/>(Page 12)"]
```

This layering explains a subtle behavior: platform detection and model discovery are *separable*. A manifest may force the platform without declaring a layout, in which case detection's output label is used but the structural finders still do the pairing work ([lis.py](lis.py#L2837-L2852)).

Sources: [lis.py](lis.py#L105-L133), [lis.py](lis.py#L2820-L2863)

## Stage 1: The Virtual File Inventory (`scan_files`)

`scan_files` returns a three-part contract: `filenames` (relative paths with `.gz`/`.xz` extensions stripped), `read_fn(name)` (a lazy, on-demand content reader), and `file_map` (the underlying storage mapping). Scanning reads *only names* — no file contents are touched at this stage, which keeps discovery fast even on multi-gigabyte archives ([lis.py](lis.py#L105-L112)).

The unifying trick is that `file_map` abstracts over four physically different storage backends, so every later stage operates on the same flat namespace:

| Backend | Detection | `file_map` value | Reader behavior |
|---|---|---|---|
| tar.zstd | `.tar.zstd`/`.tar.zst` suffix | extracted temp dir path under `'__tmpdir__'` key | directory reader on temp extraction ([lis.py](lis.py#L169-L199)) |
| zip archive | `zipfile.is_zipfile` | `(zip_path, member_name)` tuple | reopens the zip per read ([lis.py](lis.py#L233-L243)) |
| nested zips | member ending `.zip` inside zip or folder | nesting chain: `[(outer, entry1), (entry2, ...)]` | iteratively unpacks through temp files ([lis.py](lis.py#L244-L266)) |
| plain folder | `os.path.isdir` | absolute filesystem path | direct `open()` with decompression ([lis.py](lis.py#L215-L230)) |

Notably, `_scan_dir` transparently unrolls zips *inside* folders into the same namespace ([lis.py](lis.py#L202-L212)), and `_strip_compression_ext` guarantees that `model.pdb.gz` and `model.pdb` collapse to one inventory key — redundancy across compression formats never produces duplicate discoveries ([lis.py](lis.py#L79-L85)).

Sources: [lis.py](lis.py#L105-L133), [lis.py](lis.py#L136-L166), [lis.py](lis.py#L202-L267)

## Stage 2: Platform Classification as Finder Routing

`detect_platform` evaluates an ordered cascade of filename-regex probes and returns a single label. The ordering encodes hard-won disambiguation rules: AlphaPulldown must be tested *before* Boltz because both emit `confidence_*.json` files ([lis.py](lis.py#L321-L333)); the local AlphaFold3 detector is placed *last* so it can only upgrade a folder that every other detector rejected, never re-classify one that already works ([lis.py](lis.py#L366-L375)). One probe even peeks at content: Tamarind/OpenFold3 layouts are distinguished by reading `experiment_config.json` and checking the `inference_ckpt_path` for `'of3'` ([lis.py](lis.py#L278-L292)).

The `esmfold2_native` probe is deliberately format-flexible — any folder containing at least one structure file (`.pdb`/`.cif`, optionally compressed) *and* at least one `.npy`/`.npz` array qualifies, because "naming" is abandoned entirely in favor of structural properties ([lis.py](lis.py#L347-L364)).

| Probe order | Platform label | Signature files required |
|---|---|---|
| 1 | `alphafold3` / `openfold3` | `result_sample_N_model.pdb` + `result_sample_N_confidences.json` (+ `experiment_config.json` ckpt check) |
| 2 | `alphafold3` | `_model_N.cif` + `_summary_confidences_N.json` + `_full_data_N.json` |
| 3 | `alphafold3` | Protenix-v2: `_sample_N.cif` + `_full_data_sample_N.json` variants |
| 4 | `alphafold3` | `seed-N_sample-M/model.cif` + `confidences.json` (server layout) |
| 5 | `colabfold` | `_unrelaxed_rank_N.(pdb\|cif)` + `_scores_rank_N.json` |
| 6 | `alphapulldown` | `pae_model_N_*.json` + `confidence_model_N_*.json` |
| 7 | `boltz` | `confidence_*.json` + any `.cif`/`.pdb` |
| 8 | `chai` | `pred.rank_N.cif` + `scores.rank_N.(json\|npz)` |
| 9 | `esmfold2` | `_model.pdb` + `_pae.json` |
| 10 | `esmfold2_native` | any folder: structure + `.npy`/`.npz` (no naming convention) |
| 11 | `alphafold3` | local AF3: `*_model.cif` + `*_confidences.json` (index-less, fallback only) |
| 12 | `generic` | default catch-all |

Sources: [lis.py](lis.py#L274-L377)

## Stage 3: The Model Tuple Contract

Every finder, without exception, yields the same atomic unit — the manifest tuple. `find_models` is a thin dispatcher that routes by platform label to the correct finder and pre-filters macOS resource-fork artifacts (`__MACOSX`, `._` prefixed names) ([lis.py](lis.py#L395-L425)).

| Position | Field | Role |
|---|---|---|
| 0 | `name` | prediction name → CSV `name` column; the resume key part 1 |
| 1 | `rank` | rank/sample identifier (zero-stripped, or `seed_sample` composite) → CSV `rank`; resume key part 2 |
| 2 | `model` | model label written verbatim to CSV (filename or underlying `model_id`) |
| 3 | `struct` | structure file (PDB/mmCIF) in the inventory namespace |
| 4 | `pae` | PAE source: JSON, `.npz`, or the scores file itself |
| 5 | `scores` | per-residue confidence source (may equal `pae`) |
| 6 | `fmt` | `'pdb'` or `'cif'` parser routing |
| 7 (optional) | `pae_key` | appended only for manifest-declared models with a non-standard PAE JSON key |

The optional eighth element is worth noting: `_find_from_manifest` appends `pae_key` to the tuple, and `extract_pae` tries that key *first* before falling back to the standard `pae`/`predicted_aligned_error` keys — the manifest thus extends the tuple schema without breaking consumers that only read seven fields ([lis.py](lis.py#L1026-L1046), [lis.py](lis.py#L1083-L1092)).

Sources: [lis.py](lis.py#L380-L425)

## Finder Strategy Patterns

The nine platform finders share four recurring pairing strategies. Understanding the pattern makes any individual finder readable:

| Strategy | Used by | Mechanism |
|---|---|---|
| **Exact basename join** | `_find_af3`, `_find_esmfold2`, `_find_chai` | construct the sibling filename from the structure's prefix and look it up in a `{basename: path}` map ([lis.py](lis.py#L484-L488)) |
| **Model-ID registry + rank ordering** | `_find_alphapulldown` | build `pae_by_id`/`struct_by_id`/`ranked_by_rank` dicts, then order by `ranking_debug.json`'s `order` list; falls back to sorted model_ids, then to `ranked_N.pdb` + order pairing ([lis.py](lis.py#L609-L700)) |
| **Directory grouping** | `_find_boltz`, `_find_alphapulldown`, `_find_esmfold2_native` | `defaultdict(list)` keyed on `os.path.dirname(f)`; each directory is processed as an independent prediction ([lis.py](lis.py#L708-L717)) |
| **Longest-common-prefix ID extraction** | `_find_esmfold2_native` | strip the LCP of all stems within a file-type group; the remainder is the sample ID; pair IDs present in *both* struct and PAE sets ([lis.py](lis.py#L844-L917)) |

Two finders deserve special attention. ColabFold's scores lookup is a three-stage fallback (padded rank `001` → unpadded rank `1` → any scores JSON under the prefix), explicitly guarding against the case where one prediction's name is a prefix of another's (`AAA___BBB` vs `AAA___BBB___CCC`) — the scores prefix must be followed by `_scores_`, not merely *contained* ([lis.py](lis.py#L443-L465)). And `_find_generic` adds a "generosity pass": if the pairing heuristic selected a JSON that turns out to contain no readable PAE (verified by actually calling `extract_pae`), the remaining candidates are probed for one that does — but only ever to *rescue* a case that would previously fail, never to alter a previously-correct pick ([lis.py](lis.py#L920-L980)).

> [!TIP]
> `_find_af3_local` prefers the per-sample ensemble (`seed-S_sample-M` subdirs) over the top-level `job_model.cif`, because the top-level file is a duplicate copy of the best sample — declaring it as a separate model would double-count that prediction in any per-name aggregation ([lis.py](lis.py#L555-L578)).

Sources: [lis.py](lis.py#L428-L980)

## Escaping Ambiguity: The `lis.json` Manifest Declaration

When layout heuristics fail — exotic naming, non-standard PAE keys, formats auto-detection has never seen — the pipeline offers an explicit escape hatch: a `lis.json` (or `lis_manifest.json`) file. `load_manifest` locates it via the `--manifest` argument or by scanning the inventory for either canonical filename, parses it, and attaches `_dir` so relative paths inside resolve correctly ([lis.py](lis.py#L987-L1018)). The design philosophy is "every field optional": declare as little or as much as needed.

| Manifest field | Purpose | Effect when present |
|---|---|---|
| `platform` | force a finder | overrides `detect_platform` (same as `--platform`) |
| `models` | explicit per-prediction list | each entry `{name, structure, pae, summary, rank}` becomes one tuple directly; rank defaults to list index, name to `model_{i}` ([lis.py](lis.py#L1048-L1056)) |
| `structure` | glob for structure files | patterns match on basename via `fnmatch` in inventory order; if absent, all `.cif`/`.pdb` are used |
| `pae` | glob for PAE files | per-structure pairing via the `sibling()` helper: same-directory match first, then name containment, then positional fallback ([lis.py](lis.py#L1058-L1076)) |
| `summary` | glob for scores files | optional; falls back to the PAE source |
| `pae_key` | custom PAE JSON key | injected into each tuple as the 8th element for `extract_pae` |

The distinction between a *platform-only* manifest and a *layout* manifest is enforced by `manifest_has_layout`: only if `models` or `pae` is declared does the manifest take over discovery entirely (platform label becomes `manifest`); otherwise it merely contributes the platform override to the normal detection path ([lis.py](lis.py#L1021-L1023), [lis.py](lis.py#L2837-L2852)). Pattern matching is intentionally conservative: `resolve()` first tries literal path candidates (`_dir + pattern`), then falls back to basename globbing — a manifest entry either names a file that exists in the inventory, or patterns against basenames ([lis.py](lis.py#L1034-L1041)).

A minimal layout-declaring manifest looks like:

```json
{
  "platform": "generic",
  "pae_key": "pae_matrix",
  "structure": "*.cif",
  "pae": "pae_*.npz"
}
```

An explicit-declaration variant:

```json
{
  "models": [
    {"name": "p53_mdm2", "rank": 0, "structure": "job/job_model.cif", "pae": "job/job_confidences.json"}
  ]
}
```

The error path is wired to this mechanism: if discovery yields zero models *and* no layout manifest was used, the tool explicitly instructs you to add a `lis.json` declaring `structure`/`pae`/`pae_key` or a `models` list ([lis.py](lis.py#L2856-L2861)).

Sources: [lis.py](lis.py#L983-L1077)

## Manifest to Work List: Integration in `run()`

The `run()` orchestrator stitches the layers together and adds two final transformations that make the manifest list *operational*. First, all yielded tuples are materialized eagerly (`list(find_models(...))`) and filtered again for `._` artifacts; the count is reported as `[LIS] N model(s) found` ([lis.py](lis.py#L2852-L2863)). Second — and this is the handoff point to [Parallel Processing and Resumable Output](12-parallel-processing-and-resumable-output) — the `(name, rank)` pair of each tuple acts as the primary key for resumability: existing keys are loaded from a prior output CSV, and the manifest list is partitioned into `models_todo` versus already-processed entries ([lis.py](lis.py#L2875-L2897)).

```mermaid
flowchart LR
    subgraph "Declaration outcomes"
        M1["lis.json with layout<br/>→ _find_from_manifest"]
        M2["lis.json platform only<br/>→ platform override"]
        M3["--platform flag<br/>→ manual override"]
        M4["no declaration<br/>→ detect_platform cascade"]
    end
    M1 --> W["models list"]
    M2 --> F2["find_models(filenames, platform)"]
    M3 --> F2
    M4 --> F2
    F2 --> W
    W --> S{"(name, rank) in<br/>existing CSV?"}
    S -- "yes" --> SKIP["skipped<br/>counted, not reprocessed"]
    S -- "no" --> TODO["models_todo<br/>→ workers / sequential loop"]
```

After processing, `_sort_csv` restores deterministic ordering by `name` then zero-padded `rank`, so incremental appends from parallel workers still converge to a stable, comparable file ([lis.py](lis.py#L2785-L2802)). Note also that zip-backed inventories downgrade `--workers` to sequential automatically, since zip `read_fn` closures cannot be pickled for multiprocessing — a discovery-layer constraint that leaks deliberately into the execution layer ([lis.py](lis.py#L2934-L2954)).

> [!TIP]
> The `(name, rank)` resume key means rank *stability* matters: finders that derive rank positionally (e.g., `_find_generic`'s enumerate index) will mismatch a resumed CSV if the input folder's file ordering changed between runs. Prefer manifests with explicit `rank` values for long-running, interrupt-prone jobs.

Sources: [lis.py](lis.py#L2820-L2897), [lis.py](lis.py#L2934-L2965), [lis.py](lis.py#L2785-L2802)

## Where to Go Next

The tuples documented here are the exact units that get distributed to worker processes and incrementally appended to CSV — the mechanics are covered in [Parallel Processing and Resumable Output](12-parallel-processing-and-resumable-output). For how the `pae` and `scores` file paths are actually parsed into matrices and aligned against structure tokens, continue to [PAE-Coordinate Token Alignment](14-pae-coordinate-token-alignment) and [Structure Parsing: PDB and mmCIF Coordinates](13-structure-parsing-pdb-and-mmcif-coordinates). To see how the resulting CSV columns map back to the tuples (`name`/`rank`/`model`/`structure_file`), consult [CSV Output Column Reference](17-csv-output-column-reference).
