

This page explains the two execution-management mechanisms inside `lis.py`'s `run()` pipeline: how a batch of prediction models can be distributed across multiple worker processes, and how the output CSV doubles as a checkpoint file that lets an interrupted or extended run pick up where it left off. Both mechanisms rest on a single architectural decision that makes them almost trivially correct — so we start there.

## One Architectural Rule: The Model as an Independent Unit

The module docstring states the design contract explicitly: *"scan folder, process each structure+PAE pair independently, append results to CSV one model at a time. No grouping, no averaging."* (`lis.py` was written so that every model's output rows depend exclusively on that model's own files — no cross-model aggregation ever happens). This independence is the foundation for both features on this page: a model can be computed in any process, in any order, at any time, and its rows will be identical regardless.

Concretely, each unit of work is a flat tuple unpacked at the top of the worker function: `name, rank, model_label, struct_path, pae_path, scores_path, fmt`, plus an optional manifest-declared `pae_key`. Its identity for bookkeeping purposes is just the first two elements — `(name, rank)` — which are also the first two columns of the CSV header.

Sources: [lis.py](/lis.py#L11-L12), [lis.py](/lis.py#L2717-L2725), [lis.py](/lis.py#L65-L72)

## Execution Topologies: Sequential Loop vs. Multiprocessing Pool

The `run()` entry point defaults to `workers=1`, overridable via `--workers / -w`. A single decision point routes the batch: parallel execution is only entered when `workers > 1` **and** the input is a folder on disk (`is_folder = os.path.isdir(path)`). Every task then travels through a `multiprocessing.Pool` with `imap_unordered`, so results stream back to the parent in **completion order**, not submission order — the first model to finish writes first.

```python
# lis.py — the parallel branch
task_args = [
    (m, detected, pae_cutoff, cb_cutoff, file_map, verbose, allow_pickle)
    for m in models_todo
]
with Pool(processes=workers) as pool:
    for name, rank, result_rows, err_msg in pool.imap_unordered(_mp_worker, task_args):
        if result_rows:
            with open(output, 'a') as f:
                f.write('\n'.join(result_rows) + '\n')
```

The sequential fallback (`workers=1`) is a plain `for` loop calling `_process_one_sequential`, which is a thin wrapper around the same `_do_process` core the pool workers use — identical computation, identical error handling, different transport.

| Aspect | Sequential (`-w 1`, default) | Parallel (`-w N`, folder input) |
|---|---|---|
| Entry condition | `workers == 1` or non-folder input | `workers > 1` **and** `os.path.isdir(path)` |
| Worker function | `_process_one_sequential` → `_do_process` | `_mp_worker` → `_do_process` |
| Reader source | Parent's `read_fn` closure | Each worker rebuilds its own from `file_map` |
| Result arrival | Submission order | Completion order (`imap_unordered`) |
| CSV writes | Parent, one append per model | Parent only, one append per completed model |
| Zip / tar.zstd input | Supported | Falls back to sequential with a printed notice |

Sources: [lis.py](/lis.py#L3028-L3031), [lis.py](/lis.py#L2934-L2951), [lis.py](/lis.py#L2952-L2962), [lis.py](/lis.py#L2773-L2775)

## The Pickling Boundary: Why Workers Rebuild Their Own Readers

Python closures cannot cross a process boundary, so `scan_files` deliberately returns *three* things: `filenames`, a `read_fn` closure, and the raw `file_map` dictionary it was built from. For folder inputs, `_scan_dir` populates `file_map` with values that are plain absolute path strings — trivially picklable — so the entire map is embedded into every task tuple. Each `_mp_worker` then reconstructs an equivalent reader locally by calling `_make_dir_reader(file_map)` inside its own process.

```mermaid
flowchart TB
    subgraph PARENT["Parent process — run()"]
        SCAN["scan_files(path)"] --> FMAP["file_map: name → abs path<br/>(picklable: str → str)"]
        FMAP --> RESUME["skip-existing filter<br/>(see below)"]
        RESUME --> TODO["models_todo"]
        TODO --> ARGS["embed file_map in every task tuple"]
        ARGS --> POOL["Pool(workers).imap_unordered"]
        APPEND["append rows to CSV<br/>(single writer = parent)"] --> SORT["_sort_csv()"]
    end
    subgraph WORKERS["Worker processes ×N"]
        REBUILD["_make_dir_reader(file_map)<br/>reconstruct read_fn locally"]
        PROC["_do_process(model_tuple)"]
        REBUILD --> PROC
    end
    POOL -->|"pickled (model, cutoffs, file_map)"| REBUILD
    PROC -->|"(name, rank, rows, err_msg)"| APPEND
```

A subtlety worth noting: `_make_dir_reader` is not just a file-opener. Folders may contain zipped predictions, and `_scan_dir` registers those archive members as `(zip_path, member)` tuples or nested-zip chains; the reconstructed reader dispatches such entries through `_make_zip_reader`. This means a folder of zipped per-job results still parallelizes correctly — the zip restriction only applies to the *top-level input* being a zip or tar.zstd file, where the `is_folder` guard forces the sequential path.

> [!TIP]
> Workers never touch the CSV. Results cross the process boundary as plain data `(name, rank, rows, err_msg)`, and only the parent process ever opens the output file for appending. With a single writer, there is no need for file locking or merge logic, no matter how many workers are running.

Sources: [lis.py](/lis.py#L105-L133), [lis.py](/lis.py#L202-L212), [lis.py](/lis.py#L215-L230), [lis.py](/lis.py#L233-L267), [lis.py](/lis.py#L2778-L2782), [lis.py](/lis.py#L2940-L2944)

## Resumable Output: The CSV as a Checkpoint File

Resume is controlled by `skip_existing=True` (the default), flipped off by the `--no-skip-existing` flag. When enabled and the output CSV already exists, `run()` reads it line by line, performs a naive comma split on each raw line, skips the header (detected by `parts[0] != 'name'`), and collects the first two fields of every data row into an `existing_keys` set of `(name, rank)` combos. The model list is then filtered: `models_todo = [m for m in models if (m[0], m[1]) not in existing_keys]` — anything whose key appears in the CSV is excluded before any processing begins.

```mermaid
flowchart TD
    A["Output CSV exists?"] -->|no| H["write header, process everything"]
    A -->|yes + skip_existing| B["scan rows: line.split(',')<br/>skip header, collect (name, rank)"]
    B --> C["existing_keys set"]
    C --> D{"model (name, rank) in existing_keys?"}
    D -->|yes| E["skip — not recomputed"]
    D -->|no| F["add to models_todo"]
    F --> G["process → append all pair rows"]
    G --> SORT["final _sort_csv()"]
    H --> SORT
```

Two edge behaviors follow directly from the code. First, if the key set covers *all* discovered models, the run exits immediately with *"All N model(s) already processed"* — but it still invokes `_sort_csv`, so even a no-op run normalizes row ordering. Second, the header is rewritten only when the file is new **or** `existing_keys` is empty; since `--no-skip-existing` leaves the key set empty by construction, that flag effectively truncates the CSV and reprocesses from a clean slate rather than appending duplicates.

Sources: [lis.py](/lis.py#L2875-L2888), [lis.py](/lis.py#L2890-L2902), [lis.py](/lis.py#L3030-L3031), [lis.py](/lis.py#L3050-L3054)

## Incremental Appends, Unordered Arrival, Deterministic Final Order

Because results arrive via `imap_unordered` in completion order, the CSV accumulates rows in nondeterministic sequence while the run is in progress. Each completed model's rows are appended in **one** `f.write` call — all of that model's chain-pair lines joined by newlines — so a model lands in the file all-or-nothing. After the pool (or loop) drains, `_sort_csv` re-reads the whole file and sorts rows by column 0 (`name`) then column 1 (`rank`, zero-padded to width 5 so `rank_9` sorts before `rank_10`), restoring a deterministic order that is stable across runs with different worker counts.

This pairs precisely with the resume mechanism: the checkpoint key is per *model*, and the write granularity is also per *model*. A crash between two appends leaves a file where every present model is complete, and the next invocation's key scan re-queues exactly the models whose rows never landed.

> [!TIP]
> Resume granularity is the model, not the chain pair. One model may emit several chain-pair rows, but they are serialized in a single write, and the skip key is the model-level `(name, rank)`. This is why a partially completed model can never appear half-written in a resumed CSV.

Sources: [lis.py](/lis.py#L2947-L2962), [lis.py](/lis.py#L2785-L2802), [lis.py](/lis.py#L2965)

## Failure Isolation and Progress Reporting

`_do_process` wraps the entire per-model computation — file reads, PAE extraction, analysis, row formatting — in layered exception handling. Any failure (corrupt gzip, truncated file, unreadable JSON, analysis error) is converted into an error string returned alongside the result tuple; the message even carries recovery hints, such as the `--allow-pickle` suggestion for pickle PAE files. One bad prediction therefore costs one `FAIL` line, not the batch.

The parent's `_progress` callback renders a 30-character block bar with percent complete, elapsed time, and a per-item ETA, updated in place on stdout. Failures are always echoed to stderr with their error message — deliberately, so that diagnostics survive even when stdout progress output is captured by another process.

| Per-model outcome | Rows appended to CSV? | Recorded in resume keys next run? | User-visible signal |
|---|---|---|---|
| Success | Yes (all pair rows, one write) | Yes → skipped on re-run | `OK` on progress bar |
| Failure | No | No → automatically retried on re-run | `FAIL` + error on stderr, always |
| Already in CSV | No | Already present → skipped | `N skipped` in summary |

The final summary line (`{done} done, {skipped} skipped, {failed} failed`) plus the implicit retry semantics give the pipeline a self-healing property: re-running the same command after a failure or interruption converges on the full result set without duplicating work.

Sources: [lis.py](/lis.py#L2717-L2770), [lis.py](/lis.py#L2910-L2932), [lis.py](/lis.py#L2967-L2974)

## Constraints and Practical Limits

| Constraint | Behavior | Code basis |
|---|---|---|
| Parallel requires a folder | Zip / tar.zstd top-level inputs run sequentially; a note is printed when `-w > 1` was requested | `is_folder` guard and fallback notice |
| tar.zstd input | Extracted to a temp dir via external `zstd`/`tar`, scanned as a directory; temp dir removed after the run — but the top-level path is still a file, so parallelism does not engage | `_scan_tar_zstd`, end-of-run cleanup |
| Picklable `file_map` only | Folder maps (`str → str` paths) are safe to ship to workers; nested-zip chains inside a folder are handled by the reconstructed reader | `_mp_worker` + `_make_dir_reader` |
| Key scan is a naive comma split | Resume keys are parsed from raw lines without full CSV quoting rules | `line.split(',')` in the load phase |
| `--no-skip-existing` resets output | Empty key set → header rewritten with mode `'w'` → prior rows discarded | Header-write condition |
| Row order during a run | Nondeterministic under `-w > 1`; normalized only by the final `_sort_csv` | `imap_unordered` + final sort |

Sources: [lis.py](/lis.py#L189-L199), [lis.py](/lis.py#L2953-L2954), [lis.py](/lis.py#L2976-L2980)

## Where This Fits in the Pipeline

The parallel and resume layers sit between two neighboring stages of the CLI architecture: upstream, [Model Discovery and Manifest Declaration](11-model-discovery-and-manifest-declaration) produces the `(name, rank, …)` model tuples that become both the work items and the resume keys, while [Platform Auto-Detection Strategies](10-platform-auto-detection-strategies) supplies the `detected` label carried inside every task tuple. Downstream, the appended-and-sorted rows are what [CSV Output Column Reference](17-csv-output-column-reference) documents — with `name` and `rank` as the identity columns the checkpoint scan depends on. For the whole flow in context, start from [From Inputs to CSV: Pipeline Overview](9-from-inputs-to-csv-pipeline-overview).