

This page documents **Stage 2a** of the NanoPulldown pipeline: the default folding engine that turns annotated bait/prey pair specifications into structural models and confidence data. ESMFold2-Fast folds each pair with **no MSA and no templates** — a deliberate contrast to AlphaFold-multimer-style engines — on either Apple Silicon (MLX/Metal) or NVIDIA CUDA hardware. We cover the dual-backend architecture, the seed/sampling model, the crash-safe batch execution design, the on-disk output contract, and the scheduling guards that keep one ~25 GB model load from OOM-ing a machine.

Sources: [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L1-L40), [Snakefile](Snakefile#L50-L59)

## Position in the Pipeline

Stage 2a sits between sequence annotation preprocessing and all downstream structure analysis. It consumes the resolved pair specs (chains and sequences from `configs/pairs.parquet`) and produces exactly two artifacts per pair — `results/<pair>/raw/sample_<i>.cif.gz` structures and `results/<pair>/raw/fold.parquet` scores. Every later stage (interface metrics, minimization, PLIP, min-iPAE) reads only these files, which is what makes the engine swappable:

```mermaid
flowchart LR
    A["Stage 1: annotation<br/>data/annotation/&lt;pair&gt;/annotation.yaml"] --> B["Stage 2a: run_esmfold2<br/>ESMFold2-Fast"]
    B --> C["raw/sample_i.cif.gz<br/>(gzipped mmCIF)"]
    B --> D["raw/fold.parquet<br/>(scores + PAE, one row per sample)"]
    D --> E["compute_metrics<br/>ipSAE / iLIS / Pinc"]
    D --> F["slim_minipae<br/>min-iPAE SLiM detection"]
    C --> G["minimize_cif<br/>OpenMM"]
    G --> H["run_plip → PLIP contacts"]
```

The engine is selected by `fold.engine` in the config (`esmfold2` default, or `colabfold`). Because both engines write the identical `raw/` layout through the shared `fold_table` schema, nothing downstream depends on the choice — the switching logic itself lives in [ColabFold Alternative Engine](8-colabfold-alternative-engine).

Sources: [Snakefile](Snakefile#L50-L69), [fold_table.py](src/nanopulldown/core/fold_table.py#L1-L43), [Snakefile](Snakefile#L1053-L1078)

## Dual Backend Architecture

The module is driven by a single shared code path — the `ESMFold2InputBuilder` from the `esm` package — with only the model object differing per backend. `esmfold2.backend: mlx` (default) instantiates `mlx_lm.models.esmfold2.ESMFold2Model` on Apple Silicon's unified memory; `esmfold2.backend: torch` instantiates `esm.models.esmfold2.EsmFold2Model` on a CUDA device and refuses to start if no GPU is visible (catching the "GPU job launched without `--nv`/`--gpus`" failure early). The Snakefile picks the conda env to match: `envs/esmfold2.yaml` on the Mac, `envs/esmfold2_cuda.yaml` on the IFB cluster.

| Aspect | MLX backend (default) | torch backend |
|---|---|---|
| Model class | `mlx_lm.models.esmfold2.ESMFold2Model` | `esm.models.esmfold2.EsmFold2Model` |
| Conda env | `envs/esmfold2.yaml` (esm + mlx) | `envs/esmfold2_cuda.yaml` (esm + torch cu128) |
| Extra install step | `mlx-lm` via `pip install --no-deps`, auto-run by the fold rule on first execution | none — torch 2.11.0+cu128 wheel bundles the CUDA runtime |
| Memory introspection | `mx.metal.*` / `mx.get_*` functions | `torch.cuda.*` functions |
| Target hardware | Apple Silicon Mac (unified memory) | IFB cluster L40S / H200 GPUs |

The env files document why `mlx-lm` cannot simply be a conda dependency: its packaging demands a newer `transformers` than the `esm` featurizer tolerates, so it is installed separately with `--no-deps`, and the Snakemake rule checks `import mlx_lm` before invoking pip itself — `--use-conda` alone suffices. The CUDA env instead pins `torch==2.11.0+cu128` from the PyTorch wheel index so pip cannot silently substitute a PyPI build with a different CUDA runtime, and `esm==3.4.1.post1` is pinned to the exact version the Mac's MLX runs used.

Sources: [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L27-L33), [Snakefile](Snakefile#L138-L142), [esmfold2.yaml](envs/esmfold2.yaml#L1-L28), [esmfold2_cuda.yaml](envs/esmfold2_cuda.yaml#L1-L21), [Snakefile](Snakefile#L1011-L1019)

## Sampling Model: Seeds × Diffusion Samples

A pair's sample count is `esmfold2.num_seeds × esmfold2.num_diffusion_samples`, but the two knobs are not interchangeable by design. Each seed triggers a **separate `builder.fold()` call** with seed `seed + k` rather than one call requesting more samples. The code documents the reason: all samples from one call share a single trunk pass, so `lm_dropout` (applied in the trunk) only diversifies **across** calls — and each call's activation buffers are freed before the next begins, keeping peak memory at that of a single call regardless of total sample count. `sample_index` runs seed-major across all outputs.

Sample naming is deterministic: `sample_<i>.cif.gz` with `i = seed_index × num_diffusion_samples + sample_in_seed`, structures serialized as gzipped mmCIF written with `mtime=0` so identical structures produce byte-identical files (helping cache stability and rerun detection).

Sources: [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L78-L93), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L141-L153), [fold_table.py](src/nanopulldown/core/fold_table.py#L56-L60), [Snakefile](Snakefile#L263-L264)

## Batch Execution and the Hard-Link Cache

The engine offers two invocation modes. `--pair P --out-dir D` folds a single pair with one model load. `--pairs P... --out-root R` implements Snakemake "chunking" (`esmfold2.pairs_per_load`): the ~25 GB checkpoint is loaded **once** and a list of pairs folded in a loop, instead of paying one transient 25 GB model load — with its memory-swap spike — per pair.

Crash recovery is a two-directory design:

```mermaid
flowchart TD
    A["Snakemake chunk rule<br/>run_esmfold2_chunk_NNN"] --> B["fold_batch(): scan<br/>results/_fold_cache/"]
    B --> C{"pair complete?<br/>(fold.parquet + all samples)"}
    C -- "yes" --> D["hard-link cache →<br/>results/pair/raw/"]
    C -- "todo" --> E["stage_weights → TMPDIR<br/>load model ONCE"]
    E --> F["per pair: fold_pair()"]
    F --> G["per seed: builder.fold()<br/>.seed_N.pkl checkpoint"]
    G --> H["sample_i.cif.gz +<br/>per-seed row checkpoint"]
    H --> D
    F -- "exception" --> I["log traceback,<br/>continue next pair,<br/>exit 1 at end"]
```

Results land first in `<out-root>/_fold_cache/<pair>/`, then are hard-linked into `<out-root>/<pair>/raw/`. When Snakemake deletes a failed job's declared outputs (the links), the cache survives — so a rerun after, say, a Metal allocation abort (a C++ abort no Python `except` can catch) relinks finished pairs instantly and only folds the remainder. Because hard links carry no extra disk cost and the cache holds exactly the final outputs, it is free to keep. `_link_tree` also prunes stray files from a previous run with a different sample count, falling back to `shutil.copy2` if hard linking is unsupported on the filesystem.

Sources: [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L18-L32), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L245-L265), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L268-L311), [Snakefile](Snakefile#L1021-L1050)

## Crash Safety: Checkpoints, Atomicity, and Silent Failures

Three independent mechanisms protect long folds. **Per-seed checkpoints** (`.seed_<seed>.pkl`) are written atomically after each seed's samples: a large pair can run ~5 × 70 minutes on an H200 where CAIUS preempts public-GPU jobs, so each seed's rows persist as soon as they exist and a rerun refolds only missing seeds. A checkpoint is only trusted if its `run_params` match the current configuration exactly and all its referenced structure files exist — otherwise the seed is silently refolded.

**Silent sample loss detection**: under GPU memory pressure, `builder.fold()` has been observed in practice to return *fewer* samples than requested — exit 0, no exception. The code compares the returned length against `num_diffusion_samples` and raises a loud `RuntimeError` instead of writing a partial `raw/` directory that Snakemake would only catch later via `MissingOutputException`. The message points to the likely cause (Metal/unified-memory pressure) and the remediation (retry, or lower `esmfold2.num_diffusion_samples`).

**Atomic completion marker**: `fold.parquet` is written last, via `tmp.replace(path)`, so its mere existence is the "this pair is folded" signal — a crash can never leave a partial score table behind. In `fold_batch`, exceptions are captured per pair, the traceback logged, the GPU allocator cleared (returning fold buffers while keeping the weights resident), and the loop continues; the process exits 1 if any pair failed.

Sources: [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L109-L137), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L215-L242), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L289-L311), [fold_table.py](src/nanopulldown/core/fold_table.py#L131-L133)

> [!TIP]
> The `_fold_cache` + hard-link design means you can inspect `results/_fold_cache/` to see exactly what a partially-failed chunk produced, and delete individual `.seed_<seed>.pkl` files to force a specific seed's refold without touching completed seeds.

## The Output Contract: raw/ and fold.parquet

`fold.parquet` is the single on-disk score format shared by both engines — one row per sample, written straight from ESMFold2's result objects with no intermediate JSON. The schema (`fold/1`) embeds per-column descriptions and publication references in the Arrow metadata, plus the full run parameters under the engine's key, so any table is self-describing when inspected in Data Wrangler or via `core.io.read_schema_metadata()`.

| Column | Type | Description |
|---|---|---|
| `pair`, `seed`, `sample_index` | string / int32 / int32 | Pair identifier; seed of the fold call; sample index (seed-major, 0-based) |
| `structure_path` | string | Relative path to `raw/sample_<i>.cif.gz` |
| `ptm`, `iptm`, `mean_plddt` | float32 | Predicted TM-score, interface TM-score, mean per-token pLDDT (0–1) |
| `n_tokens` | int32 | Token count; PAE is `n_tokens × n_tokens` |
| `token_chain`, `residue_index`, `chain_order` | string/int32 lists | Per-token topology into the pair spec's chain ids |
| `pair_chains_iptm` | list of float32 lists | Chain × chain ipTM matrix (row/column order = `chain_order`) |
| `plddt` | float16 list | Per-token pLDDT |
| `pae` | float16 list | Predicted aligned error (Å), flattened row-major; `read_fold()` reshapes it |

Storage discipline matters downstream: PAE and pLDDT are float16 (resolution ~0.01–0.03, far below what ipSAE/iLIS/Pinc resolve), compressed with zstd level 9 and `BYTE_STREAM_SPLIT` column encoding, keeping the folding env lean (pyarrow + numpy, no pandas needed to write). Downstream code never re-parses column layouts — it goes through `read_fold()` (arrays as numpy, PAE reshaped to (n, n)) or `read_fold_scalars()` (scalar columns only, as a DataFrame).

Sources: [fold_table.py](src/nanopulldown/core/fold_table.py#L44-L97), [fold_table.py](src/nanopulldown/core/fold_table.py#L99-L152), [fold_table.py](src/nanopulldown/core/fold_table.py#L154-L185)

## Pair Admission: the max_tokens Gate

Before any fold job is scheduled, the Snakefile filters the pair list twice: pairs absent from `configs/pairs.parquet` (never expanded by `nanopulldown inputs expand`) are dropped with a warning, and pairs whose total token count exceeds `esmfold2.max_tokens` are dropped explicitly. The gate exists because **ESMFold2 memory grows ~quadratically with tokens** and an over-limit fold aborts the whole process on the Metal buffer cap — killing sibling jobs in the same job with it. Setting `max_tokens: 0` disables the limit. This is also why chunk planning separates already-folded from still-to-fold pairs: [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting) is the sanctioned escape hatch for full-length proteins that exceed the gate.

Sources: [Snakefile](Snakefile#L144-L174), [fold_table.py](src/nanopulldown/core/fold_table.py#L52-L55), [config.yaml](config.yaml#L1795-L1799)

## GPU Resource Guarding and Scheduling

> [!TIP]
> **Required, not optional**: every fold job claims `resources: gpu=1` **and** `docker_heavy=<entire pool>`. The guard only activates when the run is launched with `--resources gpu=1` — otherwise it is a silent no-op. The `-Fast` checkpoint loads ~25 GB into Apple Silicon's *unified* memory, and Snakemake's `--cores` has no idea that is a single shared GPU resource: `--cores 4` happily dispatched four concurrent 25 GB loads and OOM-crashed the Mac once. Always pass the flag.

The `docker_heavy` claim is the second half of the guard: it takes the whole docker-heavy pool so that `minimize_cif`/`run_plip` jobs (each claiming 1 of the pool) cannot run concurrently with a model load; once the fold finishes, up to `docker_heavy_pool` of them run at once. On SLURM, the rule additionally expands `fold_resources()` into GPU-model constraints, partition, memory, CPU, and walltime requests, driven by the chunk's largest pair — which is why small pairs are never chunked together with large ones.

Sources: [Snakefile](Snakefile#L990-L1007), [Snakefile](Snakefile#L447-L455), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L33-L35)

## HPC Integration: Weight Staging and Chunk Planning

On the IFB cluster, `esmfold2.stage_weights: true` activates `_stage_weights()`: the checkpoint's (and `ccd.pkl`'s) Hugging Face cache repos are copied from the shared CephFS to the job's node-local `$TMPDIR` (NVMe scratch) before `esm`/`huggingface_hub` are imported, since those read `HF_HOME` at import time — a no-op on a Mac or when either variable is unset.

Chunk membership must be stable across a distributed run, because each SLURM job re-parses the Snakefile and, by the time it starts, other chunks may have finished — which would renumber the chunks and make `chunk_K` fold the wrong pairs. `fold_plan()` solves this: the controller writes the plan to a JSON file under the logs directory, and remote-execution jobs read that file back instead of recomputing; dry runs never write it, so a dry run during an active controller cannot swap the plan under queued jobs. The optional `hpc.fold_chunk_minutes` budget closes a chunk before its estimated fold time exceeds a short partition walltime (CAIUS public-GPU: 24 h).

Sources: [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L36-L53), [Snakefile](Snakefile#L859-L903), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L96-L100)

## Configuration Reference

All keys live under `esmfold2:` in `config.yaml` (or a run overlay); the fold rule carries `SPEC_KEY` digests as params so Snakemake reruns exactly the jobs whose pair's chains/sequences/roles changed.

| Key | Default | Effect |
|---|---|---|
| `backend` | `mlx` | `mlx` (Apple Silicon) or `torch` (CUDA); selects env, model class, memory API |
| `checkpoint` | — | Hugging Face repo id of the ESMFold2-Fast checkpoint |
| `num_seeds` | 1 | Number of separate `fold()` calls (seeds `seed`, `seed+1`, …) |
| `num_diffusion_samples` | — | Diffusion samples per call; total samples = seeds × this |
| `seed` | — | Base random seed |
| `num_loops`, `num_sampling_steps` | — | Passed through to `builder.fold()` |
| `lm_dropout` | 0.0 | Trunk dropout diversifying across seed calls |
| `stage_weights` | false | Copy HF cache to node-local `$TMPDIR` (IFB) |
| `max_tokens` | 0 | Pair admission gate (0 = unlimited) |
| `pairs_per_load` | — | Pairs per Snakemake chunk (one model load per chunk) |

Run parameters (`checkpoint`, `num_loops`, `num_sampling_steps`, `num_diffusion_samples`, `seed`, `backend`, `num_seeds`, `lm_dropout`) are recorded verbatim into each `fold.parquet`'s table metadata, and any change to them invalidates per-seed checkpoints automatically.

Sources: [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L89-L100), [esmfold2.py](src/nanopulldown/fold/esmfold2.py#L225-L242), [Snakefile](Snakefile#L176-L182), [fold_table.py](src/nanopulldown/core/fold_table.py#L134-L142)

## Reading Progression

To continue through the pipeline stages, read [ColabFold Alternative Engine](8-colabfold-alternative-engine) next to see how the MSA-based engine fills the same `raw/` contract, then [Minimization and Interface Rescoring](9-minimization-and-interface-rescoring) and [PLIP Contact Analysis](10-plip-contact-analysis) for what consumes these folds. For the operational side of everything documented here — the `gpu=1` flag discipline, memory sizing, and cluster profiles — see [GPU Resource Guarding](24-gpu-resource-guarding) and [HPC Cluster Profiles](25-hpc-cluster-profile); the full key inventory including the `esmfold2:` block is in [Configuration Reference](22-configuration-reference), and how pair specs acquire their chains and sequences upstream is covered in [Sequence Annotation Preprocessing](6-sequence-annotation-preprocessing).