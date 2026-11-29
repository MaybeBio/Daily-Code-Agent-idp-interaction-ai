

This page documents `fold.engine: colabfold` — the Stage 2a alternative to ESMFold2-Fast that folds bait/prey pairs with **ColabFold (AlphaFold2-multimer v3)** driven by MMseqs2 multiple-sequence alignments. It is CUDA-only (IFB/CAIUS GPU nodes), whereas the default engine also runs on Apple Silicon. The engine is deliberately engineered as a *drop-in*: it produces byte-compatible artifacts with the default engine so that every downstream stage — interface metrics, minimization, PLIP, pyDock, reporting — runs unchanged. This page covers the engine's two-rule workflow (MSA search → chunked folding), its content-addressed MSA cache, its crash-safety scheme, the conversion layer that normalizes ColabFold output to the pipeline's canonical schema, configuration, environments, and operational CLI.

Sources: [colabfold.py](src/nanopulldown/fold/colabfold.py#L1-L38), [config.yaml](config.yaml#L1795-L1803)

## Design Contract: One Engine, One Output Schema

The entire module is organized around a single equivalence principle, stated in its header: the fold step writes *exactly* what `nanopulldown.fold.esmfold2` writes — `results/<pair>/raw/sample_<i>.cif.gz` plus `raw/fold.parquet` following the `nanopulldown.core.fold_table` schema. Because the artifacts are identical in structure, metrics, minimization, PLIP, pyDock and the report consume ColabFold output without any engine-aware branching. The only semantic difference visible downstream is sample arithmetic: ColabFold yields `num_models × num_seeds` samples per pair (one per AF2-multimer model per seed), where ESMFold2 yields `num_seeds × num_diffusion_samples`; the shared `engine_samples()` helper in `core.fold_table` resolves this per engine, and the Snakefile computes `N_SAMPLES` from it once.

Sample identity is defined deterministically rather than by ColabFold's own confidence ranking: `sample_index` is **seed-major** (seed `random_seed` with models 1..N, then seed `random_seed+1`, …), fixed by model and seed — not by rank. Two deliberate normalizations align conventions with ESMFold2's: pLDDT is stored 0–1 (ColabFold writes 0–100) and `residue_index` is 0-based per chain (ColabFold numbers residues from 1).

Sources: [colabfold.py](src/nanopulldown/fold/colabfold.py#L1-L38), [colabfold.py](src/nanopulldown/fold/colabfold.py#L353-L410), [Snakefile](Snakefile#L57-L67), [Snakefile](Snakefile#L263)

## Engine Selection and Results-Root Isolation

Engine choice is a single config key: `fold.engine: esmfold2 | colabfold` (default `esmfold2`). The Snakefile resolves it at parse time into `ENGINE` and the corresponding `colabfold:` config block, and — critically — *which rule set exists in the DAG*: either `run_esmfold2` or the pair `colabfold_msa` + `run_colabfold_chunk_NNN`. Because both engines write into the same `results/<pair>/raw/` location, a finished fold of one engine *looks finished to the other*. The prescribed isolation mechanism is per-engine `dirs:` blocks in run overlays, and the ColabFold engine adds a second safety layer internally: its intermediate cache lives in `results/_colabfold_cache/` (constant `CACHE_DIR`), distinct from ESMFold2's cache directory, so a cache of one engine in a shared results root is never mistaken for the other's.

```mermaid
flowchart LR
    CFG["config overlay<br/>fold.engine: colabfold"] --> SNAP["Snakefile parse time"]
    SNAP -->|"ENGINE = colabfold"| RULES["DAG gains:<br/>colabfold_msa + run_colabfold_chunk_NNN"]
    RULES --> MSA["Stage A: MSA search<br/>→ data/msa/&lt;key&gt;.a3m.xz"]
    MSA --> FOLD["Stage B: chunked<br/>colabfold_batch (GPU)"]
    FOLD --> CACHE["results/_colabfold_cache/&lt;pair&gt;/<br/>sample_i.cif.gz + fold.parquet"]
    CACHE -->|"hard-link (_link_tree)"| RAW["results/&lt;pair&gt;/raw/"]
    RAW --> DOWN["Shared downstream:<br/>metrics → minimize → PLIP → report"]
    style RAW fill:#e8f5e9
```

> [!TIP]
> When switching a run to `colabfold`, always give that run its own `dirs:` in the overlay. The engines share the `results/<pair>/raw/` contract by design — without directory isolation, Snakemake will treat an ESMFold2-folded pair as complete and skip its ColabFold fold entirely.

Sources: [config.yaml](config.yaml#L1795-L1803), [Snakefile](Snakefile#L131-L136), [Snakefile](Snakefile#L50-L67), [colabfold.py](src/nanopulldown/fold/colabfold.py#L47-L48)

## Stage A — MSA Search with a Content-Addressed Cache

Rule `colabfold_msa` (CLI: `nanopulldown colabfold msa`) produces **one paired + unpaired MSA per complex** — an a3m carrying ColabFold's `#len1,len2<TAB>card1,card2` header — not one per pair. The cache is content-addressed: `msa_key()` hashes the chain sequences together with every MSA-affecting setting (`mode`, `msa_mode`, `pair_mode`, and for local mode `db1`/`db3`/`use_env`) via SHA-1 truncated to 16 hex characters, and the a3m is stored as `colabfold.msa.cache_dir/<key>.a3m.xz` (default `data/msa/`). The consequence: a complex shared between two runs — or reached under a renamed pair — is searched **once**; only missing keys are searched, and always in a single batch.

Two search backends are supported, selected by `colabfold.msa.mode`:

| | `mode: server` | `mode: local` |
|---|---|---|
| Tool | `colabfold_batch --msa-only` (client only) | `colabfold_search` (MMseqs2) |
| Backend | ColabFold's public MMseqs2 web API (or `host_url`) | Local databases from ColabFold's `setup_databases.sh` (~1 TB: UniRef30 2302 + ColabFoldDB) |
| Hardware | CPU, internet required — runs on any platform, Mac included | GPU with `gpu: 1` (MMseqs2-GPU), a GPU SLURM job on IFB/CAIUS; CPU fallback with big memory |
| Guardrail | `server_max_queries` (default 500): the batch **refuses** more new complexes than this — the public server is shared | `db_dir` must be set; `mmseqs` binary must support `gpuserver` |
| Env | `envs/colabfold_msa.yaml` (CPU jax) | `envs/colabfold.yaml` (CUDA, mmseqs2=18.8cc5c pinned) |

Storage is engineered for both durability and density. `store_a3m()` compresses each a3m with `lzma` preset 6 (measured 7–12× on their MSAs, smaller than zstd -19 and readable with the stdlib) through an **atomic** write: a `.tmp` file, then `os.replace` — but only after the compressed file is *read back* and its SHA-1 compared against the source, since a silently corrupted MSA would cost a GPU search to rediscover. Inputs to the search are validated by `_valid_a3m()` (header sanity, at least the query line, decompressable), and after the batch, collection is fault-tolerant: *whatever finished is cached*, even on non-zero exit, so a rerun searches only the remainder. Per-batch `--work-tag` gives concurrent batches isolated work directories. The `--done` marker file is touched only when every requested pair has its a3m.

Sources: [colabfold.py](src/nanopulldown/fold/colabfold.py#L68-L134), [colabfold.py](src/nanopulldown/fold/colabfold.py#L164-L262), [config.yaml](config.yaml#L1875-L1898), [envs/colabfold.yaml](envs/colabfold.yaml#L1-L24), [envs/colabfold_msa.yaml](envs/colabfold_msa.yaml#L1-L16)

## Stage B — Chunked GPU Folding with Crash Safety

Rule `run_colabfold_chunk_NNN` (CLI: `nanopulldown colabfold fold`) executes **one `colabfold_batch` call per chunk** of `pairs_per_load` pairs (default 20) so JAX compiles the model weights once per chunk rather than once per pair. The chunk identity is itself content-derived: SHA-1 of the sorted todo pair names, truncated to 12 hex chars, becomes the run directory `results/_colabfold/<chunk>/`. Inside, the tool's native `<job>.done.txt` markers plus the pipeline's own caches form a layered crash-safety state machine:

```mermaid
stateDiagram-v2
    [*] --> Todo: pair not in cache<br/>or params changed
    Todo --> Unpacked: unpack cached a3m<br/>into in_*/ tempdir
    Unpacked --> Running: colabfold_batch (chunk)
    Running --> Done: ColabFold writes<br/>&lt;job&gt;.done.txt
    Done --> Harvested: convert() → _colabfold_cache/&lt;pair&gt;/
    Harvested --> Failed: conversion error<br/>→ done marker removed
    Failed --> Running: next attempt re-folds<br/>(not skipped forever)
    Harvested --> Linked: _link_tree → results/&lt;pair&gt;/raw/
    Harvested --> Purged: _purge_outputs deletes<br/>PDB/JSON/a3m/done marker
    Linked --> [*]
    Purged --> [*]
    note right of Done
      Orphan recovery: job died after
      ColabFold finished but before
      conversion → harvest from any
      run dir with matching params
    end note
```

Every layer is verified against explicit state:

- **Refold-on-change**: `run_params()` captures *everything a fold depends on* — model type, counts, seeds, recycle settings, dropout, `calc_extra_ptm`, fast-kernel options, extra args, and the MSA settings. It is stamped into `results/_colabfold/<chunk>/nanopulldown_params.json` (a mismatched run dir is deleted outright — ColabFold's done markers no longer apply) and embedded as `colabfold` metadata in each fold.parquet. `_folded()` accepts a cache entry only when it is complete **and** its recorded params equal the current ones.
- **Orphan harvest**: a job killed by walltime or preemption after ColabFold finished some pairs leaves done markers without conversions. `fold_batch` scans every run dir whose params match, converts those orphans ("possibly another chunk's run dir"), and removes their markers — never refolding finished work.
- **Stale input sweep**: unpacked a3m inputs from a killed job (`in_*` tempdirs) are deleted once older than `STALE_INPUTS_S = 48 h` (beyond any job's lifetime on `publicgpu`), keeping running jobs safe.
- **Output purge**: after successful conversion, `_purge_outputs` deletes ColabFold's per-pair outputs — including the `<job>.a3m` copy of the input that the glob `<job>_*` alone misses (measured: 3,173 files / 108 GB for 3,075 pairs) — unless `keep_raw_outputs: true`.
- **Publication**: complete cache entries are hard-linked into `results/<pair>/raw/` via esmfold2's `_link_tree` — the same crash-safe publication scheme the default engine uses.

Sources: [colabfold.py](src/nanopulldown/fold/colabfold.py#L267-L279), [colabfold.py](src/nanopulldown/fold/colabfold.py#L413-L445), [colabfold.py](src/nanopulldown/fold/colabfold.py#L448-L527)

## The Conversion Layer: ColabFold Output → Canonical Form

`convert()` is where ColabFold's output conventions are translated into the pipeline's canonical schema — the most intricate part of the engine, and the guarantor of the cross-engine contract. Its mechanics:

**Discovery and ordering.** ColabFold names score files `<job>_scores_rank_001_alphafold2_multimer_v3_model_1_multimer_v3_seed_000.json`; the `_SCORES` regex extracts model and seed numbers, and results are sorted **seed-major** to define `sample_index`. A count mismatch against `num_models × num_seeds` raises — partial chunks are never converted into a plausible-looking cache.

**Structure processing.** Each ranked model's `*_unrelaxed_*.pdb` is read with gemmi, stripped of ligands and waters, and validated against the pair spec: chain lengths must match exactly. ColabFold letters chains A, B, … in input order; they are renamed to the pair spec's chain ids so downstream bait/prey orientation is preserved.

**Format fidelity.** The mmCIF is written by a **custom `_mmcif()` writer**, not gemmi's. It emits precisely the `_atom_site` loop columns ESMFold2's `to_mmcif()` writes — `label = auth` ids, `label_seq_id` 1..L per chain, pLDDT 0–100 as B-factor — so every downstream reader, *including ipsae.py's own column parser*, sees one layout regardless of engine. The gzip stream is written with `mtime=0` for byte-reproducibility.

> [!TIP]
> gemmi's stock mmCIF writer leaves `label_seq_id` as "." for a PDB without SEQRES — which is exactly ColabFold's case — and ipsae.py interprets those atoms as ligands. The custom writer exists solely to close this cross-engine parsing gap; do not "simplify" it back to gemmi's writer.

**Score normalization.** pLDDT is divided by 100 (0–1 convention), PAE is taken as-is into a float32 matrix, per-residue chain membership and 0-based `residue_index` arrays are flattened in chain order, and shape consistency between PDB residues and score arrays is asserted. The interface metric foundation, `pair_chains_iptm`, is built by `_pair_matrix()`: from `--calc-extra-ptm`'s `pairwise_iptm` dict it fills a chain × chain ipTM matrix with `per_chain_ptm` on the diagonal; without that flag, a 2-chain pair falls back to the complex ipTM (its only interface), larger complexes get none. `fold.parquet` is written last, atomically.

Sources: [colabfold.py](src/nanopulldown/fold/colabfold.py#L55-L56), [colabfold.py](src/nanopulldown/fold/colabfold.py#L304-L324), [colabfold.py](src/nanopulldown/fold/colabfold.py#L327-L410)

## Batch Command Construction

`_batch_cmd()` assembles the `colabfold_batch` invocation from `run_params()`. Notable choices: `--sort-queries-by length` (deterministic ordering) and `--skip-output plots,pae_json` (PAE lives in the scores JSON already; plots are dead weight). Recycle behavior defaults to ColabFold's own multimer_v3 policy (`num_recycle: null` = up to 20 with early stop), overridable with an explicit count or tolerance. `--calc-extra-ptm` is on by default because `pair_chains_iptm` depends on it. When `fast_kernels: true`, fused half-precision kernels are enabled with a selectable backend: **Pallas** on sm_80+ (A100/H100/H200), fp16 `cuda_legacy` below (V100/P100/RTX) — explicitly intended to make older cluster GPUs competitive, pairable with a cheap `gpu_classes` tier. A pre-downloaded weights directory is passed via `--data`, and user `extra_args` are appended verbatim.

Sources: [colabfold.py](src/nanopulldown/fold/colabfold.py#L282-L301), [config.yaml](config.yaml#L1848-L1874)

## Configuration Reference

The complete `colabfold:` block (top level, stage 2a):

| Key | Default | Meaning |
|---|---|---|
| `model_type` | `alphafold2_multimer_v3` | `--model-type` passed to colabfold_batch |
| `num_models` / `num_seeds` / `random_seed` | 5 / 1 / 0 | Samples per pair = product; seeds `random_seed .. +num_seeds-1` |
| `num_recycle`, `recycle_early_stop_tolerance` | `null` | `null` = ColabFold's default (up to 20, early stop) |
| `use_dropout` | `false` | `--use-dropout` |
| `calc_extra_ptm` | `true` | Per-chain-pair ipTM (`pair_iptm` in interface_metrics) + actifpTM |
| `fast_kernels`, `kernel_backend`, `compile_mode` | `false` / `auto` / `tuned` | Fused half-precision kernels; `auto\|pallas\|cuda_legacy`; autotune effort |
| `max_tokens` | 2500 | Pairs above are not expanded/folded (AF2-multimer ≈ 2,500 tokens in 48 GB, ≈ 3,500 in 80 GB) |
| `pairs_per_load` | 20 | Pairs per colabfold_batch call (= per GPU job); 0 = one per job |
| `data_dir` | `""` | AF2 weights dir (`--data`) for offline GPU nodes; `""` = ColabFold's cache |
| `conda_lib_first` | `false` | Env `lib/` first on `LD_LIBRARY_PATH` (CAIUS RHEL 8 libstdc++) |
| `keep_raw_outputs` | `false` | Keep ColabFold's PDB/JSON/a3m in `results/_colabfold/` after conversion |
| `extra_args` | `[]` | Appended to colabfold_batch, e.g. `["--max-msa", "512:1024"]` |
| `time_fit`, `runtime_safety` | `{}` / `3.0` | Per-model walltime model `t = base_s + coef_s·(n/600)^exp`; walltime = estimate × safety |
| `gpu_classes` | `[]` | `[]` = `hpc.gpu_classes`; may use SLURM `constraint:` features for small pairs on older GPUs |
| `msa.*` | see Stage A | `mode`, `cache_dir`, `msa_mode`, `pair_mode`, `server_max_queries`, `host_url`, `db_dir`, `db1`, `db3`, `use_env`, `mmseqs`, `gpu`, `gpu_server`, `db_load_mode`, `threads`, `extra_args`, `slurm` |

Two constraints bind this block to the rest of the system: `colabfold.max_tokens` is what the Snakefile's `MAX_TOKENS` resolves to when this engine is active (over-limit pairs are dropped with a warning at DAG-build time), and the `msa.slurm:` sub-block resources the local MMseqs2-GPU search job (`partition: ""` = `hpc.gpu_partition`).

Sources: [config.yaml](config.yaml#L1842-L1898), [Snakefile](Snakefile#L131-L136), [Snakefile](Snakefile#L158-L174)

## Environments and Cluster Provisioning

Two conda environments split by runtime surface:

| Env | Purpose | Platform | Pinned stack |
|---|---|---|---|
| `envs/colabfold.yaml` (`nanopulldown-colabfold`) | Folds (colabfold_batch on CUDA) **and** local MSA search (`colabfold_search` + MMseqs2-GPU) | Linux x86_64 only | `colabfold[alphafold]==1.6.3`, `jax[cuda12]>=0.6.2,<0.12` (bundles the CUDA runtime — only the node driver is needed), `mmseqs2=18.8cc5c` (the version ColabFold's README pins — same MSAs as the server), `gemmi>=0.6` (PDB → `sample_<i>.cif.gz`), `pyarrow>=15.0` (fold.parquet) |
| `envs/colabfold_msa.yaml` (`nanopulldown-colabfold-msa`) | Server-mode MSAs only (`colabfold_batch --msa-only` client) | Any platform — the Mac included | `colabfold[alphafold]==1.6.3` (extra pulls CPU jax) |

Heavy assets are provisioned once by `scripts/colabfold/setup.sh`, designed to be submitted as a SLURM job (never a login node):

| Step | What it does | Key decisions |
|---|---|---|
| `weights` | `download_alphafold_params("alphafold2_multimer_v3")` into `$CF_DATA` (→ `colabfold.data_dir`) | Uses the env's own ColabFold downloader, discovered from `.snakemake/conda/` |
| `databases` | ColabFold's `setup_databases.sh` v1.6.3 into `$CF_DB` with `GPU=1` (padded MMseqs2-GPU databases, resumable) | `SKIP_TEMPLATES`: no PDB mmCIF tree — the pipeline folds without templates, and the ~200k-file rsync alone would blow IFB's 500k-inode project cap |
| `check` | mmseqs version + `gpuserver` support test, weights presence | Warns with the exact GPU-enabled mmseqs tarball to install and the `colabfold.msa.mmseqs` key to point at it |

Sources: [envs/colabfold.yaml](envs/colabfold.yaml#L1-L24), [envs/colabfold_msa.yaml](envs/colabfold_msa.yaml#L1-L16), [scripts/colabfold/setup.sh](scripts/colabfold/setup.sh#L1-L83)

## Operational CLI

All engine functionality is reachable as `nanopulldown` subcommands, each runnable by hand exactly as the Snakefile invokes it:

| Command | Role | Notable options |
|---|---|---|
| `colabfold msa` | Search missing complex MSAs in one batch; touch `--done` only when complete | `--pairs`, `--done`, `--work-tag` (isolated work dir for concurrent batches) |
| `colabfold fold` | Chunked colabfold_batch + harvest + hard-link (the crash-safe pipeline above) | `--pairs`, `--out-root` (default `results`) |
| `colabfold tidy` | Maintenance: xz plain cached a3m files; with `--out-root`, purge outputs of finished pairs | `--out-root` |
| `colabfold convert` | Conversion alone — e.g. for folds run by hand outside the workflow | `--pair`, `--run-dir`, `--out-dir` |

Sources: [colabfold.py](src/nanopulldown/fold/colabfold.py#L252-L262), [colabfold.py](src/nanopulldown/fold/colabfold.py#L530-L570), [Snakefile](Snakefile#L88-L90)

## Engine Trade-offs at a Glance

| Dimension | ESMFold2-Fast (default) | ColabFold engine |
|---|---|---|
| Sequence input | Single-sequence (no MSA, no templates) | Paired + unpaired MMseqs2 MSAs |
| Hardware | Apple Silicon (MLX/Metal) or CUDA (`torch` backend) | CUDA only (IFB/CAIUS GPU nodes) |
| Samples per pair | `num_seeds × num_diffusion_samples` | `num_models × num_seeds`, seed-major, fixed by model+seed |
| `max_tokens` | 1050 (measured on a 36 GB M4 Max) | 2500 (AF2-multimer ≈ 48 GB; ≈ 3,500 in 80 GB) |
| Setup burden | HF checkpoint | AF2-multimer weights + ~1 TB MSA databases (local mode) |
| Granularity of jobs | `pairs_per_load` per model load | `pairs_per_load` per colabfold_batch call; MSA search is a separate GPU job |
| Output artifacts | `sample_<i>.cif.gz` + `fold.parquet` | Identical (the contract) |

The practical decision rule from the config comments: ESMFold2-Fast for local screening without cluster dependency; ColabFold when MSA-driven accuracy is worth CUDA-only operation — always with a per-run overlay carrying its own `dirs:`.

Sources: [config.yaml](config.yaml#L1795-L1803), [config.yaml](config.yaml#L1818-L1840), [config.yaml](config.yaml#L1848-L1874), [colabfold.py](src/nanopulldown/fold/colabfold.py#L1-L38)

## Where to Go Next

- The default engine this one substitutes, and the exact output schema both honor: [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine)
- The first shared consumer of `raw/fold.parquet`, engine-agnostic: [Minimization and Interface Rescoring](9-minimization-and-interface-rescoring)
- How pairs reach the fold stage and how chain ids in the spec drive conversion: [Pair Specification Schema](11-pair-specification-schema)
- Full key-by-key settings documentation: [Configuration Reference](22-configuration-reference)
- Walltime estimation and GPU class selection for `colabfold_batch` jobs: [GPU Resource Guarding](24-gpu-resource-guarding)
- The IFB/CAIUS profiles that schedule these GPU jobs: [HPC Cluster Profiles](25-hpc-cluster-profiles)