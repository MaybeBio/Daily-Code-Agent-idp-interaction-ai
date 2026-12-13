

AlphaFold-family models do not fold from sequence alone — the multiple sequence alignment (MSA) is the co-evolutionary signal the Pairformer trunk consumes. This page documents the two independent machinery paths in colabfold-jax that produce that signal: the **local HMMER pipeline** (`jackhmmer`/`nhmmer` against downloaded genetic databases) and the **ColabFold/MMseqs2 server client** (`https://api.colabfold.com`, no databases required locally). Both paths converge on the same artifact — `unpaired_msa` and `paired_msa` a3m strings attached to each chain of a `FoldInput` — which featurisation then turns into model inputs.

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L1-L11), [pipeline.py](src/alphafold3/data/pipeline.py#L20)

## Two Paths to an MSA

The entry point is the input JSON's chain records: a `ProteinChain` may carry `unpaired_msa` and `paired_msa` a3m strings; an `RnaChain` may carry `unpaired_msa`. If these fields are already populated, no search runs at all. If they are missing, you choose a supplier with `--use_msa_server`: unset (the default) routes through the local HMMER pipeline, set routes through the ColabFold server. The two paths are mutually exclusive at the CLI level but produce interchangeable a3m strings, so downstream featurisation cannot tell which one supplied the data.

Sources: [run_alphafold.py](run_alphafold.py#L759-L765), [msa_server.py](src/alphafold3/data/msa_server.py#L259-L289)

```mermaid
graph TD
    A["Input JSON (FoldInput)"] --> B{"Chains carry<br/>unpaired_msa?"}
    B -- "yes" --> F["Search skipped entirely"]
    B -- "no, --use_msa_server" --> C["data/msa_server.py<br/>fill_missing_msas"]
    C --> D["api.colabfold.com<br/>MMseqs2 search"]
    D --> E["a3m per chain<br/>+ pdb70 hits"]
    B -- "no, default" --> G["data/pipeline.py<br/>local HMMER tools"]
    G --> H["jackhmmer x4<br/>UniRef90 / BFD / Mgnify / UniProt"]
    G --> I["nhmmer x3<br/>NT RNA / Rfam / RNAcentral"]
    H --> J["merge + dedup<br/>unpaired MSA | paired MSA"]
    I --> K["merged RNA MSA"]
    E --> L["Featurisation<br/>(page 21)"]
    J --> L
    K --> L
    F --> L
```

| | Local HMMER pipeline | ColabFold server client |
|---|---|---|
| Tooling | `jackhmmer` (protein), `nhmmer` (RNA) | MMseqs2 behind `api.colabfold.com` |
| Local databases | Required (~2 TB, via `fetch_databases.sh`) | None — internet access only |
| Unpaired MSA source | UniRef90 + small BFD + Mgnify, deduplicated | `uniref.a3m` + `bfd.mgnify30.metaeuk30.smag30.a3m` from the result tar |
| Paired MSA source | UniProt search (`deduplicate=False`) | `/ticket/pair` endpoint, `pairgreedy-env` mode |
| RNA MSA | Real nhmmer search against NT/Rfam/RNAcentral | Query-sequence-only stub (server is protein-only) |
| Determinism | Bit-stable for a fixed database | Subject to server-side database updates |
| Extra artifact | — | `pdb70.m8` template hits extracted from the same tar |

Sources: [pipeline.py](src/alphafold3/data/pipeline.py#L90-L143), [msa_server.py](src/alphafold3/data/msa_server.py#L48-L53), [fetch_databases.sh](fetch_databases.sh#L36-L47), [msa_server.py](src/alphafold3/data/msa_server.py#L248-L253)

## The Local HMMER Pipeline

### The Genetic Databases

`fetch_databases.sh` downloads every database the pipeline expects from `https://storage.googleapis.com/alphafold-databases/v3.0`, streaming each zstd archive straight from `wget` into decompression with no intermediate file, all jobs launched in parallel and joined by a final `wait`. The PDB mmCIF template archive is fetched the same way but untarred rather than kept as a flat file — templates are covered separately in [Templates & Featurisation](21-templates-and-featurisation). Subsampled 1000-sequence copies of these same FASTAs ship under `test_data/miniature_databases/` so the pipeline can be exercised without the full download.

Sources: [fetch_databases.sh](fetch_databases.sh#L28-L49), [fetch_databases.sh](fetch_databases.sh#L30-L34)

| Database file (as fetched) | Tool | Feeds | Role |
|---|---|---|---|
| `uniref90_2022_05.fa` | jackhmmer | unpaired (protein) | Core protein homologs |
| `bfd-first_non_consensus_sequences.fasta` | jackhmmer | unpaired (protein) | Deep coverage ("small BFD") |
| `mgy_clusters_2022_05.fa` | jackhmmer | unpaired (protein) | Metagenomic clusters |
| `uniprot_all_2021_04.fa` | jackhmmer | paired (protein) | Cross-species pairing, kept un-deduplicated |
| `nt_rna_2023_02_23_clust_seq_id_90_cov_80_rep_seq.fasta` | nhmmer | unpaired (RNA) | Nucleotide collection |
| `rfam_14_9_clust_seq_id_90_cov_80_rep_seq.fasta` | nhmmer | unpaired (RNA) | RNA families |
| `rnacentral_active_seq_id_90_cov_80_linclust.fasta` | nhmmer | unpaired (RNA) | RNAcentral clusters |
| `pdb_seqres_2022_09_28.fasta` | hmmsearch | template search (page 21) | PDB chain sequences |
| `pdb_2022_09_28_mmcif_files.tar` | — | structure store (page 21) | Template coordinates |

Sources: [fetch_databases.sh](fetch_databases.sh#L36-L47), [pipeline.py](src/alphafold3/data/pipeline.py#L78-L87), [pipeline.py](src/alphafold3/data/pipeline.py#L164-L200)

### Parallel Search, Merging and the Unpaired/Paired Split

Per unique protein sequence, `_get_protein_msa_and_templates` submits **four** jackhmmer searches at once through a `ThreadPoolExecutor` — the comment explains this is safe under the GIL because each search is a subprocess. The three unpaired sources are then merged with `Msa.from_multiple_msas(..., deduplicate=True)` while the UniProt search becomes the paired MSA with `deduplicate=False`, both merges running concurrently in a second thread pool. An `@functools.cache` decorator on the function means homomeric chains (identical sequences) never trigger a second search — the cache key is the sequence itself.

Sources: [pipeline.py](src/alphafold3/data/pipeline.py#L76-L113), [pipeline.py](src/alphafold3/data/pipeline.py#L115-L143)

The `Msa` container enforces two invariants that matter for anyone touching this data. First, deduplication strips lowercase letters (a3m insertion codes) before comparing, so two rows differing only in insertions count as one sequence. Second, row 0 must be feature-equivalent to the query sequence — jackhmmer may mutate the query, so the check compares featurized forms rather than raw strings — and an empty search falls back to `[query_sequence]` labeled "Original query". A merged MSA also rejects contributors whose query sequence or chain polymer type disagree.

Sources: [msa.py](src/alphafold3/data/msa.py#L91-L119), [msa.py](src/alphafold3/data/msa.py#L121-L162)

Tool behavior is configured through frozen dataclasses in `msa_config.py`: `JackhmmerConfig` carries the binary path, database, CPU count, iteration count, E-value, Z-values and `max_sequences`; `RunConfig` wraps a tool config plus `chain_poly_type` and a `crop_size` that caps retained sequences (must be `None` or ≥ 2, since the query occupies a row). The RNA path mirrors the protein one with `NhmmerConfig`, which additionally requires `hmmalign`/`hmmbuild` binaries and expresses its Z-value in megabases rather than sequence counts.

Sources: [msa_config.py](src/alphafold3/data/msa_config.py#L39-L73), [msa_config.py](src/alphafold3/data/msa_config.py#L110-L129), [msa_config.py](src/alphafold3/data/msa_config.py#L76-L108)

### Sharded Databases and the `--seq_limit` Patch

The `Jackhmmer` wrapper accepts sharded database specs of the form `<db_path>@<num_shards>` and, when sharded, enforces three constraints: `n_iter` must be 1, `z_value` must be set (otherwise E-values scale incorrectly against a fraction of the database), and `max_sequences` must exceed 1. Each shard is searched in parallel with a per-shard timing log, and partial results are merged by `_merge_jackhmmer_results` using the E-values from `tblout`. The class docstring is candid about the cost: shard deduplication cannot spot duplicates across shard boundaries, so sharded searches typically return slightly more hits than an unsharded one — most visible in deep MSAs — and this is accepted as downstream-harmless.

Sources: [jackhmmer.py](src/alphafold3/data/tools/jackhmmer.py#L35-L48), [jackhmmer.py](src/alphafold3/data/tools/jackhmmer.py#L96-L120), [jackhmmer.py](src/alphafold3/data/tools/jackhmmer.py#L143-L188)

Stock HMMER 3.4 writes every accepted hit, which on deep searches means writing out massive redundant alignments and a correspondingly spiked peak memory footprint. The repository therefore carries a source patch that adds a `--seq_limit` flag: after the standard `SortBySortkey`/`Threshold` step in `serial_master`, the top-hits count is clamped with `ESL_MIN(info->th->N, seq_limit)`. The Docker image does not trust distro packages for this — it builds HMMER from the eddylab tarball (sha256-verified) precisely so the patch can be applied, and the Python wrapper detects support at init time via `subprocess_utils.jackhmmer_seq_limit_supported`, silently running unpatched binaries without the flag.

> [!TIP]
> If you install HMMER from your system package manager, you silently lose `--seq_limit`: searches still work but peak memory rises on deep MSAs because stock jackhmmer materializes every hit. The Dockerfile's comment makes the trade-off explicit — apt-installed hmmer is offered as the "easy" alternative, at the cost of exactly this control.

Sources: [jackhmmer_seq_limit.patch](docker/jackhmmer_seq_limit.patch#L16-L24), [Dockerfile](docker/Dockerfile#L46-L70), [jackhmmer.py](src/alphafold3/data/tools/jackhmmer.py#L136-L141)

## The ColabFold MSA Server Client

### The Ticket Protocol

`_query_server` in `msa_server.py` implements ColabFold's asynchronous job API. Input sequences are deduplicated while preserving order, then encoded as a FASTA block where each query gets an **M-id starting at 101** — these ids are the linkage between the request and the per-query blocks in the result tar. The endpoint and mode depend on the search kind: unpaired searches POST to `/ticket/msa` with `mode=env` (or `all` without environmental sequences); paired searches POST to `/ticket/pair` with `mode=pairgreedy-env` (or `pairgreedy`).

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L26-L64), [msa_server.py](src/alphafold3/data/msa_server.py#L48-L64)

```mermaid
sequenceDiagram
    participant C as fill_missing_msas
    participant S as api.colabfold.com
    C->>S: POST /ticket/msa (or /ticket/pair)<br/>q = FASTA of unique sequences, mode = env / pairgreedy-env
    S-->>C: {id, status}
    loop RATELIMIT / UNKNOWN
        C->>S: re-POST after 5-10 s backoff
    end
    loop RUNNING / PENDING
        C->>S: GET /ticket/{id}
        S-->>C: status
    end
    C->>S: GET /result/download/{id}
    S-->>C: tar (uniref.a3m, bfd...a3m, pdb70.m8)
    Note over C: split blocks on \\x00, merge per M-id, map back to chains
```

Every network call is defensive: submits and polls use a 6.02-second timeout with up to six attempts and 5-second sleeps between errors, `RATELIMIT` and `UNKNOWN` statuses trigger 5–10 second randomized backoff before resubmission, `ERROR` and `MAINTENANCE` statuses raise immediately with distinct messages, and the 60-second result download gets its own six-attempt retry loop. Timeout values of `6.02` mirror the upstream ColabFold client.

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L66-L107), [msa_server.py](src/alphafold3/data/msa_server.py#L112-L123)

| Endpoint | Method | Used for |
|---|---|---|
| `/ticket/msa` | POST | Unpaired MSA jobs (`mode=env`/`all`) |
| `/ticket/pair` | POST | Paired MSA jobs (`mode=pairgreedy-env`/`pairgreedy`) |
| `/ticket/{id}` | GET | Status polling until `COMPLETE` |
| `/result/download/{id}` | GET | Result tarball |
| `/template/{target}` | GET | Single template as mmCIF (`fetch_template`) |

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L48-L53), [msa_server.py](src/alphafold3/data/msa_server.py#L292-L316)

### Parsing the Result Tar

The downloaded tar is extracted to a temporary directory and parsed by M-id. Unpaired jobs yield `uniref.a3m` plus, when `use_env` is on, `bfd.mgnify30.metaeuk30.smag30.a3m`; paired jobs yield a single `pair.a3m`. ColabFold separates per-query blocks with `\x00` bytes, and the parser splits on those first so hits belonging to one query never bleed into another. When a second a3m file contributes to an M-id already seen, the merge appends everything **after** skipping the `>M` header and the query line — the comment explains that a bare sequence line with no preceding header would otherwise be concatenated onto the previous hit by AF3's parser.

> [!TIP]
> The `\x00` split and the two-line skip on merge are the whole correctness story of this parser. A "simpler" FASTA-concatenation approach corrupts multi-query results in ways that only surface later as garbage alignment features — the inline comments at each step record the exact failure modes that motivated them.

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L125-L146), [msa_server.py](src/alphafold3/data/msa_server.py#L151-L175)

The same tar carries `pdb70.m8` — MMseqs2 template hits that ColabFold produces anyway and that would otherwise be discarded. When the caller passes a dict as `template_hits`, the parser fills it as `{sequence: [pdb70 hit names, best first]}` using the M-id→sequence map. This is the only template-search capability on the server path, and it pairs naturally with `fetch_template`, which turns one hit name like `1abc_A` into mmCIF text via `/template/{target}`. The docstring warns about a real trap: the endpoint must be asked for the name **with** the chain suffix — a bare entry id returns HTTP 200 with a tar containing no structure at all.

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L131-L136), [msa_server.py](src/alphafold3/data/msa_server.py#L292-L316)

### `fill_missing_msas` Semantics

`fill_missing_msas` is the orchestration layer that turns the client into a FoldInput transformer. Its behavior partitions cleanly by chain state:

| Chain state | Action |
|---|---|
| Protein, `unpaired_msa is None` | Sequence joins the single batched unpaired query (identical sequences queried once) |
| Protein, `paired_msa is None`, ≥ 2 unique sequences | Unique sequences go through a second, pairing-mode query |
| Protein, MSA fields already set | Left untouched |
| RNA, `unpaired_msa is None` | Stub `>query\n<sequence>\n` — no server call |
| Any chain | New `FoldInput` returned via `dataclasses.replace`; original untouched |

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L209-L256), [msa_server.py](src/alphafold3/data/msa_server.py#L258-L289)

Note the paired-MSA guard: a paired search only fires when **more than one** unique protein sequence needs pairing — a monomer never pays for `/ticket/pair`. Chains whose batched unpaired result is somehow absent also receive the `>query` stub rather than an error, so a flaky response degrades to a single-row MSA instead of failing the run. `save_msas` completes the lifecycle: after the output directory exists, it writes `{chain_id}_unpaired.a3m` and `{chain_id}_paired.a3m` under `output_dir/msas/`, giving you the exact artifacts a future run can paste back into the input JSON to skip the network entirely.

Sources: [msa_server.py](src/alphafold3/data/msa_server.py#L230-L246), [msa_server.py](src/alphafold3/data/msa_server.py#L263-L266), [msa_server.py](src/alphafold3/data/msa_server.py#L319-L336)

## Driving It from the CLI

The MSA-related flags in `run_alphafold.py` fall into three groups: server selection, HMMER binaries, and database locations. Binary flags default to `shutil.which(...)` — whatever is on `PATH` — and database path flags interpolate `${DB_DIR}` from `--db_dir`, which may be given multiple times to search directories in order. Path overrides verified in source follow the `--<db>_database_path` plus optional `--<db>_z_value` pattern (shown for small BFD and Mgnify; the Z-value exists for sharded databases, per the jackhmmer constraints above).

| Flag | Default | Effect |
|---|---|---|
| `--use_msa_server` | `False` | Query ColabFold for chains missing MSAs; results cached in `--cache_dir` |
| `--msa_server_url` | `https://api.colabfold.com` | Server base URL (point at a self-hosted MMseqs2 instance) |
| `--msa_server_user_agent` | `alphafold3/1.0` | HTTP User-Agent sent to the server |
| `--run_data_pipeline` | `True` | Master switch for MSA + template search stage |
| `--jackhmmer_binary_path` / `--nhmmer_binary_path` | `shutil.which` | Local search binaries |
| `--hmmalign/_search/_build_binary_path` | `shutil.which` | nhmmer support and template tooling |
| `--db_dir` | `~/public_databases` | Repeatable database root(s) |
| `--small_bfd_database_path`, `--mgnify_database_path` (+`_z_value`) | `${DB_DIR}/...` | Per-database path and sharding scale |
| `--num_msa` | 1024 | Trunk subsample depth (a memory dial, not a speed dial) |
| `--num_extra_msa` | 1024 | AlphaFold 2 only — its second, extra MSA stack |

Sources: [run_alphafold.py](run_alphafold.py#L759-L777), [run_alphafold.py](run_alphafold.py#L147-L171), [run_alphafold.py](run_alphafold.py#L174-L199), [run_alphafold.py](run_alphafold.py#L733-L741), [run_alphafold.py](run_alphafold.py#L724-L732)

Two lifecycle flags matter when splitting the work across sessions: `--force_output_dir` exists precisely so the data pipeline and inference can write into the same output directory in separate invocations, and the documented MSA caching under `--cache_dir` means a server-backed run that completed its network phase never pays for it twice. The `--num_msa` flag clarifies the boundary between search and model: featurisation always produces a fixed 16,384-row MSA buffer regardless of how deep the downloaded a3m is — this dial controls what the trunk reads, not what is fetched.

Sources: [run_alphafold.py](run_alphafold.py#L526-L532), [run_alphafold.py](run_alphafold.py#L733-L741)

## From a3m to Model Input

Whichever path supplied it, the a3m string stored on a chain is the same currency: parsers read FASTA/a3m text into sequences and descriptions, the `Msa` container normalizes them, and `to_a3m()` serializes back out for the template search that consumes the unpaired alignment as its profiling input. The hop from "a3m on a chain" to the padded 16,384-row `msa`/`msa_mask` arrays the trunk actually sees — profile features, deletion means, pairing by chain — belongs to the next stage of the pipeline and is documented in [Templates & Featurisation](21-templates-and-featurisation); the memory consequences of MSA depth in the trunk are covered in [Performance, Memory & GPU Portability](23-performance-memory-and-gpu-portability). AlphaFold 2, which rides its own featuriser rather than the AF3 data pipeline, still consumes the same fetched databases and exposes MSA-depth flags of its own — see [AlphaFold 2 Sibling Network](17-alphafold-2-sibling-network).

Sources: [msa.py](src/alphafold3/data/msa.py#L41-L58), [pipeline.py](src/alphafold3/data/pipeline.py#L144-L159), [run_alphafold.py](run_alphafold.py#L724-L741)

## Where to Go Next

Recommended reading order from here: **[Templates & Featurisation](21-templates-and-featurisation)** — what happens to the a3m you just produced, including the template search that consumes it and the featurisation into model arrays; **[Input JSON Format](4-input-json-format)** — the `unpaired_msa`/`paired_msa` fields you can pre-populate to skip this entire page's machinery; **[Performance, Memory & GPU Portability](23-performance-memory-and-gpu-portability)** — why `--num_msa` is a memory dial and how MSA depth interacts with compile buckets; and **[Parity Testing Against Vendor Code](14-parity-testing-against-vendor-code)** — if you swap in a self-hosted MMseqs2 server or patch HMMER differently, this is the harness that tells you whether predictions still match the reference.