

Every behavior of NanoPulldown — which pairs are folded, which engine folds them, how aggressively interfaces are rescored, and where every artifact lands — is driven by YAML configuration. This page is the complete reference for that system: the three-layer precedence model, a section-by-section tour of the master config, the machine-local overlay, per-experiment run overlays, and the hand-edited companion files under `configs/`. It is written for developers who need to modify, extend, or reproduce runs, and it deliberately stops at each subsystem's boundary — folding mechanics, decoy statistics, and cluster scheduling each get their own page in the Deep Dive catalog.

Sources: [config.yaml](/config.yaml#L1-L22), [config.py](/src/nanopulldown/core/config.py#L1-L15)

## The Three-Layer Precedence Model

Configuration is assembled by a single function, `load_config()`, with a strictly defined order: the tracked master `config.yaml` is loaded first, an optional gitignored `config.local.yaml` is deep-merged on top, and finally a per-run overlay named by the `$NANOPULLDOWN_RUN_CONFIG` environment variable (set by the CLI's `--run-config` flag) is deep-merged last. The merger `_deep_merge` recurses into nested dicts key-by-key, so a layer only overrides the leaves it names — a run overlay that sets just `esmfold2.max_tokens` inherits every other ESMFold2 knob from the master file. Scalers and lists are replaced wholesale.

Sources: [config.py](/src/nanopulldown/core/config.py#L42-L64)

```mermaid
flowchart TD
    A["config.yaml<br/>master defaults (tracked)"] --> M{"deep merge<br/>(recursive per key)"}
    B["config.local.yaml<br/>per-machine (gitignored)"] --> M
    M --> C{"deep merge"}
    E["Run overlay<br/>$NANOPULLDOWN_RUN_CONFIG<br/>e.g. config_drm2_fragments.yaml"] --> C
    C --> D["CFG: merged config dict"]
    D --> R["Snakefile<br/>PAIRS / DIRS / ENGINE / MAX_TOKENS"]
    D --> L["nanopulldown CLI<br/>LazyConfig (loads on first access)"]
    R -->|"config.update(CFG)"| S["report/folding.rst<br/>reads snakemake.config"]
```

The Snakefile participates in this same protocol. It declares `configfile: config.yaml` (plus `config.local.yaml` when present) for Snakemake's own bookkeeping, then calls `load_config(REPO)` to get the fully merged dict *including the run overlay*, and pushes it back with `config.update(CFG)` — because Snakemake's native `config` object would otherwise contain only the two declared files and miss run-overlay keys like a switched `fold.engine`. This is why the report template, which reads `snakemake.config`, still sees the correct run-scoped values.

Sources: [Snakefile](/Snakefile#L118-L136)

| Layer | File | Tracked in git? | Sets |
| --- | --- | --- | --- |
| Master | `config.yaml` | Yes | All pipeline defaults, the default `pairs:` scope |
| Machine | `config.local.yaml` | No (gitignored) | Per-user/per-host paths, credentials, backends |
| Run | `config_<experiment>.yaml` | Yes | `run_name`, pair scope, engine, token limits, `dirs:` |

Sources: [config.py](/src/nanopulldown/core/config.py#L52-L64), [config.local.yaml.example](/config.local.yaml.example#L1-L3), [config_bpm6_full.yaml](/config_bpm6_full.yaml#L1-L17)

Two details make the system robust for CLI use. First, paths are always resolved relative to the repo root, which `repo_root()` finds from `$NANOPULLDOWN_REPO`, else by walking up from the cwd to the nearest directory holding both `config.yaml` and `configs/`, else from the package checkout itself — so jobs can run from anywhere. Second, the `LazyConfig` mapping defers `load_config()` until first key access, which means a module that keeps a module-level config reference will pick up a `--run-config` that was set *after* import.

Sources: [config.py](/src/nanopulldown/core/config.py#L26-L37), [config.py](/src/nanopulldown/core/config.py#L68-L88)

## Top-Level Key Map

The master config is organized by pipeline stage, with banner comments (`# ── Stage 1a: …`) marking each block. The design goal stated in the header is deliberate: adding a new pair should require *only* an edit to `pairs:` (or a run overlay) — nothing else. The table below is the complete inventory of top-level keys and where each one acts.

Sources: [config.yaml](/config.yaml#L1-L22)

| Key | Stage | Controls |
| --- | --- | --- |
| `pairs:` / `pairs_file:` | scoping | Which `bait__prey` entries the workflow folds |
| `uniprot:` | 1a | UniProt REST fetch, FASTA/metadata/query caches, retries |
| `interactors:` | 1a | PPI database access for positives/decoys (IntAct, MINT, IMEx, BioGRID, STRING, ComplexPortal) |
| `controls:` | 1a | Positive-control evidence tiers and the matched decoy generator |
| `annotate:` | 1b | InterPro/ScanProsite/AIUPred/ELM/DeepCoil/SPARROW annotation services |
| `fragments:` | 1a | Domain-cutting (fragment mode) before pairing |
| `fold:` | 2a | Engine selection: `esmfold2` (default) or `colabfold` |
| `esmfold2:` / `colabfold:` | 2a | Engine-specific folding parameters |
| `metrics:` | 2b | ipSAE / iLIS / Pinc interface metrics |
| `minipae:` | 2d | min-iPAE SLiM detection thresholds |
| `minimize:` | 2c | OpenMM minimization, divergence guards, cg2all fallback |
| `coiled_coil:` | 2d' | SOCKET-style knobs-into-holes geometry test |
| `plip:` | 2d | PLIP container image and ChimeraX rendering |
| `scheduling:` | both | Local concurrency pools (`docker_heavy`) |
| `execution:` | both | Container runtime (docker vs apptainer) |
| `hpc:` | cluster | SLURM partitions, GPU classes, runtime budgets |
| `report:` | 2e | Figure formats/theme, datavzrd toggle |
| `dirs:` | both | Output directory layout |

Sources: [config.yaml](/config.yaml#L1586-L1663), [config.yaml](/config.yaml#L1665-L1803), [config.yaml](/config.yaml#L1900-L2057)

## Pair Scoping: `pairs:` vs `pairs_file:`

The master config carries an inline `pairs:` list — one `<bait>__<prey>` string per line. A run overlay may instead (or additionally) set `pairs_file:` pointing at a text file such as `configs/pairs_drm2_fragments.txt`; the Snakefile resolves this with an explicit precedence rule: when `pairs_file` is set, it is read (comments stripped, blanks dropped) and the inline list is ignored. Every listed pair must exist as a row in `configs/pairs.parquet` (built ahead of time by `nanopulldown inputs expand`); pairs missing from the table, or exceeding the active engine's `max_tokens`, are dropped with a stderr warning rather than silently folded or crashed.

Sources: [config.yaml](/config.yaml#L24-L31), [Snakefile](/Snakefile#L144-L174)

> [!TIP]
> Because `pairs_file:` wins over the inline `pairs:` list, a run overlay's pair scope is defined entirely by the generated file — rerunning `nanopulldown --run-config <overlay> inputs expand` is what refreshes it. The Snakefile warns (never aborts) on pairs absent from `configs/pairs.parquet`, so a stale table shrinks your run silently; watch for the `[Snakefile] WARNING:` line at startup.

Rerun sensitivity is content-based, not mtime-based: rules carry three digest params derived from each pair's spec — `SPEC_KEY` (chains/sequences/roles, what folding and annotation see), `CUR_KEY` (curated domains, what figures also use), and `LABEL_KEY` (display names). Editing one pair's curation or renaming one protein triggers exactly that pair's jobs and figures, never the whole run. Notably, fragment *names* are excluded from the digest, so renaming a fragment never re-folds anything.

Sources: [Snakefile](/Snakefile#L176-L189), [configs/_schema.md](/configs/_schema.md#L23-L26)

## Stage 1a: Sequence Fetch and Interactor Services

The `uniprot:` block points at the UniProt REST API and defines the three caches the pipeline maintains: per-accession FASTA files (`cache_dir` → `data/sequences`), per-accession metadata JSON used for display names (`meta_cache_dir` → `data/uniprot_meta`; delete it to refresh names after a UniProt release), and query snapshots (`query_dir`). Network behavior is bounded by `retries: 3` and `timeout_s: 30`.

Sources: [config.yaml](/config.yaml#L1586-L1593), [configs/_schema.md](/configs/_schema.md#L88-L91)

The `interactors:` block configures how known partners of the baits are harvested for positive controls and decoy exclusion. It defines the snapshot directory, the OLS endpoint used to expand PSI-MI term descendants, PSICQUIC REST endpoints for IntAct/MINT/IMEx/BioGRID, the ComplexPortal API, and a STRING sub-block (`network_type: physical`, `min_score: 400` — the medium combined-score threshold, `limit: 100` partners per query). Every lookup is snapshotted to `data/interactors/interactors_<run>.tsv` with per-database evidence, PubMed ids, and confidence values.

Sources: [config.yaml](/config.yaml#L1595-L1614), [configs/_schema.md](/configs/_schema.md#L120-L128)

## Controls: Positive Tiers and the Decoy Generator

The `controls:` block configures the statistical scaffold of a screen. `controls.positives` classifies each (bait, partner) pair into evidence tiers — `curated` (hand-listed with PMIDs under `curated:`), `high`, `medium`, `low` — using PSI-MI vocabulary: `direct_types: ["MI:0407"]` (covalent binding and descendants), `direct_methods: ["MI:0018"]` (two-hybrid), `structure_methods` (X-ray, NMR), with FRET/BRET/BiFC promoted via `proximity_methods`. The tier boundary itself is `min_tier: high`; set `low` to treat every reported partner as a positive. Partners at or above `min_tier` are tagged in `inputs_<run>.parquet` via `known_direct_of`.

Sources: [config.yaml](/config.yaml#L1616-L1652), [configs/_schema.md](/configs/_schema.md#L106-L119)

`controls.decoys` parameterizes the matched negative set: `n: 500` decoy preys per run (each paired with every bait fragment), `seed: 0` for reproducibility, matching stratification via `length_bins: 8` and `cys_his_cutoff: 0.08`, `max_per_protein: 2` fragments per donor protein, and `exclude_interactors: true` so a decoy is never a known partner of any bait. Because the conformal calibration uses these decoys, the smallest achievable p-value is `1/(n+1)`. The Snakefile's `decoy_calibration` rule turns both control sets into per-bait conformal p-values, BH hits, and positive-control recall.

Sources: [config.yaml](/config.yaml#L1653-L1663), [config.yaml](/config.yaml#L1616-L1621)

| Knob | Default | Effect |
| --- | --- | --- |
| `positives.min_tier` | `high` | Tier floor for counting a partner as a positive control |
| `positives.high_miscore` | `0.6` | MIscore threshold for the `high` tier |
| `positives.high_min_publications` | `2` | Distinct PMIDs with direct evidence for `high` |
| `positives.curated` | `{bait: [...]}` | Hand-picked positives, tier `curated`, with PMIDs/notes |
| `decoys.n` | `500` | Decoy preys per run; smallest conformal p = 1/(n+1) |
| `decoys.exclude_interactors` | `true` | Never draw a known bait partner as a decoy |

Sources: [config.yaml](/config.yaml#L1622-L1663)

## Stage 1b: Annotation Services

The `annotate:` block is the largest section, coordinating five external services with careful rate discipline. The `rate_limits:` sub-block throttles the shared web APIs — InterPro at 1 request/s, ScanProsite at 0.5/s, with a linear ramp over `ramp_s: 120` and an abort after `max_throttle_events: 10` HTTP 429/502/503/504 responses (progress is cached, so an abort is resumable). All requests share these limiters regardless of `web_workers`, which sets concurrency only.

Sources: [config.yaml](/config.yaml#L1665-L1698)

The remaining sub-blocks map one-to-one onto annotation capabilities:

| Sub-block | Service | Notable defaults |
| --- | --- | --- |
| `prosite:` | ScanProsite patterns/profiles | `skip_profiles: false` |
| `interproscan:` | InterPro MATCH API + iprscan6 fallback | `email: ""` (required for the fallback — set in local config); `applications:` PfamA/SMART/PrositeProfiles/Gene3d/MobiDBLite |
| `aiupred:` | Disorder + MoRF via container | `image_cpu`, `use_gpu: false`, `batch_size: 200` |
| `morfchibi:` | MoRF calling from AIUPred | `score_threshold: 0.725`, `min_len: 5` |
| `consensus:` | Disorder binarization | `disorder_cutoff: 0.5` |
| `elm:` | ELM motif fetch + partner-domain matching | `base_url: http://elm.eu.org`, `min_disorder_fraction: 0.8` |
| `deepcoil:` | Coiled coils + heptad register | `cc_threshold: 0.5`, `min_len: 7`, `weights_dir: data/deepcoil_weights`, `chunk: 100` |
| `idr_pairs:` | SPARROW/ALBATROSS IDR complementarity | `windows: [15, 25]`, `n_shuffles: 1000`, background proteome `taxon: 3702, n: 500` |

Sources: [config.yaml](/config.yaml#L1681-L1768)

Two environment-sensitive knobs live here and are the classic content of a machine overlay: `deepcoil.conda_env` (null → `envs/deepcoil.yaml`, but Apple Silicon needs an osx-64 path since DeepCoil requires Python 3.7) and `aiupred.docker_platform` (e.g. `linux/amd64` when no arm64 image exists). Both are pre-commented in `config.local.yaml.example` as the intended place to set them.

Sources: [config.yaml](/config.yaml#L1730-L1739), [config.local.yaml.example](/config.local.yaml.example#L5-L13)

## Fragment Mode

The `fragments:` block is the off-by-default domain-cutting mode: baits and preys are split into their annotated domains and paired domain × domain, the way yeast two-hybrid constructs are made. Cutting is controlled by merge rules — `merge_gap: 0` (only abutting/overlapping signatures merge, so MATH and BTB stay separate), `repeat_gap: 20` (same-domain repeats like WD40 coalesce), `min_length: 15` (kept low deliberately: short motifs such as JAZ1's 26-aa Jas are often the binder), and `padding: 10` residues clipped to the protein. `sides: [bait, prey]` chooses which sides are cut, `without_domains: full_length` keeps domain-less proteins whole, and `include_full_length: false` can add full-length controls per protein. Hand-curated cuts override the InterPro-derived ones via `overrides: configs/fragment_domains.yaml`.

Sources: [config.yaml](/config.yaml#L1770-L1793)

Fragment mode is a *run-level* decision, not a global one: the shipped overlay `config_drm2_fragments.yaml` enables it (`fragments.enabled: true`), raises `esmfold2.max_tokens` to 1200, and — critically — isolates all outputs under new `dirs:` before rerunning `nanopulldown inputs expand`. Fragments appear as ordinary region specs downstream, so every other stage runs unchanged. The full mechanics are documented in [Fragment Mode Domain Cutting](12-fragment-mode-domain-cutting).

Sources: [config_drm2_fragments.yaml](/config_drm2_fragments.yaml#L12-L35), [config.yaml](/config.yaml#L1777-L1780)

## Stage 2a: Fold Engine Selection and Parameters

`fold.engine` chooses between two rule sets that write *identical* outputs (`results/<pair>/raw/sample_<i>.cif.gz` + `fold.parquet`): `esmfold2` (default, no MSA, MLX on Apple Silicon or torch/CUDA) and `colabfold` (AlphaFold2-multimer with MMseqs2 MSAs, CUDA only). The key knobs for the default engine:

Sources: [config.yaml](/config.yaml#L1795-L1803), [Snakefile](/Snakefile#L131-L136)

| Knob (`esmfold2:`) | Default | Meaning |
| --- | --- | --- |
| `backend` | `mlx` | `mlx` (Mac) or `torch` (CUDA; selects the `esmfold2_cuda` env) |
| `max_tokens` | `1050` | Pairs whose total chain lengths exceed this are never expanded/folded; `0` = unlimited. Measured: 945 tokens ≈ 29 GiB total on a 36 GB M4 Max; peak grows ~n²·² |
| `num_loops` / `num_sampling_steps` | `10` / `100` | Diffusion loop and step counts |
| `num_diffusion_samples` | `1` | Peak memory scales with samples (~4 GiB per sample at 600 tokens), not with loops/steps |
| `num_seeds` / `seed` | `1` / `1` | Separate fold runs per pair, seeds `seed..seed+num_seeds-1`; samples per pair = product |
| `lm_dropout` | `0.0` | Diversity across runs; MLX never applies it, so it is passed explicitly on CUDA to keep folds comparable |
| `pairs_per_load` | `50` | Pairs per model load (one chunk job); avoids a ~25 GB transient load per pair |
| `hf_home` / `stage_weights` / `conda_lib_first` | `""` / `false` / `false` | Cluster-oriented: pre-downloaded HF cache, node-local `$TMPDIR` weights, LD_LIBRARY_PATH ordering |

Sources: [config.yaml](/config.yaml#L1805-L1840)

The ColabFold engine mirrors the shape: `model_type: alphafold2_multimer_v3`, `num_models: 5` × `num_seeds: 1` samples per pair, its own higher `max_tokens: 2500` (AF2-multimer fits ~2,500 tokens in 48 GB), `pairs_per_load: 20`, GPU kernel selection (`fast_kernels`, `kernel_backend: auto|pallas|cuda_legacy`, `compile_mode`), and a nested `msa:` block choosing between the public MMseqs2 server (`mode: server`, capped at `server_max_queries: 500` new complexes) and local MMseqs2-GPU search over ~1 TB of databases (`mode: local`, with SLURM resources in `msa.slurm`).

Sources: [config.yaml](/config.yaml#L1842-L1898)

> [!TIP]
> Both engines write to the same `results/<pair>/raw/` layout, so a finished fold from one engine *looks finished* to the other — Snakemake will skip re-folding. When comparing engines, always give each run its own `dirs:` in the overlay (as `config_drm2_fragments.yaml` does); the config header and Snakefile both call this out explicitly.

## Post-Folding Analysis Thresholds

Four blocks parameterize rescoring and contact analysis, and their defaults encode measured calibration rather than folklore. `metrics:` computes ipSAE/iLIS/Pinc with `pae_cutoff: 12.0` Å as the interaction-region ceiling and `contact_cutoff_cb: 8.0` Å for Cb–Cb contacts, restricted by default to `pairs: "bait_prey"`. `minipae:` extracts min-iPAE SLiM segments with `pae_threshold: 4.0` Å (AF2_MiniPAE's default), a residue counting when below threshold in ≥ `min_sample_fraction: 0.5` of samples, segments of ≥ `min_len: 3` residues with gaps ≤ `max_gap: 2` bridged, capped at `max_slim_len: 30` (longer confident stretches are domain interfaces, not SLiMs).

Sources: [config.yaml](/config.yaml#L1900-L1905), [config.yaml](/config.yaml#L1907-L1920)

`minimize:` runs OpenMM minimization with a two-stage scheme: `pre_relax` does a vacuum pass with a 1.0 nm cutoff first (raw models start at ~10¹² kJ/mol, which pushes the GB minimizer into a slow one-thread NoCutoff pass), then the implicit-solvent GB stage tracks energy every `trace_interval: 50` steps and stops early on `convergence_delta: 1.0e-3` kJ/mol. Divergence guards (`max_abs_energy: 1e15`, `divergence_factor: 100`) flag hopeless models; `cg2all_fallback` rebuilds the rare NaN/∞-energy model (4 of 2765 ColabFold DNE1 samples) via a Cα-based all-atom reconstruction; `max_minutes: 75` caps wall time per structure and must stay below the rule's SLURM runtime. The `minimize.clashes:` sub-block copies ChimeraX's clash definition (`overlap_cutoff: 0.6` Å, `hbond_allowance: 0.4` Å, `bond_separation: 4`) for the raw-vs-minimized Wilcoxon comparison.

Sources: [config.yaml](/config.yaml#L1922-L1961)

`coiled_coil:` tests knobs-into-holes packing between predicted coil segments (`packing_cutoff: 7.0` Å, `min_knobs: 3` per helix, helicity windows `ca_i3: [4.5, 5.9]` / `ca_i4: [5.5, 6.9]`). `plip:` selects the PLIP container (`docker.io/pharmai/plip:latest`, 8 GB, `linux/amd64` — there is no arm64 build) and works around PLIP 3.0's segfault on long chains by splitting them above `max_chain_len: 700` residues (850 was tested insufficient: a 415+778 aa pair crashed at 850 and passed at 700); `plip.cxc:` styles the ChimeraX output (bait gray, prey cornflowerblue, 65% transparency).

Sources: [config.yaml](/config.yaml#L1963-L1995)

## Execution, Scheduling, and HPC Resources

`execution:` routes the two image-based tools (PLIP, AIUPred) through `container_runtime: "docker"` (Mac) or `"apptainer"` (clusters, no docker daemon), with `images_dir` for pulled `.sif` files and `apptainer_args: "--bind /shared"`. `scheduling.docker_heavy_pool: 3` caps how many `minimize_cif`/`run_plip` jobs run concurrently once folding frees them — but only when launched with `--resources docker_heavy=<n>`; omitting the flag leaves the pool uncapped. Since minimization also opens OpenCL contexts on the same Metal GPU as folding, the config warns that N>1 concurrent minimizations are untested on a single Mac.

Sources: [config.yaml](/config.yaml#L1997-L2017)

The `hpc:` block is consumed only under `--profile profiles/ifb` (see [HPC Cluster Profiles](25-hpc-cluster-profiles)). Its `gpu_classes` list implements size-based routing: each fold chunk is matched to the *first* class whose `max_tokens` covers its largest pair — `{l40s, max_tokens: 1200, mem_mb: 128000}` before the catch-all `{h200, max_tokens: 0}`. Runtime estimates come from a fitted time model (`fold_time_fit`, {} = the Mac fit from `notebooks/esmfold2_memory_model.ipynb`), scaled by `fold_runtime_safety: 3.0`, floored at `fold_runtime_min: 60` and capped at `fold_runtime_max: 4320` minutes (the partition's 3-day walltime). Cluster dialect quirks are parameterized here too: `gpu_request: "gpus"` vs `"gres"` (SLURM without cons_tres, CAIUS) and `gpu_constraints` for untyped GPU gres node features.

Sources: [config.yaml](/config.yaml#L2019-L2042)

## Reporting and Output Directories

`report:` fixes figure output as `figure_formats: ["svg", "pdf"]` — with an emphatic "NEVER png/jpeg" — a `figure_theme` of `dark` (matching the report stylesheet) or `light` for print/slides, optional transparent backgrounds, and `datavzrd: true` to render tabular report items through the datavzrd wrapper (see [Datavzrd Report Bundle](19-datavzrd-report-bundle)). `dirs:` defines the five output roots: `data/sequences`, `data/annotation`, `results` (per-pair results at `results/<pair>/`), `reports`, and `logs`. Every run overlay that changes engine or fragment mode overrides these to isolate its artifacts.

Sources: [config.yaml](/config.yaml#L2044-L2057), [config_drm2_fragments.yaml](/config_drm2_fragments.yaml#L20-L24)

## Layer 2 in Practice: `config.local.yaml`

Copy `config.local.yaml.example` to `config.local.yaml` (gitignored, never committed) for anything tied to *your* machine or identity. The shipped example demonstrates the pattern with three canonical entries: the InterProScan contact `email` (marked REQUIRED — EBI rejects requests without one, and it is only needed for the submission fallback), the optional DeepCoil osx-64 conda env path for Apple Silicon, and `aiupred.docker_platform` for images without arm64 builds. Cluster hosts use dedicated examples instead: `config.ifb.yaml.example` and `config.caius.yaml.example` document, among other things, switching the container runtime to apptainer, pre-downloaded HF caches in project storage (`esmfold2.hf_home`), and `stage_weights` staging to node-local NVMe.

Sources: [config.local.yaml.example](/config.local.yaml.example#L1-L13), [config.yaml](/config.yaml#L2008-L2017), [config.yaml](/config.yaml#L1809-L1814)

## Layer 3 in Practice: Run Overlays

Run overlays are tracked, per-experiment files named `config_<run>.yaml` that make one master config serve many screens. The minimal example, `config_bpm6_full.yaml`, changes exactly three things: `run_name: "bpm6_full"` (which names every generated artifact: `configs/inputs_bpm6_full.parquet`, `decoys_bpm6_full.txt`, …), `pairs_file: configs/pairs_bpm6_full.txt` (replacing the master's inline pair scope), and `esmfold2.max_tokens: 1200` (a run-specific bump from the master's 1050, noted as accepted because the harness tolerates the swap). Everything else — controls, annotation services, minimize thresholds, report styling — is inherited by deep merge.

Sources: [config_bpm6_full.yaml](/config_bpm6_full.yaml#L1-L17)

Larger overlays add an `inputs:` block so that `nanopulldown inputs expand` *generates* the pair scope instead of you listing it: `inputs.baits` by UniProt accession and `inputs.preys` from an interactor snapshot (`name: drm2_ppi` reuses `data/interactors/drm2_ppi.tsv` with `min_databases: 1`). `config_drm2_fragments.yaml` shows the full pattern: `run_name`, `fragments.enabled: true`, the token bump, isolated `dirs:`, the `inputs:` block, and the resulting `pairs_file`. Roughly twenty such overlays ship in the repo root, encoding every published screen as a reproducible diff against the master.

Sources: [config_drm2_fragments.yaml](/config_drm2_fragments.yaml#L1-L35), [config.yaml](/config.yaml#L1-L10)

| Overlay key | Required? | Effect |
| --- | --- | --- |
| `run_name` | Recommended | Names generated artifacts (`inputs_<run>.parquet`, `decoys_<run>.txt`, …); default `main` |
| `pairs_file:` | One of pairs/pairs_file | Replaces the inline `pairs:` scope (explicit precedence) |
| `inputs:` | For generated scopes | Baits/preys by accession, prey files, or interactor snapshots |
| `fold.engine` / engine block | Engine switches | Selects rule set; must pair with isolated `dirs:` |
| `dirs:` | Strongly advised for new modes | Isolates annotation/results/reports/logs per run |

Sources: [Snakefile](/Snakefile#L131-L157), [configs/_schema.md](/configs/_schema.md#L100-L104)

## Companion Artifacts Under `configs/`

Beyond the YAML, the `configs/` directory holds both hand-edited inputs and generated per-run artifacts. The hand-edited, tracked files follow the schemas in `configs/_schema.md`: `curated_domains.yaml` (reviewed domain annotations per pair, activated by `annotation_reviewed: true` — curation is informational and never gates folding, and editing one entry reruns only that pair's figures), `fragment_domains.yaml` (`{accession: [{name, start, end}]}` overrides for fragment cutting), and `protein_names.yaml` (per-accession display-name overrides, e.g. `Q9LMA8: {short: JAZ1}`). The `baits.txt` × `preys.txt` pair follows AlphaPulldown's combinatorial convention and feeds `nanopulldown inputs expand`.

Sources: [configs/_schema.md](/configs/_schema.md#L1-L10), [configs/_schema.md](/configs/_schema.md#L30-L31), [configs/_schema.md](/configs/_schema.md#L49-L98)

Generated files are named per run and are reproducible (hence mostly gitignored or derived): `pairs_<run>.txt` (the run's pair scope), `inputs_<run>.parquet` (one row per (accession, role) with `sources` and the `known_*` control columns), `decoys_<run>.txt`, `fragments_<run>.parquet` (fragment mode), and `skipped_too_long_<run>.tsv` (pairs dropped by `max_tokens`, with reasons). The `pairs.parquet` itself is content-addressed by convention — re-running expand only *adds* rows, never rewrites existing ones — and every column is documented in the file's own schema metadata.

Sources: [configs/_schema.md](/configs/_schema.md#L5-L10), [configs/_schema.md](/configs/_schema.md#L100-L131)

| File | Hand-edited? | Role |
| --- | --- | --- |
| `configs/curated_domains.yaml` | Yes | Reviewed domain blocks; figures prefer it once `annotation_reviewed: true` |
| `configs/fragment_domains.yaml` | Yes | Hand-picked fragment boundaries per accession |
| `configs/protein_names.yaml` | Yes | Display-name overrides per accession |
| `configs/baits.txt`, `preys.txt` | Yes | Combinatorial screen definition for `inputs expand` |
| `configs/pairs_<run>.txt`, `decoys_<run>.txt`, `inputs_<run>.parquet` | Generated | Per-run scope and control artifacts |
| `configs/skipped_too_long_<run>.tsv` | Generated | Audit trail of pairs excluded by token limits |

Sources: [configs/_schema.md](/configs/_schema.md#L39-L98), [configs/_schema.md](/configs/_schema.md#L100-L131)

## Where Configuration Ends and Behavior Begins

Several blocks on this page are entry points into deeper subsystems documented elsewhere: `esmfold2.max_tokens` and memory scaling in [ESMFold2-Fast Folding Engine](7-esmfold2-fast-folding-engine); `colabfold.*` in [ColabFold Alternative Engine](8-colabfold-alternative-engine); `controls.positives` tier logic in [Positive Controls Evidence Tiers](13-positive-controls-evidence-tiers); `controls.decoys` in [Matched Decoy Set Design](14-matched-decoy-set-design); `scheduling.docker_heavy_pool` in [GPU Resource Guarding](24-gpu-resource-guarding); and `--run-config` usage in [CLI Command Reference](23-cli-command-reference). For a first run, [Quick Start](2-quick-start) walks the minimal edit; [Launching Long Runs Safely](4-launching-long-runs-safely) covers the operational discipline (snapshots, resources flags) around these files.
