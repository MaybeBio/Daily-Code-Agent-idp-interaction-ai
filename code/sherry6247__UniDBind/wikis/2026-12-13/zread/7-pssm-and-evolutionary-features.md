

This page documents the **evolutionary feature track** of UniDBind's multi-view feature engineering: how Position-Specific Scoring Matrices (PSSMs) are generated, stored, discovered at training time, normalized, and delivered to the model as a `(B, L, 20)` tensor. It covers the dual-mode generation script `preprocess_folder/gen_pssm.py` (PSI-BLAST homology search with a BLOSUM62 fallback), the tolerant file resolver and ASCII parser in `mv_dbrpred/data.py`, and the batch contract that hands evolutionary features to the fusion layer. Deep-dives into how the PSSM tensor is *fused* with other views are out of scope here — see [Gated Multi-View Fusion](10-gated-multi-view-fusion).

## Role Of The Evolutionary View In UniDBind

UniDBind feeds three complementary sequence views into its fusion layer: contextual embeddings from a pretrained protein language model ([ESM-2 Embedding Extraction](6-esm-2-embedding-extraction)), on-the-fly physicochemical descriptors ([Physicochemical Descriptor Encoding](8-physicochemical-descriptor-encoding)), and evolutionary profiles. The PSSM view encodes *conservation pressure* per residue — information orthogonal to both learned contextual embeddings and intrinsic biophysical properties. The dataset loader's module docstring makes this explicit: it "Loads ESM-2 embeddings, PSSM, physicochemical features, and optional privileged structure/disorder annotations", treating PSSM as a first-class, always-on input alongside the other views.

The PSSM tensor travels through the entire pipeline with a fixed shape contract: `(B, L, 20)` — batch size, sequence length, and one score per standard amino acid. This contract is declared in the shared `Batch` dataclass (`pssm: torch.Tensor  # (B, L, 20)`) and is preserved from file parsing through collation into the model forward pass.

Sources: [data.py](/mv_dbrpred/data.py#L1-L6), [utils.py](/mv_dbrpred/utils.py#L19-L34)

## Generation Pipeline: gen_pssm.py

The generation script implements a **dual-mode architecture** with deliberate graceful degradation. Its default mode is `psiblast`: for each protein it runs a real homology search against an indexed database and emits an ASCII PSSM profile. If the PSI-BLAST executable or database cannot be located — or if a subprocess call fails mid-run — the script transparently degrades to `blosum` mode, which synthesizes a "PSSM-like" file directly from the BLOSUM62 substitution matrix. This design guarantees every protein in the dataset always receives a `.pssm` artifact, even on machines without BLAST+ installed.

The overall flow is as follows (each node maps to a concrete function):

```mermaid
flowchart TD
    A["3-line dataset files<br/>(header / sequence / label)"] --> B["parse_3line<br/>extract pid + seq"]
    B --> C["Write per-protein FASTA<br/>fasta/{pid}.fasta"]
    C --> D{"PSI-BLAST + DB<br/>available?"}
    D -- "yes" --> E["PSI-BLAST search<br/>3 iterations, e-value 1e-3"]
    E --> F{"Subprocess<br/>succeeded?"}
    F -- "yes" --> G["ASCII .pssm<br/>true evolutionary profile"]
    F -- "no / exception" --> H["BLOSUM62 fallback"]
    D -- "no" --> H
    H --> I["PSSM-like ASCII file<br/>(substitution-matrix rows)"]
    G --> J["pssm/{pid}.pssm"]
    I --> J
```

Two prerequisites help read this diagram: first, the *input* is the Kurgan-style dataset layout — six files spanning structure-annotated and disorder-annotated train/validation/test splits — where each record is a three-line block (`>id`, sequence, residue labels). Second, generation is **idempotent and parallel**: `_run_one` returns immediately if the target `.pssm` already exists (`if pssm_path.exists(): return`), and all tasks are dispatched through a `multiprocessing.Pool` sized by `--num_workers` (default 8), falling back to serial execution when `--num_workers <= 1`.

Sources: [gen_pssm.py](/preprocess_folder/gen_pssm.py#L18-L32), [gen_pssm.py](/preprocess_folder/gen_pssm.py#L85-L105), [gen_pssm.py](/preprocess_folder/gen_pssm.py#L160-L167), [gen_pssm.py](/preprocess_folder/gen_pssm.py#L194-L199)

## PSI-BLAST Mode: Homology Search Configuration

When `--mode psiblast` is active, the script builds a standard BLAST+ command line via `_psiblast_cmd`: the query FASTA is searched against `-db`, results are written as XML (`-outfmt 5`) for provenance, and the position-specific matrix is emitted with `-out_ascii_pssm`. The evolutionary depth of the profile is controlled by three CLI parameters: `--num_iter` (default **3** iterations of query refinement against found homologs), `--evalue` (default **1e-3** inclusion threshold), and `--num_threads` (default **4** threads per search job).

Binary discovery is also layered. `locate_psiblast` checks, in order: (1) an explicit `--psiblast` path, (2) `shutil.which("psiblast")` on `PATH`, then (3) a small list of conventional install locations. If neither the binary nor a valid database can be resolved, `main()` prints a warning and forces BLOSUM mode for the entire run — the fallback is decided *upfront* at startup, not per-protein, so a run is internally consistent.

| CLI Parameter | Default | Purpose |
| --- | --- | --- |
| `--dataset_root` | required | Root containing the six annotated dataset files |
| `--out_root` | required | Output root for evolutionary features |
| `--mode` | `psiblast` | `psiblast` or `blosum` |
| `--psiblast` | `None` | Explicit path to the PSI-BLAST executable |
| `--db` | `None` | Indexed protein database for homology search |
| `--num_workers` | `8` | Parallel worker processes |
| `--num_threads` | `4` | CPU threads per PSI-BLAST invocation |
| `--num_iter` | `3` | PSI-BLAST profile refinement iterations |
| `--evalue` | `1e-3` | E-value threshold for homolog inclusion |

Sources: [gen_pssm.py](/preprocess_folder/gen_pssm.py#L63-L82), [gen_pssm.py](/preprocess_folder/gen_pssm.py#L108-L123), [gen_pssm.py](/preprocess_folder/gen_pssm.py#L126-L155)

## BLOSUM62 Fallback Mode

The fallback encodes each residue with its **BLOSUM62 substitution row** — a 20-dimensional vector of log-odds scores describing how likely that residue is to be substituted by each of the 20 standard amino acids. The matrix is parsed from `mv_dbrpred/blosum62.txt` by `read_blosum62`, which skips comment/blank lines, takes the first line as a column header, and stores exactly 20 float values per amino acid row. At write time, unknown characters (anything outside the parsed table) map to an all-zero vector rather than raising an error.

The writer `write_pssm_like_fusionencoder` is the interesting part: it deliberately emits files in a **PSI-BLAST ASCII-compatible layout** — three blank header lines, then one row per residue formatted as ` position residue s1 s2 ... s20`. This is not cosmetic: it lets a single downstream parser (documented below) consume both true PSI-BLAST profiles and BLOSUM synthetics without knowing which mode produced the file. The repo's preprocessing notes confirm this is the format of the shipped reference cache — all 1,293 `.pssm` files in it use the BLOSUM62 fallback layout, with residue rows starting at position 0 and 22 tokens per line.

> [!TIP]
> The BLOSUM62 matrix file lives at `mv_dbrpred/blosum62.txt` — resolved *relative to the script location* (`Path(__file__).resolve().parent.parent / "mv_dbrpred" / "blosum62.txt"`), not the working directory. Running `gen_pssm.py` from a copied or relocated tree breaks this resolution, so keep `preprocess_folder/` and `mv_dbrpred/` as siblings.

Sources: [gen_pssm.py](/preprocess_folder/gen_pssm.py#L35-L50), [gen_pssm.py](/preprocess_folder/gen_pssm.py#L53-L60), [gen_pssm.py](/preprocess_folder/gen_pssm.py#L157-L158), [readme.md](/preprocess_folder/readme.md#L42-L43)

## Output Layout And Manifest

The script preserves the dataset's annotation-source hierarchy in its output. For each of the six input files it creates a directory named after the file stem, containing three parallel subdirectories — `fasta/` (per-protein query files), `xml/` (BLAST XML hit reports, PSI-BLAST mode only), and `pssm/` (the per-residue matrices) — plus an `id_list.txt` manifest listing all protein IDs for that split. This mirrors the exact tree the loader later probes:

```
{out_root}/
├── Structure_annotated proteins/
│   ├── sturcture_annotated_train/
│   │   ├── fasta/{pid}.fasta
│   │   ├── xml/{pid}.xml
│   │   ├── pssm/{pid}.pssm
│   │   └── id_list.txt
│   ├── sturcture_annotated_validation/ ...
│   └── sturcture_annotated_test/ ...
└── Disorder_annotatred proteins/
    ├── disorder_annotated_train/ ...
    ├── disorder_annotated_validation/ ...
    └── disorder_annotated_test/ ...
```

Note that the (misspelled) directory names — `sturcture_annotated_*`, `Disorder_annotatred proteins` — are **not typos to fix casually**: they are the canonical Kurgan dataset filenames that both `gen_pssm.py` and the loader's search paths reference verbatim. Renaming either side silently breaks resolution.

Sources: [gen_pssm.py](/preprocess_folder/gen_pssm.py#L169-L182), [readme.md](/preprocess_folder/readme.md#L40-L43)

## Loader-Side Consumption: Resolution And Parsing

On the training side, `HybridDBRpred2024.__init__` stores `pssm_root` (defaulting to `data_root` when `--pssm_root` is omitted, as wired through `train.py` from `scripts/run_train.sh`). Per sample, `__getitem__` resolves and loads the matrix; if resolution fails entirely, it substitutes a zeros tensor of shape `(L, 20)` — the loader never crashes on missing evolutionary features.

Path resolution is intentionally promiscuous. `_find_pssm` probes **nine candidate locations** per protein ID, in order: flat files (`{pid}.npy`, `{pid}.txt`, `{pid}.pssm`), generic `pssm/` subdirectories, and the full generator output layout (`{subset}/{file_stem}/pssm/{pid}.pssm` and its flattened variants). This makes the loader compatible with the generator's tree, pre-flattened caches, and user-organized directories alike.

Parsing rules differ by file format and are summarized below:

| Condition | Behavior |
| --- | --- |
| Suffix `.npy` | `np.load(...).astype(np.float32)` — treated as an already-extracted matrix |
| Suffix `.pssm` / `.txt` | Line-by-line parse: keep rows with ≥22 whitespace tokens where token 0 is an integer (position); extract scores `parts[2:22]` |
| Empty/invalid file | Return zeros `(expected_len, 20)` |
| Any other suffix | Return zeros `(expected_len, 20)` |
| File not found at any candidate path | Zeros `(L, 20)` substituted in `__getitem__` |

The ≥22-token rule deserves attention because it is the glue between the two generation modes: a PSI-BLAST ASCII row is `position residue score×20 ...` and a BLOSUM fallback row is `position residue score×20` — both satisfy the parser, so the downstream pipeline is mode-agnostic.

```mermaid
flowchart LR
    A["--pssm_root<br/>(run_train.sh)"] --> B["HybridDBRpred2024<br/>pssm_root"]
    B --> C["_find_pssm<br/>9 candidate paths"]
    C --> D{"File found?"}
    D -- "no" --> E["zeros (L, 20)"]
    D -- "yes" --> F["_load_pssm"]
    F --> G{"Suffix?"}
    G -- ".npy" --> H["np.load → float32"]
    G -- ".pssm/.txt" --> I["Rows ≥22 tokens<br/>scores = parts[2:22]"]
    H --> J["Sigmoid 1/(1+e^-x)"]
    I --> J
    J --> K["Truncate / zero-pad<br/>to length L"]
    E --> L["collate_batch<br/>(B, max_len, 20)"]
    K --> L
    L --> M["Batch.pssm"]
```

Sources: [data.py](/mv_dbrpred/data.py#L41-L62), [data.py](/mv_dbrpred/data.py#L75-L91), [data.py](/mv_dbrpred/data.py#L338-L343), [run_train.sh](/scripts/run_train.sh#L4-L10)

## Sigmoid Normalization And Length Reconciliation

Regardless of format, every loaded matrix passes through the same normalization: an element-wise logistic transform `arr = 1.0 / (1.0 + np.exp(-arr))`. The preprocessing readme documents the semantics precisely: a raw score of 0 maps to 0.5, positive BLOSUM scores (favorable substitutions) push above 0.5, and negative scores (disfavored substitutions) pull below 0.5. This bounds all values to `(0, 1)` — which both stabilizes optimization and makes the evolutionary view scale-comparable to sigmoid-activated encodings elsewhere in the model.

Length reconciliation happens immediately after normalization: if the matrix row count exceeds the expected sequence length `L`, the tensor is truncated from the end (`t = t[:expected_len]`); if it is shorter, it is zero-padded on the sequence dimension. The preprocessing notes state the same alignment policy applies batch-wide — padding to the longest sequence in the batch with a boolean residue mask marking valid positions (for mask semantics, see [Dataset Loader Internals](20-dataset-loader-internals)).

> [!TIP]
> The zeros-substitution on missing PSSM files is *silent* — no warning is raised at load time. If `--pssm_root` is misconfigured (e.g., pointing at `Evo_features` parent rather than the dataset root), every training example quietly trains on all-zero evolutionary views and metrics degrade without errors. When debugging suspicious convergence, verify with a quick `torch.any(batch.pssm != 0)` check that the view is actually populated.

Sources: [data.py](/mv_dbrpred/data.py#L64-L73), [readme.md](/preprocess_folder/readme.md#L51-L51)

## From File To Batch: The Batch Contract

Collation fixes the final shape. `collate_batch` allocates `pssm = torch.zeros(B, max_len, 20)` once for the batch (unlike ESM-2, whose dimension must be inferred, the PSSM width of 20 is a compile-time constant of the pipeline) and copies each sample's matrix into the leading `L` rows: `pssm[i, :L] = s["pssm"]`. The result is packed into `Batch.pssm` and moved device-side through the standard `.to()` pathway together with all other views.

The model then consumes `Batch.pssm` as an independent view: it is projected from 20 dimensions into the shared hidden space by a `ViewProjector` and combined with the ESM-2 and physicochemical projections inside `GatedFusion` via an attention-like softmax gate over three view weights. The mechanics of that gating — how per-residue gate weights are computed and applied — are documented in [Gated Multi-View Fusion](10-gated-multi-view-fusion); the essential point here is that the evolutionary track's entire preprocessing exists to deliver a clean, bounded, length-aligned `(B, L, 20)` tensor to that boundary.

Sources: [data.py](/mv_dbrpred/data.py#L403-L431), [data.py](/mv_dbrpred/data.py#L445-L453), [utils.py](/mv_dbrpred/utils.py#L21-L24), [model.py](/mv_dbrpred/model.py#L50-L69)

## Comparing The Two Generation Modes

Because both modes emit parser-identical files, the choice between them is purely about **information content versus operational cost** — a trade-off worth stating explicitly:

| Dimension | PSI-BLAST Mode | BLOSUM62 Fallback |
| --- | --- | --- |
| Information source | Homologous sequences found in a search database | Static substitution matrix lookup |
| Per-residue signal | Conservation statistics from actual homologs | Intrinsic substitution propensity of the residue itself |
| External dependencies | BLAST+ binary + indexed database (potentially large) | Only `mv_dbrpred/blosum62.txt` |
| Runtime cost | Seconds-to-minutes per protein (3 search iterations) | Milliseconds per protein |
| Reproducibility | Tied to database version and binary | Fully deterministic |
| Output format | ASCII PSSM | PSSM-like ASCII (identical parser) |
| Failure behavior | Per-job fallback to BLOSUM on subprocess error | Always succeeds |

A practical consequence follows from this table: the shipped reference cache (1,293 BLOSUM-format files) is cheap to regenerate anywhere, but reproducing PSI-BLAST-quality profiles requires the same database and parameters (`--num_iter 3 --evalue 1e-3`) to be meaningful for comparison. Because generation skips existing files, re-running the script after a failed PSI-BLAST attempt will *keep* any BLOSUM fallbacks already written — delete them first if you want them upgraded to true profiles.

Sources: [gen_pssm.py](/preprocess_folder/gen_pssm.py#L85-L105), [readme.md](/preprocess_folder/readme.md#L42-L49)

## Where To Go Next

The evolutionary view is one of three feature tracks feeding the fusion layer. Logical continuations from this page:

- **Sibling feature tracks**: [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction) for the contextual language-model view, [Physicochemical Descriptor Encoding](8-physicochemical-descriptor-encoding) for the in-memory descriptor lookup, and [Structure Features From DSSP](9-structure-features-from-dssp) for privileged structure annotations.
- **Consumption of all views**: [Gated Multi-View Fusion](10-gated-multi-view-fusion) explains exactly how `h_pssm` is weighted against the other two projections.
- **Pipeline wiring**: [Dataset Loader Internals](20-dataset-loader-internals) covers the full `HybridDBRpred2024` resolution logic, and [Configuration And Scripts Reference](21-configuration-and-scripts-reference) details the `--pssm_root` and preprocessing entry points.
