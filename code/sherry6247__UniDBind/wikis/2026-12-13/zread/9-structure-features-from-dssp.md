

This page documents how UniDBind extracts secondary-structure (SS) and solvent-accessible surface area (SASA) annotations from 3D protein structures, and how those artifacts flow into the training pipeline. The extraction path lives entirely in `preprocess_folder/precompute_ss_sasa_from_pdb.py`, which drives the `mkdssp` executable through Biopython's DSSP wrapper and produces per-protein NumPy artifacts. The consumption path lives in `mv_dbrpred/data.py`, where SS and SASA are treated as **privileged features** — ground-truth structure annotations available only during training, never at inference.

The defining constraint of this view is that it depends on structural data (PDB or AlphaFold mmCIF files keyed by UniProt ID) that the other three input views (sequence, PSSM, ESM-2) do not require. This asymmetry is deliberate: at inference time no structure file exists, so SS/SASA can never enter the prediction path directly. Instead, they are consumed by a training-only auxiliary branch that shapes the main model through distillation — a mechanism covered in depth in [Privileged Information Distillation](14-privileged-information-distillation). This page stays focused on the extraction, encoding, and loading mechanics.

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L1-L11), [data.py](mv_dbrpred/data.py#L187-L195), [readme.md](preprocess_folder/readme.md#L61-L64)

## Architectural Position of the Structure View

Within the multi-view feature stack, the structure view is the only one derived from 3D coordinates rather than sequence information. The pipeline follows a strict offline/online split: an expensive one-pass batch conversion (structure files → `.npy` artifacts) happens at preprocessing time, while training-time loading is a cheap file-resolution and length-alignment step. The offline stage never touches PyTorch; the online stage never invokes `mkdssp`. This separation keeps the DSSP dependency (external binary + Biopython) confined to a preprocessing environment concern.

```mermaid
flowchart TD
    A["hybridDBRpred2024 annotation files<br/>sturcture_annotated_{split}.txt"] -->|"parse '>ID' headers"| B["Sorted UniProt ID list"]
    B --> C["Structure file discovery<br/>.pdb / .cif / .mmcif / .cif.gz"]
    C -->|"found"| D["mkdssp 4.0.0<br/>via Bio.PDB.DSSP"]
    C -->|"missing"| X["skip → fail counter"]
    D --> E["Chain filter (default A)<br/>sort by residue number + insertion code"]
    E --> F["dssp_ss_to_3class<br/>H/G/I→0, E/B→1, else→2"]
    E --> G["Absolute ASA value (Å²)"]
    F --> H["out_ss_dir/{pid}.npy<br/>int64, shape (L,)"]
    G --> I["out_sasa_dir/{pid}.npy<br/>float32, shape (L, 1)"]
    H --> J["HybridDBRpred2024 loader<br/>mv_dbrpred/data.py"]
    I --> J
    J --> K["Batch.ss / Batch.sasa<br/>training-only privileged inputs"]
```

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L90-L154), [data.py](mv_dbrpred/data.py#L107-L160)

## The Preprocessing Script: mkdssp-Driven Extraction

### Target Population and Structure Discovery

The script can obtain its work list in two mutually exclusive ways. When `--data_root` is provided, `_read_structure_ids` parses the FASTA-like annotation files under `Structure_annotated proteins/sturcture_annotated_{split}.txt` (note the `sturcture_` spelling preserved from the upstream hybridDBRpred2024 dataset), collecting every `>`-prefixed UniProt ID across the requested splits, deduplicated and sorted. Without `--data_root`, it falls back to scanning the `--pdb_dir` directory itself for all recognized structure extensions. Note that the ID population comes exclusively from the **structure-annotated** track — the disorder-annotated split has no structural ground truth, which is consistent with the view's privileged role.

Structure files are located by `_find_structure_file`, which probes `{pid}.pdb`, `{pid}.cif`, `{pid}.mmcif`, and finally `{pid}.cif.gz` in order. The `.cif.gz` support combined with the default chain `"A"` (whose help text notes "AlphaFold single chain mostly A") indicates the reference workflow targets AlphaFold DB predictions for UniProt IDs, which ship as single-chain compressed mmCIF files.

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L13-L27), [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L41-L49), [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L52-L63), [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L113)

### DSSP Invocation and Residue Ordering

`_run_mkdssp` calls `Bio.PDB.DSSP.dssp_dict_from_pdb_file` with the resolved `mkdssp` executable path and pins `dssp_version="4.0.0"` — the modern C++ implementation of DSSP rather than the legacy Kabsch–Sander binary. From the returned dictionary it selects only the keys belonging to the requested chain, then **sorts them by `(residue sequence number, insertion code)`**. This ordering step is the correctness anchor of the whole view: DSSP output order follows the file's residue records, which need not match the canonical sequence order, whereas the training loader aligns SS against the FASTA sequence positionally. Sorting on residue number plus insertion code is what makes the later `len(ss_str) == L` check meaningful.

For each residue the script reads the two fields it needs from the DSSP tuple: the 8-state secondary-structure code and the `acc` field (absolute solvent-accessible surface area in Å²). The executable is resolved in priority order: the `--mkdssp` CLI argument, then the `MKDSSP` environment variable, then a hardcoded developer-local fallback path, and finally bare `mkdssp` from `PATH`.

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L66-L87), [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L122-L128)

### Three-Class Secondary-Structure Encoding

The function `dssp_ss_to_3class` collapses DSSP's 8-state alphabet into 3 classes, and its docstring explicitly states it must stay consistent with `priv_ss_oh` in `mv_dbrpred/data.py`. The mapping is: helix family (H = α-helix, G = 3₁₀ helix, I = π-helix) → class 0; sheet family (E = β-strand, B = β-bridge) → class 1; everything else including T (turn), S (bend), P, blank, and `-` (missing) → class 2 (coil).

| DSSP code | Structural meaning | 3-class index | Loader symbol |
| --- | --- | --- | --- |
| H | α-helix | 0 | H |
| G | 3₁₀ helix | 0 | H |
| I | π-helix | 0 | H |
| E | β-strand | 1 | E |
| B | β-bridge | 1 | E |
| T / S / P / space / `-` | turn / bend / PPII / unknown / missing | 2 | C |

This 3-way grouping mirrors the loader's `SS_TYPES = ["H", "E", "C"]` vocabulary, which one-hot encodes to dimension 3. Collapsing to 3 classes trades fine-grained conformational detail for robustness: unknown or missing residues degrade gracefully into the coil class instead of corrupting the alignment.

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L30-L38), [data.py](mv_dbrpred/data.py#L27-L37)

### Output Artifacts

Per successful protein the script writes two files, both named `{pid}.npy` but in separate output roots:

| Artifact | Directory | Shape | dtype | Content |
| --- | --- | --- | --- | --- |
| SS class array | `--out_ss_dir/{pid}.npy` | `(L,)` | int64 | 3-class codes: 0 = helix, 1 = sheet, 2 = coil |
| SASA array | `--out_sasa_dir/{pid}.npy` | `(L, 1)` | float32 | absolute accessible surface area in Å² |

Failures are non-fatal by design: a missing structure file or a DSSP exception prints a warning to stderr, increments the fail counter, and continues, so one malformed protein cannot abort a batch of thousands. The final summary line reports `done: {ok} written, {fail} skipped/failed`.

> [!TIP]
> The SASA array stores the **absolute** ASA value straight from the DSSP `acc` field (Å², roughly 0–300 depending on residue type) — the local variable is named `rsa`, but no normalization by residue maximum is ever applied. If you port this pipeline or interpret trained SASA weights, remember the values are unnormalized areas, not relative solvent accessibility percentages.

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L136-L154), [readme.md](preprocess_folder/readme.md#L61-L64)

## CLI Reference

```bash
python preprocess_folder/precompute_ss_sasa_from_pdb.py \
  --pdb_dir /path/to/alphafold_structures \
  --out_ss_dir preprocess_folder/ss_cache \
  --out_sasa_dir preprocess_folder/sasa_cache \
  --data_root /path/to/hybridDBRpred2024 \
  --splits train,validation,test \
  --chain A
```

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--mkdssp` | `$MKDSSP`, else PATH lookup | Path to the mkdssp executable (DSSP 4.x API) |
| `--pdb_dir` | required | Directory containing `{pid}.pdb` / `.cif` / `.mmcif` / `.cif.gz` |
| `--out_ss_dir` | required | Output root for SS class arrays (int64 `.npy`) |
| `--out_sasa_dir` | required | Output root for SASA arrays (float32 `.npy`) |
| `--data_root` | None | If set, collect UniProt IDs from structure-annotated split files |
| `--splits` | `train,validation,test` | Comma-separated splits to read when `--data_root` is used |
| `--chain` | `A` | mmCIF/PDB chain identifier to extract |

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L90-L114)

## Runtime Consumption in the Dataset Loader

### SS Resolution and Re-Encoding

The loader's `_find_ss` accepts the preprocessed `.npy` artifacts plus two string-based fallback formats (`.ss` and `.txt` files whose last non-empty line is an `H/E/C` string). NPY arrays are loaded, flattened, and mapped back through `{0: "H", 1: "E", 2: "C"}` — with any out-of-vocabulary integer falling back to `C` — producing an SS **string** of length L. The string then goes through `_encode_ss`, a one-hot encoder over `SS_TYPES`, producing the `(L, 3)` float tensor stored in the sample dict under the `"ss"` key.

### SASA Resolution and Alignment

`_find_sasa` loads `{pid}.npy` (preferred) or whitespace-delimited `{pid}.txt`, flattens to 1-D, and unsqueezes to `(L, 1)`. Unlike SS, SASA is **length-normalized during loading**: if the array is longer than the sequence it is truncated from the end; if shorter it is zero-padded at the end.

| Aspect | SS handling | SASA handling |
| --- | --- | --- |
| Accepted formats | `.ss`, `.txt` (string), `.npy` (int codes) | `.npy` (float), `.txt` (numeric) |
| Length mismatch policy | Strict: silently discarded (None) unless exact `== L` | Lenient: truncate or zero-pad |
| Per-residue shape | `(L, 3)` one-hot | `(L, 1)` |
| Missing-file behavior | None → excluded from batch | None → excluded from batch |

> [!TIP]
> These two length policies are asymmetric, and it matters for data hygiene: a DSSP run whose residue numbering disagrees with the FASTA sequence (disordered regions unresolved in the structure, insertion codes, chain clipping) will make the **entire SS annotation silently vanish** for that protein — the sample trains without SS without any warning — while the same mismatch in SASA produces silently fabricated zero-padding. If you see unexpectedly high "missing privileged feature" rates, check DSSP-vs-FASTA length agreement before suspecting file paths.

Sources: [data.py](mv_dbrpred/data.py#L109-L136), [data.py](mv_dbrpred/data.py#L138-L160), [data.py](mv_dbrpred/data.py#L363-L369)

### Batch Collation

`collate_batch` uses **presence-based batching**: it first scans the sample list with `has_ss` / `has_sasa` probes, allocating `(B, max_len, ss_dim)` and `(B, max_len, 1)` tensors only if at least one sample carries the feature. Valid positions are filled; padding stays zero. This keeps batches light when the structure cache only covers part of a split, and the resulting tensors land in the `Batch` dataclass fields `ss` and `sasa`, both explicitly documented as "Privileged (training only; may be None)".

Sources: [data.py](mv_dbrpred/data.py#L410-L419), [data.py](mv_dbrpred/data.py#L435-L459), [utils.py](mv_dbrpred/utils.py#L29-L34)

## Wiring Into Training and the Privileged Branch

Training exposes the structure view through two arguments — `--ss_root` and `--sasa_root` — alongside the dimension flags `--ss_dim 3` and `--sasa_dim 1`. These are forwarded into every `HybridDBRpred2024` instance (train/val alike) via a shared `common_kwargs` dict, so the identical artifact layout must be visible for all three splits. The dimension vocabulary also feeds the model constructor: since the privileged branch receives the concatenation of SS one-hot, SASA, and disorder annotations, its `aux_dim` is effectively `ss_dim + sasa_dim + disorder_dim = 3 + 1 + 1`.

Inside the model, `PrivilegedBranch` is a small two-layer MLP that projects this concatenated `(B, L, aux_dim)` tensor into the hidden space and emits an auxiliary per-residue logit via a final `Linear(hidden_dim, 1)` head. Those auxiliary logits are the substrate for the training-time distillation that transfers structural knowledge into the main, structure-free prediction path. The full mechanics of that transfer are the subject of [Privileged Information Distillation](14-privileged-information-distillation); the fusion and routing decisions that the distilled knowledge ultimately influences are covered in [Gated Multi-View Fusion](10-gated-multi-view-fusion) and [Mixture-of-Experts Routing](11-mixture-of-experts-routing).

```mermaid
flowchart LR
    subgraph offline["Offline (preprocess_folder)"]
        P["pdb/cif"] --> Q["mkdssp"] --> R["ss/*.npy + sasa/*.npy"]
    end
    subgraph online["Training (mv_dbrpred)"]
        R --> S["_find_ss / _find_sasa"] --> T["Batch.ss (B,L,3)<br/>Batch.sasa (B,L,1)"]
        T --> U["concat: ss ⊕ sasa ⊕ disorder<br/>(B, L, 5)"]
        U --> V["PrivilegedBranch MLP<br/>+ aux logit head"]
        V --> W["Distillation into main path<br/>(training only)"]
    end
```

Sources: [train.py](mv_dbrpred/train.py#L67-L70), [train.py](mv_dbrpred/train.py#L96-L98), [train.py](mv_dbrpred/train.py#L118-L125), [model.py](mv_dbrpred/model.py#L26-L28), [model.py](mv_dbrpred/model.py#L116-L140)

## Environment Requirements

Running the extraction stage requires three things beyond the base training environment: the `mkdssp` binary (DSSP 4.x, resolved via `MKDSSP` environment variable or `PATH`), Biopython (for `Bio.PDB.DSSP.dssp_dict_from_pdb_file`), and NumPy for artifact serialization. The conda environment defined in `environment.yml` pins `numpy=1.26.4`, matching the loader's dtype expectations (`int64` SS codes, `float32` SASA). Crucially, none of these dependencies are needed at training or inference time — the consuming side needs only NumPy and PyTorch, which is what makes the privileged view safely deployable as a training-only concern.

Sources: [precompute_ss_sasa_from_pdb.py](preprocess_folder/precompute_ss_sasa_from_pdb.py#L71-L73), [environment.yml](environment.yml#L61), [readme.md](preprocess_folder/readme.md#L63-L64)

## Where To Go Next

The structure view is one quarter of the feature engineering pipeline. To see how the other views are produced, continue with [ESM-2 Embedding Extraction](6-esm-2-embedding-extraction), [PSSM And Evolutionary Features](7-pssm-and-evolutionary-features), or [Physicochemical Descriptor Encoding](8-physicochemical-descriptor-encoding). To understand exactly how the SS/SASA tensors exert their training-time influence through the auxiliary head, read [Privileged Information Distillation](14-privileged-information-distillation). For the full resolution-path and collation behavior of the loader that consumes these artifacts, see [Dataset Loader Internals](20-dataset-loader-internals), and for end-to-end command invocations see [Configuration And Scripts Reference](21-configuration-and-scripts-reference).