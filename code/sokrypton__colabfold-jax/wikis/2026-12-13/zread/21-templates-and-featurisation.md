

Templates are the second information channel — alongside MSAs — that AlphaFold-family models use to inject *experimental* structural priors into a prediction. This page documents the two cooperating featurisation stages in this repository: the **data-side template search & featurisation** (`src/alphafold3/data/`, runs before inference and produces per-hit NumPy feature maps), and the **model-side featurisation** (`src/alphafold3/model/`, converts a validated `FoldingInput` into padded per-seed feature batches the JAX network consumes). MSA generation itself is out of scope here and covered in [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server); how the network embeds template features internally is covered in [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer). The same input JSON drives every model in this fork, with per-model limits documented separately in [Input JSON Format](4-input-json-format).

Sources: [pipeline.py](src/alphafold3/data/pipeline.py#L20), [templates.py](src/alphafold3/data/templates.py#L20), [featurisation.py](src/alphafold3/data/featurisation.py#L20), [input.md](docs/input.md#L1-L9)

## End-to-End Architecture

The template pipeline is a layered funnel: a profile HMM built from the query MSA is searched against the PDB sequence database, candidate hits are reconciled against full mmCIF structures, filtered, and finally scattered into query-aligned coordinate arrays. User-supplied templates bypass the search entirely and enter the funnel at the featurisation stage.

```mermaid
flowchart TD
    subgraph JSON["Input JSON (protein chain)"]
        SEQ["sequence"]
        MSA["unpairedMsa (A3M)"]
        UTPL["templates: mmcif + queryIndices/templateIndices"]
    end
    subgraph DATA["Stage 1 — data/ pipeline"]
        HMM["HMM profile built from a3m"]
        HS["hmmsearch vs PDB seqres DB"]
        META["Hit metadata from mmCIF<br/>(release date, seqres, unresolved res)"]
        FIL["_filter_hits<br/>date / length / align-ratio / dedup / max_hits"]
        FEAT["Templates.featurize()<br/>get_polymer_features + ligand features"]
    end
    subgraph MODEL["Stage 2 — model/ pipeline"]
        WP["WholePdbPipeline.process_item()<br/>(tokenisation, reference conformers,<br/>template policy)"]
        B["BatchDict per rng_seed<br/>(bucket-padded)"]
    end
    SEQ --> HMM
    MSA --> HMM
    HMM --> HS --> META --> FIL --> FEAT
    UTPL --> WP
    FEAT --> WP --> B
```

Both stages are seeded deterministically: Stage 2 runs once per `modelSeeds` entry, so *n* seeds produce *n* independently featurised batches from one input.

Sources: [pipeline.py](src/alphafold3/data/pipeline.py#L38-L76), [templates.py](src/alphafold3/data/templates.py#L438-L492), [featurisation.py](src/alphafold3/data/featurisation.py#L47-L135), [input.md](docs/input.md#L578-L592)

## Stage 1a — Template Search via hmmsearch

Template search is deliberately *profile-based*: instead of searching with the raw sequence, the pipeline builds an HMM from the query's unpaired MSA (the A3M produced by the MSA stage) and runs `hmmsearch` against the PDB seqres database. The entry point is `Templates.from_seq_and_a3m`, which takes the query sequence, the MSA A3M, a `hmmsearch_config`, a database path, a `StructureStore`, and an optional `TemplateFilterConfig`. The optional `max_a3m_query_sequences` caps how many MSA sequences feed the profile; at inference the data pipeline passes `None` (unlimited).

Each A3M hit line encodes its provenance in the description header, parsed with a strict regex into `pdb_id`, `auth_chain_id`, `start`, `end`, and `full_length` — e.g. `>4pqx_A/2-217 [subseq from] mol:protein length:217`. For every hit the pipeline then opens the corresponding mmCIF in the structure store and extracts three pieces of metadata: the release date, the full seqres sequence (including missing residues), and the list of unresolved residue numbers. Hits whose mmCIF cannot be found are silently dropped with a warning; hits with no unresolved-residue record (`None`) are skipped outright.

Sources: [templates.py](src/alphafold3/data/templates.py#L438-L492), [templates.py](src/alphafold3/data/templates.py#L145-L149), [templates.py](src/alphafold3/data/templates.py#L764-L826), [pipeline.py](src/alphafold3/data/pipeline.py#L51-L61)

## Stage 1b — Aligning Hits to the Query (the A3M Semantics)

The heart of template featurisation is `Hit.query_to_hit_mapping`, a 0-based query-index → template-index map derived directly from the A3M alignment string. The walk is a three-case state machine:

| A3M character | Meaning | Index effect |
|---|---|---|
| Uppercase residue | Aligned in both query and template | record `query_idx → hit_idx`, advance both |
| Lowercase residue | Insertion in the template (gap in query) | advance hit index only |
| `-` | Gap in the template (insertion in query) | advance query index only |

Because `hmmsearch` reports a subsequence, indices are finally offset by `start_index` to become positions in the full seqres sequence. When the seqres sequence does not match the actual structure sequence *and* their lengths differ, the pipeline falls back to `template_realign.realign_hit_to_structure` — a realignment algorithm the code notes was validated against all PDB seqres (2023_01_12) entries. Identical-length mismatches (different 3-letter→1-letter conventions) keep the original mapping unchanged.

> [!TIP]
> When debugging missing template coordinates, start here: `output_templates_sequence` (the gap-padded template string projected onto the query) is a direct, human-readable dump of `query_to_hit_mapping` — a `-` in that string means that query residue will receive zeroed coordinates and a zero mask downstream.

Sources: [templates.py](src/alphafold3/data/templates.py#L166-L263), [templates.py](src/alphafold3/data/templates.py#L244-L247), [templates.py](src/alphafold3/data/templates.py#L224-L242)

## Stage 1c — Filtering Policy

`Hit.keep` and the module-level `_filter_hits` implement the quality and anti-leakage gates. Filtering runs eagerly inside `from_hmmsearch_a3m` when a `TemplateFilterConfig` is supplied (the docs note this is more performant than post-filtering), and the `Templates.filter()` method exposes the same policy for later refinement.

| Filter | Semantics | Purpose |
|---|---|---|
| `release_date_cutoff` | Drop hits released after the cutoff | Prevents test-set / future leakage |
| `max_subsequence_ratio` | Drop hits whose sequence is an exact subsequence of the query and longer than this ratio | Blocks ground-truth leakage |
| `min_hit_length` | Minimum aligned template length | Discards fragmentary hits |
| `min_align_ratio` | Aligned residues must exceed this fraction of query length | Ensures coverage; alignment failures are warned and dropped |
| `deduplicate_sequences` | Keep first occurrence of each distinct `output_templates_sequence` | Diversity, esp. homomer hits |
| `max_hits` | Hard cap on retained hits | Cost control |

A hit is also structurally invalid if every aligned position is unresolved in the structure (`is_valid` requires at least one resolved aligned residue), and duplicate-hit suppression and the `max_hits` early break happen in the same pass.

> [!TIP]
> The effective date cutoff is `min(max_template_date, query_release_date − 60 days)` (`_DAYS_BEFORE_QUERY_DATE = 60`). At inference, `query_release_date` is unset so the cutoff is simply `max_template_date`; in training contexts the 60-day safety margin additionally shields the query's own structure from being recovered as its template. Featurisation enforces this again at structure-fetch time by raising `HitDateError`.

Sources: [templates.py](src/alphafold3/data/templates.py#L311-L368), [templates.py](src/alphafold3/data/templates.py#L371-L402), [templates.py](src/alphafold3/data/templates.py#L560-L571), [templates.py](src/alphafold3/data/templates.py#L597-L605), [templates.py](src/alphafold3/data/templates.py#L275-L284)

## Stage 1d — Feature Extraction from Hits

`Templates.featurize()` groups hits by PDB ID (so each mmCIF is parsed once even for multiple chain hits), filters each structure to the hit's author chain, and calls `get_polymer_features` per hit. Coordinates come from `chain.to_res_arrays(include_missing_residues=True, atom_order=...)` and are then **scattered** into query-length arrays using `query_to_hit_mapping` — unaligned query rows stay zeroed. The atom vocabulary is alphabet-specific:

| Polymer | Atom layout | Atoms | `min_atoms` |
|---|---|---|---|
| Protein | `ATOM37_ORDER` | 37 | 5 |
| DNA | `ATOM29_ORDER` | 29 | 21 |
| RNA | `ATOM29_ORDER` | 29 | 20 |

The six per-hit polymer features (declared in `_POLYMER_FEATURES` and stacked by `package_template_features`) are:

| Feature | Type | Content |
|---|---|---|
| `template_all_atom_positions` | float64, `[query_len, num_atom_types, 3]` | Template backbone/side-chain coordinates, query-indexed |
| `template_all_atom_masks` | int64, `[query_len, num_atom_types]` | Per-atom presence mask (declared float64 in the stacking spec) |
| `template_aatype` | int32, `[query_len]` | Restype encoding per chain type (protein single-letter; nucleic via CCD/one-letter mapping with UNK fallbacks) |
| `template_sequence` | bytes | Gap-padded template string projected onto the query |
| `template_domain_names` | bytes | `<pdb_id>_<auth_chain_id>` provenance tag |
| `template_release_date` | bytes | ISO-8601 date string from the mmCIF |

When `include_ligand_features=True`, each template structure additionally contributes a nested `ligand_features` map (not stacked) keyed per ligand chain: `ligand_atom_positions` (float32), `ligand_atom_names`, `ligand_atom_occupancies` (float32), and `ccd_id`. Structure loading applies canonical fix-ups — `fix_mse_residues=True` (selenomethionine → MET), `fix_arginines=True`, waters and bonds excluded, non-standard polymer chains included.

Sources: [templates.py](src/alphafold3/data/templates.py#L671-L727), [templates.py](src/alphafold3/data/templates.py#L829-L903), [templates.py](src/alphafold3/data/templates.py#L79-L95), [templates.py](src/alphafold3/data/templates.py#L45-L56), [templates.py](src/alphafold3/data/templates.py#L906-L949), [templates.py](src/alphafold3/data/templates.py#L753-L761)

## Structure Retrieval — `StructureStore`

`StructureStore` abstracts where template mmCIFs live, with three interchangeable backends selected by constructor argument type: a **directory** of `<target>.cif` files, a single **tar archive** (members indexed lazily by lowercase stem), or an **in-memory mapping** from target name to mmCIF string (used by tests and programmatic callers). Missing targets raise a typed `NotFoundError`; the file backend normalises common storage-layer error strings to keep "not found" distinguishable from I/O failures. The data pipeline instantiates one store per run from `--pdb_database_path` equivalent config and shares it across all chains.

| Backend | Constructor input | Lookup |
|---|---|---|
| Directory | path to dir | `<dir>/<target>.cif` read |
| Tar archive | path ending in `.tar` | lazy member index → `extractfile` |
| In-memory | `Mapping[str, str]` | direct dict lookup |

Sources: [structure_stores.py](src/alphafold3/data/structure_stores.py#L32-L62), [structure_stores.py](src/alphafold3/data/structure_stores.py#L74-L111), [pipeline.py](src/alphafold3/data/pipeline.py#L53-L61)

## User-Supplied Templates and Run Modes

The input JSON gives you three mutually exclusive postures per protein chain via the `templates` field. User templates are mmCIF strings (or `mmcifPath` files, optionally gzip/xz/zstd-compressed) plus two equal-length 0-based index lists defining the query→template residue mapping. The mmCIF must contain exactly one chain — multi-chain files are rejected. Critically, `templateIndices` index the *atom-site* sequence, so unresolved residues (present in seqres but absent from coordinates) must be counted; the docs walk through the 8UXY example where residues 1–20 are unresolved and an alignment of residues 4–7 requires indices 3–6.

| `templates` value | MSA fields | Behaviour |
|---|---|---|
| `[{"mmcif": ..., "queryIndices": [...], "templateIndices": [...]}]` | any | User template used directly; no search |
| `[]` | `null` or omitted | Template-free run (genetic search/MSA still available) |
| `null` / omitted | set | Auto-search: hmmsearch profile built from the provided `unpairedMsa` |
| `null` / omitted | `null` | Full pipeline: MSA tools then template search |

At featurisation time, `validate_fold_input` enforces that protein chains ended up with unpaired MSA, paired MSA, and templates resolved (i.e. neither `None`), so a misconfigured posture fails fast before the model runs.

Sources: [input.md](docs/input.md#L578-L630), [input.md](docs/input.md#L632-L682), [input.md](docs/input.md#L256-L257), [featurisation.py](src/alphafold3/data/featurisation.py#L33-L44)

## Stage 2 — Model-Side Featurisation

`featurise_input` is the bridge from a validated `FoldingInput` to model-ready tensors. It constructs a `model.pipeline.pipeline.WholePdbPipeline` with a configuration that is largely model-portability-aware, then calls `process_item` once per `rng_seed`, seeding a `np.random.RandomState` for stochastic featurisation decisions (e.g. conformer generation). The result is one `features.BatchDict` per seed — the unit the JAX model executes on.

Notable configuration knobs exposed at this boundary:

| Flag | Effect |
|---|---|
| `buckets` | Pads token count to a bucket to avoid excessive JAX re-compilation; `None` derives one from token count (error above the largest bucket) |
| `resolve_msa_overlaps` | Deduplicates unpaired MSA against paired MSA (AF3-paper behaviour); set `False` to keep a hand-crafted paired MSA intact |
| `flatten_non_standard_residues` | AF3 convention: one token per atom for modified residues; disabling yields one token per whole residue (Boltz-2 convention — feeding AF3-style atoms inflates such residues ~2.4×) |
| `ref_max_modified_date` / `conformer_max_iterations` | Control CCD reference-coordinate fallback and RDKit conformer search cost |
| Glycan/leaving-atom flags | `fix_standalone_glycans`, `drop_ligand_leaving_atoms`, `ccd_leaving_atoms`, `keep_modified_nucleotide_op3` — ligand/token cleanup policy |

Inside the model pipeline, template features flow through `model/pipeline/template_policy.py` and are consumed by the network's template modules (`model/network/template_modules.py`); the embedding mathematics themselves belong to [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer), and diffusion-stage interactions with templates to [Diffusion Sampler & Noise Embedding](9-diffusion-sampler-and-noise-embedding).

Sources: [featurisation.py](src/alphafold3/data/featurisation.py#L47-L135), [featurisation.py](src/alphafold3/data/featurisation.py#L60-L98)

## Operational Notes

Two implementation details materially affect cost and correctness. First, the data pipeline memoises `_get_protein_templates` and `_get_protein_msa_and_templates` with `functools.cache`, keyed on the raw sequence string — homomeric chains (identical sequences under multiple IDs) trigger template search exactly once, though this also means the cache lives for the process lifetime. Second, the search always consumes the *unpaired* MSA A3M as its HMM source (`input_msa_a3m=unpaired_protein_msa.to_a3m()`), so the quality of your templates is coupled to your unpaired MSA depth — which is precisely why supplying `unpairedMsa` with templates unset still yields searched templates, and why `max_a3m_query_sequences=None` at inference lets the full profile depth participate.

If you need to inspect what a run would produce without executing the model, `test_data/featurised_example.json` and `featurised_example.pkl` provide a reference featurised batch, and the miniature databases under `test_data/miniature_databases/` (including `pdb_seqres` and `pdb_mmcif`) allow end-to-end template search smoke tests on a laptop-scale footprint.

Sources: [pipeline.py](src/alphafold3/data/pipeline.py#L38-L39), [pipeline.py](src/alphafold3/data/pipeline.py#L79-L80), [pipeline.py](src/alphafold3/data/pipeline.py#L153-L159), [pipeline.py](src/alphafold3/data/pipeline.py#L57)

## Where to Go Next

- Template search depends entirely on the MSA stage — start with [MSA Search & ColabFold Server](20-msa-search-and-colabfold-server) for database setup and server-based MSA generation.
- The JSON fields `templates`, `queryIndices`, and `templateIndices` are specified in [Input JSON Format](4-input-json-format); ligand-level inputs referenced by template ligand features appear in [Special Inputs: Cyclic, Crosslinks, Modifications](22-special-inputs-cyclic-crosslinks-modifications).
- To understand what happens to `template_all_atom_positions` after featurisation — template embedding, Pairformer conditioning, and diffusion cross-attention — continue with [Architecture Overview](6-architecture-overview) and [Pairformer Trunk & Evoformer](8-pairformer-trunk-and-evoformer).
- If a chosen model (e.g. Boltz-2) needs different token conventions, see the `flatten_non_standard_residues` discussion above and [Model Selection & Weights](3-model-selection-and-weights).