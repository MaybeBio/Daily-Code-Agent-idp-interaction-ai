# Tokenisation, Atom Layout and Batch Features

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [converters/chai1.py](converters/chai1.py)
- [dev/oracles/struct_atom_axis_probe.py](dev/oracles/struct_atom_axis_probe.py)
- [src/alphafold3/data/featurisation.py](src/alphafold3/data/featurisation.py)
- [src/alphafold3/model/atom_layout/atom_layout.py](src/alphafold3/model/atom_layout/atom_layout.py)
- [src/alphafold3/model/feat_batch.py](src/alphafold3/model/feat_batch.py)
- [src/alphafold3/model/features.py](src/alphafold3/model/features.py)
- [src/alphafold3/model/network/featurization.py](src/alphafold3/model/network/featurization.py)
- [src/alphafold3/model/params.py](src/alphafold3/model/params.py)
- [src/alphafold3/model/pipeline/pipeline.py](src/alphafold3/model/pipeline/pipeline.py)
- [src/alphafold3/model/pipeline/structural_features.py](src/alphafold3/model/pipeline/structural_features.py)
- [src/alphafold3/model/pipeline/structure_cleaning.py](src/alphafold3/model/pipeline/structure_cleaning.py)

</details>



This section covers the conversion of raw molecular inputs (mmCIF, JSON folding inputs) into numerical tensor batches consumed by the AlphaFold 3 model graph in `colabfold-jax`. This involves structure cleaning, atom-to-token mapping via the `tokenizer`, multi-dimensional array management using `AtomLayout`, bucket-based dimension padding, and batch assembly through `WholePdbPipeline` and `Batch`.

---

## 1. Structure Cleaning and Preprocessing (`clean_structure`)

Before tokenisation, raw structural inputs are processed by `clean_structure` in `src/alphafold3/model/pipeline/structure_cleaning.py` to strip out unsupported entities, resolve missing sequences, and handle leaving atoms or bad covalent bonds.

The cleaning routine performs several sequential filters:
- Drops chains without specified sequences if `drop_missing_sequence` is enabled `[src/alphafold3/model/pipeline/structure_cleaning.py:155-158]()`.
- Removes non-standard atoms via `drop_non_standard_atoms` `[src/alphafold3/model/pipeline/structure_cleaning.py:161-164]()`.
- Sorts polymer chains into standard model-dependent order unless overridden by `SORT_CHAINS` `[src/alphafold3/model/pipeline/structure_cleaning.py:166-168]()`.
- Computes leaving atom masks via `_get_leaving_atom_mask` and `declared_bond_leaving_atoms` to remove terminal leaving groups (e.g., `OXT`, `HXT`) or custom CCD leaving atoms depending on the variant specification `[src/alphafold3/model/pipeline/structure_cleaning.py:35-113]()`.

```mermaid
graph TD
    subcode ["Code Entity Space"]
    A[folding_input.Input] --> B[WholePdbPipeline.process_item]
    B --> C[structure_cleaning.clean_structure]
    C --> D[structure_cleaning._get_leaving_atom_mask]
    C --> E[structure_cleaning.declared_bond_leaving_atoms]
    D --> F[structure.Structure]
    E --> F
    
    style A stroke:#000,stroke-width:2px
    style B stroke:#000,stroke-width:2px
    style C stroke:#000,stroke-width:2px
    style D stroke:#000,stroke-width:2px
    style E stroke:#000,stroke-width:2px
    style F stroke:#000,stroke-width:2px
```

*Sources: [src/alphafold3/model/pipeline/structure_cleaning.py:35-168]()*, *[src/alphafold3/model/pipeline/pipeline.py:100-148]()*

---

## 2. Atom Layout Representation (`AtomLayout`)

The codebase uses the `AtomLayout` dataclass in `src/alphafold3/model/atom_layout/atom_layout.py` to manage multi-dimensional structures without relying on fixed-size string issues in NumPy. `AtomLayout` maintains parallel object and numeric arrays sharing identical shapes `[src/alphafold3/model/atom_layout/atom_layout.py:46-84]`:

- `atom_name`: `np.ndarray` of `str` (e.g., `'CA'`, `'NE2'`) with object dtype `[src/alphafold3/model/atom_layout/atom_layout.py:58-62]()`.
- `res_id`: `np.ndarray` of `int` (residue sequence IDs) `[src/alphafold3/model/atom_layout/atom_layout.py:62-64]()`.
- `chain_id`: `np.ndarray` of `str` (chain identifiers) `[src/alphafold3/model/atom_layout/atom_layout.py:64-66]()`.
- `atom_element`: Optional element symbols (`'C'`, `'N'`, `'O'`) `[src/alphafold3/model/atom_layout/atom_layout.py:66-68]()`.
- `res_name`: Optional residue names (`'ARG'`, `'TRP'`) `[src/alphafold3/model/atom_layout/atom_layout.py:69-72]()`.
- `chain_type`: Optional chain type classifications `[src/alphafold3/model/atom_layout/atom_layout.py:72-75]()`.

It supports slicing (`__getitem__`) and padding via `copy_and_pad_to` to match fixed network shapes `[src/alphafold3/model/atom_layout/atom_layout.py:108-177]()`.

```mermaid
graph TD
    subcode ["Code Entity Space"]
    A["AtomLayout"] --> B["atom_name: np.ndarray(dtype=object)"]
    A --> C["res_id: np.ndarray(dtype=int)"]
    A --> D["chain_id: np.ndarray(dtype=object)"]
    A --> E["atom_element: np.ndarray(dtype=object)"]
    A --> F["res_name: np.ndarray(dtype=object)"]
    A --> G["chain_type: np.ndarray(dtype=object)"]
    
    A --> H["copy_and_pad_to(shape)"]
    A --> I["__getitem__(key)"]

    style A stroke:#000,stroke-width:2px
    style B stroke:#000,stroke-width:2px
    style C stroke:#000,stroke-width:2px
    style D stroke:#000,stroke-width:2px
    style E stroke:#000,stroke-width:2px
    style F stroke:#000,stroke-width:2px
    style G stroke:#000,stroke-width:2px
    style H stroke:#000,stroke-width:2px
    style I stroke:#000,stroke-width:2px
```

*Sources: [src/alphafold3/model/atom_layout/atom_layout.py:46-177]()*

---

## 3. Tokenisation (`tokenizer`)

The core tokenisation logic resides in `tokenizer` located in `src/alphafold3/model/features.py`. It converts a flat output atom layout into token representations required by the Evoformer trunk:
- Polymer residues are typically mapped to **one token per residue** (with representative atoms like `CA` for proteins).
- Ligands or non-standard residues can be atomised or represented as dense tokens up to `max_atoms_per_token` slots using Chemical Component Dictionary (CCD) geometries `[src/alphafold3/model/features.py:181-206]()`.

Helper functions like `_compute_asym_entity_and_sym_id` assign chain symmetry, entity identifiers, and asymmetric unit IDs based on sequence identity `[src/alphafold3/model/features.py:131-174]()`.

*Sources: [src/alphafold3/model/features.py:131-206]()*

---

## 4. Bucket Sizes and Padding (`calculate_bucket_size`)

To prevent excessive JAX compilation recompilations when processing inputs of varying lengths, token counts are padded to predefined bucket sizes. 

`calculate_bucket_size` in `src/alphafold3/model/pipeline/pipeline.py` takes the input token count and a sequence of bucket thresholds, using `bisect.bisect_left` to select the tightest matching bucket size `[src/alphafold3/model/pipeline/pipeline.py:57-86]`:

```python
def calculate_bucket_size(
    num_tokens: int, buckets: Sequence[int] | None
) -> int:
  """Calculates the bucket size to pad the data to."""
  if buckets is None:
    return num_tokens
  ...
  bucket_idx = bisect.bisect_left(buckets, num_tokens)
  return num_tokens if bucket_idx == len(buckets) else buckets[bucket_idx]
```

`PaddingShapes` in `src/alphafold3/model/features.py` defines the corresponding padding limits across tokens, MSA depths, chains, templates, and atoms `[src/alphafold3/model/features.py:63-70]`.

*Sources: [src/alphafold3/model/pipeline/pipeline.py:57-86]()*, *[src/alphafold3/model/features.py:63-70]()*

---

## 5. Pipeline Orchestration (`WholePdbPipeline` & `featurise_input`)

`WholePdbPipeline` coordinates the complete ingestion of mmCIF files, feature extraction, MSA pairing, template retrieval, and structure cleaning `[src/alphafold3/model/pipeline/pipeline.py:100-148]`. 

The high-level entrypoint `featurise_input` in `src/alphafold3/data/featurisation.py` validates input structures, instantiates `WholePdbPipeline` with user-specified configuration flags, and loops over random seeds to produce feature dictionaries (`BatchDict`) for inference or training `[src/alphafold3/data/featurisation.py:33-135]()`.

*Sources: [src/alphafold3/model/pipeline/pipeline.py:100-148]()*, *[src/alphafold3/data/featurisation.py:33-135]()*

---

## 6. Model-Side Feature Creation and `Batch` Dataclass

Once data dictionaries (`BatchDict`) are generated by the pipeline, they are wrapped into a JAX-compatible `Batch` dataclass defined in `src/alphafold3/model/feat_batch.py` `[src/alphafold3/model/feat_batch.py:29-100]`:

```mermaid
graph TD
    subcode ["Code Entity Space"]
    A["features.BatchDict"] --> B["Batch.from_data_dict"]
    B --> C["Batch dataclass"]
    C --> D["msa: features.MSA"]
    C --> E["templates: features.Templates"]
    C --> F["token_features: features.TokenFeatures"]
    C --> G["ref_structure: features.RefStructure"]
    C --> H["frames: features.Frames"]
    C --> I["Batch.as_data_dict"]
    I --> A

    style A stroke:#000,stroke-width:2px
    style B stroke:#000,stroke-width:2px
    style C stroke:#000,stroke-width:2px
    style D stroke:#000,stroke-width:2px
    style E stroke:#000,stroke-width:2px
    style F stroke:#000,stroke-width:2px
    style G stroke:#000,stroke-width:2px
    style H stroke:#000,stroke-width:2px
    style I stroke:#000,stroke-width:2px
```

Model-side helpers such as `widen_s_inputs` and `widen_to_esm_classes` in `src/alphafold3/model/network/featurization.py` adapt standard 31-class AF3 residue representations into specialized width variants required by alternative model backbones like ESMFold2 `[src/alphafold3/model/network/featurization.py:34-55]()`.

*Sources: [src/alphafold3/model/feat_batch.py:29-133]()*, *[src/alphafold3/model/network/featurization.py:34-55]()*

---