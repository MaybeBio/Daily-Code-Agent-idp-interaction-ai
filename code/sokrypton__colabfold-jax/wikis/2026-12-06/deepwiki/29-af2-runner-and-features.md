# AF2 Runner and Features

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/alphafold3/af2/features.py](src/alphafold3/af2/features.py)
- [src/alphafold3/af2/features_test.py](src/alphafold3/af2/features_test.py)
- [src/alphafold3/af2/inference.py](src/alphafold3/af2/inference.py)
- [src/alphafold3/af2/output.py](src/alphafold3/af2/output.py)
- [src/alphafold3/af2/runner.py](src/alphafold3/af2/runner.py)
- [src/alphafold3/af2/sequence.py](src/alphafold3/af2/sequence.py)

</details>



## Purpose and Scope

The `src/alphafold3/af2/` package implements the AlphaFold 2 engine integration within the broader AlphaFold 3 JAX infrastructure. It enables AlphaFold 2 models to be executed through the unified `ModelRunner` interface (`src/alphafold3/af2/inference.py:31-32`), sharing input featurization and output serialization workflows with AF3-family models without forcing an architectural rewrite of the underlying network [src/alphafold3/af2/inference.py:1-14](). 

Because AlphaFold 2 relies on an independent network topology (MSA row/column attention and Invariant Point Attention) rather than the AF3 pair-trunk and diffusion architecture, it runs as a sibling network via a dedicated runner class (`src/alphafold3/af2/runner.py:24-30]`). The scope of this engine is strictly protein-only: ligands, DNA, RNA, covalent bonds, and modified residues are explicitly rejected to maintain alignment with AF2's native input limitations [src/alphafold3/af2/features.py:14-18]().

Sources: `src/alphafold3/af2/inference.py:1-14]`, `[src/alphafold3/af2/runner.py:24-30]`, `[src/alphafold3/af2/features.py:14-18]()`

---

## Architectural Data Flow and System Components

The following diagram maps the high-level inference concepts of the AF2 engine to their concrete code entities within the package.

```mermaid
graph TD
    A["Fold Input JSON"] --> B["featurisation.featurise_input"]
    B --> C["feat_batch.Batch"]
    C --> D["AF2ModelRunner.forward (src/alphafold3/af2/inference.py:102)"]
    D --> E["af2_features.from_af3_batch (src/alphafold3/af2/features.py)"]
    E --> F["AF2Runner.forward (src/alphafold3/af2/runner.py)"]
    F --> G["af2_output.predicted_structure (src/alphafold3/af2/output.py:90)"]
    G --> H["af3_model.predicted_structure_from_coords"]
```
*Figure 1: Data flow bridging high-level execution steps to module-level entry points.*

Sources: `[src/alphafold3/af2/inference.py:102]`, `[src/alphafold3/af2/features.py]`, `[src/alphafold3/af2/runner.py]`, `[src/alphafold3/af2/output.py:90]()`

---

## AF2ModelRunner and Inference Interface

`AF2ModelRunner` wraps the vendored AF2 runner to expose the standard API expected by downstream prediction and design loops (`model_name`, `model_dir`, `model_params`, `forward`) [src/alphafold3/af2/inference.py:3-8](). 

Key parameters handled during initialization include recycling counts (`_num_recycles`), bfloat16 usage (`_use_bfloat16`), MSA depth controls (`_num_msa`, `_num_extra_msa`), mask-语言-modeling (`_use_mlm`), and template policies (`_use_templates`) [src/alphafold3/af2/inference.py:34-59](). Templates determine whether template-enabled configuration variants (such as `model_1_ptm` versus `model_3_ptm`) are loaded [src/alphafold3/af2/inference.py:52-59]().

The `forward()` method accepts an AF3 featurized `batch` alongside optional continuous sequence distributions (`soft_seq`) and design masks, allowing a single design loop to drive either engine [src/alphafold3/af2/inference.py:102-124]().

```mermaid
graph TD
    subcode["Code Entity Space"]
    AF2ModelRunner["AF2ModelRunner (inference.py:31)"] --> AF2Runner["AF2Runner (runner.py)"]
    AF2Runner --> LoadParams["load_params (runner.py:59)"]
    AF2Runner --> MakeConfig["make_config (runner.py:103)"]
    AF2Runner --> ModelExec["model.model.run (vendored)"]
end
```
*Figure 2: Bridging system execution objects to their corresponding code entities.*

Sources: `[src/alphafold3/af2/inference.py:31-124]`, `[src/alphafold3/af2/runner.py:59-103]()`

Sources: `[src/alphafold3/af2/inference.py:1-124]`, `[src/alphafold3/af2/runner.py:24-103]()`

---

## Feature Construction and Sequence Handling

Instead of implementing a separate featurization pipeline, `alphafold3.af2.features.from_af3_batch` extracts required fields directly from the primary AF3 featurized batch [src/alphafold3/af2/features.py:3-5](). This ensures complex chain-pairing and tokenization are preserved identically across engines [src/alphafold3/af2/features.py:7-12]().

### Alphabet Mappings and Scope Enforcement
AF2 operates on restricted residue alphabets. The module explicitly validates and derives index mappings between AF3 polymer types and AF2/HHblits alphabets:
- `_af3_to_af2_aatype()` maps AF3 residue indices to standard 22-element AF2 amino acid codes [src/alphafold3/af2/features.py:36-74]().
- `_af2_to_hhblits_aatype()` maps internal types to the `HHBLITS` alphabet expected by template embedders [src/alphafold3/af2/features.py:79-96]().
- Non-protein components (RNA, DNA, ligands, and modified residues with PTM specifications) trigger immediate `ValueError` exceptions to prevent silent reduction [src/alphafold3/af2/features.py:14-18](), [src/alphafold3/af2/features_test.py:36-47]().

### Continuous Sequence Relaxation
Continuous sequence parameterization is managed in `src/alphafold3/af2/sequence.py` [src/alphafold3/af2/sequence.py:1-18]():
- `soft_seq()` converts free parameters into a distribution over amino acids using adjustable parameters (`alpha`, `temp`, `soft`, `hard`) supporting straight-through estimators [src/alphafold3/af2/sequence.py:26-61]().
- `pin_fixed()` overrides designed positions with wild-type residues where `seq_fixed` masks are active [src/alphafold3/af2/sequence.py:64-81]().
- `expand_copies()` supports multi-copy expansions and block-diagonal MSA construction [src/alphafold3/af2/sequence.py:84-114]().
- `aa_bias()` applies compositional penalties (such as discouraging cysteines or tryptophans) via negative logit shifts [src/alphafold3/af2/sequence.py:141-173]().

Sources: `[src/alphafold3/af2/features.py:1-148]`, `[src/alphafold3/af2/features_test.py:36-47]`, `[src/alphafold3/af2/sequence.py:1-173]()`

---

## Output Writing and Coordinate Mapping

AlphaFold 2 predicts coordinates in `atom37` format (a fixed 37-slot layout per residue ordered by `residue_constants.atom_types`) [src/alphafold3/af2/output.py:1-6](). To unify downstream file writing (such as mmCIF generation and confidence JSONs), AF2 outputs are mapped back to AF3's token atom layouts [src/alphafold3/af2/output.py:6-14]().

Key functions in `src/alphafold3/af2/output.py`:
- `atom37_to_token_atoms(atom37, batch, per_residue)`: Gathers `atom37` slots into the batch's `token_atoms_layout` arrays, handling padding and broadcasting per-residue confidence scores (pLDDT) onto individual atoms for b-factor columns [src/alphafold3/af2/output.py:23-87]().
- `predicted_structure(af2_outputs, batch)`: Extracts final atom positions and calculates bin-centre expectation values for pLDDT logits (converting 50-bin distributions over $[0, 100]$ into scalar expectations), then delegates to `alphafold3.model.predicted_structure_from_coords` to produce standard `Structure` objects [src/alphafold3/af2/output.py:90-112]().

Sources: `[src/alphafold3/af2/output.py:1-112]()`

---