# Template Embedding

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/alphafold3/data/templates.py](src/alphafold3/data/templates.py)
- [src/alphafold3/model/network/atom_cross_attention.py](src/alphafold3/model/network/atom_cross_attention.py)
- [src/alphafold3/model/network/confidence_head.py](src/alphafold3/model/network/confidence_head.py)
- [src/alphafold3/model/network/diffusion_head.py](src/alphafold3/model/network/diffusion_head.py)
- [src/alphafold3/model/network/diffusion_transformer.py](src/alphafold3/model/network/diffusion_transformer.py)
- [src/alphafold3/model/network/distogram_head.py](src/alphafold3/model/network/distogram_head.py)
- [src/alphafold3/model/network/modules.py](src/alphafold3/model/network/modules.py)
- [src/alphafold3/model/network/template_modules.py](src/alphafold3/model/network/template_modules.py)
- [src/alphafold3/model/pipeline/template_policy.py](src/alphafold3/model/pipeline/template_policy.py)
- [src/alphafold3/model/pipeline/template_policy_test.py](src/alphafold3/model/pipeline/template_policy_test.py)
- [src/alphafold3/structure/bonds.py](src/alphafold3/structure/bonds.py)
- [src/alphafold3/structure/structure.py](src/alphafold3/structure/structure.py)
- [src/alphafold3/structure/structure_tables.py](src/alphafold3/structure/structure_tables.py)

</details>



## Purpose and Scope
This page details the template embedding infrastructure in `colabfold-jax`, covering the neural network modules responsible for encoding protein/nucleic acid templates, distogram feature extraction, backbone rigid transformations, and the vendor-specific template policy selection engine. The implementation spans `src/alphafold3/model/network/template_modules.py` and `src/alphafold3/model/pipeline/template_policy.py`.

---

## 1. Template Modules and Core Architecture

The template embedding pipeline ingests external structural hits (from mmCIF files or parsed structures) and transforms them into pair representations that condition the model's main pair trunk (`evoformer` or `pairformer`). 

### Key Classes and Functions
* `TemplateEmbedding`: The primary Haiku module defined in `src/alphafold3/model/network/template_modules.py:167-200` that coordinates embedding multiple template slots.
* `DistogramFeaturesConfig`: Configuration dataclass for binning pairwise distances (`src/alphafold3/model/network/template_modules.py:40-48`).
* `dgram_from_positions`: Computes binned distograms from amino acid or atom positions (`src/alphafold3/model/network/template_modules.py:50-78`).
* `make_backbone_rigid`: Constructs backbone `Rigid3Array` representations and masks using 3-vector geometry (`src/alphafold3/model/network/template_modules.py:80-120`).

```mermaid
graph TD
    A["features.Templates"] --> B["TemplateEmbedding.__call__"]
    B --> C["make_backbone_rigid"]
    B --> D["dgram_from_positions"]
    C --> E["geometry.Rigid3Array"]
    D --> F["Distogram Features"]
    E --> G["PairFormerIteration Stack"]
    F --> G
    G --> H["Template Pair Embedding"]

    style A fill:#fff,stroke:#000,stroke-width:1px
    style B fill:#fff,stroke:#000,stroke-width:1px
    style G fill:#fff,stroke:#000,stroke-width:1px
    style H fill:#fff,stroke:#000,stroke-width:1px
```
Sources: `[src/alphafold3/model/network/template_modules.py:40-200]()`

---

## 2. Template Policy Selection and Vendor Adaptation

Because different structure prediction architectures (AF3, Boltz-2, Protenix, OpenFold3, Chai-1, OpenDDE) parse and process template mmCIF files differently, `colabfold-jax` introduces a policy selection framework [src/alphafold3/model/pipeline/template_policy.py:1-45]().

### The Five Policy Axes
The policy dictionary configures how templates are preprocessed before featurisation:
1. `altloc`: Controls alternative location handling (`'occupancy'` for AF3, `'first'` for Boltz-2).
2. `modified`: Controls modified residue mapping (`'parent'` like SEP->SER, `'unk_n'`, `'drop_hit'`, or OpenFold3's `'unk_restype'`).
3. `realign`: Alignment strategy (`'given'` vs `'whole_chain'` kalign).
4. `prefilter`: Boolean flag to drop templates based on date cutoff (e.g., 2021-09-30 for Protenix), coverage, or duplicates.
5. `hit_letter`: Letter rendering for modified residues (`'X'` vs parent code).
6. `rank`: Boolean flag to score and sort templates by sequence identity $\times$ coverage (OpenFold3 policy).

```table
| Axis | AF3 Default | OpenFold3 / OpenBind0 | Boltz-2 / Protenix |
| :--- | :--- | :--- | :--- |
| `altloc` | `'occupancy'` | `'occupancy'` | `'first'` / `'occupancy'` |
| `modified` | `'parent'` | `'unk_restype'` | `'unk_n'` / `'drop_hit'` |
| `realign` | `'given'` | `'whole_chain'` | `'whole_chain'` |
| `prefilter` | `False` | `False` | `True` |
| `rank` | `False` | `True` (`RANK_MIN_SCORE = 0.1`) | `False` |
```

### Key Functions
* `template_policy.resolve`: Validates policy dictionaries against supported axes and values [src/alphafold3/model/pipeline/template_policy.py:70-76]().
* `template_policy.apply`: Modifies folding inputs per-chain according to the resolved policy [src/alphafold3/model/pipeline/template_policy.py:83-124]().
* `template_policy.rewrite_mmcif`: Rewrites mmCIF text records for altloc filtering or modified residue conversion [src/alphafold3/model/pipeline/template_policy_test.py:81-99]().

```mermaid
graph TD
    A["fi.Input"] --> B["template_policy.apply"]
    B --> C["template_policy.resolve"]
    C --> D{"Policy Configured?"}
    D -- "Default AF3" --> E["Pass-through Input"]
    D -- "Vendor Policy" --> F["Filter / Prefilter Hits"]
    F --> G["rewrite_mmcif"]
    G --> H["Rank & Realign Templates"]
    H --> I["Modified Featurisation Batch"]

    style A fill:#fff,stroke:#000,stroke-width:1px
    style B fill:#fff,stroke:#000,stroke-width:1px
    style I fill:#fff,stroke:#000,stroke-width:1px
```
Sources: `[src/alphafold3/model/pipeline/template_policy.py:1-124](), [src/alphafold3/model/pipeline/template_policy_test.py:33-100]()`

---