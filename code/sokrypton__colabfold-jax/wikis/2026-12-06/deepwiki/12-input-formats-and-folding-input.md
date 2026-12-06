# Input Formats and Folding Input

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/oracles/chai1_trunk_parity.py](dev/oracles/chai1_trunk_parity.py)
- [dev/oracles/real_trunk_parity.py](dev/oracles/real_trunk_parity.py)
- [docs/input.md](docs/input.md)
- [examples/modified_rna.json](examples/modified_rna.json)
- [src/alphafold3/common/crosslinkers.cif](src/alphafold3/common/crosslinkers.cif)
- [src/alphafold3/common/crosslinks.py](src/alphafold3/common/crosslinks.py)
- [src/alphafold3/common/crosslinks_test.py](src/alphafold3/common/crosslinks_test.py)
- [src/alphafold3/common/folding_input.py](src/alphafold3/common/folding_input.py)
- [src/alphafold3/data/pipeline.py](src/alphafold3/data/pipeline.py)
- [src/alphafold3/data/tools/shards.py](src/alphafold3/data/tools/shards.py)
- [src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_1024.pkl](src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_1024.pkl)
- [src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_default.pkl](src/alphafold3/test_data/alphafold_run_outputs/run_alphafold_test_output_bucket_default.pkl)

</details>



## Purpose and Scope
This section details how `colabfold-jax` ingests, validates, and represents folding inputs. The pipeline handles custom JSON dialects, mmCIF ingestion, sequence dataclasses (`ProteinChain`, `RNAModel`, `DNAModel`, `Ligand`), structural constraints, chemical crosslinks, and cyclic chains.

Sources: `src/alphafold3/common/folding_input.py`, `docs/input.md`

---

## 1. Dataclasses and Core Entities
The system models heterogeneous molecular complexes through frozen dataclasses defined in `src/alphafold3/common/folding_input.py`. The root container is `Input`, which aggregates metadata, seed configurations, molecular chains, covalent bonds, constraints, and custom Chemical Component Dictionary (CCD) definitions.

```mermaid
classDiagram
    class Input {
        +str name
        +tuple model_seeds
        +tuple chains
        +tuple bonded_atom_pairs
        +tuple constraints
        +str user_ccd
        +from_json(str) Input
        +to_json() str
        +expand_crosslinks() tuple
    }
    class ProteinChain {
        +str id
        +str sequence
        +tuple modifications
        +tuple unpaired_msa
        +tuple paired_msa
        +tuple templates
    }
    class RNAModel {
        +str id
        +str sequence
        +tuple modifications
        +tuple unpaired_msa
    }
    class DNAModel {
        +str id
        +str sequence
        +tuple modifications
        +tuple unpaired_msa
    }
    class Ligand {
        +str id
        +tuple ccd_ids
        +str smiles
    }
    class PocketConstraint {
        +str binder
        +tuple contacts
        +float max_distance
        +bool force
    }
    class ContactConstraint {
        +ConstraintToken token1
        +ConstraintToken token2
        +float max_distance
        +bool force
    }

    Input --> ProteinChain : "chains"
    Input --> RNAModel : "chains"
    Input --> DNAModel : "chains"
    Input --> Ligand : "chains"
    Input --> PocketConstraint : "constraints"
    Input --> ContactConstraint : "constraints"
```
*Diagram 1: Core Dataclass Architecture bridging JSON inputs to code entities in `src/alphafold3/common/folding_input.py`.*

Sources: `src/alphafold3/common/folding_input.py`

---

## 2. JSON Dialects and Compatibility Layers
`colabfold-jax` supports two primary JSON dialects via `src/alphafold3/common/folding_input.py`:
- `alphafold3`: The native format supporting multi-polymer chains, user-provided CCD strings/paths (`userCCD`, `userCCDPath`), explicit `bondedAtomPairs`, and versioning (`version: 4`).
- `alphafoldserver`: Compatibility mode for AlphaFold Server format inputs. The converter checks whether the top-level structure is a list or dictionary (`docs/input.md`).

```mermaid
flowchart TD
    RawJSON[("Raw JSON Input")] --> CheckList{"Top-level is list?"}
    CheckList -- Yes --> TransServer["Convert alphafoldserver to alphafold3"]
    CheckList -- No --> ValidateAF3["Validate alphafold3 Schema"]
    TransServer --> ValidateAF3
    ValidateAF3 --> ParseDataclasses["Instantiate Input & Chain Dataclasses"]
    ParseDataclasses --> ExpandCrosslinks["Expand crosslinks via src/alphafold3/common/crosslinks.py"]
    ExpandCrosslinks --> PipelineReady(("Pipeline Ready"))
```
*Diagram 2: Data flow for JSON Ingestion and Dialect Translation.*

Sources: `src/alphafold3/common/folding_input.py`, `docs/input.md`

---

## 3. mmCIF Ingestion and Custom CCD Libraries
Structure ingestion relies heavily on mmCIF parsers binding C++ extensions (`alphafold3.cpp.cif_dict`). 
- **CCD Integration**: Ligands and modified residues reference standard or user-supplied dictionaries. Custom chemical components can be supplied inline via `userCCD` or via file paths (`userCCDPath`).
- **Crosslinks**: Handled by `src/alphafold3/common/crosslinks.py`, which implements `af3x`-style mass-spectrometry restraints. Crosslinkers (such as DSS, DSSO, SDA, SDAD) are treated as explicit reacted bridges defined in `src/alphafold3/common/crosslinkers.cif`.

```mermaid
flowchart LR
    CrosslinkInput["Crosslink JSON Input\n(src/alphafold3/common/crosslinks.py)"] --> Lookup["Lookup Crosslinker Definition\n(CROSSLINKERS)"]
    Lookup --> GenerateCIF["Generate mmCIF ChemComp Record\n(_component)"]
    GenerateCIF --> AppendLigand["Append XL Ligand Entity to Chains"]
    AppendLigand --> AppendBonds["Append 2x bondedAtomPairs"]
    AppendBonds --> Featurisation["Featurisation Pipeline\n(src/alphafold3/data/pipeline.py)"]
```
*Diagram 3: Chemical Crosslink Expansion to Code Entities.*

Sources: `src/alphafold3/common/folding_input.py`, `src/alphafold3/common/crosslinks.py`, `src/alphafold3/common/crosslinkers.cif`

---

## 4. Constraints, Crosslinks, and Cyclic Chains
- **Pocket and Contact Constraints**: Validated through `PocketConstraint` and `ContactConstraint` dataclasses (`src/alphafold3/common/folding_input.py`). These are consumed by models trained with spatial conditioning (e.g., `boltz2`, `chai1`, `bioemu2`). Un-conditioned models refuse inputs containing these fields.
- **Bonded Atom Pairs**: Declared via `bondedAtomPairs`, specifying atom-level connections between residue tokens (`ConstraintToken` tuples like `["A", 12]` or `["A", 1, "C3"]`).
- **Cyclic Chains**: Handled natively through bonded atom pairs connecting terminal amine/carboxyl groups or sidechains to close peptide or polynucleotide rings.

Sources: `src/alphafold3/common/folding_input.py`, `src/alphafold3/common/crosslinks.py`

---