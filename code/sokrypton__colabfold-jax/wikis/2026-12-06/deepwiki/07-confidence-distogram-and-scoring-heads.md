# Confidence, Distogram and Scoring Heads

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [dev/oracles/mol1_upstream_runner.py](dev/oracles/mol1_upstream_runner.py)
- [docs/output.md](docs/output.md)
- [run_alphafold_test.py](run_alphafold_test.py)
- [src/alphafold3/cpp.cc](src/alphafold3/cpp.cc)
- [src/alphafold3/data/tools/rdkit_utils.py](src/alphafold3/data/tools/rdkit_utils.py)
- [src/alphafold3/model/confidence_types.py](src/alphafold3/model/confidence_types.py)
- [src/alphafold3/model/confidences.py](src/alphafold3/model/confidences.py)
- [src/alphafold3/model/json_serialize_pybind.cc](src/alphafold3/model/json_serialize_pybind.cc)
- [src/alphafold3/model/json_serialize_pybind.h](src/alphafold3/model/json_serialize_pybind.h)
- [src/alphafold3/model/network/opendde_confidence.py](src/alphafold3/model/network/opendde_confidence.py)
- [src/alphafold3/model/post_processing.py](src/alphafold3/model/post_processing.py)
- [src/alphafold3/model/scoring/chirality.py](src/alphafold3/model/scoring/chirality.py)
- [src/alphafold3/structure/mmcif.py](src/alphafold3/structure/mmcif.py)

</details>



This page covers the technical architecture and implementation details of the confidence prediction heads, distogram generation, ranking score calculations, post-processing utilities, and chirality scoring systems in colabfold-jax. These modules evaluate structural predictions, translate raw network outputs into bioinformatically meaningful confidence metrics (pLDDT, PAE, PDE, pTM, ipTM), structure summary files, and ensure physical validity via clash detection and stereochemical checks.

---

## 1. Confidence and Distogram Heads Overview

The post-trunk architecture features dedicated output heads that process token and pair representations to yield structural confidence distributions and geometric distances. The distogram head outputs a binned probability distribution over inter-token/inter-atom distances, which can optionally be written to disk when `--save_distogram=true` is specified [docs/output.md:27-32](). 

Confidence heads extract per-atom and per-residue confidence estimates. Specifically:
* **pLDDT**: Per-atom confidence estimate mapped to a 0–100 scale, predicting local distance difference test (LDDT) scores against reference polymer structures [docs/output.md:110-118]().
* **PAE (Predicted Aligned Error)**: Estimates positional and orientational error between token pairs relative to local reference frames [docs/output.md:119-126]().
* **pTM and ipTM**: Global accuracy metrics derived from TM-score formulations measuring whole-structure and interface quality [docs/output.md:127-130]().

Sources:
- `docs/output.md:1-130`

---

## 2. Confidence Types, Data Classes, and Serialisation

Raw arrays returned by model inference are parsed and structured into strongly typed data classes defined in `src/alphafold3/model/confidence_types.py` and processed via `src/alphafold3/model/post_processing.py`.

### Structure Confidence Data Structures
* `AtomConfidence`: Encapsulates 1D per-atom confidences, associating each atom's chain ID, atom number, float confidence score, and discrete `ConfidenceCategory` (`HIGH`, `MEDIUM`, `LOW`, `DISORDERED`) [src/alphafold3/model/confidence_types.py:96-139]().
* `StructureConfidenceSummary`: Stores global and chain-level summary metrics including `ptm`, `iptm`, `ranking_score`, `fraction_disordered`, `has_clash`, `chain_pair_pae_min`, and `chain_ptm` [src/alphafold3/model/confidence_types.py:160-187]().

### Pybind11 JSON Serialisation
High-performance serialization of large confidence arrays (such as full PAE matrices and contact probabilities) is accelerated via C++ bindings implemented in `src/alphafold3/model/json_serialize_pybind.cc`. Functions like `StructureConfidenceFullToJson` format floating-point arrays and strings into compact JSON buffers while releasing the Python GIL [src/alphafold3/model/json_serialize_pybind.cc:117-142]().

```mermaid
graph TD
    A["InferenceResult"] --> B["post_process_inference_result"]
    B --> C["AtomConfidence.from_inference_result"]
    B --> D["StructureConfidenceSummary.from_inference_result"]
    B --> E["StructureConfidenceFull.from_inference_result"]
    C --> F["Atom Confidence JSON"]
    D --> G["Summary Confidences JSON"]
    E --> H["StructureConfidenceFullToJson"]
    H --> I["Full Confidences JSON"]
    B --> J["mmcif_metadata.add_metadata_to_mmcif"]
    J --> K["model.cif"]

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Figure 1: Data flow from `InferenceResult` through post-processing structures and pybind11 serialization.*

Sources:
- `src/alphafold3/model/post_processing.py:34-96`
- `src/alphafold3/model/confidence_types.py:95-204`
- `src/alphafold3/model/json_serialize_pybind.cc:117-187`

---

## 3. Ranking Scores, Fraction Disordered, and Clash Detection

Model ranking balances interface quality, structural disorder, and physical plausibility. The ranking score calculation utilizes components implemented in `src/alphafold3/model/confidences.py`.

### Key Metrics
* **Fraction Disordered (`fraction_disordered`)**: Computes the fraction of protein residues predicted as disordered using AlphaFold-RSA (Relative Solvent Accessibility calculated via `windowed_solvent_accessible_area` using `mkdssp`) against a standard disorder cutoff threshold (default `0.581`) [src/alphafold3/model/confidences.py:63-138]().
* **Clash Detection (`has_clash`)**: Uses spatial `cKDTree` queries (`spatial.cKDTree`) over polymer coordinates to detect overlapping atoms within a cutoff radius (default `1.1Å`), penalizing chains exceeding clash thresholds [src/alphafold3/model/confidences.py:142-192]().
* **Ranking Score (`get_ranking_score`)**: Combines ipTM (weighted by `_IPTM_WEIGHT = 0.8`), disorder fraction (`_FRACTION_DISORDERED_WEIGHT = 0.5`), and clash penalization (`_CLASH_PENALIZATION_WEIGHT = 100.0`) [src/alphafold3/model/confidences.py:57-61, 195-198]().

```mermaid
graph TD
    A["Structure"] --> B["fraction_disordered"]
    A --> C["has_clash"]
    B --> D["get_ranking_score"]
    C --> D
    E["ptm"] --> D
    F["iptm"] --> D
    D --> G["ranking_score"]

    classDef default fill:#fff,stroke:#000,stroke-width:1px;
```
*Figure 2: Computation flow for the final ranking score from structural coordinates and global pTM/ipTM metrics.*

Sources:
- `src/alphafold3/model/confidences.py:63-198`

---

## 4. Chirality Scoring and Post-Processing

Stereochemical integrity and chirality are validated post-inference to flag improper inversions, particularly for ligands and small molecules.

### Chirality Comparison
The module `src/alphafold3/model/scoring/chirality.py` implements `compare_chirality`, which evaluates test structures against reference molecules or standard Chemical Component Dictionary (CCD) entries retrieved via RDKit (`rdkit_utils.mol_from_ccd_cif`) [src/alphafold3/data/tools/rdkit_utils.py:164-171](), [src/alphafold3/model/scoring/chirality.py:127-185]().
* Chiral centers on carbon and sulfur elements (`_CHIRAL_ELEMENTS = frozenset({'C', 'S'})`) are identified using `rd_chem.FindMolChiralCenters` [src/alphafold3/model/scoring/chirality.py:30-55]().
* `_chiral_match` ensures that matched atom subsets maintain consistent directional stereochemistry without enforcing rigid global isomorphism [src/alphafold3/model/scoring/chirality.py:58-78]().

Sources:
- `src/alphafold3/model/scoring/chirality.py:20-200`
- `src/alphafold3/data/tools/rdkit_utils.py:164-186`

---

## 5. Specialized Confidence Heads (OpenDDE)

Certain ported architectures substitute standard confidence projections with custom heads. For instance, the OpenDDE confidence head in `src/alphafold3/model/network/opendde_confidence.py` provides an alternative parameterisation [src/alphafold3/model/network/opendde_confidence.py:1-13]().

### OpenDDEConfidenceHead Implementation
* Initializes pair representations from inputs `s_inputs` combined with trunk pair representations `z_trunk` [src/alphafold3/model/network/opendde_confidence.py:49-57]().
* Incorporates distance embeddings of predicted structures via binned one-hot encodings over 39 bins (`_dist_onehot`) combined with raw scalar distances [src/alphafold3/model/network/opendde_confidence.py:59-65]().
* Passes through a 4-block pairformer stack (`pairformer_modules.PairFormerIteration`) with single and pair updates [src/alphafold3/model/network/opendde_confidence.py:67-87]().
* Projects outputs into PAE, PDE, pLDDT, and experimentally-resolved logits via per-atom einsum operations against learned parameter weights, subsequently reduced to scalar expectation scores via softmax bin center weighting [src/alphafold3/model/network/opendde_confidence.py:89-135]().

Sources:
- `src/alphafold3/model/network/opendde_confidence.py:1-153`

---