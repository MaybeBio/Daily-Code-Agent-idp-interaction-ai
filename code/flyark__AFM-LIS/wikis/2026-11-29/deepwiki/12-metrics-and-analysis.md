# Metrics and Analysis

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



This document provides comprehensive coverage of the scoring algorithms, calculation methodologies, and analytical frameworks used in the AFM-LIS system. It details the computation of interaction metrics from AlphaFold structural predictions and their interpretation for protein-protein interaction (PPI) prediction.

For detailed calculation implementations of specific metrics, see [LIS and LIA Calculation](#4.1), [Contact Analysis (cLIS/cLIA)](#4.2), [Integrated Scoring (iLIS)](#4.3), and [PPI Prediction and Validation](#4.4).

## Core Metrics Framework

The AFM-LIS system computes multiple complementary metrics to assess protein-protein interactions from AlphaFold predictions. These metrics are derived from the Predicted Aligned Error (PAE) matrix and structural coordinates.

```mermaid
graph TB
    subgraph "Input Data"
        PAE["PAE Matrix<br/>(Predicted Aligned Error)"]
        PDB["PDB Structure<br/>(3D Coordinates)"]
        JSON["JSON Metadata<br/>(pTM, ipTM, pLDDT)"]
    end
    
    subgraph "Transformation Layer"
        TRANSFORM["transform_pae_matrix()<br/>PAE → LIS Values"]
        CONTACT["calculate_contact_map_from_structure()<br/>Distance-based Contact Map"]
    end
    
    subgraph "Core Metrics"
        LIS["LIS<br/>(Local Interaction Score)<br/>Mean transformed PAE"]
        LIA["LIA<br/>(Local Interaction Area)<br/>Count of interactions"]
        LIR["LIR<br/>(Local Interaction Residues)<br/>Unique residue count"]
    end
    
    subgraph "Contact-Based Metrics"
        CLIS["cLIS<br/>(Contact LIS)<br/>Distance-filtered LIS"]
        CLIA["cLIA<br/>(Contact LIA)<br/>Distance-filtered LIA"]
        CLIR["cLIR<br/>(Contact LIR)<br/>Distance-filtered LIR"]
    end
    
    subgraph "Integrated Metrics"
        ILIS["iLIS<br/>(Integrated LIS)<br/>sqrt(LIS × cLIS)"]
        CONFIDENCE["Confidence<br/>0.8×ipTM + 0.2×pTM"]
    end
    
    PAE --> TRANSFORM
    PDB --> CONTACT
    TRANSFORM --> LIS
    TRANSFORM --> LIA
    TRANSFORM --> LIR
    
    TRANSFORM --> CLIS
    CONTACT --> CLIS
    TRANSFORM --> CLIA
    CONTACT --> CLIA
    TRANSFORM --> CLIR
    CONTACT --> CLIR
    
    LIS --> ILIS
    CLIS --> ILIS
    JSON --> CONFIDENCE
```

**PAE Transformation Algorithm**

The core transformation converts PAE values to Local Interaction Scores using the function `transform_pae_matrix()`:

| PAE Condition | LIS Value | Interpretation |
|---------------|-----------|----------------|
| PAE < cutoff | 1.0 - (PAE/cutoff) | Transformed score (0-1) |
| PAE ≥ cutoff | 0.0 | No interaction |

**Sources:** [README.md:1-99](), [lis_analysis_colabfold.py:67-74]()

## Metric Calculation Pipeline

The calculation pipeline processes AlphaFold outputs through a series of transformations to produce interaction metrics for each chain pair.

```mermaid
graph LR
    subgraph "Data Parsing"
        PARSE_PDB["parse_pdb_chains_from_structure()<br/>Extract chain lengths"]
        READ_JSON["read_colabfold_json()<br/>Extract PAE, pTM, ipTM, pLDDT"]
    end
    
    subgraph "Matrix Operations"
        PAE_TRANSFORM["transform_pae_matrix(pae_matrix, pae_cutoff)<br/>PAE → LIS transformation"]
        CONTACT_MAP["calculate_contact_map_from_structure(structure, distance_threshold)<br/>3D distance contacts"]
        LIA_MAP["lia_map = (transformed_pae > 0)<br/>Binary interaction map"]
        CLIA_MAP["clia_map = (transformed_pae > 0) & (contact_map == 1)<br/>Contact-filtered map"]
    end
    
    subgraph "Chain-Pair Analysis"
        MEAN_LIS["calculate_mean_lis(transformed_pae, chain_lengths)<br/>Per-chain-pair LIS"]
        MEAN_CLIS["calculate_mean_lis(contact_filtered, chain_lengths)<br/>Per-chain-pair cLIS"]
        COUNT_METRICS["Count-based metrics:<br/>LIA, cLIA, LIR, cLIR"]
    end
    
    subgraph "Integration"
        ILIS_CALC["iLIS = sqrt(LIS × cLIS)<br/>Geometric mean integration"]
        DF_BUILD["colabfold_lis_analysis_to_df()<br/>DataFrame construction"]
    end
    
    PARSE_PDB --> PAE_TRANSFORM
    READ_JSON --> PAE_TRANSFORM
    PAE_TRANSFORM --> LIA_MAP
    PAE_TRANSFORM --> CONTACT_MAP
    CONTACT_MAP --> CLIA_MAP
    LIA_MAP --> MEAN_LIS
    CLIA_MAP --> MEAN_CLIS
    LIA_MAP --> COUNT_METRICS
    CLIA_MAP --> COUNT_METRICS
    MEAN_LIS --> ILIS_CALC
    MEAN_CLIS --> ILIS_CALC
    COUNT_METRICS --> DF_BUILD
    ILIS_CALC --> DF_BUILD
```

**Implementation Details**

The `calculate_mean_lis()` function processes chain-pair submatrices:

1. **Submatrix Extraction**: For chains i and j, extract PAE submatrix using cumulative chain lengths
2. **Positive Value Filtering**: Only consider transformed PAE values > 0
3. **Mean Calculation**: Compute arithmetic mean of filtered values

**Sources:** [lis_analysis_colabfold.py:99-115](), [lis_analysis_colabfold.py:120-283]()

## Threshold-Based PPI Prediction

The system uses empirically derived thresholds for binary PPI prediction based on analysis of fly and human protein datasets.

```mermaid
graph TD
    subgraph "Input Metrics"
        BEST_LIS["Best LIS<br/>(Maximum across models)"]
        BEST_LIA["Best LIA<br/>(Maximum across models)"]
        AVG_LIS["Average LIS<br/>(Mean across models)"]
        AVG_LIA["Average LIA<br/>(Mean across models)"]
    end
    
    subgraph "Threshold Conditions"
        COND1["Condition 1:<br/>Best LIS ≥ 0.203<br/>AND Best LIA ≥ 3432"]
        COND2["Condition 2:<br/>Average LIS ≥ 0.073<br/>AND Average LIA ≥ 1610"]
    end
    
    subgraph "Decision Logic"
        OR_GATE{"Either Condition Met?"}
        POSITIVE["Positive PPI<br/>Interaction Predicted"]
        NEGATIVE["Negative PPI<br/>No Interaction"]
    end
    
    BEST_LIS --> COND1
    BEST_LIA --> COND1
    AVG_LIS --> COND2
    AVG_LIA --> COND2
    
    COND1 --> OR_GATE
    COND2 --> OR_GATE
    OR_GATE -->|Yes| POSITIVE
    OR_GATE -->|No| NEGATIVE
```

**Threshold Derivation**

The thresholds were established through analysis of reference datasets:
- **Fly dataset**: Tang et al. (2023) Nature Communications
- **Human dataset**: Braun et al. (2009) Nature Methods

**Validation Considerations**

| Aspect | Recommendation |
|--------|----------------|
| Dataset Specificity | Thresholds may require adjustment for different PPI types |
| Experimental Validation | Highly recommended for predicted interactions |
| Structural Quality | Consider ipTM and pTM scores alongside LIS/LIA |

**Sources:** [README.md:21-29](), [README.md:94-99]()

## Multi-Subunit Complex Analysis

For complexes with more than two subunits, contact-based metrics (cLIS/cLIA) provide enhanced specificity for identifying interacting partners.

```mermaid
graph TB
    subgraph "Structure Analysis"
        COORDS["Coordinate Extraction<br/>CB/CA atoms per residue"]
        DIST_CALC["Distance Matrix<br/>pdist(coords)"]
        CONTACT_DEF["Contact Definition<br/>distance < 8.0 Å"]
    end
    
    subgraph "Contact Integration"
        CONTACT_FILTER["Contact Filtering<br/>clia_map = (transformed_pae > 0) & (contact_map == 1)"]
        CLIS_CALC["cLIS Calculation<br/>Mean of contact-filtered LIS values"]
        ILIS_INTEGRATION["iLIS Integration<br/>sqrt(LIS × cLIS)"]
    end
    
    subgraph "Chain-Pair Matrix"
        MATRIX["Chain-Pair Results Matrix<br/>n_chains × n_chains"]
        SYMMETRIC["Symmetric Averaging<br/>(i,j) + (j,i) / 2"]
        RESIDUE_IDX["Residue Index Tracking<br/>LIR_indices_A, LIR_indices_B"]
    end
    
    COORDS --> DIST_CALC
    DIST_CALC --> CONTACT_DEF
    CONTACT_DEF --> CONTACT_FILTER
    CONTACT_FILTER --> CLIS_CALC
    CLIS_CALC --> ILIS_INTEGRATION
    ILIS_INTEGRATION --> MATRIX
    MATRIX --> SYMMETRIC
    CONTACT_FILTER --> RESIDUE_IDX
```

**Distance Calculation Implementation**

The `calculate_contact_map_from_structure()` function:

1. **Atom Selection**: Prefers CB atoms, falls back to CA atoms
2. **Distance Matrix**: Uses `scipy.spatial.distance.pdist()` for efficiency  
3. **Contact Map**: Binary matrix where 1 indicates distance < threshold

**Chain-Pair Processing**

For each chain pair (i,j), the system calculates:

| Metric | Calculation | Purpose |
|--------|-------------|---------|
| `LIA` | `np.count_nonzero(sub_lia)` | Count of transformed PAE positions |
| `cLIA` | `np.count_nonzero(sub_clia)` | Count of contact-filtered positions |
| `LIR` | `len(unique_rows) + len(unique_cols)` | Total unique residues involved |
| `cLIR` | Contact-based unique residue count | Distance-constrained residues |

**Sources:** [lis_analysis_colabfold.py:79-94](), [lis_analysis_colabfold.py:190-238]()

## Implementation Architecture

The metrics calculation is implemented across multiple processing pipelines with consistent core algorithms.

```mermaid
graph TB
    subgraph "Processing Entry Points"
        JUPYTER_CF["alphafold_interaction_scores_github_20240209.ipynb<br/>ColabFold Jupyter Interface"]
        JUPYTER_AF2["alphafold_interaction_scores_for_alphafold-multimer<br/>AF2 Original Interface"]
        JUPYTER_AF3["alphafold3_local_interaction_score.ipynb<br/>AF3 Colab Interface"]
        CLI["lis_analysis_colabfold.py<br/>Command-line Interface"]
    end
    
    subgraph "Core Functions"
        GET_STRUCTURE["get_structure(pdb_file)<br/>Bio.PDB.PDBParser"]
        PARSE_CHAINS["parse_pdb_chains_from_structure(structure)<br/>Chain length extraction"]
        READ_JSON["read_colabfold_json(json_file)<br/>Metadata parsing"]
        TRANSFORM["transform_pae_matrix(pae_matrix, pae_cutoff)<br/>PAE → LIS conversion"]
        CONTACT_MAP["calculate_contact_map_from_structure(structure, distance_threshold)<br/>3D contact analysis"]
        MEAN_LIS["calculate_mean_lis(transformed_map, subunit_number)<br/>Chain-pair averaging"]
    end
    
    subgraph "Output Generation"
        DF_CONSTRUCTION["colabfold_lis_analysis_to_df()<br/>DataFrame assembly"]
        CSV_EXPORT["CSV export with symmetric averaging"]
        EXCEL_EXPORT["Excel export with formatting"]
    end
    
    JUPYTER_CF --> GET_STRUCTURE
    JUPYTER_AF2 --> GET_STRUCTURE
    JUPYTER_AF3 --> GET_STRUCTURE
    CLI --> GET_STRUCTURE
    
    GET_STRUCTURE --> PARSE_CHAINS
    GET_STRUCTURE --> CONTACT_MAP
    CLI --> READ_JSON
    CLI --> TRANSFORM
    
    PARSE_CHAINS --> MEAN_LIS
    TRANSFORM --> MEAN_LIS
    CONTACT_MAP --> MEAN_LIS
    
    MEAN_LIS --> DF_CONSTRUCTION
    DF_CONSTRUCTION --> CSV_EXPORT
    DF_CONSTRUCTION --> EXCEL_EXPORT
```

**Parameter Configuration**

| Parameter | Default | Function | Adjustability |
|-----------|---------|----------|---------------|
| `pae_cutoff` | 12.0 | PAE transformation threshold | Configurable |
| `distance_cutoff` | 8.0 | Contact distance threshold | Configurable |
| `result_save` | "True" | Enable output file generation | Boolean |

**Data Flow Pattern**

1. **Input Validation**: PDB/JSON file pair consistency
2. **Structure Parsing**: Chain identification and residue counting
3. **Matrix Operations**: PAE transformation and contact mapping
4. **Submatrix Analysis**: Chain-pair metric calculation
5. **Aggregation**: Symmetric averaging and DataFrame construction
6. **Export**: CSV/Excel output with standardized formatting

**Sources:** [lis_analysis_colabfold.py:13-16](), [lis_analysis_colabfold.py:287-312]()

---