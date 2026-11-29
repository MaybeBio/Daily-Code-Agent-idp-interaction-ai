# Contact Analysis (cLIS/cLIA)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb)
- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



## Purpose and Scope

This page documents the contact-based versions of Local Interaction Score (cLIS) and Local Interaction Area (cLIA) metrics within the AFM-LIS system. Contact analysis enhances traditional LIS/LIA calculations by incorporating structural distance constraints, making it particularly valuable for analyzing multi-subunit protein complexes where spatial proximity is critical for meaningful interactions.

For basic LIS and LIA calculation methodology, see [LIS and LIA Calculation](#4.1). For integrated scoring methods that combine cLIS with LIS, see [Integrated Scoring (iLIS)](#4.3).

## Contact-Based Methodology Overview

Contact analysis filters interaction predictions to include only residue pairs that are within a specified spatial distance threshold. This approach addresses limitations of PAE-based analysis alone by ensuring that predicted interactions correspond to structurally plausible contacts.

### Key Concepts

| Metric | Description | Calculation Basis |
|--------|-------------|-------------------|
| `cLIA` | Contact Local Interaction Area | Count of PAE interactions within distance threshold |
| `cLIS` | Contact Local Interaction Score | Mean confidence of PAE interactions within distance threshold |
| `cLIR` | Contact Local Interaction Residues | Count of unique residues involved in contact interactions |
| `iLIS` | Integrated Local Interaction Score | Geometric mean: `√(LIS × cLIS)` |

### Contact Distance Criteria

The system uses backbone carbon atoms to determine contacts:
- Primary: Cβ (beta carbon) atoms when available
- Fallback: Cα (alpha carbon) atoms for glycine residues
- Default threshold: 8.0 Å distance cutoff

Sources: [README.md:4](), [README.md:19](), [lis_analysis_colabfold.py:79-94]()

## Implementation Architecture

### Contact Map Generation Pipeline

```mermaid
graph TB
    subgraph "Structure Processing"
        PDB["PDB Structure Input"] --> PARSE["get_structure()"]
        PARSE --> CHAINS["parse_pdb_chains_from_structure()"]
    end
    
    subgraph "Coordinate Extraction"
        CHAINS --> COORDS["Coordinate Collection"]
        COORDS --> CB["CB Atom Priority"]
        CB --> CA["CA Atom Fallback"]
        CA --> COORD_ARRAY["coords = np.array()"]
    end
    
    subgraph "Distance Calculation"
        COORD_ARRAY --> PDIST["pdist(coords)"]
        PDIST --> SQUAREFORM["squareform()"]
        SQUAREFORM --> DISTMAT["Distance Matrix"]
        DISTMAT --> THRESHOLD["< distance_threshold"]
        THRESHOLD --> CONTACT_MAP["contact_map.astype(int)"]
    end
    
    subgraph "Contact Integration"
        CONTACT_MAP --> CLIA["clia_map = (pae_mask & contact_map)"]
        PAE_MASK["transformed_pae > 0"] --> CLIA
        CLIA --> METRICS["cLIS/cLIA Calculation"]
    end
```

Sources: [lis_analysis_colabfold.py:79-94](), [lis_analysis_colabfold.py:180-181]()

### Core Contact Analysis Functions

```mermaid
graph TB
    subgraph "calculate_contact_map_from_structure"
        INPUT_STRUCT["structure"] --> COORD_LOOP["for chain in structure.get_chains()"]
        COORD_LOOP --> ATOM_CHECK["residue.has_id('CB')"]
        ATOM_CHECK -->|Yes| CB_COORD["residue['CB'].coord"]
        ATOM_CHECK -->|No| CA_CHECK["residue.has_id('CA')"]
        CA_CHECK --> CA_COORD["residue['CA'].coord"]
        CB_COORD --> COORDS_ARRAY["coords.append()"]
        CA_COORD --> COORDS_ARRAY
        COORDS_ARRAY --> PDIST_CALC["pdist(coords)"]
        PDIST_CALC --> CONTACT_RESULT["contact_map < distance_threshold"]
    end
    
    subgraph "Contact Filtering Integration"
        CONTACT_RESULT --> CLIA_CALC["clia_map calculation"]
        PAE_TRANSFORMED["transformed_pae > 0"] --> CLIA_CALC
        CLIA_CALC --> MEAN_CLIS["calculate_mean_lis(clia_filtered)"]
        MEAN_CLIS --> ILIS_CALC["sqrt(LIS * cLIS)"]
    end
```

Sources: [lis_analysis_colabfold.py:79-94](), [lis_analysis_colabfold.py:184-186]()

## Contact Analysis Workflow

### Data Processing Pipeline

The contact analysis follows a structured workflow that integrates structural and confidence information:

```mermaid
flowchart TD
    subgraph "Input Processing"
        A["PDB File"] --> B["Structure Parsing"]
        C["JSON File"] --> D["PAE Matrix Extraction"]
        E["Configuration"] --> F["distance_cutoff=8.0<br/>pae_cutoff=12.0"]
    end
    
    subgraph "Parallel Processing"
        B --> G["Contact Map Generation"]
        D --> H["PAE Transformation"]
        G --> I["contact_map[i,j] = 1"]
        H --> J["transformed_pae[i,j] = 1-(PAE/12)"]
        F --> G
        F --> H
    end
    
    subgraph "Integration Layer"
        I --> K["Contact Filtering"]
        J --> K
        K --> L["clia_map = (pae_mask & contact_map)"]
        L --> M["Contact Metrics Calculation"]
    end
    
    subgraph "Metrics Generation"
        M --> N["cLIA = np.count_nonzero(clia_map)"]
        M --> O["cLIS = mean_of_contact_filtered_pae"]
        M --> P["cLIR = unique_residue_indices"]
        N --> Q["Chain Pair Analysis"]
        O --> Q
        P --> Q
    end
    
    subgraph "Output Integration"
        Q --> R["iLIS = sqrt(LIS * cLIS)"]
        R --> S["DataFrame Generation"]
        S --> T["CSV/Excel Export"]
    end
```

Sources: [lis_analysis_colabfold.py:120-309](), [lis_analysis_colabfold.py:175-186]()

### Chain Pair Processing Logic

For multi-subunit complexes, contact analysis operates on each chain pair independently:

```mermaid
graph TB
    subgraph "Chain Iteration Logic"
        CHAINS["chain_lengths = [len1, len2, ...]"] --> CUM["cum_lengths = np.cumsum()"]
        CUM --> STARTS["starts = [0, cum[0], cum[1], ...]"]
        STARTS --> NESTED["for i in range(n_chains):"]
        NESTED --> INNER["for j in range(n_chains):"]
    end
    
    subgraph "Submatrix Extraction"
        INNER --> INDICES["si, ei = starts[i], cum_lengths[i]"]
        INDICES --> BLOCK["block = clia_map[si:ei, sj:ej]"]
        BLOCK --> METRICS["Contact Metrics for (i,j)"]
    end
    
    subgraph "Per-Chain-Pair Metrics"
        METRICS --> CLIA_VAL["cLIA_val = np.count_nonzero(block)"]
        METRICS --> CLIS_VAL["cLIS_val = mean_clis[i,j]"]
        METRICS --> CLIR_VAL["cLIR_val = unique_residue_count"]
        METRICS --> INDICES_A["cLIR_indices_A = unique_rows + 1"]
        METRICS --> INDICES_B["cLIR_indices_B = unique_cols + 1"]
    end
```

Sources: [lis_analysis_colabfold.py:188-214](), [lis_analysis_colabfold.py:99-115]()

## Contact Analysis Applications

### Multi-Subunit Complex Analysis

Contact analysis is particularly critical for complexes with more than two subunits, where traditional LIS may capture spurious long-range interactions:

| Complex Type | Recommended Metric | Reasoning |
|--------------|-------------------|-----------|
| Binary (2 subunits) | LIS or cLIS | Both metrics perform equivalently |
| Multi-subunit (>2) | **cLIS** | Eliminates non-contacting false positives |
| Membrane proteins | cLIS | Spatial constraints critical |
| Flexible domains | Combined LIS+cLIS | Balance flexibility with proximity |

### Implementation in Different Platforms

| Platform | Primary Notebook | Contact Analysis Support |
|----------|------------------|---------------------------|
| Local Jupyter | `alphafold3_lis_contact_v0.15.ipynb` | Full cLIS/cLIA implementation |
| Google Colab | `alphafold3_local_interaction_score.ipynb` | Integrated contact analysis |
| Command Line | `lis_analysis_colabfold.py` | Complete contact pipeline |

Sources: [README.md:4](), [README.md:56-60]()

## Integration with Standard LIS Metrics

### Geometric Mean Integration (iLIS)

The integrated score `iLIS` combines standard and contact-based metrics using geometric mean:

```mermaid
graph LR
    subgraph "Score Integration"
        LIS["LIS Value"] --> SQRT["sqrt()"]
        CLIS["cLIS Value"] --> SQRT
        SQRT --> ILIS["iLIS = √(LIS × cLIS)"]
    end
    
    subgraph "Matrix Operations"
        LIS_MATRIX["mean_lis[i,j]"] --> ELEMENT_WISE["Element-wise Operations"]
        CLIS_MATRIX["mean_clis[i,j]"] --> ELEMENT_WISE
        ELEMENT_WISE --> ILIS_MATRIX["iLIS_matrix = np.sqrt(lis * clis)"]
    end
    
    subgraph "Validation Logic"
        ILIS --> THRESHOLD["iLIS-based Thresholds"]
        THRESHOLD --> PPI["PPI Prediction"]
    end
```

Sources: [lis_analysis_colabfold.py:186](), [lis_analysis_colabfold.py:213]()

### Data Structure Integration

The contact analysis results are integrated into the standard DataFrame structure with additional columns:

| Column | Type | Description |
|--------|------|-------------|
| `cLIS` | float | Contact-filtered Local Interaction Score |
| `cLIA` | int | Contact-filtered Local Interaction Area |
| `cLIR` | int | Contact-filtered Local Interaction Residues |
| `cLIR_indices_A` | list | 1-based residue indices for chain A contacts |
| `cLIR_indices_B` | list | 1-based residue indices for chain B contacts |
| `iLIS` | float | Integrated score combining LIS and cLIS |

Sources: [lis_analysis_colabfold.py:269-274](), [lis_analysis_colabfold.py:215-237]()

---