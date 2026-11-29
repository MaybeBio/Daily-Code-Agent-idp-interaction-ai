# LIS and LIA Calculation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [integrated_local_interaction_score_20250514.ipynb](integrated_local_interaction_score_20250514.ipynb)
- [lis_analysis_colabfold.py](lis_analysis_colabfold.py)

</details>



This document provides a detailed explanation of the Local Interaction Score (LIS) and Local Interaction Area (LIA) calculation methodology used in the AFM-LIS system. It covers the mathematical transformations, algorithmic implementation, and the relationship between different scoring metrics.

For information about contact-based analysis extensions, see [Contact Analysis (cLIS/cLIA)](#4.2). For integrated scoring methodology, see [Integrated Scoring (iLIS)](#4.3). For practical usage examples, see [Basic Binary Interaction Analysis](#5.1).

## Core Calculation Methodology

The LIS and LIA calculations form the foundation of protein-protein interaction prediction in the AFM-LIS system. The methodology transforms Predicted Aligned Error (PAE) matrices from AlphaFold predictions into interaction confidence scores through a systematic process.

### PAE Matrix Transformation

The core transformation converts PAE values into confidence scores using the formula:

```
LIS_value = 1 - (PAE_value / PAE_cutoff)  for PAE_value < PAE_cutoff
LIS_value = 0                             for PAE_value >= PAE_cutoff
```

This transformation inverts the PAE values so that lower alignment errors (better predictions) result in higher interaction scores on a 0-1 scale.

#### PAE Transformation Flow

```mermaid
graph TD
    A[PAE_Matrix] --> B{PAE < PAE_cutoff}
    B -->|Yes| C["LIS = 1 - (PAE/cutoff)"]
    B -->|No| D["LIS = 0"]
    C --> E[Transformed_Matrix]
    D --> E
    E --> F["LIA = count(LIS > 0)"]
    E --> G["LIS = mean(LIS > 0)"]
    F --> H[Local_Interaction_Area]
    G --> I[Local_Interaction_Score]
```

**Sources:** [README.md:11](), [lis_analysis_colabfold.py:67-74]()

### Local Interaction Area (LIA) Calculation

LIA represents the count of amino acid pairs that show predicted interactions below the PAE cutoff threshold. It quantifies the size of the interaction interface.

The calculation process involves:
1. Apply PAE cutoff threshold to create binary interaction map
2. Count non-zero entries in the interaction region
3. Sum across both directional interactions (A→B and B→A)

```mermaid
graph LR
    A["PAE_Matrix"] --> B["apply_cutoff()"]
    B --> C["Binary_Map"]
    C --> D["count_nonzero()"]
    D --> E["LIA_Value"]
    
    F["Protein_A_Region"] --> G["LIA_AB"]
    H["Protein_B_Region"] --> I["LIA_BA"] 
    G --> J["LIA_Total"]
    I --> J
```

**Sources:** [lis_analysis_colabfold.py:200](), [integrated_local_interaction_score_20250514.ipynb:171-173]()

### Local Interaction Score (LIS) Calculation

LIS represents the mean confidence of predicted interactions within the interaction interface. It measures the quality of the predicted interactions.

The implementation follows these steps:
1. Extract transformed PAE values where LIS > 0
2. Calculate mean of these positive values
3. Apply per-chain-pair calculation for multi-subunit complexes

#### LIS Calculation Implementation

```mermaid
graph TD
    A["Transformed_PAE"] --> B["extract_positive_values()"]
    B --> C["calculate_mean()"]
    C --> D["LIS_per_chain_pair"]
    
    E["Chain_Lengths"] --> F["cumsum()"]
    F --> G["chain_boundaries"]
    G --> H["submatrix_extraction"]
    H --> B
    
    I["calculate_mean_lis()"] --> J["mean_matrix[i,j]"]
    J --> K["LIS_Result"]
```

**Sources:** [lis_analysis_colabfold.py:99-115](), [lis_analysis_colabfold.py:184]()

## Contact-Based Analysis Integration

The system extends basic LIS/LIA calculations with contact-based analysis using structural distance information. This creates contact LIS (cLIS) and contact LIA (cLIA) metrics that filter interactions based on 3D proximity.

### Contact Map Generation

Contact maps are generated from PDB structural coordinates using Ca/Cb atom distances:

```mermaid
graph TD
    A["PDB_Structure"] --> B["extract_coordinates()"]
    B --> C["CB_atoms"] 
    B --> D["CA_atoms_fallback"]
    C --> E["calculate_distance_matrix()"]
    D --> E
    E --> F{"distance < threshold"}
    F -->|Yes| G["contact = 1"]
    F -->|No| H["contact = 0"]
    G --> I["Contact_Map"]
    H --> I
```

**Sources:** [lis_analysis_colabfold.py:79-94](), [integrated_local_interaction_score_20250514.ipynb:20-57]()

### Combined LIS/Contact Calculation

The system combines PAE-based and structure-based information to create refined interaction scores:

```mermaid
graph LR
    A["Transformed_PAE"] --> C["LIS_Map"]
    B["Contact_Map"] --> D["Structure_Filter"]
    C --> E["Intersection"]
    D --> E
    E --> F["cLIS_Map"]
    F --> G["calculate_mean()"]
    G --> H["cLIS_Score"]
    
    C --> I["count()"]
    I --> J["LIA"]
    F --> K["count()"]
    K --> L["cLIA"]
```

**Sources:** [lis_analysis_colabfold.py:181](), [lis_analysis_colabfold.py:185]()

## Implementation Functions and Data Flow

The calculation methodology is implemented across several key functions that process input data through the transformation pipeline.

### Core Function Mapping

| Function Name | Purpose | Input | Output |
|--------------|---------|--------|---------|
| `transform_pae_matrix` | PAE to LIS conversion | PAE matrix, cutoff | Transformed matrix |
| `calculate_contact_map_from_structure` | Generate contact map | PDB structure, threshold | Contact binary map |
| `calculate_mean_lis` | Average LIS per chain pair | Transformed matrix, chain lengths | Mean LIS matrix |
| `colabfold_lis_analysis_to_df` | Complete analysis pipeline | PDB/JSON files, parameters | Results DataFrame |

**Sources:** [lis_analysis_colabfold.py:67](), [lis_analysis_colabfold.py:79](), [lis_analysis_colabfold.py:99](), [lis_analysis_colabfold.py:120]()

### Data Processing Pipeline

```mermaid
graph TD
    A["PDB_File + JSON_File"] --> B["get_structure()"]
    B --> C["parse_pdb_chains_from_structure()"]
    C --> D["Chain_Order + Chain_Lengths"]
    
    A --> E["read_colabfold_json()"]
    E --> F["PAE_Matrix + Metrics"]
    
    F --> G["transform_pae_matrix()"]
    G --> H["Transformed_PAE"]
    
    B --> I["calculate_contact_map_from_structure()"]
    I --> J["Contact_Map"]
    
    H --> K["calculate_mean_lis()"]
    J --> K
    D --> K
    K --> L["LIS + cLIS + iLIS"]
    
    L --> M["DataFrame_Output"]
```

**Sources:** [lis_analysis_colabfold.py:13](), [lis_analysis_colabfold.py:21](), [lis_analysis_colabfold.py:40](), [lis_analysis_colabfold.py:120-283]()

## Parameter Configuration

The calculation methodology uses several configurable parameters that affect the sensitivity and specificity of interaction detection.

### Key Parameters

| Parameter | Default Value | Purpose | Impact |
|-----------|---------------|---------|---------|
| `pae_cutoff` | 12.0 | PAE threshold for interaction detection | Lower = stricter interaction criteria |
| `distance_cutoff` | 8.0 Å | Contact distance threshold | Lower = stricter contact criteria |

**Sources:** [README.md:19](), [lis_analysis_colabfold.py:294-295]()

### Residue Index Extraction

The system tracks specific residue positions involved in interactions for detailed analysis:

```mermaid
graph TD
    A["LIA_Map"] --> B["np.where(LIA > 0)"]
    B --> C["Row_Indices + Col_Indices"]
    C --> D["np.unique()"]
    D --> E["LIR_indices_A + LIR_indices_B"]
    
    F["cLIA_Map"] --> G["np.where(cLIA > 0)"]
    G --> H["Contact_Row_Indices + Contact_Col_Indices"]
    H --> I["np.unique()"]
    I --> J["cLIR_indices_A + cLIR_indices_B"]
```

**Sources:** [lis_analysis_colabfold.py:206-209](), [integrated_local_interaction_score_20250514.ipynb:199-219]()

---