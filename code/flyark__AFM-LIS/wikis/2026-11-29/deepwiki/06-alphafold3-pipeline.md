# AlphaFold3 Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphafold3_lis_contact_v0.2.ipynb](alphafold3_lis_contact_v0.2.ipynb)
- [alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb)
- [alphafold3_local_interaction_score_v0.15.ipynb](alphafold3_local_interaction_score_v0.15.ipynb)

</details>



This document describes the processing pipeline for analyzing AlphaFold3 outputs to compute Local Interaction Scores (LIS) and related metrics for protein-protein interaction prediction. The pipeline handles multi-model AF3 predictions and includes advanced contact-based analysis methods.

For AlphaFold2 processing, see [AlphaFold2 ColabFold Pipeline](#2.1) and [AlphaFold2 Original Pipeline](#2.2). For comprehensive multi-pipeline analysis, see [Integrated Processing Pipeline](#2.4).

## Overview

The AlphaFold3 pipeline processes AF3 output files to calculate interaction metrics including traditional LIS/LIA scores plus advanced contact-based metrics (cLIS/cLIA) and integrated scores (iLIS). The pipeline is designed for Google Colab execution and handles the complete workflow from file upload to results export.

```mermaid
graph TD
    subgraph "Input Files"
        ZIP["AF3 Output ZIP"]
        JSON_FULL["*_full_data_*.json<br/>PAE + Chain IDs"]
        JSON_CONF["*_summary_confidences_*.json<br/>ipTM Data"]
        CIF["*_model_*.cif<br/>Structure Files"]
    end
    
    subgraph "Core Processing Functions"
        UPLOAD["File Upload & Extract"]
        PATH_GEN["generate_json_paths()"]
        TRANSFORM["transform_pae_matrix()"]
        MEAN_LIS["calculate_mean_lis()"]
        CONTACT["calculate_contact_map()"]
    end
    
    subgraph "Analysis & Visualization"
        PLOT_SINGLE["afm3_plot()<br/>Individual Models"]
        PLOT_AVG["afm3_plot_average()<br/>Multi-Model Average"]
        TO_DF["afm3_plot_average_to_df()<br/>DataFrame Export"]
    end
    
    subgraph "Output"
        VIZ["6-Panel Visualizations<br/>PAE, LIA, cLIA, LIS, iLIS, ipTM"]
        CSV["*_lis_analysis.csv<br/>Tabular Results"]
    end
    
    ZIP --> UPLOAD
    UPLOAD --> JSON_FULL
    UPLOAD --> JSON_CONF  
    UPLOAD --> CIF
    
    JSON_FULL --> PATH_GEN
    PATH_GEN --> TRANSFORM
    TRANSFORM --> MEAN_LIS
    CIF --> CONTACT
    
    MEAN_LIS --> PLOT_SINGLE
    CONTACT --> PLOT_SINGLE
    JSON_CONF --> PLOT_SINGLE
    
    PLOT_SINGLE --> PLOT_AVG
    PLOT_AVG --> TO_DF
    TO_DF --> CSV
    PLOT_SINGLE --> VIZ
    PLOT_AVG --> VIZ
```

Sources: [alphafold3_local_interaction_score.ipynb:1-1039]()

## Input File Structure

The AlphaFold3 pipeline expects a specific file structure with multiple model predictions:

| File Type | Pattern | Content | Purpose |
|-----------|---------|---------|----------|
| Full Data JSON | `*_full_data_0.json` to `*_full_data_4.json` | PAE matrices, token chain IDs | Core interaction analysis |
| Confidence JSON | `*_summary_confidences_0.json` to `*_summary_confidences_4.json` | ipTM scores per chain pair | Interface confidence metrics |
| Structure CIF | `*_model_0.cif` to `*_model_4.cif` | 3D coordinates | Contact distance calculations |

The pipeline automatically generates file paths using the `generate_json_paths()` function, which creates paths for a configurable number of models (default: 5).

Sources: [alphafold3_local_interaction_score.ipynb:432-445]()

## Core Metrics and Calculations

### Traditional LIS Metrics

The pipeline calculates standard LIS metrics by transforming PAE matrices:

```mermaid
graph LR
    PAE["PAE Matrix<br/>Raw AlphaFold3 Output"]
    TRANSFORM["transform_pae_matrix()<br/>PAE < cutoff → Score 0-1"]
    LIA_MAP["LIA Map<br/>Binary Interaction Matrix"]
    LIS_CALC["calculate_mean_lis()<br/>Per-Subunit Averages"]
    
    PAE --> TRANSFORM
    TRANSFORM --> LIA_MAP
    TRANSFORM --> LIS_CALC
    
    subgraph "Output Metrics"
        LIS["LIS: Local Interaction Score<br/>Mean transformed PAE"]
        LIA["LIA: Local Interaction Area<br/>Count of interactions"]
        LIR["LIR: Local Interaction Residues<br/>Unique residues involved"]
    end
    
    LIS_CALC --> LIS
    LIA_MAP --> LIA
    LIA_MAP --> LIR
```

The `transform_pae_matrix()` function applies the transformation: `score = 1 - (pae_value / pae_cutoff)` for values below the cutoff, zero otherwise.

Sources: [alphafold3_local_interaction_score.ipynb:176-185]()

### Contact-Based Analysis (AF3 Enhancement)

AlphaFold3 pipeline introduces contact-based refinement using structural coordinates:

```mermaid
graph TD
    CIF["CIF Structure File"]
    CONTACT_CALC["calculate_contact_map()<br/>Distance Threshold: 8Å"]
    CONTACT_MAP["Contact Map<br/>Binary Distance Matrix"]
    
    LIA_MAP["LIA Map<br/>From PAE Analysis"]
    COMBINE["Combined Map<br/>LIA ∩ Contact"]
    
    CIF --> CONTACT_CALC
    CONTACT_CALC --> CONTACT_MAP
    LIA_MAP --> COMBINE
    CONTACT_MAP --> COMBINE
    
    subgraph "Contact Metrics"
        CLIS["cLIS: Contact LIS<br/>LIS within contact interface"]
        CLIA["cLIA: Contact LIA<br/>LIA within contact interface"] 
        CLIR["cLIR: Contact LIR<br/>Residues in contact interactions"]
    end
    
    COMBINE --> CLIS
    COMBINE --> CLIA
    COMBINE --> CLIR
```

The contact map calculation handles different atom types, including phosphorus adjustment for nucleic acids.

Sources: [alphafold3_local_interaction_score.ipynb:215-242]()

### Integrated Scoring (iLIS)

The pipeline computes an integrated score combining traditional and contact-based metrics:

**iLIS Formula**: `iLIS = √(LIS × cLIS)`

This geometric mean provides a balanced metric that requires both PAE-based confidence and structural contact evidence.

Sources: [alphafold3_local_interaction_score.ipynb:52](), [alphafold3_local_interaction_score.ipynb:368]()

## Processing Workflow

### Single Model Analysis

The `afm3_plot()` function processes individual models and generates comprehensive visualizations:

```mermaid
graph LR
    subgraph "Input Processing"
        JSON["JSON Full Data"]
        CIF["CIF Structure"]
        CONF["Confidence JSON"]
    end
    
    subgraph "Matrix Calculations"
        PAE_MAT["PAE Matrix"]
        TRANS_PAE["Transformed PAE"]
        CONTACT["Contact Map"]
        COMBINED["Combined Map"]
    end
    
    subgraph "6-Panel Output"
        PANEL1["1. PAE Map"]
        PANEL2["2. LIA Map"]
        PANEL3["3. cLIA Map"] 
        PANEL4["4. LIS Heatmap"]
        PANEL5["5. iLIS Heatmap"]
        PANEL6["6. ipTM Heatmap"]
    end
    
    JSON --> PAE_MAT
    PAE_MAT --> TRANS_PAE
    CIF --> CONTACT
    TRANS_PAE --> COMBINED
    CONTACT --> COMBINED
    
    PAE_MAT --> PANEL1
    TRANS_PAE --> PANEL2
    COMBINED --> PANEL3
    TRANS_PAE --> PANEL4
    COMBINED --> PANEL5
    CONF --> PANEL6
```

Sources: [alphafold3_local_interaction_score.ipynb:275-412]()

### Multi-Model Averaging

The `afm3_plot_average()` function processes multiple models and computes averaged metrics:

| Step | Function | Purpose |
|------|----------|---------|
| 1. Initialize | Sum matrices to None | Prepare accumulators |
| 2. Loop Models | Process each JSON/CIF pair | Calculate individual metrics |
| 3. Accumulate | Sum all matrices | Aggregate across models |
| 4. Average | Divide by model count | Compute final averages |
| 5. Visualize | Generate 6-panel plot | Display averaged results |

Sources: [alphafold3_local_interaction_score.ipynb:447-621]()

### DataFrame Export

The `afm3_plot_average_to_df()` function generates structured CSV output with the following columns:

| Column | Type | Description |
|--------|------|-------------|
| `folder_name` | String | Input directory name |
| `model_number` | String/Int | Model ID or "average" |
| `protein_1`, `protein_2` | Int | Subunit pair identifiers |
| `iLIS` | Float | Integrated LIS score |
| `LIS`, `cLIS` | Float | Local Interaction Scores |
| `LIA`, `cLIA` | Int | Interaction area counts |
| `LIR`, `cLIR` | Int | Residue counts |
| `iptm` | Float | Interface confidence |
| `LIR_indices_A/B` | List | Per-subunit residue indices |
| `cLIR_indices_A/B` | List | Contact residue indices |

The function includes symmetry handling by grouping `(protein_1, protein_2)` and `(protein_2, protein_1)` interactions.

Sources: [alphafold3_local_interaction_score.ipynb:787-1038]()

## Configuration Parameters

The pipeline uses several configurable parameters:

| Parameter | Default | Purpose | Location |
|-----------|---------|---------|----------|
| `pae_cutoff` | 12 | PAE threshold for interactions | `transform_pae_matrix()` |
| `distance_cutoff` | 8.0 | Contact distance threshold (Å) | `calculate_contact_map()` |
| `number_of_models` | 5 | Models to process | `generate_json_paths()` |
| `result_save` | "True" | Enable CSV export | `afm3_plot_average_to_df()` |

Sources: [alphafold3_local_interaction_score.ipynb:1002-1004]()

## Execution Environment

The pipeline is designed for Google Colab execution with the following features:

### File Upload and Management

```mermaid
graph TD
    UPLOAD["files.upload()<br/>ZIP Upload Widget"]
    EXTRACT["zipfile.ZipFile<br/>Auto-extract to /content/alphafold3/"]
    PROCESS["Process Multiple Models<br/>Batch Analysis"]
    SAVE["Auto-save Results<br/>CSV Export"]
    
    UPLOAD --> EXTRACT
    EXTRACT --> PROCESS
    PROCESS --> SAVE
```

### Dependencies and Setup

The notebook automatically installs required packages:
- `biopython` for structure parsing
- Standard scientific libraries (`numpy`, `pandas`, `matplotlib`, `scipy`)

Sources: [alphafold3_local_interaction_score.ipynb:87-91](), [alphafold3_local_interaction_score.ipynb:127-175]()

## Version Differences

The system includes two main AF3 notebooks:

| Notebook | Version | Key Features |
|----------|---------|--------------|
| `alphafold3_local_interaction_score.ipynb` | Main | Complete pipeline, iLIS calculation, residue indices |
| `alphafold3_local_interaction_score_v0.15.ipynb` | v0.15 | Contact analysis focus, simplified output |

The main notebook includes enhanced features like residue index tracking and integrated scoring that are not present in the v0.15 version.

Sources: [alphafold3_local_interaction_score.ipynb:37](), [alphafold3_local_interaction_score_v0.15.ipynb:37]()

## Error Handling and Data Quality

The pipeline includes robust error handling:

- **NaN Handling**: `np.nan_to_num()` applied to all matrices
- **File Validation**: Automatic CIF file path construction and validation
- **Model Flexibility**: Configurable model count for different AF3 outputs
- **Memory Management**: Efficient matrix operations for large protein complexes

The contact map calculation includes special handling for phosphorus-containing residues (nucleic acids) with adjusted distance thresholds.

Sources: [alphafold3_local_interaction_score.ipynb:268-272](), [alphafold3_local_interaction_score.ipynb:806-807]()

---