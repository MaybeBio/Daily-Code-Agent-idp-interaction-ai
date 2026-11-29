# Processing Pipelines

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb)

</details>



## Purpose and Scope

This document provides an overview of the different processing pipelines available in the AFM-LIS system for analyzing AlphaFold-derived protein interaction data. The AFM-LIS system supports multiple processing workflows designed to handle outputs from different AlphaFold versions and execution environments.

For detailed implementation guides of each pipeline, see: AlphaFold2 ColabFold Pipeline ([#2.1](#2.1)), AlphaFold2 Original Pipeline ([#2.2](#2.2)), AlphaFold3 Pipeline ([#2.3](#2.3)), and Integrated Processing Pipeline ([#2.4](#2.4)). For information about the underlying calculation methods and metrics, see Metrics and Analysis ([#4](#4)).

## Pipeline Overview

The AFM-LIS system provides five distinct processing pipelines, each optimized for specific AlphaFold versions and use cases:

| Pipeline | Primary Notebook | Input Source | Environment | Key Features |
|----------|------------------|--------------|-------------|--------------|
| AF2 ColabFold | `alphafold_interaction_scores_github_20240209.ipynb` | ColabFold outputs | Local Jupyter | Standard LIS/LIA analysis |
| AF2 Original | `alphafold_interaction_scores_for_alphafold-multimer_data_v0.31.ipynb` | AlphaFold-Multimer outputs | Local Jupyter | Original AF2 format support |
| AF3 Cloud | `alphafold3_local_interaction_score.ipynb` | AlphaFold3 outputs | Google Colab | Cloud-based processing |
| AF3 Local | `alphafold3_lis_contact_v0.15.ipynb` | AlphaFold3 outputs | Local Jupyter | Advanced contact analysis (cLIS/cLIA) |
| Integrated | `integrated_local_interaction_score_20250514.ipynb` | Multiple sources | Local Jupyter | Batch processing, parallel execution |
| CLI Utility | `lis_analysis_colabfold.py` | ColabFold outputs | Command line | Programmatic access |

## Pipeline Selection Decision Tree

```mermaid
graph TD
    A["Input Data Source"] --> B{"AlphaFold Version?"}
    
    B -->|"AF2/ColabFold"| C{"Processing Environment?"}
    B -->|"AF3"| D{"Analysis Type?"}
    B -->|"Mixed/Multiple"| H["integrated_local_interaction_score_20250514.ipynb"]
    
    C -->|"Jupyter Local"| E["alphafold_interaction_scores_github_20240209.ipynb"]
    C -->|"Command Line"| F["lis_analysis_colabfold.py"]
    C -->|"Original AF2 Format"| G["alphafold_interaction_scores_for_alphafold-multimer_data_v0.31.ipynb"]
    
    D -->|"Standard Analysis"| I{"Preferred Environment?"}
    D -->|"Contact Analysis (cLIS)"| J["alphafold3_lis_contact_v0.15.ipynb"]
    D -->|"Multi-subunit Complex"| J
    
    I -->|"Google Colab"| K["alphafold3_local_interaction_score.ipynb"]
    I -->|"Local Jupyter"| L["alphafold3_lis_contact_v0.15.ipynb"]
    
    E --> M["LIS, LIA, ipTM Analysis"]
    F --> N["Programmatic LIS/LIA"]
    G --> O["Original AF2 Metrics"]
    H --> P["Batch Processing, iLIS"]
    J --> Q["cLIS, cLIA, Distance Filtering"]
    K --> R["Standard AF3 Analysis"]
    L --> Q
```

Sources: [README.md:56-61]()

## Data Processing Architecture

The following diagram shows the core data processing flow across all pipelines, mapping natural language concepts to specific code entities and file structures:

```mermaid
graph TB
    subgraph "Input_Data_Sources"
        PDB_Files["PDB Files<br/>(.pdb structure files)"]
        JSON_Files["JSON Files<br/>(PAE, pTM, ipTM, pLDDT)"]
        Config_Files["Configuration<br/>(thresholds_data_yfh_keep_iLIS.xlsx)"]
    end
    
    subgraph "Pipeline_Notebooks"
        AF2_CF_NB["alphafold_interaction_scores_github_20240209.ipynb<br/>base_path, saving_base_path variables"]
        AF2_OG_NB["alphafold_interaction_scores_for_alphafold-multimer_data_v0.31.ipynb<br/>directory processing loops"]
        AF3_COLAB["alphafold3_local_interaction_score.ipynb<br/>PAE cutoff: 12, distance: 8"]
        AF3_LOCAL["alphafold3_lis_contact_v0.15.ipynb<br/>contact analysis functions"]
        INTEGRATED["integrated_local_interaction_score_20250514.ipynb<br/>multiprocessing support"]
        CLI_UTIL["lis_analysis_colabfold.py<br/>command line interface"]
    end
    
    subgraph "Processing_Functions"
        PAE_PROC["PAE matrix processing<br/>PAE inversion: (31.75 - PAE) / 31.75"]
        LIS_CALC["LIS calculation<br/>mean of inverted PAE values"]
        LIA_CALC["LIA calculation<br/>count of interactions"]
        CLIS_CALC["cLIS calculation<br/>distance-filtered contacts"]
        ILIS_CALC["iLIS calculation<br/>sqrt(LIS × cLIS)"]
    end
    
    subgraph "Output_Generation"
        CSV_OUT["CSV files<br/>tabular results"]
        EXCEL_OUT["Excel files<br/>comprehensive reports"]
        VIZ_OUT["Visualizations<br/>PAE/LIS heatmaps"]
    end
    
    PDB_Files --> AF2_CF_NB
    PDB_Files --> AF2_OG_NB
    PDB_Files --> AF3_COLAB
    PDB_Files --> AF3_LOCAL
    PDB_Files --> CLI_UTIL
    
    JSON_Files --> AF2_CF_NB
    JSON_Files --> AF2_OG_NB
    JSON_Files --> AF3_COLAB
    JSON_Files --> AF3_LOCAL
    JSON_Files --> CLI_UTIL
    
    Config_Files --> INTEGRATED
    
    AF2_CF_NB --> PAE_PROC
    AF2_OG_NB --> PAE_PROC
    CLI_UTIL --> PAE_PROC
    
    AF3_COLAB --> PAE_PROC
    AF3_LOCAL --> PAE_PROC
    AF3_LOCAL --> CLIS_CALC
    
    INTEGRATED --> PAE_PROC
    INTEGRATED --> ILIS_CALC
    
    PAE_PROC --> LIS_CALC
    PAE_PROC --> LIA_CALC
    LIS_CALC --> ILIS_CALC
    CLIS_CALC --> ILIS_CALC
    
    LIS_CALC --> CSV_OUT
    LIA_CALC --> CSV_OUT
    CLIS_CALC --> CSV_OUT
    ILIS_CALC --> CSV_OUT
    
    AF2_CF_NB --> EXCEL_OUT
    AF2_OG_NB --> EXCEL_OUT
    INTEGRATED --> EXCEL_OUT
    
    AF3_COLAB --> VIZ_OUT
    AF3_LOCAL --> VIZ_OUT
```

Sources: [README.md:70-76](), [README.md:11-19]()

## Input and Output Specifications

### Input Requirements

All pipelines require structured input data from AlphaFold predictions:

| File Type | Required Content | Naming Convention | Pipeline Support |
|-----------|------------------|-------------------|-------------------|
| `.pdb` | 3D protein structure coordinates | `protein1___protein2.pdb` | AF2 pipelines |
| `.json` | PAE matrix, pTM, ipTM, pLDDT scores | `protein1___protein2_scores.json` | AF2 pipelines |
| `.pdb` | 3D structure (AF3 format) | Various formats supported | AF3 pipelines |
| `.json` | AF3 confidence scores | Corresponding to PDB files | AF3 pipelines |

### Processing Parameters

Common configurable parameters across pipelines:

| Parameter | Default Value | Purpose | Applicable Pipelines |
|-----------|---------------|---------|---------------------|
| `PAE_cutoff` | 12.0 | Maximum PAE value for interaction consideration | All |
| `distance_cutoff` | 8.0 | Maximum atomic distance for contact analysis | AF3 contact analysis |
| `base_path` | User-defined | Input directory path | Jupyter notebooks |
| `saving_base_path` | User-defined | Output directory path | Jupyter notebooks |

### Output Formats

| Output Type | File Extension | Content Description | Generated By |
|-------------|----------------|---------------------|--------------|
| Tabular Results | `.csv` | LIS, LIA, ipTM, pTM scores | All pipelines |
| Comprehensive Reports | `.xlsx` | Multi-sheet analysis with metadata | Jupyter notebooks |
| Visualizations | `.png`, `.svg` | PAE heatmaps, LIS distribution plots | AF3 pipelines |

Sources: [README.md:71-75](), [README.md:81-87](), [README.md:19]()

## Processing Environments and Execution Models

### Environment-Specific Features

```mermaid
graph TB
    subgraph "Local_Jupyter_Environment"
        LOCAL_FEAT["Local Processing Features"]
        LOCAL_FEAT --> LF1["Direct file system access"]
        LOCAL_FEAT --> LF2["Multiprocessing support"]
        LOCAL_FEAT --> LF3["Large dataset handling"]
        LOCAL_FEAT --> LF4["Custom visualization"]
    end
    
    subgraph "Google_Colab_Environment"
        COLAB_FEAT["Google Colab Features"]
        COLAB_FEAT --> CF1["Cloud-based execution"]
        COLAB_FEAT --> CF2["Pre-installed dependencies"]
        COLAB_FEAT --> CF3["GPU acceleration available"]
        COLAB_FEAT --> CF4["Easy sharing and collaboration"]
    end
    
    subgraph "Command_Line_Environment"
        CLI_FEAT["CLI Features"]
        CLI_FEAT --> CLI1["Scriptable automation"]
        CLI_FEAT --> CLI2["Integration with pipelines"]
        CLI_FEAT --> CLI3["Batch processing"]
        CLI_FEAT --> CLI4["Server deployment ready"]
    end
    
    subgraph "Pipeline_Notebooks"
        LOCAL_NB1["alphafold_interaction_scores_github_20240209.ipynb"]
        LOCAL_NB2["alphafold_interaction_scores_for_alphafold-multimer_data_v0.31.ipynb"]
        LOCAL_NB3["alphafold3_lis_contact_v0.15.ipynb"]
        LOCAL_NB4["integrated_local_interaction_score_20250514.ipynb"]
        
        COLAB_NB["alphafold3_local_interaction_score.ipynb"]
        
        CLI_SCRIPT["lis_analysis_colabfold.py"]
    end
    
    LOCAL_FEAT --> LOCAL_NB1
    LOCAL_FEAT --> LOCAL_NB2
    LOCAL_FEAT --> LOCAL_NB3
    LOCAL_FEAT --> LOCAL_NB4
    
    COLAB_FEAT --> COLAB_NB
    
    CLI_FEAT --> CLI_SCRIPT
```

### Execution Models

| Model | Implementation | Use Case | Resource Requirements |
|-------|----------------|----------|---------------------|
| Sequential Processing | Single-threaded cell execution | Small datasets, interactive analysis | Low CPU, moderate memory |
| Parallel Processing | `multiprocessing.fork` support | Large batch datasets | Multi-core CPU, high memory |
| Cloud Processing | Google Colab runtime | Remote analysis, collaboration | Cloud resources, internet connection |
| Command-line Automation | Python script execution | Production pipelines, CI/CD | Server environment, programmatic access |

Sources: [README.md:50](), [README.md:73](), [README.md:56-61]()

## Pipeline Integration and Data Flow

The integrated processing pipeline combines multiple approaches to provide comprehensive analysis:

```mermaid
graph TD
    subgraph "Data_Sources"
        DS1["ColabFold outputs<br/>(.pdb + .json)"]
        DS2["AF-Multimer outputs<br/>(.pdb + .json)"]
        DS3["AlphaFold3 outputs<br/>(.pdb + .json)"]
        THRESH["Threshold configuration<br/>(thresholds_data_yfh_keep_iLIS.xlsx)"]
    end
    
    subgraph "Processing_Layer"
        PROC1["Standard LIS/LIA<br/>(AF2 pipelines)"]
        PROC2["Contact Analysis<br/>(cLIS/cLIA for AF3)"]
        PROC3["Integrated Scoring<br/>(iLIS calculation)"]
    end
    
    subgraph "Analysis_Components"
        COMP1["PAE matrix inversion<br/>formula: (31.75 - PAE) / 31.75"]
        COMP2["Distance filtering<br/>cutoff: 8.0 Å"]
        COMP3["Geometric mean calculation<br/>iLIS = sqrt(LIS × cLIS)"]
        COMP4["Threshold evaluation<br/>Best/Average LIS/LIA"]
    end
    
    subgraph "Output_Layer"
        OUT1["CSV results<br/>(tabular data)"]
        OUT2["Excel reports<br/>(comprehensive analysis)"]
        OUT3["Visualization<br/>(heatmaps, plots)"]
        OUT4["PPI predictions<br/>(binary classifications)"]
    end
    
    DS1 --> PROC1
    DS2 --> PROC1
    DS3 --> PROC2
    THRESH --> PROC3
    
    PROC1 --> COMP1
    PROC2 --> COMP2
    PROC3 --> COMP3
    
    COMP1 --> COMP4
    COMP2 --> COMP4
    COMP3 --> COMP4
    
    COMP4 --> OUT1
    COMP4 --> OUT2
    COMP4 --> OUT3
    COMP4 --> OUT4
```

Sources: [README.md:11](), [README.md:19](), [README.md:25-28]()

---