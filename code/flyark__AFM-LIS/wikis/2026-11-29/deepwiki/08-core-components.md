# Core Components

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphafold3_local_interaction_score.ipynb](alphafold3_local_interaction_score.ipynb)

</details>



This document describes the main software components that make up the AFM-LIS (AlphaFold-Multimer Local Interaction Score) system. It covers the primary processing notebooks, utility scripts, and configuration files that form the system's architecture.

For specific usage workflows and examples, see [Usage Examples and Workflows](#5). For detailed explanation of the calculation methods and algorithms, see [Metrics and Analysis](#4).

## System Architecture Overview

The AFM-LIS system consists of three main categories of components: Jupyter notebooks for interactive processing, Python utilities for programmatic access, and configuration files that define analysis parameters and thresholds.

### Component Categories

```mermaid
graph TB
    subgraph "Jupyter Notebooks"
        NB_CF["alphafold_interaction_scores_github_20240209.ipynb"]
        NB_AF2["alphafold_interaction_scores_for_alphafold-multimer_v0.31.ipynb"]
        NB_AF3_LOCAL["alphafold3_lis_contact_v0.15.ipynb"]
        NB_AF3_COLAB["alphafold3_local_interaction_score.ipynb"]
        NB_INTEGRATED["integrated_local_interaction_score_20250514.ipynb"]
    end
    
    subgraph "Python Utilities"
        PY_UTIL["lis_analysis_colabfold.py"]
        PY_LIB["Core Processing Functions"]
    end
    
    subgraph "Configuration & Thresholds"
        THRESH_MAIN["thresholds_data_yfh_keep_iLIS.xlsx"]
        THRESH_OLD["old/metrics_optimal_threshold.xlsx"]
        CONFIG["Processing Parameters"]
    end
    
    subgraph "Data Flow"
        INPUT["PDB + JSON Files"]
        OUTPUT["CSV + Excel Results"]
    end
    
    INPUT --> NB_CF
    INPUT --> NB_AF2
    INPUT --> NB_AF3_LOCAL
    INPUT --> NB_AF3_COLAB
    INPUT --> PY_UTIL
    
    THRESH_MAIN --> NB_AF3_LOCAL
    THRESH_OLD --> NB_CF
    CONFIG --> NB_CF
    CONFIG --> NB_AF2
    CONFIG --> NB_AF3_LOCAL
    
    NB_CF --> OUTPUT
    NB_AF2 --> OUTPUT
    NB_AF3_LOCAL --> OUTPUT
    NB_AF3_COLAB --> OUTPUT
    NB_INTEGRATED --> OUTPUT
    PY_UTIL --> OUTPUT
```

**Sources:** [README.md:56-60]()

### Processing Component Matrix

The system supports different AlphaFold versions through specialized components:

| Component | AlphaFold Version | Platform | Primary Use Case |
|-----------|------------------|----------|------------------|
| `alphafold_interaction_scores_github_20240209.ipynb` | AF2 ColabFold | Local | Standard binary PPI analysis |
| `alphafold_interaction_scores_for_alphafold-multimer_v0.31.ipynb` | AF2 Original | Local | Original AF2-Multimer output |
| `alphafold3_lis_contact_v0.15.ipynb` | AF3 | Local | Multi-subunit contact analysis |
| `alphafold3_local_interaction_score.ipynb` | AF3 | Google Colab | Cloud-based AF3 processing |
| `lis_analysis_colabfold.py` | AF2 ColabFold | CLI | Batch processing utility |
| `integrated_local_interaction_score_20250514.ipynb` | Multi-version | Local | Comprehensive pipeline |

**Sources:** [README.md:56-60]()

## Component Interface Architecture

### Data Processing Flow

```mermaid
graph LR
    subgraph "Input Processing"
        PDB["PDB Files"] --> PARSER["File Parser"]
        JSON["JSON Files<br/>(PAE, pTM, ipTM)"] --> PARSER
        PARSER --> DATA_STRUCT["Data Structures"]
    end
    
    subgraph "Core Processing Components"
        DATA_STRUCT --> PAE_PROC["PAE Matrix Processor"]
        DATA_STRUCT --> STRUCT_PROC["Structure Distance Calculator"]
        
        PAE_PROC --> LIS_CALC["LIS Calculator"]
        PAE_PROC --> LIA_CALC["LIA Calculator"]
        
        STRUCT_PROC --> CLIS_CALC["cLIS Calculator"]
        STRUCT_PROC --> CLIA_CALC["cLIA Calculator"]
        
        LIS_CALC --> INTEGRATOR["iLIS Integrator"]
        CLIS_CALC --> INTEGRATOR
    end
    
    subgraph "Configuration Interface"
        PAE_CUTOFF["pae_cutoff: 12"] --> PAE_PROC
        DIST_CUTOFF["distance_cutoff: 8"] --> STRUCT_PROC
        THRESH_FILE["thresholds_data_yfh_keep_iLIS.xlsx"] --> INTEGRATOR
    end
    
    subgraph "Output Interface"
        INTEGRATOR --> CSV_OUT["CSV Files"]
        INTEGRATOR --> EXCEL_OUT["Excel Reports"]
        INTEGRATOR --> VIZ_OUT["Heatmap Visualizations"]
    end
```

**Sources:** [README.md:11](), [README.md:19]()

### Variable and Parameter Structure

The core components use standardized variable names and parameters across different notebooks:

```mermaid
graph TB
    subgraph "Path Configuration"
        BASE_PATH["base_path<br/>Input directory"]
        SAVE_PATH["saving_base_path<br/>Output directory"]
    end
    
    subgraph "Processing Parameters"
        PAE_CUT["pae_cutoff = 12<br/>PAE threshold"]
        DIST_CUT["distance_cutoff = 8<br/>Structure distance limit"]
        SEP["separator = '___'<br/>Filename separator"]
    end
    
    subgraph "Calculation Variables"
        PAE_MAT["pae_matrix<br/>Raw PAE data"]
        DIST_MAT["distance_matrix<br/>Structural distances"]
        LIS_VAL["lis_value<br/>Local Interaction Score"]
        LIA_VAL["lia_value<br/>Local Interaction Area"]
        CLIS_VAL["clis_value<br/>Contact LIS"]
        ILIS_VAL["ilis_value<br/>Integrated LIS"]
    end
    
    subgraph "Output Structures"
        RESULTS_DF["results_dataframe<br/>Comprehensive results"]
        CSV_FILE["output.csv<br/>Tabular data"]
        EXCEL_FILE["output.xlsx<br/>Formatted report"]
    end
    
    BASE_PATH --> PAE_MAT
    SAVE_PATH --> CSV_FILE
    PAE_CUT --> LIS_VAL
    DIST_CUT --> CLIS_VAL
    
    PAE_MAT --> LIS_VAL
    DIST_MAT --> CLIS_VAL
    LIS_VAL --> ILIS_VAL
    CLIS_VAL --> ILIS_VAL
    
    ILIS_VAL --> RESULTS_DF
    RESULTS_DF --> CSV_FILE
    RESULTS_DF --> EXCEL_FILE
```

**Sources:** [README.md:81-85]()

## File Naming and Organization Conventions

### Standard File Structure

The system expects specific file naming patterns for proper operation:

| File Type | Naming Convention | Example |
|-----------|------------------|---------|
| Input PDB | `protein1___protein2.pdb` | `ProteinA___ProteinB.pdb` |
| Input JSON | `protein1___protein2.json` | `ProteinA___ProteinB.json` |
| Output CSV | `interaction_scores_YYYYMMDD.csv` | `interaction_scores_20240209.csv` |
| Notebooks | `component_version_date.ipynb` | `alphafold3_lis_contact_v0.15.ipynb` |
| Thresholds | `thresholds_data_dataset.xlsx` | `thresholds_data_yfh_keep_iLIS.xlsx` |

The triple underscore (`___`) separator is a critical requirement for protein pair identification across all components.

**Sources:** [README.md:81]()

### Component Version Tracking

```mermaid
graph LR
    subgraph "Current Active Versions"
        AF2_CF_V["v20240209<br/>ColabFold Processing"]
        AF2_ORIG_V["v0.31<br/>Original AF2-Multimer"]
        AF3_LOCAL_V["v0.15<br/>Local AF3 + Contact"]
        AF3_COLAB_V["Current<br/>Colab AF3"]
        INTEGRATED_V["v20250514<br/>Integrated Pipeline"]
    end
    
    subgraph "Legacy Versions"
        OLD_DIR["old/ directory<br/>Previous versions"]
        METRICS_OLD["metrics_optimal_threshold.xlsx<br/>Legacy thresholds"]
    end
    
    AF2_CF_V --> OLD_DIR
    AF2_ORIG_V --> OLD_DIR
    AF3_LOCAL_V --> METRICS_OLD
```

**Sources:** [README.md:58-60]()

## Component Interfaces and Dependencies

### Multiprocessing Support

Key components implement multiprocessing capabilities for enhanced performance:

- **Fork-based multiprocessing**: Available in local Jupyter notebooks
- **Parallel file processing**: Batch processing of multiple protein pairs
- **Memory management**: Efficient handling of large PAE matrices

**Sources:** [README.md:50](), [README.md:73]()

### External Dependencies

| Component | Primary Dependencies | Version Requirements |
|-----------|---------------------|---------------------|
| All notebooks | `numpy`, `pandas`, `biopython` | numpy≥1.19.4, pandas≥1.1.4 |
| Excel output | `openpyxl` | ≥3.0.5 |
| Python utilities | `multiprocessing` | Fork support required |
| Visualization | `matplotlib`, `seaborn` | Standard versions |

**Sources:** [README.md:44-52]()

### Configuration Parameter Interfaces

The system uses standardized parameter names across components:

- `pae_cutoff`: PAE threshold for interaction identification (default: 12)
- `distance_cutoff`: Structural distance limit for contact analysis (default: 8)
- `base_path`: Input directory path for PDB/JSON files
- `saving_base_path`: Output directory for results
- Threshold values loaded from Excel configuration files

**Sources:** [README.md:19]()

---